"""One linear solve A x = b with a direct factorization: what a static problem needs (mechanics.release), and a
driven one at each of its frequencies.

The same factorization as the eigensolver's (linalg/direct.py), with its symmetry test, fallbacks and memory
limit, used once. The residual ``|A x - b| / |b|`` of the solution itself is measured and returned; while it is above
REFINE_ABOVE the solution is corrected with the same factorization (iterative refinement), which costs one more
solve each time and takes a large, badly scaled problem (a film of millimetres with elements of 0.1 µm) from 1e-7
to 1e-13.

`ShiftedSolver` solves (A - λM) x = b for one λ after another (a driven sweep). The matrices of a sweep share
their sparsity pattern, so with MKL PARDISO A and M are converted once, the ordering of the first λ is used for
all, and each further λ costs the numeric factorization and its solves only.
"""

from __future__ import annotations

import time
import warnings
from typing import TYPE_CHECKING

import numpy as np
import scipy.sparse as sparse

from ..messages import InaccurateFactorizationWarning, InaccurateSolveWarning, warn
from . import checks
from .direct import auto_backends, factorize
from .operators import matvec_on_free_dofs, shifted_matrix, to_scipy
from .pardiso import SYMMETRIC_STORAGE, MklPardiso, mkl_available, stored_form

if TYPE_CHECKING:
    from collections.abc import Callable, Sequence
    from typing import Any

    import scipy.sparse as sp
    from ngsolve import BaseMatrix
    from numpy.typing import ArrayLike

RESIDUAL_LIMIT = 1e-8
"""`solve` warns when |A x - b| / |b| is above this, unless given another `residual_limit`."""

FILM_RESIDUAL_LIMIT = 1e-6
"""The limit for the heat equation on a film meshed in prisms (``mesh.film``), which the thermal solvers pass. A
film 50 nm thick and mm long has a condition number near (L/h)² ≈ 1e9, and |A x - b| / |b| then stops at 1e-8 to
4e-8 after refinement, while its backward error is at round-off (2e-16) and its results are exact to 2e-7
(VALIDATION.md, "Heat in time against exact answers"). A singular matrix still shows: an insulated static problem,
or a piece that nothing holds, leaves 0.1 or more. It stands here beside RESIDUAL_LIMIT, the value it replaces as
`residual_limit`; the one place that chooses between them is ``ThermalProblem.residual_limit``
(physics/thermal/forms.py, by ``mesh.film.is_film``)."""

REFINE_ABOVE = 1e-11
"""While the residual is above this, the solution is corrected with one more solve, at most MAX_REFINEMENTS times."""

MAX_REFINEMENTS = 3


def solve(
    matrix: BaseMatrix | sp.spmatrix,
    rhs: ArrayLike,
    symmetry: str = "complex_symmetric",
    free_dofs: np.ndarray | None = None,
    backend: str = "auto",
    residual_limit: float = RESIDUAL_LIMIT,
) -> tuple[np.ndarray, dict[str, Any]]:
    """The solution of A x = b on the free DOF.

    Parameters
    ----------
    matrix : ngsolve.BaseMatrix or scipy sparse matrix
        A: an assembled NGSolve matrix (then give `free_dofs`), or a scipy sparse matrix already restricted to the
        free DOF.
    rhs : array_like of complex
        The right-hand side b on the free DOF, a numpy vector.
    symmetry : str, default "complex_symmetric"
        What A is declared to be: ``"complex_symmetric"``, ``"hermitian"``, ``"general"`` or ``"real_symmetric"``
        (linalg/checks.py; ``direct.real_symmetry`` says whether a matrix is real).
    free_dofs : ndarray of int, optional
        The indices of the free DOF, from ``operators.free_dof_indices``: needed for an NGSolve matrix.
    backend : str, default "auto"
        The direct solver, ``"auto"`` or one of ``linalg.direct.BACKENDS``.
    residual_limit : float, default RESIDUAL_LIMIT
        Warn when ``|A x - b| / |b|`` is above this (FILM_RESIDUAL_LIMIT for a film).

    Returns
    -------
    x : ndarray of complex
        The solution on the free DOF. Real for a ``"real_symmetric"`` A and a b without an imaginary part, which
        are then solved in real arithmetic.
    info : dict
        What ``linalg.direct.factorize`` measured (backend, factor_gb, symmetry_error, ...), and ``residual``, the
        ``|A x - b| / |b|`` of this solution, ``refinements``, how often it was corrected, and ``seconds``.

    Warns
    -----
    SimulationWarning
        If the residual of the solution is above `residual_limit`.

    Raises
    ------
    FloatingPointError
        If the solution is not finite (NaN or infinity).
    """
    started = time.perf_counter()
    rhs = np.asarray(rhs)
    # A real matrix and a real b: solved in real numbers. A complex b on a real factorization costs two solves.
    real = symmetry == "real_symmetric" and not (np.iscomplexobj(rhs) and np.any(rhs.imag))
    rhs = np.ascontiguousarray(rhs.real, dtype=float) if real else rhs.astype(complex)
    if free_dofs is None:
        free_dofs = np.arange(matrix.shape[0])
    # The factorization tests itself with one solve and warns when that is inaccurate. Here the refinement below
    # deals with it, and the residual that counts is the one after it: that warning is held back.
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", InaccurateFactorizationWarning)
        factorization = factorize(matrix, symmetry, free_dofs if hasattr(matrix, "CreateColVector") else None, backend)
    apply, invert = matvec_on_free_dofs(matrix, free_dofs), factorization.solve
    if real:  # the matrix may be stored in complex numbers, and another backend than PARDISO factorizes it so
        product = apply
        apply, invert = (lambda x: np.real(product(x))), (lambda b: np.real(factorization.solve(b)))
    try:
        solution, residual, refinements = _refined(apply, invert, rhs, residual_limit)
    finally:
        factorization.close()
    info = {
        **factorization.info,
        "residual": residual,
        "refinements": refinements,
        "seconds": time.perf_counter() - started,
    }
    return solution, info


def _refined(
    apply: Callable, invert: Callable, rhs: np.ndarray, limit: float = RESIDUAL_LIMIT
) -> tuple[np.ndarray, float, int]:
    """x = A⁻¹ b by `invert`, corrected with it while its residual (by `apply`, x -> A x) is above REFINE_ABOVE and
    falls. Returns (x, ``|A x - b| / |b|``, the number of corrections); warns above `limit`."""
    scale = np.linalg.norm(rhs)
    refinements = 0
    solution = np.asarray(invert(rhs))
    left = rhs - apply(solution)
    residual = float(np.linalg.norm(left) / scale) if scale else 0.0
    while residual > REFINE_ABOVE and refinements < MAX_REFINEMENTS:
        corrected = solution + np.asarray(invert(left))
        left_after = rhs - apply(corrected)
        after = float(np.linalg.norm(left_after) / scale)
        if after >= residual:  # no gain: the factorization is as good as it gets
            break
        solution, left, residual, refinements = corrected, left_after, after, refinements + 1
    if not np.isfinite(residual):  # NaN compares as False with every limit: it would pass as an accurate solve
        raise FloatingPointError(
            "The linear solve returned values that are not finite (NaN or infinity): the matrix or the right-hand "
            "side holds such values, or the direct solver broke down. Run phofo_sim.check_environment() to see which "
            "solver is used, and try another with backend=..."
        )
    if residual > limit:
        warn(
            InaccurateSolveWarning(
                f"The linear solve is inaccurate: |A x - b| / |b| = {residual:.1e} (expected below {limit:.0e}). "
                f"The matrix may be singular: for a static problem, a structure that nothing holds in place.",
                residual,
            )
        )
    return solution, residual, refinements


class ShiftedSolver:
    """The solutions of (A - λM) x = b for one λ after another, as `solve` gives each: a driven sweep.

    With MKL PARDISO and a symmetric declaration, what does not depend on λ is done once: the stored halves of A
    and M are taken from NGSolve once, on one sparsity pattern, so that the values of A - λM follow without forming
    that matrix; PARDISO's analysis (the ordering) runs for the first λ, with ``ps.limit_memory`` checked before
    its factorization; and every further λ is a numeric factorization with that ordering, none for the λ factorized
    last (``MklPardiso.refactorize_values``). The symmetry is tested at the first λ. Each solution's own residual is
    measured with A and M and corrected as in `solve`; the factorization's test solve, whose result `solve` drops,
    is left out.

    With another backend, with the declaration ``"general"`` (its analysis depends on the values), or when PARDISO
    or the symmetry test fails at the first λ, each λ is `solve` on the matrix A - λM, as before.

    Parameters
    ----------
    a_matrix : ngsolve.BaseMatrix or scipy sparse matrix
        The assembled A (then give `free_dofs`), or a scipy sparse matrix already restricted to the free DOF.
    m_matrix : ngsolve.BaseMatrix or scipy sparse matrix
        M, of the same kind as `a_matrix` and on the same space.
    symmetry : str
        What A - λM is declared to be (linalg/checks.py).
    free_dofs : ndarray of int, optional
        The indices of the free DOF, from ``operators.free_dof_indices``: needed for NGSolve matrices.
    backend : str, default "auto"
        The direct solver, ``"auto"`` or one of ``linalg.direct.BACKENDS``.
    residual_limit : float, default RESIDUAL_LIMIT
        Warn when a solution's ``|A x - b| / |b|`` is above this, as in `solve`.
    positive_definite : bool, default False
        A ``"real_symmetric"`` A - λM positive definite at every λ given (K + C/γh of a heat step): MKL PARDISO
        factorizes it by Cholesky. Its symmetric indefinite factorization perturbs pivots of such a matrix when M's
        diagonal spans many decades (high-order elements, graded meshes), which refinement does not repair. If
        Cholesky fails at a λ (the matrix is not positive definite there): with ``backend="auto"`` a warning says
        so, and that λ and the later ones are each factorized anew by `solve`, as symmetric indefinite matrices;
        with ``backend="mkl"`` the error is raised, as every failure of a backend asked for by name is. Without
        MKL PARDISO it changes nothing.

    Attributes
    ----------
    reuses : bool
        Whether the factorization is kept from one λ to the next (False: each λ is `solve` on its own).

    Examples
    --------
    >>> solver = ShiftedSolver(problem.a.mat, problem.m.mat, problem.symmetry, free)
    >>> for shift in shifts:
    ...     x, info = solver.solve(shift, b)
    >>> solver.close()
    """

    def __init__(
        self,
        a_matrix: BaseMatrix | sp.spmatrix,
        m_matrix: BaseMatrix | sp.spmatrix,
        symmetry: str,
        free_dofs: np.ndarray | None = None,
        backend: str = "auto",
        residual_limit: float = RESIDUAL_LIMIT,
        positive_definite: bool = False,
    ) -> None:
        checks.check_symmetry_kind(symmetry)
        if positive_definite and symmetry != "real_symmetric":
            raise ValueError(f"positive_definite needs real_symmetric, not {symmetry}.")
        self.positive_definite = positive_definite
        if free_dofs is None:
            free_dofs = np.arange(a_matrix.shape[0])
        self.a_matrix, self.m_matrix, self.symmetry, self.free_dofs = a_matrix, m_matrix, symmetry, free_dofs
        self.backend, self.residual_limit = backend, residual_limit
        with_mkl = backend == "mkl" or (backend == "auto" and "mkl" in auto_backends())
        self.reuses = with_mkl and symmetry in SYMMETRIC_STORAGE and mkl_available()
        self._pardiso, self._pattern, self._a_values, self._m_values = None, None, None, None
        self._apply_a, self._apply_m, self._symmetry_error = None, None, None
        self._shift = None  # the λ factorized now: a repeated λ is solved with it

    def solve(self, shift: complex, rhs: ArrayLike) -> tuple[np.ndarray, dict[str, Any]]:
        """The solution of (A - shift M) x = b on the free DOF.

        Parameters
        ----------
        shift : complex
            The shift λ.
        rhs : array_like of complex
            The right-hand side b on the free DOF.

        Returns
        -------
        x : ndarray of complex
            The solution on the free DOF.
        info : dict
            As `solve` gives it: the factorization's measurements, and ``residual``, ``refinements`` and
            ``seconds`` of this solution. ``refactorizations`` counts the λ factorized with the ordering of the
            first (MKL PARDISO); ``solve_residual`` is None there (no test solve).

        Raises
        ------
        MemoryLimitExceeded
            If the factorization is predicted to need more than ``ps.limit_memory`` (before the first one starts).
        RuntimeError, OSError or ValueError
            With ``backend="mkl"``, if MKL PARDISO cannot factorize the matrix: with `positive_definite`, a matrix
            that is not positive definite at this shift (PARDISO's error -4). With ``"auto"`` these warn, and the
            sweep goes on with a factorization of its own for each shift.

        Warns
        -----
        SimulationWarning
            If the factorization of the sweep could not be kept (``backend="auto"``), and as `solve` warns.
        """
        started = time.perf_counter()
        shift = complex(shift)
        if self.reuses:
            try:
                self._factorize(shift)
            except (OSError, RuntimeError, ValueError) as error:  # not a memory error: as before, with its fallbacks
                self.close()
                self.reuses = False
                if self.backend == "mkl":
                    raise
                if self.positive_definite and isinstance(error, RuntimeError):
                    warn(
                        f"The Cholesky factorization of a sweep declared positive definite failed ({error}): the "
                        "matrix is not positive definite at this shift. The factorization could not be kept; this "
                        "shift and the later ones are each factorized anew, as symmetric indefinite matrices."
                    )
                else:
                    warn(
                        f"The factorization of a sweep could not be kept ({error}); each frequency is factorized anew."
                    )
        if not self.reuses:
            shifted = shifted_matrix(self.a_matrix, self.m_matrix, shift)
            return solve(shifted, rhs, self.symmetry, self.free_dofs, self.backend, self.residual_limit)
        rhs = np.asarray(rhs, dtype=complex)

        def apply(x):
            return self._apply_a(x) - shift * self._apply_m(x)

        solution, residual, refinements = _refined(apply, self._pardiso.solve, rhs, self.residual_limit)
        info = dict(
            declared_symmetry=self.symmetry,
            size=len(self.free_dofs),
            symmetry_error=self._symmetry_error,
            symmetry=self.symmetry,
            backend="mkl",
            **self._pardiso.info,
            solve_residual=None,
            residual=residual,
            refinements=refinements,
            seconds=time.perf_counter() - started,
        )
        return solution, info

    def _factorize(self, shift: complex) -> None:
        """PARDISO's factorization of A - shift M: the first with its analysis, the others numeric only."""
        if self._pardiso is not None:
            if shift != self._shift:
                self._pardiso.refactorize_values(self._a_values - shift * self._m_values)
                self._shift = shift
            return
        free = self.free_dofs
        self._apply_a = matvec_on_free_dofs(self.a_matrix, free)
        self._apply_m = matvec_on_free_dofs(self.m_matrix, free)

        def apply(x):
            return self._apply_a(x) - shift * self._apply_m(x)

        error = checks.symmetry_error(apply, len(free), self.symmetry)
        if error > checks.SYMMETRY_TOLERANCE:
            raise ValueError(f"declared {self.symmetry}, relative asymmetry {error:.1e}")
        self._symmetry_error = error
        self._pattern, (self._a_values, self._m_values) = _on_one_pattern(
            [
                stored_form(to_scipy(matrix, None if sparse.issparse(matrix) else free), self.symmetry)
                for matrix in (self.a_matrix, self.m_matrix)
            ]
        )
        first = sparse.csr_matrix(
            (self._a_values - shift * self._m_values, self._pattern.indices, self._pattern.indptr),
            shape=self._pattern.shape,
        )
        self._pardiso = MklPardiso(first, self.symmetry, stored=True, positive_definite=self.positive_definite)
        self._shift = shift

    def replace_m(self, m_matrix: BaseMatrix | sp.spmatrix) -> None:
        """Another M from the next `solve` on, as for a material whose ε follows the frequency.

        The ordering of the factorization is kept where the new M has its entries at the same places, as a form of the
        same space has; else it is found again.

        Parameters
        ----------
        m_matrix : ngsolve.BaseMatrix or scipy sparse matrix
            M, of the same kind and size as the one before, and with the same symmetry.
        """
        self.m_matrix, self._shift = m_matrix, None
        if self._pardiso is None:
            return
        free = self.free_dofs
        self._apply_m = matvec_on_free_dofs(m_matrix, free)
        before = self._pattern
        a = sparse.csr_matrix((self._a_values, before.indices, before.indptr), shape=before.shape)
        m = stored_form(to_scipy(m_matrix, None if sparse.issparse(m_matrix) else free), self.symmetry)
        pattern, (a_values, m_values) = _on_one_pattern([a, m])
        if pattern.nnz != before.nnz:
            self.close()  # the next solve starts anew
        else:
            self._a_values, self._m_values = a_values, m_values

    def close(self) -> None:
        """Free the memory of the factorization and of the stored A and M. Closing it again does nothing."""
        if self._pardiso is not None:
            self._pardiso.close()
        self._pardiso, self._pattern, self._a_values, self._m_values = None, None, None, None
        self._shift = None


def _on_one_pattern(matrices: Sequence[sparse.csr_matrix]) -> tuple[sparse.csr_matrix, list[np.ndarray]]:
    """Sorted CSR matrices of one shape on the union of their sparsity patterns. Returns (a CSR matrix with that
    pattern, the values of each matrix in it, 0 where it has no entry). Matrices of one pattern, as A and M of one
    space are, keep it, and their values are not copied."""
    first = matrices[0]
    if all(
        m.nnz == first.nnz and np.array_equal(m.indptr, first.indptr) and np.array_equal(m.indices, first.indices)
        for m in matrices[1:]
    ):
        return first, [m.data for m in matrices]
    ones = [sparse.csr_matrix((np.ones(m.nnz), m.indices, m.indptr), shape=m.shape) for m in matrices]
    union = sum(ones[1:], ones[0]).tocsr()
    union.sort_indices()
    columns = union.shape[1]
    rows = np.repeat(np.arange(union.shape[0]), np.diff(union.indptr))
    keys = rows * columns + union.indices  # increasing: sorted rows, sorted columns in each
    values = []
    for m in matrices:
        own = np.repeat(np.arange(m.shape[0]), np.diff(m.indptr)) * columns + m.indices
        placed = np.zeros(union.nnz, dtype=m.dtype)
        placed[np.searchsorted(keys, own)] = m.data
        values.append(placed)
    return union, values
