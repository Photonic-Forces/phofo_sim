"""Factorize a sparse matrix once, then solve with it many times: the core of the shift-invert eigensolver.

`factorize` does three things around the factorization itself:

1. **Symmetry test before factorizing.** The declared symmetry ("complex_symmetric", "hermitian", "general")
   picks the fast solver path. If the matrix fails the test, a warning is shown and the safe general path is
   used instead (about twice the memory). "real_symmetric" is a real matrix: MKL PARDISO and cuDSS factorize it in
   real arithmetic (a smaller factor: half the memory of its values, about 0.65 of PARDISO's whole factor with its
   indices; linalg/eigen.py) and count its eigenvalues by sign
   (``info["negative_eigenvalues"]``); the other backends factorize it as complex symmetric and give no count
   (None). `real_symmetry` says whether a matrix stored in complex numbers is one; the eigensolver factorizes
   A - σM so when asked (``eigen.solve(..., real_arithmetic=True)``: less memory, slower solves).
2. **The fastest available solver, with fallbacks.** In order of preference::

      "mkl"              MKL PARDISO called directly (linalg/pardiso.py), half the memory for symmetric matrices
      "accelerate"       Apple Accelerate (linalg/accelerate.py): macOS only, half the memory for symmetric
                         matrices as PARDISO
      "sparsecholesky"   NGSolve's own LDLᵀ factorization: complex symmetric matrices only, no pivoting
      "umfpack"          UMFPACK through NGSolve
      "scipy"            SciPy's SuperLU: always available, slowest

   ``backend="auto"`` takes the first that works and says so if it had to fall back. It leaves out what cannot
   exist on this computer (`auto_backends`): Accelerate anywhere but on macOS, MKL on Apple Silicon.

   One more backend is only used when asked for by name::

      "cudss"            NVIDIA cuDSS on the GPU (linalg/cudss.py): needs nvmath-python and an NVIDIA GPU with
                         room for the factor; solves about 6 times faster than PARDISO,
                         factorizes no faster

   ``backend="cudss"`` falls back to the ``"auto"`` backends, with a warning that says why, when cuDSS is not
   installed, finds no GPU, or predicts more GPU memory than is free.

   "accelerate" is the fast path on Apple Silicon (VALIDATION.md, "Apple Accelerate as the direct solver").

   "sparsecholesky" is what remains there without Accelerate (before macOS 15.5, or without Apple's command line
   tools). It factorizes A = LDLᵀ without conjugation, so it is used only for symmetry "complex_symmetric" (on a
   Hermitian matrix it gives wrong results without an error). It does not pivot, so when it is a fallback
   (``backend="auto"``, or ``"cudss"`` that could not be used) its solve residual is checked at once, and an
   inaccurate factorization is replaced by the next backend.

   Every factorization is tested with one solve. If that gives NaN or infinity, the backend counts as failed: the
   next one is taken, or a RuntimeError names it when there is none (a backend asked for by name).

   With ps.limit_memory set, MKL PARDISO, Accelerate and cuDSS refuse a factorization predicted to need more,
   counting what the process holds already (MemoryLimitExceeded, before it starts). That is no reason to fall
   back, and neither is running out of memory while factorizing (PardisoMemoryError, AccelerateMemoryError): the
   other backends would need more memory, not less (on a cavity of 9.3M unknowns a second solver, tried after
   PARDISO had run out, ran another 4 minutes and failed too).
3. **Solve residual after factorizing.** One random right-hand side, checked with the full matrix. A residual that is
   only the rounding of A x (its backward error is at round-off, linalg/checks.py) is not reported as inaccurate.

Everything measured is in ``factorization.info``.
"""

from __future__ import annotations

import platform
import sys
import time
from typing import TYPE_CHECKING

import numpy as np
import scipy.sparse as sp

from ..environment import memory_limit_gb
from ..messages import InaccurateFactorizationWarning, warn
from . import checks
from .operators import by_columns, is_ngsolve_matrix, matvec_on_free_dofs, to_scipy
from .pardiso import MklPardiso, stored_form

if TYPE_CHECKING:
    from collections.abc import Callable
    from typing import Any

    from ngsolve import BaseMatrix
    from numpy.typing import ArrayLike

BACKENDS = ("mkl", "accelerate", "sparsecholesky", "umfpack", "scipy", "cudss")
NGSOLVE_BACKENDS = ("sparsecholesky", "umfpack")
"""The backends that are NGSolve inverses: they need the NGSolve matrix."""
OPT_IN_BACKENDS = ("cudss",)
"""The backends that ``backend="auto"`` never takes: only asked for by name."""
PREDICTS_MEMORY = ("mkl", "accelerate", "cudss")
"""The backends that check ps.limit_memory: they predict their memory before they factorize."""


def auto_backends() -> tuple[str, ...]:
    """BACKENDS as ``backend="auto"`` tries them on this computer.

    Without those that cannot exist here, so that their absence is not reported as a fallback. Accelerate exists
    only on macOS, MKL not on Apple Silicon. Without OPT_IN_BACKENDS too.

    Returns
    -------
    tuple of str
        The names of the backends, in order of preference.
    """
    backends = tuple(name for name in BACKENDS if name not in OPT_IN_BACKENDS)
    if sys.platform != "darwin":
        return tuple(name for name in backends if name != "accelerate")
    if platform.machine() == "arm64":
        return tuple(name for name in backends if name != "mkl")
    return backends


class Factorization:
    """A factorized matrix.

    Call ``solve(b)`` for A⁻¹ b on the free DOF, ``close()`` to free its memory.

    Parameters
    ----------
    solve_function : callable
        ``solve_function(b)`` returns A⁻¹ b on the free DOF.
    info : dict
        What was measured, kept as the attribute ``info``. Of a factorization from `factorize` it holds: backend,
        symmetry and PARDISO matrix type used, symmetry_error, solve_residual, backward_error, perturbed_pivots,
        factor_gb, seconds, and fallback_reason if the preferred path was not taken; positive_eigenvalues and
        negative_eigenvalues for symmetry ``"real_symmetric"`` with MKL PARDISO or cuDSS (None otherwise).
    close_function : callable, optional
        Frees the memory of the factorization; ``close()`` calls it.
    """

    def __init__(
        self,
        solve_function: Callable[[np.ndarray], np.ndarray],
        info: dict[str, Any],
        close_function: Callable[[], None] | None = None,
    ) -> None:
        self._solve = solve_function
        self._close = close_function
        self.info = info

    def solve(self, rhs: ArrayLike) -> np.ndarray:
        """The solution A⁻¹ b on the free DOF.

        Parameters
        ----------
        rhs : array_like
            The right-hand side b on the free DOF: a vector, or a 2D array with one b in each column.

        Returns
        -------
        ndarray
            A⁻¹ b, of the shape of `rhs`.
        """
        return self._solve(rhs)

    def close(self) -> None:
        """Free the memory of the factorization. Closing it again does nothing."""
        if self._close is not None:
            self._close()
            self._close = None


def factorize(
    matrix: BaseMatrix | sp.spmatrix | Callable[[], BaseMatrix | sp.spmatrix],
    symmetry: str,
    free_dofs: np.ndarray | None = None,
    backend: str = "auto",
    threads: int | None = None,
    matvec: Callable[[np.ndarray], np.ndarray] | None = None,
    reserve_gb: float = 0.0,
) -> Factorization:
    """Factorize `matrix` on its free DOF and return a Factorization.

    Parameters
    ----------
    matrix : ngsolve.BaseMatrix or scipy sparse matrix, or a callable that returns one
        An assembled NGSolve matrix (then give `free_dofs`), or a scipy sparse matrix that is already restricted to
        the free DOF. A function that makes the matrix (with `matvec`): the matrix is then dropped as soon as MKL
        PARDISO has its own copy, before the factorization, which then holds one copy of it less in memory; it is
        made again if another backend has to take over.
    symmetry : {"complex_symmetric", "hermitian", "general", "real_symmetric"}
        What the matrix is declared to be (module docstring).
    free_dofs : ndarray of int, optional
        The indices of the free DOF, from ``operators.free_dof_indices``: needed for an NGSolve matrix.
    backend : str, default "auto"
        ``"auto"`` (recommended) or one of BACKENDS. ``"cudss"`` (the GPU) falls back to the ``"auto"`` backends
        when it cannot be used; any other backend asked for by name raises instead.
    threads : int, optional
        Number of threads for MKL and Accelerate. Default: the limit of ``ps.limit_threads``.
    matvec : callable, optional
        ``matvec(x)`` gives A x on the free DOF, for the symmetry test and the solve residual. Default: the product
        with `matrix` itself. Needed when `matrix` is a function (for A - σM: A x - σ M x, from A and M).
    reserve_gb : float, default 0.0
        Memory that will be needed while the factorization is held (the eigensolver's vectors): MKL PARDISO,
        Accelerate and cuDSS count it against ``ps.limit_memory`` with their own.

    Returns
    -------
    Factorization
        The factorized matrix, with everything measured in its ``info``.

    Raises
    ------
    ValueError
        If `symmetry` is not one of the four kinds; if an NGSolve matrix comes without `free_dofs`; if `matrix` is
        a function and no `matvec` is given; or if `backend` is not ``"auto"`` or one of BACKENDS.
    RuntimeError
        If no direct solver could factorize the matrix, or the test solve of the one asked for is not finite.

    Warns
    -----
    SimulationWarning
        If the matrix is not as symmetric as declared (the general solver is then used); if ``backend="auto"`` or
        ``"cudss"`` had to fall back to a slower solver; or if the solve residual of the factorization is above
        ``checks.SOLVE_RESIDUAL_TOLERANCE`` and its backward error above ``checks.BACKWARD_ERROR_TOLERANCE``.
    """
    checks.check_symmetry_kind(symmetry)
    started = time.perf_counter()
    make = None if sp.issparse(matrix) or is_ngsolve_matrix(matrix) else matrix  # a function that makes the matrix
    if make is not None:
        if matvec is None:
            raise ValueError("A matrix given as a function needs matvec (the product with it) for the checks.")
        matrix = make()
    if is_ngsolve_matrix(matrix) and free_dofs is None:
        raise ValueError("An NGSolve matrix needs free_dofs (the indices of the free degrees of freedom).")
    if free_dofs is None:
        free_dofs = np.arange(matrix.shape[0])
    size = len(free_dofs)
    if matvec is None:
        matvec = matvec_on_free_dofs(matrix, free_dofs)
    info = dict(declared_symmetry=symmetry, size=size)

    # 1. Is the matrix really as symmetric as declared?
    error = checks.symmetry_error(matvec, size, symmetry)
    info["symmetry_error"] = error
    if error is not None and error > checks.SYMMETRY_TOLERANCE:
        message = (
            f"The matrix was declared {symmetry} but is not: relative asymmetry {error:.1e} "
            f"(tolerance {checks.SYMMETRY_TOLERANCE:.0e}). This usually means a mistake in a bilinear "
            f"form, such as a complex conjugate where none belongs."
        )
        warn(message + " Using the general (unsymmetric) solver instead: correct, but about twice the memory.")
        info["fallback_reason"] = f"declared {symmetry}, failed the symmetry test"
        symmetry = "general"
    info["symmetry"] = symmetry

    # 2. Factorize with the first backend that works.
    if backend != "auto" and backend not in BACKENDS:
        raise ValueError(f"Unknown backend {backend!r}; use 'auto' or one of {', '.join(BACKENDS)}.")
    falls_back = backend == "auto" or backend in OPT_IN_BACKENDS
    asked = [] if backend == "auto" else [backend]
    candidates = asked + (list(auto_backends()) if falls_back else [])
    failures = []
    scipy_matrix = None
    factorization = None
    residual = backward_error = None
    for name in candidates:
        if matrix is None:  # dropped for PARDISO, which did not factorize it
            matrix = make()
        needs_ngsolve = name in NGSOLVE_BACKENDS
        if needs_ngsolve and not is_ngsolve_matrix(matrix):
            failures.append(f"{name}: needs an NGSolve matrix")
            continue
        if name == "sparsecholesky" and symmetry not in ("complex_symmetric", "real_symmetric"):
            failures.append(f"{name}: only for complex symmetric matrices, this one is {symmetry}")
            continue
        if name not in PREDICTS_MEMORY:
            _warn_memory_unchecked(name)
        try:
            if not needs_ngsolve and scipy_matrix is None:
                scipy_matrix = to_scipy(matrix, None if sp.issparse(matrix) else free_dofs)
            if name == "mkl":
                # PARDISO keeps its own copy (the upper triangle for a symmetric type). The copies made here are
                # dropped before it factorizes, when its memory peaks: the scipy matrix, and the matrix itself
                # if it was made here (the caller keeps a matrix it gave).
                stored, scipy_matrix = stored_form(scipy_matrix, symmetry), None
                if make is not None:
                    matrix = None
                try:
                    lu = MklPardiso(stored, symmetry, threads=threads, stored=True, reserve_gb=reserve_gb)
                finally:
                    del stored
                factorization = Factorization(lu.solve, dict(backend="mkl", **lu.info), lu.close)
            else:
                factorization = _factorize_with(name, matrix, scipy_matrix, free_dofs, symmetry, threads, reserve_gb)
        except (OSError, RuntimeError, ImportError, AttributeError) as err:
            failures.append(f"{name}: {err}")
            continue
        # One test solve. A factorization that returns NaN or infinity is of no use, whatever the backend. Without
        # pivoting (sparsecholesky) it can also be inaccurate: the next backend is taken then too.
        residual, backward_error = checks.solve_errors(matvec, factorization.solve, size)
        if not np.isfinite(residual):
            failures.append(f"{name}: its test solve is not finite ({residual})")
        elif name == "sparsecholesky" and falls_back and residual > checks.SOLVE_RESIDUAL_TOLERANCE:
            failures.append(f"{name}: inaccurate without pivoting (solve residual {residual:.1e})")
        else:
            break
        factorization.close()
        factorization, residual, backward_error = None, None, None
    if factorization is None:
        raise RuntimeError("No direct solver could factorize the matrix:\n  " + "\n  ".join(failures))
    if failures and falls_back:
        used = factorization.info["backend"]
        if backend == "auto":
            opening = f"The fast solver path was not available, so {used} is used."
        else:
            opening = f"The {backend} solver asked for could not be used, so {used} is used."
        warn(f"{opening} Reasons: {'; '.join(failures)}. Run phofo_sim.check_environment() to see what is installed.")
        info["fallback_reason"] = "; ".join(filter(None, [info.get("fallback_reason"), *failures]))
    factorization.info = {**info, **factorization.info, "seconds": time.perf_counter() - started}

    # 3. Does solving with the factorization give back the right-hand side? (The test solve of the loop above.)
    factorization.info.update(solve_residual=residual, backward_error=backward_error)
    if residual > checks.SOLVE_RESIDUAL_TOLERANCE and backward_error > checks.BACKWARD_ERROR_TOLERANCE:
        message = (
            f"The direct solver is inaccurate: |Ax - b| / |b| = {residual:.1e} "
            f"(expected below {checks.SOLVE_RESIDUAL_TOLERANCE:.0e}), and more than rounding: its backward error is "
            f"{backward_error:.1e}. "
            f"Perturbed pivots: {factorization.info.get('perturbed_pivots', 'unknown')}. "
            f"Eigenvalues may still converge, but check their residuals."
        )
        warn(message, InaccurateFactorizationWarning)
    return factorization


_memory_unchecked_warned = False


def _warn_memory_unchecked(backend: str) -> None:
    """Once per session: with a memory limit set, say that this backend's memory cannot be checked."""
    global _memory_unchecked_warned
    if memory_limit_gb() is None or _memory_unchecked_warned:
        return
    _memory_unchecked_warned = True
    warn(
        f"ps.limit_memory is set, but the {backend} solver does not predict its memory, so the limit is not "
        f"checked (only PARDISO, Accelerate and cuDSS predict it). Mind the model size."
    )


def _factorize_with(
    name: str,
    matrix: BaseMatrix | sp.spmatrix,
    scipy_matrix: sp.csr_matrix | None,
    free_dofs: np.ndarray,
    symmetry: str,
    threads: int | None,
    reserve_gb: float = 0.0,
) -> Factorization:
    """One factorization attempt with the named backend; MKL PARDISO is called by `factorize` itself."""
    if name == "cudss":  # real symmetric in real arithmetic, as PARDISO
        from .cudss import Cudss  # here: nvmath-python is optional

        lu = Cudss(scipy_matrix, symmetry, reserve_gb=reserve_gb)
        return Factorization(lu.solve, dict(backend="cudss", **lu.info), lu.close)

    if symmetry == "real_symmetric":  # only PARDISO and cuDSS have a real symmetric type
        symmetry = "complex_symmetric"
        scipy_matrix = scipy_matrix.astype(complex) if scipy_matrix is not None else None

    if name == "accelerate":
        from .accelerate import AppleAccelerate  # here: only macOS has it

        lu = AppleAccelerate(scipy_matrix, symmetry, threads=threads, reserve_gb=reserve_gb)
        return Factorization(lu.solve, dict(backend="accelerate", **lu.info), lu.close)

    if name == "scipy":
        from scipy.sparse.linalg import splu

        lu = splu(sp.csc_matrix(scipy_matrix))
        nonzeros = lu.L.nnz + lu.U.nnz
        real = not np.iscomplexobj(scipy_matrix)

        def solve(rhs):
            rhs = np.asarray(rhs)
            if real and np.iscomplexobj(rhs):  # SuperLU does not take a complex b on a real factor: two solves
                return lu.solve(np.ascontiguousarray(rhs.real)) + 1j * lu.solve(np.ascontiguousarray(rhs.imag))
            return lu.solve(rhs)

        return Factorization(
            solve,
            dict(
                backend="scipy",
                matrix_type=None,
                factor_nonzeros=nonzeros,
                factor_gb=nonzeros * 16 / 1e9,
                perturbed_pivots=None,
            ),
        )

    # NGSolve's own inverses: they need the NGSolve matrix and a BitArray of the free DOF.
    from ngsolve import BitArray, TaskManager

    free_mask = np.zeros(matrix.height, dtype=bool)
    free_mask[free_dofs] = True
    free_bits = BitArray(free_mask.tolist())
    with TaskManager():
        inverse = matrix.Inverse(free_bits, inverse=name)
    full_rhs, full_solution = matrix.CreateColVector(), matrix.CreateColVector()
    full_rhs[:] = 0

    def solve_vector(rhs):
        full_rhs.FV().NumPy()[free_dofs] = rhs
        with TaskManager():
            full_solution.data = inverse * full_rhs
        return full_solution.FV().NumPy()[free_dofs].copy()

    def solve(rhs):
        return by_columns(solve_vector, rhs)

    def close():
        nonlocal inverse
        inverse = None  # NGSolve frees the factor with its last reference

    return Factorization(solve, dict(backend=name, matrix_type=None, perturbed_pivots=None), close)


def real_symmetry(matrix: BaseMatrix | sp.spmatrix, symmetry: str = "complex_symmetric") -> str:
    """The symmetry to factorize a matrix with, when it may be real: ``"real_symmetric"`` for real values.

    A static problem without a PML or losses is real and symmetric, but assembled on a complex space it is stored
    in complex numbers. Factorized as ``"real_symmetric"``, MKL PARDISO and cuDSS work in real arithmetic (a
    smaller factor, and less work); the other backends factorize it as complex symmetric, as before. A real
    Hermitian matrix is real symmetric too: that of a Bloch condition with phases ±1 (Γ and the zone edge).

    Parameters
    ----------
    matrix : ngsolve.BaseMatrix or scipy sparse matrix
        The matrix to factorize.
    symmetry : str, default "complex_symmetric"
        What the matrix is declared to be.

    Returns
    -------
    str
        ``"real_symmetric"`` if `symmetry` is ``"complex_symmetric"`` or ``"hermitian"`` and no stored value of
        `matrix` has an imaginary part (every DOF counted, the fixed ones too); `symmetry` otherwise.
    """
    if symmetry not in ("complex_symmetric", "hermitian"):
        return symmetry
    values = matrix.data if sp.issparse(matrix) else matrix.AsVector().FV().NumPy()
    if np.iscomplexobj(values) and np.any(values.imag):
        return symmetry
    return "real_symmetric"


def negative_eigenvalues(factorization: Factorization) -> int | None:
    """The number of negative eigenvalues of a factorized ``"real_symmetric"`` matrix, or None when it is not known.

    It is not known with another backend than MKL PARDISO or cuDSS, with another symmetry (a failed symmetry test
    too), or with perturbed pivots.

    Parameters
    ----------
    factorization : Factorization
        A factorization from `factorize`.

    Returns
    -------
    int or None
        The number of negative eigenvalues, or None when it is not known.
    """
    info = factorization.info
    if info.get("symmetry") != "real_symmetric" or info.get("perturbed_pivots"):
        return None
    return info.get("negative_eigenvalues")
