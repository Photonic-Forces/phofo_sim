"""The eigensolver: eigenpairs of A x = λ M x closest to a shift σ.

Method: shift-invert ARPACK. The matrix A - σM is factorized once (linalg/direct.py); ARPACK then finds the
largest eigenvalues μ of T = (A - σM)⁻¹ M, which belong to the λ = σ + 1/μ closest to σ. ARPACK is restarted
until every returned mode has converged.

Why not NGSolve's ArnoldiSolver: it builds one Krylov space and never checks convergence. Near the many low-Q
air-box modes of a cavity it returned unconverged modes, and even a mode that does not exist (Q = 131 on a small
Ren2020 cavity, where ARPACK converged all 8 modes to residuals of 1e-13).

Every mode comes back with its residual ``|A x - λ M x| / |A x|``. Above RESIDUAL_LIMIT (1e-6) the eigenvalue, and
the Q above all, cannot be trusted; such modes are flagged (``EigenResult.converged``), and ``EigenProblem.solve``
warns about those among the modes it keeps (`warn_if_unconverged`).

A mode far from the shift can end above the limit though ARPACK converged it: a relative error of 1e-11 in x, in the
stiffest shapes of the mesh, is multiplied in A x by ``|A| |x| / |A x|``, up to 1e9 on a soft beam. One more product with
T (one solve) damps those shapes, so such a mode gets one before it is judged (`_refine`): on a sliced nanobeam the
residual of a mode at 13 times the shift's frequency went from 3e-6 to 2e-9. Its eigenvalue stays ARPACK's.

A problem without a PML or losses, with no Bloch condition or one at Γ or the zone edge (phases ±1), has real A
and M, though they are stored in complex numbers. With a real shift and ``real_arithmetic=True``, A - σM is then
factorized as "real_symmetric" (`factorization_symmetry`): a smaller factor (about 0.65 of the memory), but slower
solves with ARPACK's complex vectors, so a mode solve takes about 10% longer (`solve`). Off by default. The declared
symmetry decides everything else, such as how the modes are normalized.

This module knows nothing about optics or mechanics: λ is just a number. EigenProblem (physics/problem.py) turns
frequencies into shifts and λ back into frequencies.
"""

from __future__ import annotations

import gc
import time
from dataclasses import dataclass, field
from typing import TYPE_CHECKING

import numpy as np
import scipy.sparse as sp

from ..messages import warn
from . import pardiso
from .direct import factorize, real_symmetry
from .operators import free_dof_indices, matvec_on_free_dofs, shifted_matrix, to_scipy

if TYPE_CHECKING:
    from collections.abc import Callable
    from typing import Any

    from ngsolve import BaseMatrix, BilinearForm
    from numpy.typing import ArrayLike, NDArray

RESIDUAL_LIMIT = 1e-6
"""Modes with a residual |A x - λ M x| / |A x| above this are reported as not converged."""

MAX_RESTARTS = 100
"""ARPACK restarts before it gives up. The modes that have not converged by then are left out, and
`warn_if_unconverged` says so."""

MAX_MODES = 200
"""The most modes asked of ARPACK when their number grows to cover a search radius (a frequency window)."""


@dataclass
class EigenResult:
    """Eigenpairs from `solve`, sorted by distance from the shift (closest first).

    Parameters
    ----------
    eigenvalues : ndarray of complex
        The eigenvalue λ of each mode.
    vectors : ndarray of complex
        Eigenvectors on the free DOF, one column per mode.
    free_dofs : ndarray of int
        Indices of the free DOF in the finite-element space.
    residuals : ndarray of float
        ``|A x - λ M x| / |A x|`` of each mode.
    info : dict
        How the solve went: factorization checks, number of solves, timing, ...
    frequencies : ndarray of complex, optional
        Complex frequencies in Hz, filled in when the physics is known (``EigenProblem.solve``).
    dropped : list of dict, default []
        Modes removed by a filter, each a dict with the reason, so nothing disappears silently.
    """

    eigenvalues: np.ndarray
    vectors: np.ndarray
    free_dofs: np.ndarray
    residuals: np.ndarray
    info: dict[str, Any]
    frequencies: np.ndarray | None = None
    dropped: list[dict[str, Any]] = field(default_factory=list)

    def __len__(self) -> int:
        return len(self.eigenvalues)

    @property
    def converged(self) -> NDArray[np.bool_]:
        """True for each mode whose residual is below RESIDUAL_LIMIT."""
        return self.residuals < RESIDUAL_LIMIT

    @property
    def quality_factors(self) -> NDArray[np.floating]:
        """The quality factor ``Q = Re f / (2 |Im f|)`` of each mode (needs frequencies)."""
        from ..units import quality_factor

        return quality_factor(self.frequencies)

    def keep(self, mask: ArrayLike, reason: str) -> EigenResult:
        """A copy with only the modes where `mask` is True.

        The others are listed in `dropped` with the reason.

        Parameters
        ----------
        mask : array_like of bool
            True for each mode to keep.
        reason : str
            Why the others are removed; kept with each of them in `dropped`.

        Returns
        -------
        EigenResult
            The modes kept, with the others added to `dropped`.
        """
        mask = np.asarray(mask, dtype=bool)
        dropped = list(self.dropped)
        for i in np.flatnonzero(~mask):
            entry = dict(reason=reason, eigenvalue=complex(self.eigenvalues[i]), residual=float(self.residuals[i]))
            if self.frequencies is not None:
                entry.update(frequency_hz=complex(self.frequencies[i]), Q=float(self.quality_factors[i]))
            dropped.append(entry)
        return EigenResult(
            self.eigenvalues[mask],
            self.vectors[:, mask],
            self.free_dofs,
            self.residuals[mask],
            self.info,
            None if self.frequencies is None else self.frequencies[mask],
            dropped,
        )


def solve(
    a: BilinearForm | sp.spmatrix,
    m: BilinearForm | sp.spmatrix,
    shift: complex,
    n_modes: int = 6,
    symmetry: str = "complex_symmetric",
    search_radius: float | None = None,
    backend: str = "auto",
    tolerance: float = 1e-8,
    progress: Callable[[str], Any] | None = None,
    expected_solves: int | None = None,
    real_arithmetic: bool = False,
) -> EigenResult:
    """The `n_modes` eigenpairs of A x = λ M x closest to `shift`.

    Parameters
    ----------
    a : ngsolve.BilinearForm or scipy sparse matrix
        A: an assembled NGSolve BilinearForm, or a scipy sparse matrix already restricted to the free DOF (a
        problem with a constraint, see EigenProblem).
    m : ngsolve.BilinearForm or scipy sparse matrix
        M, given in the same way as `a`.
    shift : complex
        The shift σ, in the units of λ.
    n_modes : int, default 6
        How many modes to find (the first try, if `search_radius` is given).
    symmetry : str, default "complex_symmetric"
        Declared symmetry of A and M, see linalg/checks.py.
    search_radius : float, optional
        If given, ask for more modes (up to MAX_MODES) until the farthest one found is at least this far from the
        shift, so that no eigenvalue within the radius can be missing.
    backend : str, default "auto"
        Direct solver, see linalg/direct.py (``"auto"`` picks the fastest available).
    tolerance : float, default 1e-8
        ARPACK tolerance: ``|T x - μ x| <= tolerance |μ|``. 1e-8 keeps the error of λ below about 1e-9 λ for modes
        near the shift, under 1% of Im λ for Q up to 1e7.
    progress : callable, optional
        Function called with a short text now and then (for example ``print``, or a ``messages.Status``).
    expected_solves : int, optional
        How many ARPACK solves to expect, for the time estimate in the progress text. Default: one Krylov basis; a
        similar solve done before is a better guess.
    real_arithmetic : bool, default False
        Factorize A - σM in real arithmetic (``"real_symmetric"``, PARDISO type -2) when A, M and the shift are real
        (`factorization_symmetry`); by default, and when they are not, in the declared symmetry. It trades time for
        memory: the factor takes about 0.65 of the memory, but ARPACK's vectors are complex, so each solve takes their
        real and imaginary parts one after the other and reads the factor twice. On a 3D mechanical supercell
        at k = 0 (391k unknowns, a workstation) the factorization was 1.1-1.2 times faster and each solve 0.82 times as fast,
        so a mode solve of 112 solves took 10% longer (VALIDATION.md, "Faster paths of 7 December 2026"). Worth it
        when the factor's memory is what limits a solve. ``info["factorized_as"]`` says which symmetry was used.

    Returns
    -------
    EigenResult
        The eigenpairs with their residuals. Modes that did not converge are in it, with their residuals; nothing
        warns about them here, because the caller may still drop modes: call `warn_if_unconverged` on what is
        kept, as ``EigenProblem.solve`` does.

    Raises
    ------
    ValueError
        If the problem has fewer than 3 free degrees of freedom.

    Warns
    -----
    SimulationWarning
        If the search stopped at the largest number of modes before it covered `search_radius`.
    """
    a_matrix, m_matrix, free_dofs = _matrices_and_free_dofs(a, m)
    size = len(free_dofs)
    if size < 3:
        raise ValueError(f"The problem has only {size} free degrees of freedom; check the boundary conditions.")

    # Factorize A - σM once; every ARPACK step then costs one solve with it.
    started = time.perf_counter()
    if progress:
        progress(f"factorizing A - σM: {size:,} unknowns")
    shift = complex(shift)
    factorized_as = factorization_symmetry(a_matrix, m_matrix, shift, symmetry) if real_arithmetic else symmetry
    apply_stiffness = matvec_on_free_dofs(a_matrix, free_dofs)
    apply_mass = matvec_on_free_dofs(m_matrix, free_dofs)
    # A - σM is made inside factorize, which drops it once PARDISO has its copy: while it factorizes, when the
    # memory peaks, neither that matrix nor its scipy copy is held (they were, two copies of the matrix). The
    # checks take their products from A and M. ARPACK's vectors count against ps.limit_memory with the factor.
    factorization = factorize(
        lambda: shifted_matrix(a_matrix, m_matrix, shift),
        factorized_as,
        free_dofs,
        backend=backend,
        matvec=lambda x: apply_stiffness(x) - shift * apply_mass(x),
        reserve_gb=krylov_gb(n_modes, size),
    )
    gc.collect()
    factorization.info["declared_symmetry"] = symmetry  # the problem's; info["symmetry"] is the one factorized
    info = dict(
        factorization=factorization.info,
        factorize_seconds=time.perf_counter() - started,
        shift=shift,
        symmetry=symmetry,
        factorized_as=factorization.info["symmetry"],
        krylov_gb=krylov_gb(n_modes, size),
    )
    if progress:
        memory = factorization.info.get("factor_gb")
        progress(f"factorized in {info['factorize_seconds']:.0f} s" + (f" ({memory:.1f} GB)" if memory else ""))

    # ARPACK; with a search radius, ask for more modes until the radius is covered.
    n_asked, total_solves, total_seconds = n_modes, 0, 0.0
    largest_possible = min(MAX_MODES, size - 2)
    while True:
        eigenvalues, vectors, arpack_info = _arpack_shift_invert(
            apply_mass,
            factorization.solve,
            size,
            shift,
            min(n_asked, largest_possible),
            tolerance,
            progress,
            expected_solves if total_solves == 0 else None,
        )
        total_solves += arpack_info["solves"]
        total_seconds += arpack_info["seconds"]
        reach = float(np.abs(eigenvalues - shift).max()) if len(eigenvalues) else 0.0
        if search_radius is None or reach >= search_radius or n_asked >= largest_possible:
            break
        n_asked = min(int(n_asked * 1.6) + 4, largest_possible)
        if progress:
            progress(
                f"{len(eigenvalues)} modes reach {reach / search_radius:.0%} of the search radius; asking for {n_asked}"
            )
    info.update(
        arpack_info,
        solves=total_solves,
        arpack_seconds=total_seconds,
        modes_asked=n_asked,
        modes_in_radius=None if search_radius is None else int(np.sum(np.abs(eigenvalues - shift) < search_radius)),
        radius_covered=search_radius is None or reach >= search_radius,
    )
    if search_radius is not None and not info["radius_covered"]:
        warn(
            f"The eigensolver stopped at {n_asked} modes before covering the whole search window "
            f"({reach / search_radius:.0%} of it). Modes near the edges of the window may be missing. "
            f"Use a narrower window."
        )
    if progress:
        progress(f"{len(eigenvalues)} modes from {total_solves} solves; checking their residuals")
    reference = max(abs(complex(shift)), float(np.abs(eigenvalues).max()) if len(eigenvalues) else 0.0)
    residuals = eigen_residuals(a_matrix, m_matrix, free_dofs, vectors, eigenvalues, reference)
    info["modes_refined"] = _refine(
        a_matrix, m_matrix, free_dofs, vectors, eigenvalues, residuals, reference, apply_mass, factorization.solve
    )
    factorization.close()
    del factorization
    gc.collect()  # NGSolve's factorization objects can sit in reference cycles; free their memory now
    return EigenResult(eigenvalues, vectors, free_dofs, residuals, info)


def krylov_vectors(n_modes: int, size: int) -> int:
    """The size of ARPACK's Krylov space for a number of modes.

    Parameters
    ----------
    n_modes : int
        The number of modes asked for.
    size : int
        The number of unknowns.

    Returns
    -------
    int
        Twice the modes plus 20, at least 40, and less than `size`.
    """
    return min(max(2 * n_modes + 20, 40), size - 1)


def krylov_gb(n_modes: int, size: int) -> float:
    """The memory of ARPACK's vectors for a number of modes, in GB.

    The Krylov basis (`krylov_vectors` complex vectors of `size`) and ARPACK's four work vectors: for 40 vectors
    on 9.3 million unknowns 6.5 GB, held while the factorization is.

    Parameters
    ----------
    n_modes : int
        The number of modes asked for.
    size : int
        The number of unknowns.

    Returns
    -------
    float
        The memory in GB.
    """
    return (krylov_vectors(n_modes, size) + 4) * size * 16 / 1e9


def predict_memory(
    a: BilinearForm | sp.spmatrix,
    m: BilinearForm | sp.spmatrix,
    shift: complex,
    symmetry: str = "complex_symmetric",
    n_modes: int = 6,
    real_arithmetic: bool = False,
) -> tuple[int, float, float | None]:
    """The memory that the `solve` with these arguments will need for its factorization and its vectors.

    MKL PARDISO's analysis of the same matrix (``pardiso.predict_memory``), which the solve then reports in
    ``info["factorization"]["predicted_gb"]``, and ARPACK's vectors (`krylov_gb`, the solve's ``info["krylov_gb"]``).

    Parameters
    ----------
    a : ngsolve.BilinearForm or scipy sparse matrix
        A, as for `solve`.
    m : ngsolve.BilinearForm or scipy sparse matrix
        M, as for `solve`.
    shift : complex
        The shift σ, in the units of λ.
    symmetry : str, default "complex_symmetric"
        Declared symmetry of A and M, see linalg/checks.py.
    n_modes : int, default 6
        The number of modes the solve asks for: up to 10 the vectors are the same 44.
    real_arithmetic : bool, default False
        As for `solve`: the factor in real arithmetic, when A, M and the shift are real.

    Returns
    -------
    unknowns : int
        The number of free DOF.
    predicted_gb : float
        GB that factorizing A - σM and ARPACK's vectors will need.
    held_gb : float or None
        GB this process holds now, as the solve does when it factorizes: with A and M, without A - σM (PARDISO
        has its own copy); None if unknown.
    """
    a_matrix, m_matrix, free_dofs = _matrices_and_free_dofs(a, m)
    if real_arithmetic:  # as `solve` factorizes it
        symmetry = factorization_symmetry(a_matrix, m_matrix, shift, symmetry)
    shifted = shifted_matrix(a_matrix, m_matrix, shift)
    # what factorize passes to PARDISO, and as there A - σM itself is dropped before the analysis
    matrix = pardiso.stored_form(to_scipy(shifted, None if sp.issparse(shifted) else free_dofs), symmetry)
    del shifted
    gc.collect()
    predicted_gb, held_gb = pardiso.predict_memory(matrix, symmetry, stored=True)
    return len(free_dofs), predicted_gb + krylov_gb(n_modes, len(free_dofs)), held_gb


def factorization_symmetry(
    a_matrix: BaseMatrix | sp.spmatrix, m_matrix: BaseMatrix | sp.spmatrix, shift: complex, symmetry: str
) -> str:
    """The symmetry to factorize A - σM with: ``"real_symmetric"`` when A, M and σ are real, `symmetry` otherwise.

    A and M are stored in complex numbers, but without a PML or losses, and with no Bloch condition or one with
    phases ±1, no stored value has an imaginary part. A - σM is then real and symmetric, and MKL PARDISO or cuDSS
    can factorize it in real arithmetic (`solve`'s ``real_arithmetic``). A ``"general"`` declaration is kept: a real
    matrix need not be symmetric.

    Parameters
    ----------
    a_matrix : ngsolve.BaseMatrix or scipy sparse matrix
        A, as `solve` takes it from its BilinearForm (every stored value is checked, those of fixed DOF too).
    m_matrix : ngsolve.BaseMatrix or scipy sparse matrix
        M, given in the same way.
    shift : complex
        The shift σ.
    symmetry : str
        The declared symmetry of A and M.

    Returns
    -------
    str
        ``"real_symmetric"`` or `symmetry`.
    """
    if complex(shift).imag != 0:
        return symmetry
    if all(real_symmetry(matrix, symmetry) == "real_symmetric" for matrix in (a_matrix, m_matrix)):
        return "real_symmetric"
    return symmetry


def warn_if_unconverged(
    result: EigenResult, label: str = "", hint: str = "Ask for fewer modes or a narrower window."
) -> None:
    """Warn in plain words if some modes of an EigenResult did not converge.

    Parameters
    ----------
    result : EigenResult
        The modes to check.
    label : str, default ""
        What kind of modes they are, for the message: "`label` modes".
    hint : str, default "Ask for fewer modes or a narrower window."
        What to do about it, the last sentence of the message.

    Warns
    -----
    SimulationWarning
        If some modes have a residual above RESIDUAL_LIMIT, and if ARPACK did not converge all requested modes
        within its restarts.
    """
    bad = int(np.sum(~result.converged))
    if bad:
        what = f"{label} modes" if label else "modes"
        warn(
            f"{bad} of {len(result)} {what} did not converge (residual > {RESIDUAL_LIMIT:.0e}). "
            f"Their frequency and Q cannot be trusted. {hint}"
        )
    if not result.info.get("arpack_converged", True):
        warn("ARPACK did not converge all requested modes within its restarts; the unconverged ones were left out.")


def eigen_residuals(
    a_matrix: BaseMatrix | sp.spmatrix,
    m_matrix: BaseMatrix | sp.spmatrix,
    free_dofs: np.ndarray,
    vectors: np.ndarray,
    eigenvalues: np.ndarray,
    reference: complex = 0.0,
) -> NDArray[np.floating]:
    """The residual of each eigenpair on the free DOF: ``|A x - λ M x| / max(|A x|, |λ_ref| |M x|)``.

    For an ordinary mode the denominator is ``|A x|``. For a mode with λ near 0, such as a rigid translation of a
    free cell at k = 0, A x is itself near 0, and ``|A x - λ M x| / |A x|`` would be noise divided by noise;
    compared with ``|λ_ref| |M x|`` it is a meaningful (backward) error.

    Parameters
    ----------
    a_matrix : ngsolve.BaseMatrix or scipy sparse matrix
        A: an assembled NGSolve matrix, or a scipy sparse matrix already restricted to the free DOF.
    m_matrix : ngsolve.BaseMatrix or scipy sparse matrix
        M, given in the same way as `a_matrix`.
    free_dofs : ndarray of int
        Indices of the free DOF.
    vectors : ndarray of complex
        The eigenvectors on the free DOF, one column per eigenpair.
    eigenvalues : ndarray of complex
        The eigenvalue λ of each eigenpair.
    reference : complex, default 0.0
        The size of the eigenvalues searched for (λ_ref), e.g. the shift.

    Returns
    -------
    ndarray of float
        The residual of each eigenpair.
    """
    apply_a = matvec_on_free_dofs(a_matrix, free_dofs)
    apply_m = matvec_on_free_dofs(m_matrix, free_dofs)
    residuals = []
    for x, lam in zip(vectors.T, eigenvalues):
        Ax, Mx = apply_a(x), apply_m(x)
        scale = max(np.linalg.norm(Ax), abs(reference) * np.linalg.norm(Mx))
        residuals.append(float(np.linalg.norm(Ax - lam * Mx) / scale))
    return np.array(residuals)


def _refine(
    a_matrix: BaseMatrix | sp.spmatrix,
    m_matrix: BaseMatrix | sp.spmatrix,
    free_dofs: np.ndarray,
    vectors: np.ndarray,
    eigenvalues: np.ndarray,
    residuals: np.ndarray,
    reference: float,
    apply_mass: Callable[[np.ndarray], np.ndarray],
    solve: Callable[[np.ndarray], np.ndarray],
) -> int:
    """One product with T = (A - σM)⁻¹ M for each mode with a residual above RESIDUAL_LIMIT (module docstring).

    `vectors` and `residuals` are changed in place, for the modes whose residual, computed anew, is smaller. The other
    modes are not touched: near the shift the product can only add round-off. Returns how many modes were changed."""
    changed = 0
    for i in np.flatnonzero(~(residuals < RESIDUAL_LIMIT)):
        x = solve(apply_mass(vectors[:, i]))
        x = x / np.linalg.norm(x)
        residual = eigen_residuals(a_matrix, m_matrix, free_dofs, x[:, None], eigenvalues[i : i + 1], reference)[0]
        if residual < residuals[i]:
            vectors[:, i], residuals[i] = x, residual
            changed += 1
    return changed


def _matrices_and_free_dofs(
    a: BilinearForm | sp.spmatrix, m: BilinearForm | sp.spmatrix
) -> tuple[BaseMatrix | sp.spmatrix, BaseMatrix | sp.spmatrix, np.ndarray]:
    """(A, M, free DOF indices) of assembled BilinearForms, or of scipy matrices on the free DOF."""
    if hasattr(a, "mat") and hasattr(a, "space"):  # assembled BilinearForms
        return a.mat, m.mat, free_dof_indices(a.space)
    a, m = sp.csr_matrix(a), sp.csr_matrix(m)
    return a, m, np.arange(a.shape[0])


def _arpack_shift_invert(
    apply_mass: Callable[[np.ndarray], np.ndarray],
    solve: Callable[[np.ndarray], np.ndarray],
    size: int,
    shift: complex,
    n_modes: int,
    tolerance: float,
    progress: Callable[[str], Any] | None,
    expected_solves: int | None = None,
) -> tuple[np.ndarray, np.ndarray, dict[str, Any]]:
    """Shift-invert Arnoldi: the n_modes largest eigenvalues μ of T = (A - σM)⁻¹ M, which give the eigenvalues
    λ = σ + 1/μ of A x = λ M x closest to the shift σ. Returns (λ sorted by distance from σ, vectors, info).

    apply_mass(x) is M x and solve(b) is (A - σM)⁻¹ b, so each product with T costs one solve with the
    factorization. T is not Hermitian (a PML makes A and M complex), so this is ARPACK's general mode in the
    Euclidean inner product, as in NGSolve's Arnoldi, but restarted until converged: |T x - μ x| <= tolerance |μ|.
    """
    from scipy.sparse.linalg import ArpackNoConvergence, LinearOperator, eigs

    krylov = krylov_vectors(n_modes, size)  # the size of ARPACK's Krylov space
    expected_solves = expected_solves or krylov + 1  # one Krylov basis: it usually converges within it
    started = time.perf_counter()
    solves = 0

    def inverse_times_mass(vector):
        """T x, counted for the progress text."""
        nonlocal solves
        solves += 1
        if progress and solves % 5 == 0:
            seconds = time.perf_counter() - started
            progress(_arpack_progress(solves, expected_solves, seconds, krylov - n_modes))
        return solve(apply_mass(vector))

    converged = True
    try:
        mu, vectors = eigs(
            LinearOperator((size, size), matvec=inverse_times_mass, dtype=complex),
            k=n_modes,
            which="LM",
            ncv=krylov,
            tol=tolerance,
            maxiter=MAX_RESTARTS,
        )
    except ArpackNoConvergence as err:  # the modes that did converge within MAX_RESTARTS
        mu, vectors, converged = err.eigenvalues, err.eigenvectors, False
    eigenvalues = shift + 1 / mu
    order = np.argsort(np.abs(eigenvalues - shift))
    info = dict(
        eigensolver="arpack",
        krylov_vectors=krylov,
        tolerance=tolerance,
        solves=solves,
        seconds=time.perf_counter() - started,
        arpack_converged=converged,
        found=len(mu),
    )
    return eigenvalues[order], vectors[:, order], info


def _arpack_progress(solves: int, expected: int, seconds: float, restart: int) -> str:
    """The progress text of ARPACK: solves done, the time per solve, and an estimate of the time left.

    expected: the solves expected in all; when ARPACK needs more, each restart adds about `restart` solves."""
    from ..messages import duration

    each = seconds / solves
    restarted = solves >= expected
    while expected <= solves:
        expected += max(restart, 1)
    left = duration(each * (expected - solves))
    return f"ARPACK{' (restarted)' if restarted else ''} {solves}/{expected} solves, {each:.2g} s each, {left} left"
