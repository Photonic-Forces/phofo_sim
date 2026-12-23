"""Checks of a matrix and of its factorization, run before and after every direct solve.

Why they exist. The fast PARDISO path stores only half of a symmetric matrix. If the matrix is in fact not
symmetric, PARDISO silently factorizes a different matrix, and nothing fails: the results are just wrong. So:

1. Every bilinear form declares its symmetry: "complex_symmetric" (A = Aᵀ, no complex conjugate),
   "hermitian" (A = Aᴴ) or "general". The declaration picks the PARDISO matrix type. A fourth, "real_symmetric"
   (real and A = Aᵀ), is for a matrix whose eigenvalues are to be counted by sign: PARDISO does that for its real
   symmetric type only (linalg/pardiso.py). It is tested as complex symmetric.
2. Before factorizing, `symmetry_error` tests the declaration with a few random vectors. This costs a few
   matrix-vector products and no extra memory.
3. After factorizing, `solve_errors` solves A x = b for one random b and checks ``|A x - b|`` with the full matrix.
   This catches what the random test missed, and accuracy lost to perturbed pivots.

Two measures of ``|A x - b|``. Relative to ``|b|`` it is the residual. Where A x is a small difference of large terms (a
soft beam shifted near its lowest modes: ``|A| |x|`` is 1e9 times ``|b|``) the rounding of A x alone puts it above 1e-8,
however good the factorization. Relative to ``|A| |x| + |b|``, the size of those terms, it is the backward error: how
far the matrix that was solved is from A. The factorization is called inaccurate when both are above their tolerance.

Why "complex symmetric" and not Hermitian: NGSolve's BilinearForm does not conjugate the test function, so the
matrix is symmetric when the form is symmetric in u and v. A PML makes the coefficients complex but keeps that
symmetry (it is not Hermitian). Bloch-periodic problems are the opposite: Hermitian, not symmetric, and with a
PML general; at real phases (±1: Γ, the zone edge) they stay complex symmetric (``physics.problem.symmetry_of``).
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

if TYPE_CHECKING:
    from collections.abc import Callable

SYMMETRY_KINDS = ("complex_symmetric", "hermitian", "general", "real_symmetric")

PARDISO_MATRIX_TYPE = {"complex_symmetric": 6, "hermitian": -4, "general": 13, "real_symmetric": -2}
"""MKL PARDISO matrix type ("mtype") for each declared symmetry: 6 complex symmetric, -4 complex Hermitian
indefinite, 13 complex general (unsymmetric), -2 real symmetric indefinite."""

SYMMETRY_TOLERANCE = 1e-10
"""Largest relative asymmetry accepted for a symmetric declaration. Assembly round-off is about 1e-14."""

SOLVE_RESIDUAL_TOLERANCE = 1e-8
"""Above this relative residual of A x = b, and BACKWARD_ERROR_TOLERANCE, the factorization is reported as inaccurate."""

BACKWARD_ERROR_TOLERANCE = 1e-13
"""Largest backward error put down to rounding. Measured on a sliced nanobeam (44,000-52,000 unknowns): 5e-16 for a
good factorization, whatever its residual, and 2e-12 when the factorized matrix is off by 1e-12."""


def check_symmetry_kind(symmetry: str) -> None:
    """Raise if `symmetry` is not one of SYMMETRY_KINDS.

    Parameters
    ----------
    symmetry : str
        The declared symmetry of a matrix.

    Raises
    ------
    ValueError
        If `symmetry` is not one of SYMMETRY_KINDS.
    """
    if symmetry not in SYMMETRY_KINDS:
        raise ValueError(f"Unknown symmetry {symmetry!r}; use one of {', '.join(SYMMETRY_KINDS)}.")


def symmetry_error(
    matvec: Callable[[np.ndarray], np.ndarray], size: int, symmetry: str, number_of_vectors: int = 3, seed: int = 0
) -> float | None:
    """Measured asymmetry of a matrix, relative to its size: 0 for an exactly symmetric matrix.

    For random complex vectors x and y::

        complex symmetric:  compare yᵀ (A x) with xᵀ (A y)       (equal if A = Aᵀ)
        Hermitian:          compare yᴴ (A x) with conj(xᴴ (A y))  (equal if A = Aᴴ)

    The difference is divided by ``|x| |A y| + |y| |A x|``, so the result does not depend on the scale of A.

    Parameters
    ----------
    matvec : callable
        ``matvec(x)`` returns A x.
    size : int
        The number of rows of A.
    symmetry : {"complex_symmetric", "hermitian", "general", "real_symmetric"}
        The declared symmetry to test; ``"real_symmetric"`` is tested as complex symmetric.
    number_of_vectors : int, default 3
        The number of random vectors; each pair of them is compared.
    seed : int, default 0
        The seed of the random vectors.

    Returns
    -------
    float or None
        The largest value over the pairs of vectors; None for symmetry ``"general"`` (nothing to test).

    Raises
    ------
    ValueError
        If `symmetry` is not one of SYMMETRY_KINDS.
    """
    check_symmetry_kind(symmetry)
    if symmetry == "general":
        return None
    rng = np.random.default_rng(seed)
    vectors = [rng.standard_normal(size) + 1j * rng.standard_normal(size) for _ in range(number_of_vectors)]
    products = [matvec(v) for v in vectors]
    worst = 0.0
    for i in range(number_of_vectors):
        for j in range(i + 1, number_of_vectors):
            x, y, Ax, Ay = vectors[i], vectors[j], products[i], products[j]
            if symmetry in ("complex_symmetric", "real_symmetric"):
                difference = y @ Ax - x @ Ay
            else:
                difference = np.vdot(y, Ax) - np.conj(np.vdot(x, Ay))
            scale = np.linalg.norm(x) * np.linalg.norm(Ay) + np.linalg.norm(y) * np.linalg.norm(Ax)
            worst = max(worst, float(abs(difference) / scale)) if scale > 0 else worst
    return worst


def solve_errors(
    matvec: Callable[[np.ndarray], np.ndarray], solve: Callable[[np.ndarray], np.ndarray], size: int, seed: int = 1
) -> tuple[float, float]:
    """The residual and the backward error of x = solve(b), for one random complex b.

    Uses the full matrix A through `matvec`. ``|A|`` is estimated as ``|A b| / |b|``, which is at most the 2-norm of A,
    so the backward error is not underestimated.

    Parameters
    ----------
    matvec : callable
        ``matvec(x)`` returns A x.
    solve : callable
        ``solve(b)`` returns A⁻¹ b, from the factorization to check.
    size : int
        The number of rows of A.
    seed : int, default 1
        The seed of the random b.

    Returns
    -------
    residual : float
        ``|A x - b| / |b|``.
    backward_error : float
        ``|A x - b| / (|A| |x| + |b|)``.
    """
    rng = np.random.default_rng(seed)
    rhs = rng.standard_normal(size) + 1j * rng.standard_normal(size)
    solution = solve(rhs)
    error, scale = np.linalg.norm(matvec(solution) - rhs), np.linalg.norm(rhs)
    matrix_norm = np.linalg.norm(matvec(rhs)) / scale
    return float(error / scale), float(error / (matrix_norm * np.linalg.norm(solution) + scale))
