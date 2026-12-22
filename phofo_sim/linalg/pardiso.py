"""MKL PARDISO, called directly: the fast sparse direct solver behind the eigensolver.

Why call it directly instead of through NGSolve: with NGSolve's defaults (general storage, minimum-degree
ordering, iterative refinement in every solve) the same MKL solved 2-4 times slower on the cavity models, and as
"complex symmetric" (matrix type 6) it stores only half the factor: on the full Ren2020 device 18 GB
instead of 68 GB peak memory (VALIDATION.md, "PARDISO through NGSolve").
The matrix type follows from the symmetry that each bilinear form declares (see checks.py).
The direct call also has what NGSolve's wrapper lacks: 64-bit indices, and several right-hand sides in one call.

This module only wraps the library. Choosing it, checking the matrix first and falling back to another solver
when MKL is missing happen in linalg/direct.py.

MKL is found as the mkl_rt library installed by ``pip install mkl`` into the running Python environment. The
environment variable PHOFO_SIM_MKL_RT can point at a specific mkl_rt file instead.
"""

from __future__ import annotations

import ctypes
import ctypes.util
import glob
import os
import sys
from typing import TYPE_CHECKING

import numpy as np
import scipy.sparse as sp

from ..environment import MemoryLimitExceeded, available_memory_gb, check_memory, process_memory_gb
from .checks import PARDISO_MATRIX_TYPE

if TYPE_CHECKING:
    from numpy.typing import ArrayLike

PARDISO_ERRORS = {
    -1: "input inconsistent",
    -2: "not enough memory",
    -3: "reordering problem",
    -4: "zero pivot, numerical factorization or iterative refinement problem",
    -5: "unclassified (internal) error",
    -6: "reordering failed",
    -7: "diagonal matrix is singular",
    -8: "32-bit integer overflow problem",
    -9: "not enough memory for out-of-core",
    -10: "error opening out-of-core files",
    -11: "read/write error with out-of-core files",
}

MEMORY_ERRORS = (-2, -8, -9)
"""Not enough memory, a 32-bit integer overflow, not enough memory out of core: a model too large, not a solver
problem. They raise PardisoMemoryError, which linalg/direct.py does not answer with another backend."""


class PardisoMemoryError(MemoryError):
    """PARDISO ran out of memory (or out of 32-bit indices) while it worked.

    A MemoryError, not a RuntimeError, so that linalg/direct.py does not fall back to another backend: the others
    need more memory, not less.
    """


def pardiso_error(phase: int, code: int) -> PardisoMemoryError | RuntimeError:
    """The exception for a PARDISO error code.

    Parameters
    ----------
    phase : int
        The PARDISO phase that failed (the "phase" argument of the library call).
    code : int
        PARDISO's error code (PARDISO_ERRORS).

    Returns
    -------
    PardisoMemoryError or RuntimeError
        A PardisoMemoryError when the model is too large (the codes in MEMORY_ERRORS), else a RuntimeError.
    """
    message = f"PARDISO phase {phase} failed with error {code}: {PARDISO_ERRORS.get(code, 'unknown')}."
    if code in MEMORY_ERRORS:
        return PardisoMemoryError(message + " The model is too large for this computer's memory.")
    return RuntimeError(message)


def out_of_memory(
    error: PardisoMemoryError, predicted_gb: float, size: int, held_gb: float | None
) -> PardisoMemoryError:
    """The PardisoMemoryError of a factorization that ran out of memory.

    Its message says what PARDISO had predicted, what the process held and what the computer has free.

    Parameters
    ----------
    error : PardisoMemoryError
        The error of the factorization; its text starts the new message.
    predicted_gb : float
        The memory that PARDISO's analysis predicted, in GB.
    size : int
        The number of unknowns.
    held_gb : float or None
        The memory the process held before the factorization started, in GB; None if unknown.

    Returns
    -------
    PardisoMemoryError
        The error to raise.
    """
    free = available_memory_gb()
    return PardisoMemoryError(
        f"{error} It predicted {predicted_gb:.1f} GB for {size:,} unknowns; the process held "
        f"{held_gb or float('nan'):.1f} GB before it started"
        + (f", and {free:.1f} GB are free now." if free is not None else ".")
        + " No other solver is tried: they need more memory. Use a coarser mesh or more mirror planes, or "
        "set ps.limit_memory below the free memory so that this stops before it starts."
    )


def peak_gb(settings: np.ndarray) -> float:
    """Peak memory in GB from PARDISO's settings array (iparm) after the analysis or the factorization.

    The analysis's own peak, or the permanent memory plus the factor, the larger.

    Parameters
    ----------
    settings : ndarray of int
        PARDISO's settings array (iparm), as the analysis or the factorization left it.

    Returns
    -------
    float
        The peak memory in GB.
    """
    return max(settings[14], settings[15] + settings[16]) / 1e6  # PARDISO reports kilobytes


# PARDISO phases (the "phase" argument of the library call)
_ANALYSE = 11
_FACTORIZE = 22
_SOLVE = 33
_RELEASE_MEMORY = -1


def find_mkl_runtimes() -> list[str]:
    """All mkl_rt library files that this Python environment could load, in the order they are tried.

    Returns
    -------
    list of str
        The files, without duplicates: the one of PHOFO_SIM_MKL_RT first, then those of the Python environment, then
        what the system finds as mkl_rt.
    """
    candidates = []
    if os.environ.get("PHOFO_SIM_MKL_RT"):
        candidates.append(os.environ["PHOFO_SIM_MKL_RT"])
    candidates += sorted(glob.glob(os.path.join(sys.prefix, "Library", "bin", "mkl_rt*.dll")))  # Windows
    candidates += sorted(glob.glob(os.path.join(sys.prefix, "lib", "libmkl_rt.so*")))  # Linux
    candidates += sorted(glob.glob(os.path.join(sys.prefix, "lib", "libmkl_rt*.dylib")))  # macOS (Intel)
    found_on_path = ctypes.util.find_library("mkl_rt")
    if found_on_path:
        candidates.append(found_on_path)
    return list(dict.fromkeys(candidates))  # without duplicates, order kept


_mkl_library = None


def load_mkl() -> ctypes.CDLL:
    """The MKL runtime library, loaded once.

    Returns
    -------
    ctypes.CDLL
        The loaded mkl_rt library.

    Raises
    ------
    OSError
        If MKL cannot be found, with an explanation.
    """
    global _mkl_library
    if _mkl_library is None:
        runtimes = find_mkl_runtimes()
        if not runtimes:
            raise OSError(
                f"MKL (mkl_rt) was not found in the Python environment {sys.prefix}. "
                f"Install it with 'pip install mkl' for the fast solver path."
            )
        library = ctypes.CDLL(runtimes[0])
        library.pardiso_64.restype = None
        _mkl_library = library
    return _mkl_library


def mkl_available() -> bool:
    """Whether the MKL runtime library can be loaded here.

    Returns
    -------
    bool
        True if `load_mkl` finds and loads MKL.
    """
    try:
        load_mkl()
        return True
    except OSError:
        return False


SYMMETRIC_STORAGE = ("complex_symmetric", "hermitian", "real_symmetric")
"""The symmetries of which PARDISO is given the upper triangle only."""


def stored_form(matrix: sp.spmatrix, symmetry: str) -> sp.csr_matrix:
    """A matrix as PARDISO is given it: CSR with sorted columns, the upper triangle only for a symmetric type.

    Parameters
    ----------
    matrix : scipy sparse matrix
        The matrix (complex; real for ``"real_symmetric"``).
    symmetry : {"complex_symmetric", "hermitian", "general", "real_symmetric"}
        What the matrix is declared to be.

    Returns
    -------
    scipy.sparse.csr_matrix
        The stored form; explicit zeros of `matrix` are kept, so matrices of one pattern keep one pattern. Real
        for ``"real_symmetric"``.

    Raises
    ------
    ValueError
        If a matrix declared ``"real_symmetric"`` has an imaginary part.
    """
    if symmetry == "real_symmetric" and np.iscomplexobj(matrix):
        if abs(matrix.imag).max() > 0:
            raise ValueError("A matrix declared real_symmetric has an imaginary part.")
        matrix = matrix.real
    stored = sp.triu(matrix, format="csr") if symmetry in SYMMETRIC_STORAGE else sp.csr_matrix(matrix)
    stored.sort_indices()
    return stored


def predict_memory(
    matrix: sp.spmatrix, symmetry: str = "complex_symmetric", stored: bool = False
) -> tuple[float, float | None]:
    """The memory that factorizing `matrix` will need, and what this process holds now, without factorizing.

    PARDISO's analysis phase runs, which orders the matrix and predicts the memory of the factorization, and
    stops there. ``ps.limit_memory`` is neither checked nor changed.

    Parameters
    ----------
    matrix : scipy sparse matrix
        As for `MklPardiso`.
    symmetry : str, default "complex_symmetric"
        As for `MklPardiso`.
    stored : bool, default False
        As for `MklPardiso`: `matrix` is already its `stored_form`.

    Returns
    -------
    predicted_gb : float
        GB that factorizing `matrix` will need: the ``predicted_gb`` in the info of a factorization of the same
        matrix.
    held_gb : float or None
        GB this process holds now, measured before the analysis, with the matrix in memory (and, unless it is
        `stored`, its copy for PARDISO); None if unknown.

    Raises
    ------
    RuntimeError
        If MKL was not found here.
    """
    if not mkl_available():
        raise RuntimeError(
            "The memory of a factorization can only be predicted with MKL PARDISO, whose analysis says what the "
            "factorization will need, and MKL was not found here. ps.check_environment() shows what is installed."
        )
    analysis = MklPardiso(matrix, symmetry, analysis_only=True, stored=stored)
    analysis.close()
    return float(analysis.predicted_gb), analysis.held_gb


class MklPardiso:
    """Factorization of a square scipy sparse matrix with MKL PARDISO.

    ``solve(b)`` then gives A⁻¹ b.

    Parameters
    ----------
    matrix : scipy sparse matrix
        The matrix (complex; real for ``"real_symmetric"``).
    symmetry : {"complex_symmetric", "hermitian", "general", "real_symmetric"}, default "complex_symmetric"
        What the matrix is declared to be. For all but ``"general"``, only the upper triangle is passed to
        PARDISO. The declaration is NOT checked here: linalg/direct.py does that first.
    threads : int, optional
        Number of MKL threads. Default: MKL's own choice.
    analysis_only : bool, default False
        Stop after the analysis, for `predict_memory`: nothing is factorized and ``ps.limit_memory`` is not
        checked. The object then has only ``predicted_gb``, ``held_gb`` and ``close()``.
    stored : bool, default False
        `matrix` is already what PARDISO is given (`stored_form`): it is used as it is, without a copy of its
        pattern.
    reserve_gb : float, default 0.0
        Memory that will be needed while the factorization is held (the eigensolver's vectors), counted against
        ``ps.limit_memory`` with the factorization.
    positive_definite : bool, default False
        A ``"real_symmetric"`` matrix known to be positive definite: factorized by Cholesky (matrix type 2), with no
        pivots perturbed. A matrix that is not positive definite then fails with error -4 (a RuntimeError).

    Attributes
    ----------
    info : dict
        The factor size and memory, and the number of perturbed pivots (pivots that PARDISO replaced because they
        were too small; a nonzero count can cost accuracy, which the solve residual check shows).

    Raises
    ------
    ValueError
        If a matrix declared ``"real_symmetric"`` has an imaginary part.
    MemoryLimitExceeded
        If the memory the analysis predicts, plus what the process holds already, is above ``ps.limit_memory``.
        Raised before the factorization starts.
    PardisoMemoryError
        If PARDISO runs out of memory anyway; it says how much it predicted and how much was held and free.

    Notes
    -----
    ``"real_symmetric"`` (matrix type -2, real symmetric indefinite) is factorized in real arithmetic, and is the
    one type for which PARDISO counts the eigenvalues by sign (the inertia of its LDLᵀ):
    ``info["positive_eigenvalues"]`` and ``info["negative_eigenvalues"]``. For the complex types, a real matrix
    among them, it reports 0 and 0 (measured), so info has None there. A perturbed pivot can make the counts
    wrong.

    The analysis runs first, on its own, so that the memory it predicts can be checked against
    ``ps.limit_memory`` before the factorization starts.

    A second matrix with the same sparsity pattern (A - λM at another λ) is factorized by `refactorize` or
    `refactorize_values`: the numeric factorization alone, with the ordering of the analysis.
    """

    def __init__(
        self,
        matrix: sp.spmatrix,
        symmetry: str = "complex_symmetric",
        threads: int | None = None,
        analysis_only: bool = False,
        stored: bool = False,
        reserve_gb: float = 0.0,
        positive_definite: bool = False,
    ) -> None:
        library = load_mkl()
        if threads:
            library.MKL_Set_Num_Threads(int(threads))
        if positive_definite and symmetry != "real_symmetric":
            raise ValueError(f"positive_definite needs a real_symmetric matrix, not {symmetry}.")
        self.symmetry = symmetry
        self.matrix_type = 2 if positive_definite else PARDISO_MATRIX_TYPE[symmetry]
        symmetric_storage = symmetry in SYMMETRIC_STORAGE
        self._real = symmetry == "real_symmetric"
        if not stored:
            matrix = stored_form(matrix, symmetry)
        elif self._real and np.iscomplexobj(matrix.data) and np.any(matrix.data.imag):
            raise ValueError("A matrix declared real_symmetric has an imaginary part.")
        self.size = matrix.shape[0]
        # PARDISO keeps pointers to these arrays, so they must stay alive (as attributes) until close().
        values = matrix.data.real if self._real else matrix.data
        self._values = np.ascontiguousarray(values, dtype=np.float64 if self._real else np.complex128)
        self._row_starts = np.ascontiguousarray(matrix.indptr, dtype=np.int64)
        self._columns = np.ascontiguousarray(matrix.indices, dtype=np.int64)
        del matrix
        self._handle = np.zeros(64, dtype=np.int64)  # PARDISO's internal memory pointer

        # iparm: PARDISO's settings. Index numbers follow the zero-based C convention of the MKL manual.
        settings = np.zeros(64, dtype=np.int64)
        settings[0] = 1  # use the settings below, not the defaults
        settings[1] = 3  # parallel nested-dissection reordering
        # settings[7] stays 0 (MKL's default): two steps of iterative refinement, but only when the factorization
        # perturbed pivots. A positive value refines every solve, which made each one cost three (VALIDATION.md).
        settings[9] = 8 if symmetric_storage else 13  # perturb pivots smaller than 1e-8 (1e-13): MKL defaults
        # Scaling and weighted matching as MKL's defaults: off for the symmetric types, on for the general type.
        # On, a full-size complex symmetric cavity matrix took 14% more time and 5% more memory, with the same
        # frequencies and no perturbed pivots either way (VALIDATION.md).
        settings[10] = 0 if symmetric_storage else 1  # scaling
        settings[12] = 0 if symmetric_storage else 1  # weighted matching
        settings[17] = -1  # report the number of nonzeros in the factor
        # Pivoting for the symmetric and Hermitian types: 1x1 and 2x2 Bunch-Kaufman pivots (MKL's default). With
        # settings[0] = 1 every entry not set here is 0, which means 1x1 pivots only; on a strongly indefinite
        # matrix (A - σM with σ inside the spectrum) that factorizes a wrong matrix without an error: a Bloch
        # solve gave |Ax - b| / |b| = 12. tests/test_solvers.py pins this down.
        settings[20] = 1 if symmetric_storage else 0
        settings[34] = 1  # zero-based indices (as scipy)
        self._settings = settings
        self._alive = False
        held_gb = process_memory_gb()  # before the analysis: its own memory is in PARDISO's prediction
        self._call(_ANALYSE)
        self._alive = True  # from here on PARDISO holds memory that close() frees
        predicted_gb = peak_gb(settings)
        self.predicted_gb, self.held_gb = predicted_gb, held_gb
        if analysis_only:
            return
        try:
            check_memory(predicted_gb, self.size, held_gb, reserve_gb)
        except MemoryLimitExceeded:
            self.close()
            raise
        self.info = dict(matrix_type=self.matrix_type, predicted_gb=predicted_gb, held_gb=held_gb, refactorizations=0)
        self._factorize()

    def _factorize(self) -> None:
        """The numeric factorization (phase 22) of the values held now, and what it measured into ``info``."""
        settings = self._settings
        try:
            self._call(_FACTORIZE)
        except PardisoMemoryError as error:
            self.close()
            raise out_of_memory(error, self.predicted_gb, self.size, self.held_gb) from None
        self.info.update(
            factor_nonzeros=int(settings[17]),
            factor_gb=peak_gb(settings),
            perturbed_pivots=int(settings[13]),
            positive_eigenvalues=int(settings[21]) if self.matrix_type == -2 else None,
            negative_eigenvalues=int(settings[22]) if self.matrix_type == -2 else None,
        )

    def refactorize(self, matrix: sp.spmatrix) -> None:
        """Factorize another matrix with the same sparsity pattern in place of the first.

        Only PARDISO's numeric factorization runs (phase 22): the ordering and the memory of the analysis are used
        again, which is right for another matrix of the same pattern, such as A - λM at another λ. ``solve`` then
        solves with the new matrix, and ``info`` is that of the new factorization.

        Parameters
        ----------
        matrix : scipy sparse matrix
            The new matrix, declared as the first one was.

        Raises
        ------
        ValueError
            If `matrix` does not have the stored sparsity pattern of the first one (nothing is changed then: the
            first factorization still stands); or if the symmetry is ``"general"``, whose analysis depends on the
            values (scaling and matching): factorize such a matrix anew.
        """
        new = stored_form(matrix, self.symmetry)
        same = (
            new.shape == (self.size, self.size)
            and new.nnz == len(self._values)
            and np.array_equal(new.indptr, self._row_starts)
            and np.array_equal(new.indices, self._columns)
        )
        if not same:
            raise ValueError(
                "The matrix has another sparsity pattern than the one this factorization was analysed for: "
                "factorize it anew."
            )
        self.refactorize_values(new.data)

    def refactorize_values(self, values: np.ndarray) -> None:
        """As `refactorize`, from the stored values alone: those of `stored_form` of the new matrix.

        For a caller that keeps the pattern itself (``stored_form(A)`` and ``stored_form(M)`` on one pattern give
        the values of A - λM without forming that matrix).

        Parameters
        ----------
        values : ndarray
            The values of the new matrix in the stored pattern of the first one, entry by entry.

        Raises
        ------
        ValueError
            If there is not one value for each stored entry, or if the symmetry is ``"general"``.
        """
        if self.symmetry not in SYMMETRIC_STORAGE:
            raise ValueError(
                "A matrix declared general is analysed with its values (scaling and matching): factorize it anew."
            )
        if np.shape(values) != self._values.shape:
            raise ValueError(
                f"{np.size(values):,} values for a stored pattern of {len(self._values):,} entries: the matrix has "
                "another sparsity pattern than the one this factorization was analysed for."
            )
        if self._real and np.iscomplexobj(values):
            if np.any(np.imag(values)):
                raise ValueError("A matrix declared real_symmetric has an imaginary part.")
            values = np.real(values)
        if not self._alive:
            raise RuntimeError("This factorization was closed; its memory is freed.")
        self._values = np.ascontiguousarray(values, dtype=self._values.dtype)
        self.info["refactorizations"] += 1
        self._factorize()

    def _call(self, phase: int, rhs: np.ndarray | None = None, number_of_rhs: int = 1) -> np.ndarray:
        kind = np.float64 if self._real else np.complex128
        solution = np.zeros_like(rhs) if rhs is not None else np.zeros(1, kind)
        rhs = rhs if rhs is not None else np.zeros(1, kind)
        error = ctypes.c_int64(0)

        def int64(value):
            return ctypes.byref(ctypes.c_int64(value))

        def pointer(array):
            return array.ctypes.data_as(ctypes.c_void_p)

        load_mkl().pardiso_64(
            pointer(self._handle),
            int64(1),
            int64(1),
            int64(self.matrix_type),
            int64(phase),
            int64(self.size),
            pointer(self._values),
            pointer(self._row_starts),
            pointer(self._columns),
            None,
            int64(number_of_rhs),
            pointer(self._settings),
            int64(0),
            pointer(rhs),
            pointer(solution),
            ctypes.byref(error),
        )
        if error.value:
            raise pardiso_error(phase, error.value)
        return solution

    def solve(self, rhs: ArrayLike) -> np.ndarray:
        """The solution A⁻¹ b for a vector b, or for each column of a 2D array b at once (faster per vector).

        A real factorization (``"real_symmetric"``) returns a real solution for a real b, and solves twice for a
        complex one.

        Parameters
        ----------
        rhs : array_like
            The right-hand side b: a vector, or a 2D array with one b in each column.

        Returns
        -------
        ndarray
            A⁻¹ b, of the shape of `rhs`.
        """
        if self._real:
            if np.iscomplexobj(rhs):
                return self.solve(np.real(rhs)) + 1j * self.solve(np.imag(rhs))
            rhs = np.asfortranarray(rhs, dtype=np.float64)
            return self._call(_SOLVE, rhs, 1 if rhs.ndim == 1 else rhs.shape[1])
        rhs = np.asfortranarray(rhs, dtype=np.complex128)
        return self._call(_SOLVE, rhs, 1 if rhs.ndim == 1 else rhs.shape[1])

    def close(self) -> None:
        """Free PARDISO's memory. The factorization cannot be used after this."""
        if self._alive:
            self._alive = False
            self._call(_RELEASE_MEMORY)

    def __del__(self) -> None:
        try:
            self.close()
        except Exception:
            pass
