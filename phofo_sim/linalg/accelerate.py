"""Apple Accelerate's sparse direct solver: the fast path on Apple Silicon, where MKL does not exist.

Accelerate is part of macOS. Since macOS 15.5 its sparse solver factorizes complex matrices: LDLᵀ with pivoting
for complex symmetric and for Hermitian matrices, storing half the matrix as PARDISO's types 6 and -4 do, and LU
for general ones. The timings and memory against the other solvers are in VALIDATION.md, "Apple Accelerate as the
direct solver".

Four things are decided here:

- **The ordering is METIS** (nested dissection), not Accelerate's default (AMD), which took 3 times the time and
  1.7 times the memory on a Maxwell matrix.
- **The memory is checked before the factorization starts.** The symbolic factorization runs first and says how
  much the factor and the workspace need; that goes to ps.limit_memory, as PARDISO's analysis does. For LDLᵀ the
  prediction is about 10% low (4.2 GB where 4.6 to 5.0 GB was measured); for LU it is too low, so it is multiplied
  by LU_MEMORY_MARGIN.
- **A small C file is compiled on first use** (accelerate_shim.c, next to this file). Accelerate's interface is
  inline C functions that take structures by value, which ctypes cannot call. The compiled library is kept in
  ~/Library/Caches/phofo_sim. This needs Apple's command line tools once (``xcode-select --install``).
- **ps.limit_threads is followed by running each factorization nested in a dispatch_apply.** Accelerate has no
  call to set its number of threads, but Grand Central Dispatch gives a ``dispatch_apply`` inside another one the
  cores divided by the outer one's iterations. So the shim runs the work as the first of ceil(cores / threads)
  iterations that otherwise do nothing (`nesting`): on 12 cores the threads are 12, 6, 4, 3, 2 or 1, the most that
  the limit allows. Apple does not document this for Accelerate: if it stops working, a factorization uses more
  threads than asked, nothing else.

Accelerate's solves run on one thread, also for several right-hand sides.

Accelerate does not say how many pivots it delayed or perturbed, so ``info["perturbed_pivots"]`` is None; the
solve residual of linalg/direct.py shows whether a factorization is accurate.

This module only wraps the library. Choosing it and checking the matrix first happen in linalg/direct.py.
"""

from __future__ import annotations

import ctypes
import hashlib
import os
import platform
import subprocess
import sys
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np
import scipy.sparse as sp

from ..environment import check_memory, process_memory_gb, thread_limit

if TYPE_CHECKING:
    from numpy.typing import ArrayLike

SHIM_SOURCE = Path(__file__).with_name("accelerate_shim.c")
MINIMUM_MACOS = (15, 5)
"""The first macOS whose Accelerate factorizes complex sparse matrices."""

LU_MEMORY_MARGIN = 1.5
"""Accelerate's predicted memory of an LU factorization is multiplied by this before it is checked against
ps.limit_memory: the five matrices measured needed 1.19 to 1.50 times the prediction (VALIDATION.md)."""

# Accelerate's constants (Sparse/Solve.h)
_MATRIX_KIND = {"general": 0, "complex_symmetric": 3, "hermitian": 7}  # SparseOrdinary, -Symmetric, -Hermitian
_LDLT, _LU = 1, 80  # SparseFactorizationLDLT and -LU: both with threshold partial pivoting
_METIS = 3  # SparseOrderMetis
_INTERNAL_ERROR = -3
STATUS = {
    -1: "the factorization failed numerically",
    -2: "the matrix is singular",
    _INTERNAL_ERROR: "internal error, which Accelerate gives when it cannot allocate memory",
    -4: "wrong parameter",
}


class AccelerateMemoryError(MemoryError):
    """Accelerate could not allocate memory while it worked.

    A MemoryError, not a RuntimeError, so that linalg/direct.py does not fall back to another backend: the others
    need more memory, not less.
    """


def shim_path() -> Path:
    """Where the compiled shim is kept: one file per version of its source.

    Returns
    -------
    pathlib.Path
        The file in ~/Library/Caches/phofo_sim, named after a hash of accelerate_shim.c.
    """
    digest = hashlib.sha256(SHIM_SOURCE.read_bytes()).hexdigest()[:12]
    return Path.home() / "Library" / "Caches" / "phofo_sim" / f"accelerate_shim_{digest}.dylib"


def _compile(path: Path) -> None:
    """Compile accelerate_shim.c to `path`. Raises OSError with what to do if that is not possible."""
    try:
        tools = subprocess.run(["xcode-select", "-p"], capture_output=True, timeout=30)
        if tools.returncode != 0:
            raise OSError("no developer tools are installed")
        path.parent.mkdir(parents=True, exist_ok=True)
        temporary = path.with_name(f"{path.name}.{os.getpid()}")  # renamed when complete: other processes may load it
        command = [
            "/usr/bin/clang",
            "-O2",
            "-shared",
            "-o",
            str(temporary),
            str(SHIM_SOURCE),
            "-framework",
            "Accelerate",
        ]
        compiled = subprocess.run(command, capture_output=True, text=True, timeout=300)
        if compiled.returncode != 0:
            temporary.unlink(missing_ok=True)
            raise OSError(compiled.stderr.strip()[-600:] or f"clang returned {compiled.returncode}")
        os.replace(temporary, path)
    except (OSError, subprocess.SubprocessError) as error:
        raise OSError(
            f"The Accelerate solver needs {SHIM_SOURCE.name} compiled once, with Apple's command line tools, and "
            f"that failed: {error}. Install the tools with 'xcode-select --install' and try again."
        ) from None


_library = None


def load_accelerate() -> ctypes.CDLL:
    """The compiled shim, loaded once and compiled first if needed.

    Returns
    -------
    ctypes.CDLL
        The loaded shim library.

    Raises
    ------
    OSError
        If Accelerate's complex sparse solver cannot be used on this computer, with an explanation.
    """
    global _library
    if _library is None:
        if sys.platform != "darwin":
            raise OSError("Apple Accelerate exists only on macOS.")
        version = platform.mac_ver()[0]
        if tuple(int(part) for part in version.split(".")[:2]) < MINIMUM_MACOS:
            minimum = ".".join(map(str, MINIMUM_MACOS))
            raise OSError(f"Accelerate factorizes complex sparse matrices from macOS {minimum}; this is {version}.")
        path = shim_path()
        if not path.exists():
            _compile(path)
        library = ctypes.CDLL(str(path))
        pointer, integer = ctypes.c_void_p, ctypes.c_int
        library.phofo_accelerate_symbolic.restype = pointer
        library.phofo_accelerate_symbolic.argtypes = [integer, pointer, pointer] + [integer] * 4 + [pointer] * 3
        library.phofo_accelerate_numeric.restype = integer
        library.phofo_accelerate_numeric.argtypes = [pointer, pointer, integer]
        library.phofo_accelerate_solve.restype = None
        library.phofo_accelerate_solve.argtypes = [pointer, pointer, integer, integer, integer]
        library.phofo_accelerate_free.restype = None
        library.phofo_accelerate_free.argtypes = [pointer]
        library.phofo_accelerate_parameter_error.restype = ctypes.c_char_p
        _library = library
    return _library


def nesting(threads: int | None = None) -> int:
    """In how many iterations of a ``dispatch_apply`` a call of Accelerate is nested, to limit its threads.

    Nested in that many, it uses at most `threads` threads. See the module text.

    Parameters
    ----------
    threads : int, optional
        The most threads Accelerate may use. Default: the limit of ``ps.limit_threads``.

    Returns
    -------
    int
        The number of iterations: ceil(cores / threads), 1 for no limit.
    """
    threads = thread_limit() if threads is None else threads
    cores = os.cpu_count() or 1
    if not threads or threads >= cores:
        return 1
    return -(-cores // max(int(threads), 1))


def accelerate_available() -> bool:
    """Whether Apple Accelerate's complex sparse solver can be used here.

    Returns
    -------
    bool
        True if `load_accelerate` loads the shim (compiling it first if needed).
    """
    try:
        load_accelerate()
        return True
    except OSError:
        return False


class AppleAccelerate:
    """Factorization of a square scipy sparse matrix with Apple Accelerate.

    ``solve(b)`` then gives A⁻¹ b.

    Parameters
    ----------
    matrix : scipy sparse matrix
        The matrix (complex).
    symmetry : {"complex_symmetric", "hermitian", "general"}, default "complex_symmetric"
        What the matrix is declared to be. For the first two, only the lower triangle is passed to Accelerate. The
        declaration is NOT checked here: linalg/direct.py does that first.
    threads : int, optional
        Use at most this many threads. Default: the limit of ``ps.limit_threads``, else every core. See `nesting`
        for the numbers that are possible.
    reserve_gb : float, default 0.0
        Memory that will be needed while the factorization is held (the eigensolver's vectors), counted against
        ``ps.limit_memory`` with the factorization.

    Attributes
    ----------
    info : dict
        The predicted memory (factor and workspace; Accelerate does not report what it used) and what the process
        held before.

    Raises
    ------
    MemoryLimitExceeded
        If the memory the symbolic factorization predicts, plus what the process holds already, is above
        ``ps.limit_memory``. Raised before the numerical factorization starts.
    AccelerateMemoryError
        If Accelerate could not allocate memory in the symbolic or the numerical factorization.
    RuntimeError
        If the symbolic or the numerical factorization fails for another reason.

    Notes
    -----
    The symbolic factorization runs first, on its own, so that the memory it predicts can be checked against
    ``ps.limit_memory`` before the numerical factorization starts.
    """

    def __init__(
        self,
        matrix: sp.spmatrix,
        symmetry: str = "complex_symmetric",
        threads: int | None = None,
        reserve_gb: float = 0.0,
    ) -> None:
        self._library = load_accelerate()
        self._handle = None
        self._nesting = nesting(threads)
        self.symmetry = symmetry
        symmetric_storage = symmetry in ("complex_symmetric", "hermitian")
        stored = sp.tril(matrix, format="csc") if symmetric_storage else sp.csc_matrix(matrix)
        stored.sort_indices()
        self.size = stored.shape[0]
        # Accelerate reads these arrays during both factorizations, and copies what it keeps: they are not
        # needed for the solves, so they are local.
        column_starts = np.ascontiguousarray(stored.indptr, dtype=np.int64)
        row_indices = np.ascontiguousarray(stored.indices, dtype=np.int32)
        # Accelerate takes a pivot below its zero tolerance (an absolute number, 1e-4 of the machine precision:
        # 2e-20) for zero. A matrix in small units is far below that as a whole: the heat capacity matrix of a
        # 0.2 µm block in J/K has entries of 1e-17 and less. The matrix is therefore factorized with its largest
        # entry at 1, and `solve` divides b by the same number.
        largest = float(np.abs(stored.data).max()) if stored.nnz else 0.0
        self._scale = largest if np.isfinite(largest) and largest > 0 else 1.0
        values = np.ascontiguousarray(stored.data / self._scale, dtype=np.complex128)
        del stored

        held_gb = process_memory_gb()  # before the symbolic factorization, as for PARDISO's analysis
        factor_bytes, workspace_bytes, status = ctypes.c_double(), ctypes.c_double(), ctypes.c_int()
        self._handle = self._library.phofo_accelerate_symbolic(
            self.size,
            column_starts.ctypes.data,
            row_indices.ctypes.data,
            _MATRIX_KIND[symmetry],
            _LDLT if symmetric_storage else _LU,
            _METIS,
            self._nesting,
            ctypes.byref(factor_bytes),
            ctypes.byref(workspace_bytes),
            ctypes.byref(status),
        )
        predicted_gb = (factor_bytes.value + workspace_bytes.value) / 1e9
        if not symmetric_storage:
            predicted_gb *= LU_MEMORY_MARGIN
        try:
            self._raise_for(status.value, "symbolic", predicted_gb, held_gb)
            check_memory(predicted_gb, self.size, held_gb, reserve_gb)
            status = self._library.phofo_accelerate_numeric(self._handle, values.ctypes.data, self._nesting)
            self._raise_for(status, "numerical", predicted_gb, held_gb)
        except (MemoryError, RuntimeError):
            self.close()
            raise
        self.info = dict(
            matrix_type=None,  # PARDISO's; Accelerate has kinds instead
            factorization={"complex_symmetric": "LDLᵀ", "hermitian": "LDLᴴ", "general": "LU"}[symmetry],
            factor_gb=predicted_gb,
            predicted_gb=predicted_gb,
            held_gb=held_gb,
            perturbed_pivots=None,
            threads=(os.cpu_count() or 1) // self._nesting,
        )

    def _raise_for(self, status: int, stage: str, predicted_gb: float, held_gb: float | None) -> None:
        """The exception for a status of Accelerate that is not 0: an AccelerateMemoryError when it could not
        allocate memory, else a RuntimeError."""
        if status == 0:
            return
        detail = self._library.phofo_accelerate_parameter_error().decode(errors="replace")
        message = (
            f"Accelerate's {stage} factorization of {self.size:,} unknowns failed with status {status}: "
            f"{STATUS.get(status, 'unknown')}" + (f" ({detail})" if detail else "") + "."
        )
        if status == _INTERNAL_ERROR:
            raise AccelerateMemoryError(
                f"{message} It predicted {predicted_gb:.1f} GB; the process held {held_gb or float('nan'):.1f} GB "
                f"before it started. No other solver is tried: they need more memory. Use a coarser mesh or more "
                f"mirror planes, or set ps.limit_memory below the free memory so that this stops before it starts."
            )
        raise RuntimeError(message)

    def solve(self, rhs: ArrayLike) -> np.ndarray:
        """The solution A⁻¹ b for a vector b, or for each column of a 2D array b at once.

        Parameters
        ----------
        rhs : array_like
            The right-hand side b: a vector, or a 2D array with one b in each column.

        Returns
        -------
        ndarray of complex
            A⁻¹ b, of the shape of `rhs`.

        Raises
        ------
        RuntimeError
            If the factorization was closed.
        """
        if self._handle is None:
            raise RuntimeError("This factorization was closed; its memory is freed.")
        solution = np.array(rhs, dtype=np.complex128, order="F")  # a copy: Accelerate solves in place
        solution /= self._scale  # the factor is of A / scale
        count = 1 if solution.ndim == 1 else solution.shape[1]
        # One right-hand side is solved on one thread anyway: not nested, which would wake idle threads each time.
        nested = self._nesting if count > 1 else 1
        self._library.phofo_accelerate_solve(self._handle, solution.ctypes.data, self.size, count, nested)
        return solution

    def close(self) -> None:
        """Free Accelerate's memory. The factorization cannot be used after this."""
        if self._handle is not None:
            self._library.phofo_accelerate_free(self._handle)
            self._handle = None

    def __del__(self) -> None:
        try:
            self.close()
        except Exception:
            pass
