"""NVIDIA cuDSS, the sparse direct solver on an NVIDIA GPU, through nvmath-python: an opt-in backend.

cuDSS factorizes on the GPU and keeps the factor in the GPU's memory, where it also solves. The solves are what it
gains most on: they read the whole factor, and a GPU's memory is many times faster than a CPU's. On a workstation's
GeForce RTX 3080 (10 GB) against MKL PARDISO on 16 threads, for the optical A - σM of chan2012 at 253k and 394k
unknowns (VALIDATION.md, "cuDSS as the direct solver"): solves 5.7 to 6.5 times faster, the factorization no faster,
a 6-mode eigensolve 1.6 to 1.7 times faster; eigenvalues the same to 2e-12. It works in double precision only: on a
GeForce card single precision is much faster for the factorization, but the refinement back to double precision
cost more than it saved.

Three things are decided here:

- **It is never chosen by ``backend="auto"``**: only by ``backend="cudss"``. It needs nvmath-python
  (``pip install nvmath-python[cu13]``, or ``[cu12]`` for a driver older than 580) and an NVIDIA GPU, and the
  factor has to fit in the GPU's memory, which is far smaller than a simulation computer's. When it cannot be
  used (not installed, no GPU, too little GPU memory, any error of cuDSS), linalg/direct.py says why and
  continues with the ``"auto"`` backends.
- **The GPU's memory is checked after the analysis, before the factorization.** cuDSS's analysis predicts the GPU
  memory of the factorization (its first two memory estimates, the permanent and the peak; within 6% of what
  nvidia-smi then showed). That times GPU_MEMORY_MARGIN plus GPU_MEMORY_RESERVE_GB must be free on the GPU, or
  `GpuMemoryError` is raised, before the factorization starts. The host memory cuDSS predicts (a few percent of the
  GPU's) is checked against ps.limit_memory, as PARDISO's is.
- **A real matrix is factorized in real arithmetic**, like PARDISO's type -2: half the GPU memory. A complex
  right-hand side is then solved as its real and its imaginary part. cuDSS counts the positive and the negative
  pivots (its inertia), which for symmetry "real_symmetric" are the counts of positive and negative eigenvalues.

cuDSS keeps one right-hand side buffer of the matrix's size; the columns of a 2D right-hand side are solved one
after the other.

This module only wraps the library. Choosing it and checking the matrix first happen in linalg/direct.py.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np
import scipy.sparse as sp

from ..environment import MemoryLimitExceeded, check_memory, process_memory_gb
from .operators import by_columns
from .pardiso import stored_form

if TYPE_CHECKING:
    from numpy.typing import ArrayLike

GPU_MEMORY_MARGIN = 1.1
"""cuDSS's predicted GPU memory is multiplied by this before it is compared with the free GPU memory: it was 6%
below what nvidia-smi showed after the factorization."""

GPU_MEMORY_RESERVE_GB = 0.5
"""GPU memory left free on top of the prediction: CUDA's own context and the buffers of the right-hand side."""

INSTALL_HINT = "pip install nvmath-python[cu13], or [cu12] for an NVIDIA driver older than 580"


class GpuMemoryError(RuntimeError):
    """The factorization would not fit in the GPU's free memory, or the GPU ran out of memory while it worked.

    A RuntimeError, so that linalg/direct.py continues with the CPU solvers: the computer's memory is another,
    larger one. A MemoryError from cuDSS or CuPy (CuPy's OutOfMemoryError is one) is raised as this, so that it
    falls back too; only ps.limit_memory's MemoryLimitExceeded stops the solve.
    """


def gpu_memory_gb() -> tuple[float, float] | None:
    """The free and the total memory of the current GPU, in GB, or None if CUDA cannot say.

    Returns
    -------
    (float, float) or None
        Free and total GB.
    """
    try:
        from cuda.bindings import runtime
    except ImportError:
        try:
            from cuda import cudart as runtime  # cuda-python before 12.6
        except ImportError:
            return None
    try:
        error, free, total = runtime.cudaMemGetInfo()
    except Exception:
        return None
    if int(error) != 0:
        return None
    return free / 1e9, total / 1e9


def cudss_available() -> bool:
    """Whether nvmath-python's cuDSS solver can be imported and CUDA sees a GPU.

    Returns
    -------
    bool
        True if ``nvmath.sparse.advanced`` imports and `gpu_memory_gb` finds a GPU.
    """
    try:
        from nvmath.sparse import advanced  # noqa: F401
    except Exception:
        return False
    return gpu_memory_gb() is not None


class Cudss:
    """Factorization of a square scipy sparse matrix with cuDSS on the GPU.

    ``solve(b)`` then gives A⁻¹ b.

    Parameters
    ----------
    matrix : scipy sparse matrix
        The matrix, real (factorized in real arithmetic) or complex.
    symmetry : {"complex_symmetric", "hermitian", "general", "real_symmetric"}, default "complex_symmetric"
        What the matrix is declared to be. For the symmetric kinds only the upper triangle is passed to cuDSS. The
        declaration is NOT checked here: linalg/direct.py does that first. "real_symmetric" needs real values
        (their imaginary parts, which must be 0, are dropped).
    reserve_gb : float, default 0.0
        Memory that will be needed on the computer while the factorization is held (the eigensolver's vectors),
        counted against ``ps.limit_memory`` with cuDSS's host memory.

    Attributes
    ----------
    info : dict
        The predicted GPU and host memory, the free GPU memory before, the nonzeros of the factor, the pivots and,
        for "real_symmetric", the counts of positive and negative eigenvalues.

    Raises
    ------
    ImportError
        If nvmath-python is not installed.
    GpuMemoryError
        If the predicted GPU memory is not free. Raised before the factorization starts.
    MemoryLimitExceeded
        If cuDSS's predicted host memory, plus what the process holds already, is above ``ps.limit_memory``.
    RuntimeError
        If cuDSS fails for another reason (no GPU, a CUDA error, ...).
    """

    def __init__(self, matrix: sp.spmatrix, symmetry: str = "complex_symmetric", reserve_gb: float = 0.0) -> None:
        try:
            from nvmath.sparse import advanced
        except ImportError as err:
            raise ImportError(f"nvmath-python is not installed ({err}): {INSTALL_HINT}") from err

        self._solver = None
        self.symmetry = symmetry
        real = symmetry == "real_symmetric"  # only it says the values are real for the solver
        self.dtype = np.float64 if real else np.complex128
        stored = stored_form(matrix, symmetry)  # the upper triangle for the symmetric kinds; raises on imaginary parts
        stored = sp.csr_matrix(
            (
                np.ascontiguousarray(stored.data, dtype=self.dtype),
                np.ascontiguousarray(stored.indices, dtype=np.int32),
                np.ascontiguousarray(stored.indptr, dtype=np.int32),
            ),
            shape=stored.shape,
        )
        self.size = stored.shape[0]
        self._rhs = np.zeros((self.size, 1), dtype=self.dtype, order="F")
        kinds = advanced.DirectSolverMatrixType
        views = advanced.DirectSolverMatrixViewType
        kind = {"general": kinds.GENERAL, "hermitian": kinds.HERMITIAN}.get(symmetry, kinds.SYMMETRIC)
        options = advanced.DirectSolverOptions(
            sparse_system_type=kind, sparse_system_view=views.FULL if symmetry == "general" else views.UPPER
        )
        held_gb = process_memory_gb()
        try:
            self._solver = advanced.DirectSolver(stored, self._rhs, options=options)
            plan = self._solver.plan()
            device_gb, host_gb = _predicted_gb(plan)
            gpu = gpu_memory_gb()
            if device_gb is not None and gpu is not None:
                needed_gb = device_gb * GPU_MEMORY_MARGIN + GPU_MEMORY_RESERVE_GB
                if needed_gb > gpu[0]:
                    raise GpuMemoryError(
                        f"cuDSS needs about {needed_gb:.1f} GB of GPU memory for {self.size:,} unknowns (its "
                        f"prediction {device_gb:.1f} GB with a margin); {gpu[0]:.1f} of {gpu[1]:.1f} GB are free"
                    )
            if host_gb is not None:
                check_memory(host_gb, self.size, held_gb, reserve_gb)
            factorization = self._solver.factorize()
        except (MemoryLimitExceeded, RuntimeError):  # ps.limit_memory stops the solve; GpuMemoryError falls back
            self.close()
            raise
        except MemoryError as err:  # the GPU ran out (CuPy's OutOfMemoryError is a MemoryError): the CPU may not
            self.close()
            raise GpuMemoryError(f"cuDSS ran out of memory: {type(err).__name__}: {err}") from err
        except Exception as err:  # nvmath's and CUDA's own exceptions: direct.py falls back on a RuntimeError
            self.close()
            raise RuntimeError(f"cuDSS failed: {type(err).__name__}: {err}") from err
        pivots = _attribute(factorization, "npivots")
        inertia = _attribute(factorization, "inertia")
        nonzeros = _attribute(factorization, "lu_nnz")
        self.info = dict(
            matrix_type=None,  # PARDISO's; cuDSS has its kinds instead
            factorization=f"cuDSS {kind.name}",
            factor_nonzeros=None if nonzeros is None else int(nonzeros),
            factor_gb=device_gb,
            predicted_gb=host_gb,
            gpu_predicted_gb=device_gb,
            gpu_free_gb=None if gpu is None else gpu[0],
            held_gb=held_gb,
            perturbed_pivots=None if pivots is None else int(pivots),
        )
        if real and inertia is not None:
            self.info["positive_eigenvalues"], self.info["negative_eigenvalues"] = (int(n) for n in inertia[:2])

    def solve(self, rhs: ArrayLike) -> np.ndarray:
        """The solution A⁻¹ b for a vector b, or for each column of a 2D array b.

        Parameters
        ----------
        rhs : array_like
            The right-hand side b: a vector, or a 2D array with one b in each column.

        Returns
        -------
        ndarray
            A⁻¹ b, of the shape of `rhs`: complex if the matrix or b is.

        Raises
        ------
        RuntimeError
            If the factorization was closed.
        """
        if self._solver is None:
            raise RuntimeError("This factorization was closed; its memory is freed.")
        return by_columns(self._solve_vector, rhs)

    def _solve_vector(self, rhs: np.ndarray) -> np.ndarray:
        if self.dtype == np.float64 and np.iscomplexobj(rhs):  # real arithmetic: the two parts one after the other
            return self._solve_vector(rhs.real) + 1j * self._solve_vector(rhs.imag)
        self._rhs[:, 0] = rhs
        self._solver.reset_operands(b=self._rhs)
        return np.array(self._solver.solve()).reshape(-1)

    def close(self) -> None:
        """Free the factorization on the GPU. It cannot be used after this."""
        if self._solver is not None:
            solver, self._solver = self._solver, None
            solver.free()

    def __del__(self) -> None:
        try:
            self.close()
        except Exception:
            pass


def _attribute(info: object, name: str) -> object | None:
    """An attribute of cuDSS's plan or factorization info, or None if this version of nvmath-python lacks it."""
    try:
        return getattr(info, name)
    except Exception:
        return None


def _predicted_gb(plan: object) -> tuple[float | None, float | None]:
    """The GPU and the host memory that cuDSS's analysis predicts for the factorization, in GB.

    nvmath-python gives cuDSS's memory estimates as one record: the permanent and the peak GPU memory first, then
    the permanent and the peak host memory. Either is None if the record is not of that form.
    """
    estimates = _attribute(plan, "memory_estimates")
    try:
        values = [float(value) for value in np.asarray(estimates).tolist()[:4]]
    except (TypeError, ValueError):
        return None, None
    if len(values) < 4:
        return None, None
    return max(values[0], values[1]) / 1e9, max(values[2], values[3]) / 1e9
