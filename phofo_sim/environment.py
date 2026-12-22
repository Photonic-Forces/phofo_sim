"""``check_environment()``: what is installed, and whether the fast solver path works.

Run it once after installing, and include its output when you report a problem:

>>> import phofo_sim as ps
>>> ps.check_environment()
"""

from __future__ import annotations

import os
import platform
import subprocess
import sys
from importlib import metadata
from pathlib import Path
from typing import TYPE_CHECKING

import psutil

if TYPE_CHECKING:
    from typing import Any

    from .linalg.accelerate import AppleAccelerate
    from .linalg.pardiso import MklPardiso


def package_version(name: str) -> str | None:
    """Installed version of a pip package, or None if it is not installed.

    Parameters
    ----------
    name : str
        The name of the package, as pip knows it.

    Returns
    -------
    str or None
        The version; None if the package is not installed.
    """
    try:
        return metadata.version(name)
    except metadata.PackageNotFoundError:
        return None


def git_revision() -> str | None:
    """The git commit of the phofo_sim source.

    Returns
    -------
    str or None
        The short commit hash, with "+changes" if there are uncommitted edits; None if unknown.
    """
    source = Path(__file__).resolve().parent
    try:
        commit = subprocess.run(
            ["git", "rev-parse", "--short", "HEAD"], cwd=source, capture_output=True, text=True, timeout=10
        ).stdout.strip()
        if not commit:
            return None
        dirty = subprocess.run(
            ["git", "status", "--porcelain", "--", "."], cwd=source, capture_output=True, text=True, timeout=10
        ).stdout.strip()
        return commit + ("+changes" if dirty else "")
    except (OSError, subprocess.SubprocessError):
        return None


_thread_limit = None  # set by limit_threads


def thread_limit() -> int | None:
    """The number of threads set by `limit_threads`.

    Returns
    -------
    int or None
        The limit; None if there is no limit.
    """
    return _thread_limit


def mesh_threads() -> int:
    """Threads for netgen's mesher: the `limit_threads` value, or every core.

    netgen meshes the regions of a model in parallel (4 threads by default); the mesh is the same for any number.

    Returns
    -------
    int
        The number of threads.
    """
    return _thread_limit or os.cpu_count() or 4


def limit_threads(threads: int = 4) -> int:
    """Use at most this many threads, to leave an office computer usable while a model runs.

    The limit is for NGSolve, MKL, Apple Accelerate and netgen's mesher, which by default use every core. Call this
    at the top of a notebook or script. 4 is half the cores of an 8-core office desktop; the test suite ran as
    fast with 4 as with 8. On Windows it also asks for timer ticks of 1 ms in this process: NGSolve's TaskManager
    waits in whole ticks, and with 2 threads and the default 15.6 ms small models ran up to 30 times slower.

    Memory is not limited by this: see `limit_memory`. Apple Accelerate (the direct solver on a Mac) can only use
    the cores divided by a whole number, and takes the most the limit allows: on 12 cores 4 threads for a limit
    of 4 or 5, 6 for a limit of 6 to 11 (linalg/accelerate.py).

    Parameters
    ----------
    threads : int, default 4
        The most threads to use.

    Returns
    -------
    int
        The limit that was set.

    Examples
    --------
    >>> import phofo_sim as ps
    >>> ps.limit_threads(4)
    """
    import ngsolve

    from .linalg import pardiso

    global _thread_limit
    threads = int(threads)
    _thread_limit = threads  # netgen's mesher (mesh_threads) and Apple Accelerate (thread_limit) read it
    for variable in ("MKL_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
        os.environ[variable] = str(threads)  # for libraries loaded after this call
    ngsolve.SetNumThreads(threads)  # NGSolve's TaskManager (assembly, matrix-vector products)
    if pardiso.mkl_available():
        pardiso.load_mkl().MKL_Set_Num_Threads(threads)  # MKL is already loaded: set it directly
    if sys.platform == "win32":
        _fine_windows_timer()
    return threads


_windows_timer_set = False


def _fine_windows_timer() -> None:
    """Ask Windows for timer ticks of 1 ms in this process, not 15.6 (`limit_threads`, once).

    NGSolve's TaskManager on Windows stalls in steps of the timer tick: with 2 threads 40 assemblies of a small
    form took 7.1 s, one of them 1.2 s, against 4.2 s on 1 thread; with 1 ms ticks 2.7 s, none above 0.1 s. With 4
    threads 1.43 s for 1.25 (VALIDATION.md, "NGSolve's TaskManager with 2 threads on Windows"). Windows ends the
    request when the process ends.
    """
    global _windows_timer_set
    if _windows_timer_set:
        return
    import ctypes

    try:
        _windows_timer_set = ctypes.WinDLL("winmm").timeBeginPeriod(1) == 0  # TIMERR_NOERROR
    except (OSError, AttributeError):
        pass


# ------------------------------------------------------------------------------------------------- memory

_memory_limit_gb = None  # None: no limit (the default, as without limit_threads every core is used)


class MemoryLimitExceeded(MemoryError):
    """A factorization would need more memory than ``ps.limit_memory`` allows. Raised before it starts.

    A MemoryError, not a RuntimeError, so that linalg/direct.py does not fall back to another backend: the
    others store the general matrix and need more memory, not less.
    """


def total_memory_gb() -> float | None:
    """The physical memory of this computer.

    Returns
    -------
    float or None
        The memory in GB (10⁹ bytes, as PARDISO's ``factor_gb``); None if unknown.
    """
    try:
        return psutil.virtual_memory().total / 1e9
    except (psutil.Error, OSError):
        return None


def available_memory_gb() -> float | None:
    """The physical memory free for new allocations now.

    Returns
    -------
    float or None
        The memory in GB; None if unknown.
    """
    try:
        return psutil.virtual_memory().available / 1e9
    except (psutil.Error, OSError):
        return None


def _macos_footprint() -> int:
    """The physical footprint of this process in bytes: what Activity Monitor shows as Memory, compressed memory
    included. From proc_pid_rusage of macOS's libproc."""
    import ctypes

    class Usage(ctypes.Structure):  # rusage_info_v2 of <sys/resource.h>
        _fields_ = [("uuid", ctypes.c_uint8 * 16)] + [
            (name, ctypes.c_uint64)
            for name in (
                ["user_time", "system_time", "idle_wakeups", "interrupt_wakeups", "pageins", "wired_size"]
                + ["resident_size", "physical_footprint", "start_time", "exit_time"]
                + ["child_user_time", "child_system_time", "child_idle_wakeups", "child_interrupt_wakeups"]
                + ["child_pageins", "child_elapsed_time", "disk_bytes_read", "disk_bytes_written"]
            )
        ]

    usage = Usage()
    if ctypes.CDLL("/usr/lib/libproc.dylib").proc_pid_rusage(os.getpid(), 2, ctypes.byref(usage)):
        raise OSError("proc_pid_rusage failed")
    return usage.physical_footprint


def process_memory_gb() -> float | None:
    """The memory this Python process holds now.

    Its resident memory (the working set on Windows, the physical footprint on macOS). Not the committed memory:
    importing NGSolve commits 2.7 GB on Windows that it never touches (working set 0.09 GB). Not the peak either:
    a band structure factorizes many matrices in one process, and the freed factor of the last one is not held.

    On recent macOS (seen on 26.7) freed memory goes back to the system only when that needs it, and counts until
    then. The value is then too high, and `limit_memory` may refuse a factorization that would fit.

    Returns
    -------
    float or None
        The memory in GB; None if unknown.
    """
    try:
        if sys.platform == "darwin":
            return _macos_footprint() / 1e9
        return psutil.Process().memory_info().rss / 1e9  # the working set on Windows, the resident set on Linux
    except (psutil.Error, OSError, AttributeError):
        return None


def limit_memory(gb: float | None = None, fraction: float = 0.5) -> float | None:
    """Refuse a factorization that would need more than `gb` of memory, before it starts.

    On a Windows office computer a model too large for the memory does not fail: Windows moves memory to disk
    and the computer stops responding, for minutes. With a limit, the solve stops at once with an error that
    says how much the factorization needs instead. Call this at the top of a notebook or script.

    The limit is for the whole process: what it holds already plus what MKL PARDISO or Apple Accelerate predicts
    for the factorization, which is almost all the memory of a solve. The other backends predict nothing: with
    them the limit is not checked (a warning says so). ``ps.predict_memory`` gives the same prediction for a solve
    without running it.

    Parameters
    ----------
    gb : float, optional
        The limit in GB; ``float("inf")`` for no limit. Default: `fraction` of the physical memory.
    fraction : float, default 0.5
        The share of the physical memory that is the limit when `gb` is not given.

    Returns
    -------
    float or None
        The limit in GB, None for no limit.

    Raises
    ------
    RuntimeError
        If `gb` is not given and the physical memory of this computer could not be read.
    ValueError
        If the limit is not positive.

    Examples
    --------
    >>> ps.limit_threads(4)
    >>> ps.limit_memory()        # half the physical memory: 8 GB on a 16 GB desktop
    >>> ps.limit_memory(12)      # 12 GB
    >>> ps.limit_memory(None, fraction=0.9)   # a simulation computer that does nothing else
    >>> ps.limit_memory(float("inf"))         # no limit again
    """
    global _memory_limit_gb
    if gb is None:
        total = total_memory_gb()
        if total is None:
            raise RuntimeError("The physical memory of this computer could not be read; give the limit in GB.")
        gb = fraction * total
    gb = float(gb)
    if gb <= 0:
        raise ValueError(f"The memory limit must be positive, not {gb} GB.")
    _memory_limit_gb = None if gb == float("inf") else gb
    return _memory_limit_gb


def memory_limit_gb() -> float | None:
    """The limit set by `limit_memory`.

    Returns
    -------
    float or None
        The limit in GB; None if there is none.
    """
    return _memory_limit_gb


def check_memory(needed_gb: float, unknowns: int, held_gb: float | None = None, reserve_gb: float = 0.0) -> None:
    """Raise MemoryLimitExceeded if a factorization would take the process above the limit of `limit_memory`.

    Parameters
    ----------
    needed_gb : float
        The GB the factorization needs.
    unknowns : int
        The number of unknowns that are factorized, for the message.
    held_gb : float, optional
        The GB this process holds already. Default: measured now.
    reserve_gb : float, default 0.0
        The GB that what follows the factorization will need while it is held: the vectors of the eigensolver.

    Raises
    ------
    MemoryLimitExceeded
        If `needed_gb` and `reserve_gb` on top of `held_gb` are above the limit.
    """
    if _memory_limit_gb is None:
        return
    if held_gb is None:
        held_gb = process_memory_gb() or 0.0
    total_gb = needed_gb + reserve_gb + held_gb
    if total_gb > _memory_limit_gb:
        vectors = f" and the eigensolver's vectors {reserve_gb:.1f} GB" if reserve_gb else ""
        raise MemoryLimitExceeded(
            f"Factorizing {unknowns:,} unknowns needs {needed_gb:.1f} GB (the solver's prediction){vectors} on top "
            f"of the {held_gb:.1f} GB this process already holds (the model and its matrices): {total_gb:.1f} GB, "
            f"more than the {_memory_limit_gb:.1f} GB that ps.limit_memory allows on this computer "
            f"({total_memory_gb() or float('nan'):.1f} GB in all). Use a coarser mesh or more mirror planes, run "
            f"it on a simulation computer, or raise the limit with ps.limit_memory(gb)."
        )


def check_environment(verbose: bool = True) -> dict[str, Any]:
    """Print the versions of Python, NGSolve, MKL and phofo_sim, and test the fast solver path.

    The fast path is MKL PARDISO, or Apple Accelerate on a Mac.

    Parameters
    ----------
    verbose : bool, default True
        Print the report.

    Returns
    -------
    dict
        The same information, for run records. Problems found are listed under ``"problems"``.
    """
    from . import __version__
    from .linalg import accelerate, pardiso

    report = {
        "phofo_sim": __version__,
        "git revision": git_revision(),
        "python": platform.python_version(),
        "platform": platform.platform(),
        "ngsolve": package_version("ngsolve"),
        "netgen-mesher": package_version("netgen-mesher"),
        "numpy": package_version("numpy"),
        "scipy": package_version("scipy"),
        "mkl (pip)": package_version("mkl"),
        "memory (GB)": _memory_summary(),
    }
    problems = []

    runtimes = pardiso.find_mkl_runtimes()
    report["mkl_rt found"] = runtimes or "none"
    if len({os.path.dirname(r) for r in runtimes}) > 1:
        problems.append(
            "MKL runtime libraries were found in more than one place. Two MKL builds in one environment "
            "(for example one from conda and one from pip) can conflict. The first one is used: "
            f"{runtimes[0]}"
        )
    if sys.platform == "darwin" and platform.machine() == "arm64":
        report["fast PARDISO path"] = "not available (MKL does not exist for Apple Silicon)"
    else:
        report["fast PARDISO path"] = _test_fast_solver("MKL PARDISO", pardiso.MklPardiso, problems)
    if sys.platform == "darwin":
        report["fast Accelerate path"] = _test_fast_solver("Apple Accelerate", accelerate.AppleAccelerate, problems)
    report["GPU solver (backend='cudss')"] = _cudss_status()
    report["problems"] = problems

    if verbose:
        width = max(len(k) for k in report)
        for key, value in report.items():
            if key == "problems":
                continue
            if isinstance(value, list):
                value = ("\n" + " " * (width + 2)).join(value)
            print(f"{key:<{width}}  {value}")
        print("\n".join(["", "Problems:"] + [f"  - {p}" for p in problems]) if problems else "\nNo problems found.")
    return report


def _cudss_status() -> str:
    """Whether the opt-in GPU solver can be used here; not a problem when it cannot (nothing chooses it by itself).

    With nvmath-python installed this asks CUDA for the GPU's memory, which opens a CUDA context that holds some
    GPU memory for the rest of the process: asked for by `check_environment` only, never on import.
    """
    from .linalg import cudss

    version = package_version("nvmath-python")
    if version is None:
        return f"not installed (optional: {cudss.INSTALL_HINT})"
    memory = cudss.gpu_memory_gb()
    if memory is None:
        return f"nvmath-python {version}, but CUDA finds no GPU"
    return f"available: nvmath-python {version}, GPU memory {memory[0]:.1f} of {memory[1]:.1f} GB free"


def _memory_summary() -> str:
    total = total_memory_gb()
    limit = f"limit {_memory_limit_gb:.1f} (ps.limit_memory)" if _memory_limit_gb is not None else "no limit"
    return f"{total:.1f}, {limit}" if total is not None else f"unknown, {limit}"


def _test_fast_solver(name: str, factorize: type[MklPardiso] | type[AppleAccelerate], problems: list[str]) -> str:
    """Factorize a small complex symmetric matrix with MKL PARDISO or Apple Accelerate (`factorize`: MklPardiso or
    AppleAccelerate) and check the solution."""
    import numpy as np
    import scipy.sparse as sp

    try:
        size = 50
        rng = np.random.default_rng(0)
        random_part = sp.random(size, size, density=0.1, random_state=1) * (1 + 1j)
        matrix = sp.csr_matrix(random_part + random_part.T + 10 * sp.identity(size))  # complex symmetric
        rhs = rng.standard_normal(size) + 1j * rng.standard_normal(size)
        lu = factorize(matrix, "complex_symmetric")
        error = np.linalg.norm(matrix @ lu.solve(rhs) - rhs) / np.linalg.norm(rhs)
        lu.close()
        if error > 1e-10:
            problems.append(f"{name} gave a wrong solution on a test matrix (error {error:.1e}).")
            return "BROKEN"
        return f"active ({name}, complex symmetric)"
    except OSError as err:
        problems.append(
            f"{err} Without {name} the solvers fall back to slower ones (NGSolve's sparse Cholesky for complex "
            f"symmetric matrices, UMFPACK, SciPy)."
        )
        return "not available"
    except Exception as err:  # anything else: report it rather than crash the check
        problems.append(f"{name} test failed: {err}")
        return "BROKEN"


if __name__ == "__main__":
    sys.exit(1 if check_environment()["problems"] else 0)
