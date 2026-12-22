"""linalg/cudss.py, the opt-in GPU solver: its logic against a stand-in for nvmath-python on any computer, and
the real cuDSS where nvmath-python and an NVIDIA GPU are (those tests skip elsewhere).

These run on small random matrices, so they take well under a second each.
"""

import numpy as np
import pytest
import scipy.sparse as sp

from phofo_sim import SimulationWarning
from phofo_sim.linalg import cudss, direct


@pytest.fixture
def real_cudss():
    """Skips the test where nvmath-python or an NVIDIA GPU is not here. Asked at run time, not when the tests are
    collected: asking opens a CUDA context, which holds GPU memory for the rest of the process."""
    if not cudss.cudss_available():
        pytest.skip("nvmath-python or an NVIDIA GPU is not here")


def random_sparse(size=60, seed=0):
    rng = np.random.default_rng(seed)
    real = sp.random(size, size, density=0.1, random_state=rng)
    imaginary = sp.random(size, size, density=0.1, random_state=rng)
    return sp.csr_matrix(real + 1j * imaginary)


def general(size=60, seed=0):
    return sp.csr_matrix(random_sparse(size, seed) + 5 * sp.identity(size))


def stand_in_nvmath(monkeypatch, free_gb=8.0, device_bytes=10**6):
    """nvmath-python's DirectSolver played by SciPy's SuperLU, for the logic of linalg/cudss.py on any computer.

    It rebuilds the full matrix from the triangle it is given (and fails if a symmetric kind gets more than the
    upper one), and reports cuDSS's memory estimates and inertia. CUDA's free memory is `free_gb`.
    """
    import enum
    import sys
    import types

    from scipy.sparse.linalg import splu

    class MatrixType(enum.IntEnum):
        GENERAL, SYMMETRIC, HERMITIAN, SPD, HPD = range(5)

    class MatrixViewType(enum.IntEnum):
        FULL, LOWER, UPPER = range(3)

    class Options:
        def __init__(self, sparse_system_type, sparse_system_view):
            self.kind, self.view = sparse_system_type, sparse_system_view

    estimates = np.zeros((), dtype=[(name, "u8") for name in ("dev", "dev_peak", "host", "host_peak")])
    estimates[()] = (device_bytes, device_bytes, 1000, 2000)

    class Solver:
        made = []

        def __init__(self, a, b, options):
            assert a.indices.dtype == np.int32 and b.flags.f_contiguous
            if options.kind != MatrixType.GENERAL:
                assert options.view == MatrixViewType.UPPER and sp.tril(a, -1).nnz == 0
                other = a.conj().T if options.kind == MatrixType.HERMITIAN else a.T
                a = a + other - sp.diags(a.diagonal())
            self.a, self.b, self.options = sp.csc_matrix(a), b, options
            Solver.made.append(self)

        def plan(self):
            return types.SimpleNamespace(memory_estimates=estimates)

        def factorize(self):
            self.lu = splu(self.a)
            signs = np.linalg.eigvalsh(self.a.toarray()) if not np.iscomplexobj(self.a.data) else np.zeros(0)
            return types.SimpleNamespace(npivots=0, inertia=np.array([(signs > 0).sum(), (signs < 0).sum()]), lu_nnz=1)

        def reset_operands(self, b):
            self.b = b

        def solve(self):
            return self.lu.solve(np.asarray(self.b)).reshape(self.b.shape)

        def free(self):
            self.lu = None

    advanced = types.SimpleNamespace(
        DirectSolverMatrixType=MatrixType,
        DirectSolverMatrixViewType=MatrixViewType,
        DirectSolverOptions=Options,
        DirectSolver=Solver,
    )
    sparse = types.SimpleNamespace(advanced=advanced)
    monkeypatch.setitem(sys.modules, "nvmath", types.SimpleNamespace(sparse=sparse))
    monkeypatch.setitem(sys.modules, "nvmath.sparse", sparse)
    monkeypatch.setitem(sys.modules, "nvmath.sparse.advanced", advanced)
    monkeypatch.setattr(cudss, "gpu_memory_gb", lambda: (free_gb, 10.0))
    return Solver


def test_cudss_gets_the_upper_triangle_and_solves_every_kind(monkeypatch):
    """Each kind of matrix, the symmetric ones as their upper triangle, a real symmetric one in real arithmetic (as
    PARDISO's -2, with its inertia); backend="auto" never takes cuDSS."""
    solvers = stand_in_nvmath(monkeypatch)
    part = random_sparse(80, seed=4)
    rhs = np.random.default_rng(0).standard_normal((80, 2)) + 1j * np.random.default_rng(1).standard_normal((80, 2))
    for kind, matrix in (
        ("complex_symmetric", part + part.T),
        ("hermitian", part + part.conj().T),
        ("general", part + 5 * sp.identity(80)),
        ("real_symmetric", part.real + part.real.T + sp.diags(np.linspace(-1, 1, 80))),
    ):
        matrix = matrix.tocsr()
        lu = direct.factorize(matrix, kind, backend="cudss")
        assert lu.info["backend"] == "cudss" and lu.info["solve_residual"] < 1e-10, kind
        assert lu.info["gpu_predicted_gb"] == pytest.approx(1e-3) and lu.info["gpu_free_gb"] == 8.0
        assert np.allclose(matrix @ lu.solve(rhs), rhs) and np.allclose(matrix @ lu.solve(rhs[:, 0]), rhs[:, 0])
        real = kind == "real_symmetric"
        assert (solvers.made[-1].a.dtype == np.float64) == real
        exact = np.linalg.eigvalsh(matrix.toarray()) if real else None
        assert direct.negative_eigenvalues(lu) == (int((exact < 0).sum()) if real else None)
        lu.close()
        with pytest.raises(RuntimeError, match="closed"):
            lu.solve(rhs)
    assert "cudss" in direct.BACKENDS and "cudss" not in direct.auto_backends()
    assert direct.factorize(general(), "general").info["backend"] != "cudss"


def test_cudss_falls_back_where_it_cannot_solve_and_the_memory_limit_does_not(monkeypatch):
    """Each with a warning that says why, and nothing left on the GPU: 1.2 GB predicted (with the margin and the
    reserve 1.82 GB) and 1.5 GB free; a MemoryError while cuDSS works (CuPy's OutOfMemoryError is one); nvmath-python
    not installed. PARDISO or the next CPU solver factorizes. ps.limit_memory's MemoryLimitExceeded still stops the
    solve."""
    import sys

    from phofo_sim.environment import MemoryLimitExceeded

    stand_in_nvmath(monkeypatch, free_gb=1.5, device_bytes=1.2e9)
    with pytest.warns(SimulationWarning, match=r"cudss solver asked for could not be used.*1\.8 GB of GPU memory"):
        lu = direct.factorize(general(), "general", backend="cudss")
    assert lu.info["backend"] != "cudss" and lu.info["solve_residual"] < 1e-10

    solvers = stand_in_nvmath(monkeypatch)

    def out_of_memory(self):
        raise MemoryError("Out of memory allocating 1,000,000,000 bytes")

    monkeypatch.setattr(solvers, "factorize", out_of_memory)
    with pytest.warns(SimulationWarning, match=r"could not be used.*cuDSS ran out of memory"):
        lu = direct.factorize(general(), "general", backend="cudss")
    assert lu.info["backend"] != "cudss" and lu.info["solve_residual"] < 1e-10

    def over_the_limit(*args, **kwargs):
        raise MemoryLimitExceeded("over ps.limit_memory")

    check_memory = cudss.check_memory
    monkeypatch.setattr(cudss, "check_memory", over_the_limit)
    with pytest.raises(MemoryLimitExceeded):
        direct.factorize(general(), "general", backend="cudss")
    monkeypatch.setattr(cudss, "check_memory", check_memory)

    # import nvmath raises ImportError; its submodules too, which an earlier import leaves in sys.modules
    for name in ("nvmath", "nvmath.sparse", "nvmath.sparse.advanced"):
        monkeypatch.setitem(sys.modules, name, None)
    with pytest.warns(SimulationWarning, match=r"could not be used.*pip install nvmath-python"):
        lu = direct.factorize(general(), "general", backend="cudss")
    assert lu.info["backend"] != "cudss" and lu.info["solve_residual"] < 1e-10


def test_a_cudss_fallback_checks_sparse_cholesky_as_auto_does(monkeypatch):
    """Without cuDSS and MKL, the fallback of backend="cudss" checks NGSolve's sparse Cholesky (no pivoting) at
    once, as "auto" does, and takes the next backend when it is inaccurate. Played here by a scipy matrix and a
    sparsecholesky that returns 0."""
    import sys

    for name in ("nvmath", "nvmath.sparse", "nvmath.sparse.advanced"):
        monkeypatch.setitem(sys.modules, name, None)
    monkeypatch.setattr(direct, "auto_backends", lambda: ("sparsecholesky", "scipy"))
    monkeypatch.setattr(direct, "NGSOLVE_BACKENDS", ("umfpack",))
    original = direct._factorize_with

    def factorize_with(name, *args, **kwargs):
        if name == "sparsecholesky":
            return direct.Factorization(np.zeros_like, dict(backend=name, perturbed_pivots=None))
        return original(name, *args, **kwargs)

    monkeypatch.setattr(direct, "_factorize_with", factorize_with)
    matrix = sp.csr_matrix(random_sparse() + random_sparse().T + 5 * sp.identity(60))
    with pytest.warns(SimulationWarning, match="sparsecholesky: inaccurate without pivoting"):
        lu = direct.factorize(matrix, "complex_symmetric", backend="cudss")
    assert lu.info["backend"] == "scipy" and lu.info["solve_residual"] < 1e-10


def test_cudss_on_the_gpu_solves_strongly_indefinite_matrices(real_cudss):
    """The real cuDSS: a zero diagonal and eigenvalues of both signs, as test_pardiso_solves_strongly_indefinite."""
    part = random_sparse(400, seed=3)
    for kind, matrix in (
        ("complex_symmetric", part + part.T),
        ("hermitian", part + part.conj().T),
        ("general", part + 5 * sp.identity(400)),
        ("real_symmetric", part.real + part.real.T),
    ):
        matrix = matrix.tocsr()
        lu = direct.factorize(matrix, kind, backend="cudss")
        assert lu.info["backend"] == "cudss" and lu.info["solve_residual"] < 1e-10, kind
        if kind == "real_symmetric":
            exact = np.linalg.eigvalsh(matrix.toarray())
            assert direct.negative_eigenvalues(lu) == int((exact < 0).sum())
        lu.close()
