"""The linear algebra: PARDISO, Accelerate and their fallbacks, the shifted matrix, ARPACK.

These run on small random matrices, so they take well under a second each.
"""

import numpy as np
import pytest
import scipy.sparse as sp

from phofo_sim import InaccurateFactorizationWarning, SimulationWarning
from phofo_sim.linalg import accelerate, direct, eigen, operators, pardiso

needs_mkl = pytest.mark.skipif(not pardiso.mkl_available(), reason="MKL is not installed")
needs_accelerate = pytest.mark.skipif(
    not accelerate.accelerate_available(), reason="Apple Accelerate's complex sparse solver (macOS 15.5) is not here"
)


def random_sparse(size=60, seed=0):
    rng = np.random.default_rng(seed)
    real = sp.random(size, size, density=0.1, random_state=rng)
    imaginary = sp.random(size, size, density=0.1, random_state=rng)
    return sp.csr_matrix(real + 1j * imaginary)


def general(size=60, seed=0):
    return sp.csr_matrix(random_sparse(size, seed) + 5 * sp.identity(size))


# ------------------------------------------------------------------------------------------------- factorization


@needs_mkl
def test_pardiso_solves_strongly_indefinite_matrices():
    """A zero diagonal and eigenvalues of both signs, like A - σM with σ inside the spectrum. With 1x1 pivots only
    (iparm[20] = 0) PARDISO factorized such a Hermitian matrix wrongly (residual 1e2) without any error. A matrix
    declared complex symmetric that is not is factorized as a general one, with a warning."""
    part = random_sparse(400, seed=3)
    for kind in ("complex_symmetric", "hermitian"):
        matrix = sp.csr_matrix(part + (part.T if kind == "complex_symmetric" else part.conj().T))
        lu = direct.factorize(matrix, kind, backend="mkl")
        assert lu.info["solve_residual"] < 1e-10, kind
        lu.close()
    with pytest.warns(SimulationWarning, match="declared complex_symmetric but is not"):
        lu = direct.factorize(general(), "complex_symmetric", backend="mkl")
    assert lu.info["symmetry"] == "general" and lu.info["matrix_type"] == 13
    assert lu.info["solve_residual"] < 1e-12  # the result is right, because the safe path was taken


# ------------------------------------------------------------------------------------------------- memory limit


@needs_mkl
def test_pardiso_counts_the_negative_eigenvalues_of_a_real_symmetric_matrix():
    """Declared "real_symmetric", a matrix is factorized in real arithmetic by PARDISO, which then counts its
    eigenvalues by sign; another backend solves it too, without the count."""
    rng = np.random.default_rng(3)
    random = sp.random(80, 80, density=0.05, random_state=rng)
    matrix = (random + random.T + sp.diags(rng.standard_normal(80))).tocsr()
    exact = np.linalg.eigvalsh(matrix.toarray())
    rhs = rng.standard_normal(80)
    counted = direct.factorize(matrix, "real_symmetric", backend="scipy")
    assert direct.negative_eigenvalues(counted) is None
    assert np.linalg.norm(matrix @ counted.solve(rhs) - rhs) < 1e-10 * np.linalg.norm(rhs)
    if not pardiso.mkl_available():
        pytest.skip("MKL PARDISO is not installed here")
    counted = direct.factorize(matrix, "real_symmetric", backend="mkl")
    assert counted.info["matrix_type"] == -2 and counted.info["solve_residual"] < 1e-10
    assert direct.negative_eigenvalues(counted) == int((exact < 0).sum())
    assert counted.info["positive_eigenvalues"] == int((exact > 0).sum())
    solution = counted.solve(rhs)
    assert not np.iscomplexobj(solution) and np.linalg.norm(matrix @ solution - rhs) < 1e-10 * np.linalg.norm(rhs)
    for complex_rhs in (rhs + 0.5j * rhs[::-1], np.column_stack([rhs + 1j, 1j * rhs, rhs - 2j])):
        solution = counted.solve(complex_rhs)
        assert solution.shape == complex_rhs.shape
        assert np.linalg.norm(matrix @ solution - complex_rhs) < 1e-10 * np.linalg.norm(complex_rhs)
    counted.close()
    assert direct.negative_eigenvalues(direct.factorize(matrix.astype(complex), "complex_symmetric")) is None
    with pytest.raises(ValueError, match="imaginary part"):
        direct.factorize(matrix + 1j * sp.identity(80), "real_symmetric", backend="mkl")


def test_a_real_matrix_stored_in_complex_numbers_is_solved_in_real_arithmetic():
    """A static problem without losses, assembled on a complex space: `real_symmetry` finds it real, also when it
    is declared Hermitian (a Bloch condition at Γ), and linear.solve then gives a real solution with any backend
    (PARDISO in real arithmetic, type -2). A matrix or a right-hand side with an imaginary part is solved in complex
    numbers as before, and a real general matrix stays general (it need not be symmetric)."""
    from phofo_sim.linalg import linear

    rng = np.random.default_rng(7)
    random = sp.random(80, 80, density=0.05, random_state=rng)
    matrix = (random + random.T + 4 * sp.identity(80)).tocsr().astype(complex)
    assert direct.real_symmetry(matrix) == "real_symmetric"
    assert direct.real_symmetry(matrix + 1e-3j * sp.identity(80)) == "complex_symmetric"
    assert direct.real_symmetry(matrix, "hermitian") == "real_symmetric"
    antisymmetric = sp.triu(random, 1) - sp.triu(random, 1).T
    assert direct.real_symmetry(matrix + 1j * antisymmetric, "hermitian") == "hermitian"
    assert direct.real_symmetry(matrix, "general") == "general"
    expected = rng.standard_normal(80)
    shifted = expected + 0.5j
    for backend in ("auto", "scipy"):
        solution, info = linear.solve(matrix, (matrix @ expected).astype(complex), "real_symmetric", backend=backend)
        assert not np.iscomplexobj(solution) and solution == pytest.approx(expected, rel=1e-10), backend
        assert info["residual"] < 1e-12
        if backend == "auto" and pardiso.mkl_available():
            assert info["matrix_type"] == -2
        solution, info = linear.solve(matrix, matrix @ shifted, "real_symmetric", backend=backend)
        assert solution == pytest.approx(shifted, rel=1e-10) and info["residual"] < 1e-12


@needs_mkl
def test_pardiso_factorizes_another_matrix_of_the_same_pattern_with_the_first_ordering():
    """`refactorize` runs the numeric factorization alone: right for A - λM at another λ. A matrix of another
    pattern is refused and leaves the first factorization standing; a general matrix is always factorized anew."""
    part, mass = random_sparse(200, seed=1), random_sparse(200, seed=2)
    a, m = sp.csr_matrix(part + part.T), sp.csr_matrix(mass + mass.T + 3 * sp.identity(200))
    rhs = np.random.default_rng(0).standard_normal(200) + 0j
    lu = pardiso.MklPardiso(sp.csr_matrix(a - 0.3 * m), "complex_symmetric")
    first = lu.solve(rhs)
    for count, shift in enumerate((0.7 + 0.2j, -1.5), start=1):
        shifted = sp.csr_matrix(a - shift * m)
        lu.refactorize(shifted)
        assert lu.info["refactorizations"] == count
        assert np.linalg.norm(shifted @ lu.solve(rhs) - rhs) < 1e-10 * np.linalg.norm(rhs)
        fresh = pardiso.MklPardiso(shifted, "complex_symmetric")
        assert lu.solve(rhs) == pytest.approx(fresh.solve(rhs), rel=1e-10)
        fresh.close()
    lu.refactorize(sp.csr_matrix(a - 0.3 * m))
    with pytest.raises(ValueError, match="another sparsity pattern"):
        lu.refactorize(m)  # M alone: without the entries that only A has
    with pytest.raises(ValueError, match="another sparsity pattern"):
        lu.refactorize_values(np.ones(5))
    assert lu.solve(rhs) == pytest.approx(first, rel=1e-10)  # the factorization before the refused ones
    lu.close()
    unsymmetric = pardiso.MklPardiso(general(), "general")
    with pytest.raises(ValueError, match="factorize it anew"):
        unsymmetric.refactorize(general())
    unsymmetric.close()


@needs_mkl
def test_a_positive_definite_sweep_is_factorized_by_cholesky_and_falls_back_where_it_is_not():
    """K + C/γh of a heat step with a mass diagonal over eight decades (order-4 elements): Cholesky (type 2)
    perturbs no pivot at any step; a shift that makes the matrix indefinite falls back to a solve of its own, with a
    warning that names Cholesky; with the backend asked for by name ("mkl") it raises PARDISO's error instead."""
    from phofo_sim.linalg import linear

    n = 300
    k = sp.diags([-np.ones(n - 1), 2 * np.ones(n), -np.ones(n - 1)], [-1, 0, 1], format="csr")
    c = sp.diags(np.geomspace(1e-8, 1.0, n), format="csr") + 1e-9 * k
    rhs = np.random.default_rng(0).standard_normal(n)
    with pytest.raises(ValueError, match="real_symmetric"):
        linear.ShiftedSolver(k, c, "complex_symmetric", positive_definite=True)
    solver = linear.ShiftedSolver(k, c, "real_symmetric", positive_definite=True)
    for gh in (1e-9, 1e-5, 1e-1, 1e3):
        x, info = solver.solve(-1 / gh, rhs)
        assert info["matrix_type"] == 2 and info["perturbed_pivots"] == 0
        assert np.linalg.norm((k + c / gh) @ x - rhs) < 1e-12 * np.linalg.norm(rhs)
    with pytest.warns(SimulationWarning, match="Cholesky factorization .* failed .* could not be kept"):
        x, _ = solver.solve(10.0, rhs)  # K - 10 C: indefinite
    assert not solver.reuses
    assert np.linalg.norm((k - 10 * c) @ x - rhs) < 1e-8 * np.linalg.norm(rhs)
    solver.close()
    by_name = linear.ShiftedSolver(k, c, "real_symmetric", backend="mkl", positive_definite=True)
    x, _ = by_name.solve(-1.0, rhs)
    assert np.linalg.norm((k + c) @ x - rhs) < 1e-12 * np.linalg.norm(rhs)
    with pytest.raises(RuntimeError, match="PARDISO"):
        by_name.solve(10.0, rhs)  # no fallback from a backend asked for by name
    by_name.close()


def test_a_sweep_of_shifts_gives_the_solutions_of_separate_solves():
    """ShiftedSolver solves (A - λM) x = b as linear.solve does for each λ, also when A and M do not have the same
    sparsity pattern; with MKL PARDISO the ordering of the first λ serves all, with another backend nothing is
    kept."""
    from phofo_sim.linalg import linear

    part, mass = random_sparse(200, seed=1), random_sparse(200, seed=2)
    a, m = sp.csr_matrix(part + part.T), sp.csr_matrix(mass + mass.T + 3 * sp.identity(200))
    rhs = np.random.default_rng(0).standard_normal(200) + 0j
    for backend in ("auto", "scipy"):
        solver = linear.ShiftedSolver(a, m, "complex_symmetric", backend=backend)
        assert solver.reuses == (backend == "auto" and pardiso.mkl_available())
        for count, shift in enumerate((-0.3, 0.7 + 0.2j, 2.5)):
            solution, info = solver.solve(shift, rhs)
            expected, _ = linear.solve(sp.csr_matrix(a - shift * m), rhs, "complex_symmetric", backend=backend)
            assert solution == pytest.approx(expected, rel=1e-10), backend
            assert info["residual"] < 1e-12
            if solver.reuses:
                assert info["refactorizations"] == count and info["matrix_type"] == 6
                assert info["symmetry_error"] < 1e-12
        solver.close()
    pattern, (a_values, m_values) = linear._on_one_pattern(
        [pardiso.stored_form(a, "complex_symmetric"), pardiso.stored_form(m, "complex_symmetric")]
    )
    rebuilt = sp.csr_matrix((a_values - 2.5 * m_values, pattern.indices, pattern.indptr), shape=pattern.shape)
    assert abs(rebuilt - sp.triu(a - 2.5 * m)).max() < 1e-14
    assert len(a_values) == len(m_values) > max(sp.triu(a).nnz, sp.triu(m).nnz)  # the union of two patterns


@needs_mkl
def test_a_sweep_and_the_eigensolver_check_the_memory_limit_before_they_factorize(monkeypatch):
    """A sweep checks before its first factorization. ARPACK's vectors are allocated after the factorization and
    held with it: a factorization that fits on its own is refused when they do not fit beside it."""
    from phofo_sim import MemoryLimitExceeded, environment, limit_memory
    from phofo_sim.linalg import linear

    monkeypatch.setattr(environment, "_memory_limit_gb", environment.memory_limit_gb())  # restored afterwards
    part = random_sparse(200, seed=1)
    solver = linear.ShiftedSolver(
        sp.csr_matrix(part + part.T), sp.identity(200, format="csr") + 0j, "complex_symmetric"
    )
    limit_memory(1e-6)
    with pytest.raises(MemoryLimitExceeded, match=r"200 unknowns needs .* GB .* ps\.limit_memory"):
        solver.solve(0.5, np.ones(200))
    limit_memory(float("inf"))
    _, info = solver.solve(0.5, np.ones(200))
    assert info["residual"] < 1e-12 and info["refactorizations"] == 0
    solver.close()

    monkeypatch.setattr(pardiso, "process_memory_gb", lambda: 60.0)
    a, m = diagonal_problem(np.arange(1, 101) + 0.01j)
    limit_memory(100)
    assert eigen.solve(a, m, shift=50.2, n_modes=4).eigenvalues.real == pytest.approx([50, 51, 49, 52])
    monkeypatch.setattr(eigen, "krylov_gb", lambda n_modes, size: 50.0)
    with pytest.raises(MemoryLimitExceeded, match=r"and the eigensolver's vectors 50\.0 GB on top of the 60\.0 GB"):
        eigen.solve(a, m, shift=50.2, n_modes=4)


@needs_mkl
def test_the_memory_limit_stops_a_factorization_before_it_starts(monkeypatch):
    """Above ps.limit_memory PARDISO's prediction stops it, with no fallback to a backend that needs more; the
    backends that predict nothing say once that the limit is not checked. The limit is for the whole process: a
    factorization that fits on its own stops when the matrices already held take the rest (on a workstation, 195 GB
    predicted on top of about 58 GB held passed a 205 GB limit)."""
    from phofo_sim import MemoryLimitExceeded, environment, limit_memory

    monkeypatch.setattr(environment, "_memory_limit_gb", environment.memory_limit_gb())  # restored afterwards
    monkeypatch.setattr(direct, "_memory_unchecked_warned", False)
    total = environment.total_memory_gb()
    assert total > 1 and limit_memory() == pytest.approx(total / 2)  # the default: half the physical memory
    limit_memory(1e-6)
    with pytest.raises(MemoryLimitExceeded, match=r"60 unknowns needs .* GB .* ps\.limit_memory"):
        direct.factorize(general(), "general")  # backend="auto": no fallback either
    with pytest.warns(SimulationWarning, match="scipy solver does not predict its memory"):
        direct.factorize(general(), "general", backend="scipy")
    assert limit_memory(float("inf")) is None
    lu = direct.factorize(general(), "general", backend="mkl")
    assert 0 < lu.info["predicted_gb"] and lu.info["solve_residual"] < 1e-12
    assert 0.01 < lu.info["held_gb"] < total  # this process: Python, NGSolve and the test matrices
    lu.close()

    limit_memory(100)
    monkeypatch.setattr(pardiso, "process_memory_gb", lambda: 99.9999)  # PARDISO predicts 0.4 MB on one thread
    with pytest.raises(MemoryLimitExceeded, match=r"on top of the 100.0 GB this process already holds"):
        direct.factorize(general(), "general")


@needs_mkl
def test_a_matrix_made_for_the_factorization_is_dropped_before_pardiso_factorizes(monkeypatch):
    """A matrix given as a function is not held while PARDISO factorizes (its memory peaks then): PARDISO has its
    own copy, and the checks take their products from `matvec`. Another backend gets the matrix made again."""
    import gc
    import weakref

    symmetric = sp.csr_matrix(general() + general().T)
    made, held = [], []

    def make():
        matrix = symmetric.copy()
        made.append(weakref.ref(matrix))
        return matrix

    numeric = pardiso.MklPardiso._factorize

    def factorize_and_look(self):
        gc.collect()
        held.append([reference() is not None for reference in made])
        numeric(self)

    monkeypatch.setattr(pardiso.MklPardiso, "_factorize", factorize_and_look)
    rhs = np.random.default_rng(0).standard_normal(60) + 0j
    lu = direct.factorize(make, "complex_symmetric", matvec=lambda x: symmetric @ x)
    assert held == [[False]] and lu.info["backend"] == "mkl" and lu.info["solve_residual"] < 1e-12
    assert symmetric @ lu.solve(rhs) == pytest.approx(rhs, abs=1e-12)
    lu.close()
    with pytest.raises(ValueError, match="needs matvec"):
        direct.factorize(make, "complex_symmetric")

    def no_pardiso(*args, **kwargs):
        raise RuntimeError("PARDISO error -4: zero pivot")

    made.clear()
    monkeypatch.setattr(direct, "MklPardiso", no_pardiso)
    monkeypatch.setattr(direct, "auto_backends", lambda: ("mkl", "scipy"))
    with pytest.warns(SimulationWarning, match="fast solver path was not available"):
        lu = direct.factorize(make, "complex_symmetric", matvec=lambda x: symmetric @ x)
    assert len(made) == 2 and lu.info["backend"] == "scipy"  # made again: the first was dropped for PARDISO
    assert symmetric @ lu.solve(rhs) == pytest.approx(rhs, abs=1e-12)


def test_pardiso_running_out_of_memory_does_not_fall_back(monkeypatch):
    """PARDISO error -2 while factorizing raises PardisoMemoryError with the prediction, and no other backend is
    tried: on the 9.3M-unknown Chen 2026 cavity NGSolve's PARDISO then ran 4 more minutes and failed too."""

    class OutOfMemoryAtFactorization:  # stands in for mkl_rt: the analysis works, the factorization reports -2
        def MKL_Set_Num_Threads(self, threads):
            pass

        def pardiso_64(self, *args):
            phase, error = args[4]._obj.value, args[-1]._obj
            error.value = -2 if phase == 22 else 0

    monkeypatch.setattr(pardiso, "load_mkl", OutOfMemoryAtFactorization)
    monkeypatch.setattr(direct, "auto_backends", lambda: direct.BACKENDS)  # as where MKL exists: it comes first
    with pytest.raises(pardiso.PardisoMemoryError, match=r"error -2: not enough memory.*No other solver is tried"):
        direct.factorize(general(), "general")


# ------------------------------------------------------------------------------------------------- shifted matrix


def small_forms():
    """Assembled A and M of a tiny H1 problem with complex coefficients, on the same space."""
    from netgen.occ import Box, OCCGeometry, Pnt
    from ngsolve import H1, BilinearForm, Mesh, dx, grad

    mesh = Mesh(OCCGeometry(Box(Pnt(0, 0, 0), Pnt(1, 1, 1))).GenerateMesh(maxh=0.4))
    space = H1(mesh, order=2, complex=True, dirichlet=".*")
    u, v = space.TnT()
    a = BilinearForm(space)
    a += (1 + 0.1j) * grad(u) * grad(v) * dx
    m = BilinearForm(space)
    m += (2 - 0.3j) * u * v * dx
    a.Assemble()
    m.Assemble()
    return space, a, m


def hermitian_form(space):
    """An assembled Hermitian, not symmetric, matrix: a real Laplacian plus i times a real antisymmetric part.
    (Not ∂x u ∂y v - ∂y u ∂x v for that part: its integral is a boundary term, zero on this space.)"""
    from ngsolve import BilinearForm, dx, grad

    u, v = space.TnT()
    form = BilinearForm(space)
    form += grad(u) * grad(v) * dx + 1j * (grad(u)[0] * v - u * grad(v)[0]) * dx
    form.Assemble()
    return form


def shifted_inside_the_spectrum():
    """A - σM of small_forms with σ above the lowest eigenvalues: complex symmetric and indefinite, like the
    matrix of every shift-invert solve."""
    space, a, m = small_forms()
    return space, operators.shifted_matrix(a.mat, m.mat, 40.0), operators.free_dof_indices(space)


def test_the_shifted_matrix_and_sparse_cholesky_on_it(monkeypatch):
    """One way to form A - σM, and it is exactly A - σM; a numpy shift used to crash NGSolve; σ = 0 also works.
    NGSolve's sparse Cholesky solves it indefinite (σ inside the spectrum, as in every shift-invert solve), and is
    never used for a Hermitian matrix: it factorizes LDLᵀ without conjugation, which solved one with residual 0.25,
    silently. Without pivoting it can be inaccurate: backend="auto" then takes the next backend (forced here by a
    tolerance of 0, on a machine as without MKL)."""
    space, a, m = small_forms()
    free = operators.free_dof_indices(space)
    for shift in (3.0, np.float64(3.0), 2.5 + 0.5j, np.complex128(1 - 1j), 0.0):
        shifted = operators.to_scipy(operators.shifted_matrix(a.mat, m.mat, shift), free)
        expected = operators.to_scipy(a.mat, free) - complex(shift) * operators.to_scipy(m.mat, free)
        assert abs(shifted - expected).max() < 1e-13 * abs(expected).max(), f"shift {shift!r} ({type(shift).__name__})"

    matrix = operators.shifted_matrix(a.mat, m.mat, 40.0)
    lu = direct.factorize(matrix, "complex_symmetric", free_dofs=free, backend="sparsecholesky")
    assert lu.info["backend"] == "sparsecholesky" and lu.info["solve_residual"] < 1e-10
    lu.close()
    with pytest.raises(RuntimeError, match="only for complex symmetric"):
        direct.factorize(hermitian_form(space).mat, "hermitian", free_dofs=free, backend="sparsecholesky")
    monkeypatch.setattr(direct, "BACKENDS", ("sparsecholesky", "umfpack", "scipy"))
    monkeypatch.setattr(direct.checks, "SOLVE_RESIDUAL_TOLERANCE", 0.0)
    with pytest.warns(SimulationWarning, match="sparsecholesky: inaccurate without pivoting"):
        lu = direct.factorize(matrix, "complex_symmetric", free_dofs=free)
    assert lu.info["backend"] == "umfpack"
    lu.close()


# ------------------------------------------------------------------------------------------------- Accelerate


@needs_accelerate
def test_accelerate_solves_strongly_indefinite_matrices():
    """As for PARDISO above: a zero diagonal and eigenvalues of both signs for the two symmetric kinds, of which
    half the matrix is stored. Several right-hand sides solve in one call; on one thread as on every core."""
    import os

    part = random_sparse(400, seed=3)
    rhs = np.random.default_rng(0).standard_normal(400) + 0j
    for kind, factorization, matrix in (
        ("complex_symmetric", "LDLᵀ", part + part.T),
        ("hermitian", "LDLᴴ", part + part.conj().T),
        ("general", "LU", general(400, 3)),
    ):
        lu = direct.factorize(sp.csr_matrix(matrix), kind, backend="accelerate")
        assert lu.info["backend"] == "accelerate" and lu.info["factorization"] == factorization, kind
        assert lu.info["solve_residual"] < 1e-10 and 0 < lu.info["predicted_gb"] == lu.info["factor_gb"]
        assert np.allclose(lu.solve(np.column_stack([rhs, 2j * rhs]))[:, 1], 2j * lu.solve(rhs))
        lu.close()
        with pytest.raises(RuntimeError, match="was closed"):
            lu.solve(rhs)

    matrix = general(400, 3)
    one = direct.factorize(matrix, "general", backend="accelerate", threads=1)
    every = direct.factorize(matrix, "general", backend="accelerate", threads=os.cpu_count())
    assert one.info["threads"] == 1 and every.info["threads"] == os.cpu_count()
    assert one.info["solve_residual"] < 1e-12 and np.allclose(one.solve(rhs), every.solve(rhs))
    assert np.allclose(one.solve(np.column_stack([rhs, 2 * rhs]))[:, 1], 2 * every.solve(rhs))  # nested solve
    one.close(), every.close()


@needs_accelerate
def test_accelerate_keeps_the_memory_checks_of_pardiso_and_is_the_automatic_choice_on_apple_silicon(
    monkeypatch, recwarn
):
    """Above ps.limit_memory its prediction stops it before the numerical factorization, and failing to allocate
    memory raises AccelerateMemoryError: neither falls back to a backend that needs more. Where MKL cannot exist,
    backend="auto" takes Accelerate without reporting a fallback, also for a Hermitian matrix (sparsecholesky refuses
    those, so UMFPACK factorized them: 10x the time and 3.7x the memory). A wrong declaration takes LU, as with
    PARDISO."""
    from phofo_sim import MemoryLimitExceeded, environment, limit_memory

    monkeypatch.setattr(direct, "auto_backends", lambda: ("accelerate", "scipy"))
    monkeypatch.setattr(environment, "_memory_limit_gb", environment.memory_limit_gb())  # restored afterwards
    limit_memory(1e-6)
    with pytest.raises(MemoryLimitExceeded, match=r"60 unknowns needs .* GB .* ps\.limit_memory"):
        direct.factorize(general(), "general")
    limit_memory(float("inf"))

    class CannotAllocate:  # stands in for the shim: the symbolic factorization works, the numerical one reports -3
        def __init__(self, shim):
            self._shim = shim

        def __getattr__(self, name):
            return getattr(self._shim, name)

        def phofo_accelerate_numeric(self, handle, values, nesting):
            return -3

    stand_in = CannotAllocate(accelerate.load_accelerate())
    monkeypatch.setattr(accelerate, "load_accelerate", lambda: stand_in)
    with pytest.raises(accelerate.AccelerateMemoryError, match=r"status -3.*No other solver is tried"):
        direct.factorize(general(), "general")

    import platform

    if platform.machine() != "arm64":
        pytest.skip("on an Intel Mac MKL comes first")
    monkeypatch.undo()  # the backends and the shim as they are
    recwarn.clear()
    space, _, free = shifted_inside_the_spectrum()
    matrix = hermitian_form(space).mat
    lu = direct.factorize(matrix, "hermitian", free_dofs=free)
    assert lu.info["backend"] == "accelerate" and lu.info["factorization"] == "LDLᴴ"
    assert lu.info["solve_residual"] < 1e-12 and "fallback_reason" not in lu.info and not recwarn.list
    lu.close()
    with pytest.warns(SimulationWarning, match="declared complex_symmetric but is not"):
        lu = direct.factorize(matrix, "complex_symmetric", free_dofs=free)
    assert lu.info["backend"] == "accelerate" and lu.info["factorization"] == "LU"
    assert lu.info["solve_residual"] < 1e-12
    lu.close()


def test_auto_leaves_out_the_backends_that_cannot_exist_here_and_accelerate_follows_the_thread_limit(monkeypatch):
    """Accelerate exists only on macOS and MKL not on Apple Silicon: their absence there is no fallback.
    ps.limit_threads reaches Accelerate through `nesting`: the work runs as the first of ceil(cores / threads)
    iterations of a dispatch_apply, which leaves it the cores divided by that number."""
    monkeypatch.setattr(direct.sys, "platform", "win32")
    assert direct.auto_backends() == ("mkl", "sparsecholesky", "umfpack", "scipy")
    monkeypatch.setattr(direct.sys, "platform", "darwin")
    monkeypatch.setattr(direct.platform, "machine", lambda: "arm64")
    assert direct.auto_backends() == ("accelerate", "sparsecholesky", "umfpack", "scipy")
    monkeypatch.setattr(direct.platform, "machine", lambda: "x86_64")
    assert direct.auto_backends() == ("mkl", "accelerate", "sparsecholesky", "umfpack", "scipy")  # never cudss

    from phofo_sim import environment

    monkeypatch.setattr(accelerate.os, "cpu_count", lambda: 12)
    monkeypatch.setattr(environment, "_thread_limit", None)
    assert accelerate.nesting() == 1  # no limit: every core
    assert [accelerate.nesting(threads) for threads in (1, 2, 3, 4, 5, 6, 8, 11, 12, 16)] == [
        12,
        6,
        4,
        3,
        3,
        2,
        2,
        2,
        1,
        1,
    ]
    monkeypatch.setattr(environment, "_thread_limit", 4)
    assert accelerate.nesting() == 3 and accelerate.nesting(1) == 12  # the limit, unless threads are given


def test_the_memory_held_is_what_the_process_holds_now():
    """Not its peak (which macOS's getrusage gives): the freed factor of the last matrix would count against
    every later factorization of a band structure. The memory is mapped, not from malloc: recent macOS returns what
    malloc frees only later."""
    import mmap
    import sys

    from phofo_sim import environment

    private = {} if sys.platform == "win32" else {"flags": mmap.MAP_PRIVATE | mmap.MAP_ANONYMOUS}
    before = environment.process_memory_gb()
    block = mmap.mmap(-1, 400_000_000, **private)  # 0.4 GB
    np.frombuffer(block, np.uint8)[:] = 1  # held only once it is written
    during = environment.process_memory_gb()
    block.close()
    assert during > before + 0.3 and environment.process_memory_gb() < during - 0.3


def test_only_an_error_beyond_rounding_is_reported_as_an_inaccurate_factorization(recwarn):
    """A soft beam (the fourth difference: |A| |x| is far above |b|) leaves |A x - b| / |b| above the tolerance by
    rounding alone: no warning. The factor of a matrix off by 1e-10 in each entry does warn, with the same tolerance."""
    second = sp.diags([1.0, -2.0, 1.0], [-1, 0, 1], shape=(3000, 3000), format="csr")
    beam = sp.csr_matrix(second @ second).astype(complex)
    free = np.arange(3000)
    lu = direct.factorize(beam, "complex_symmetric", backend="scipy")
    assert lu.info["solve_residual"] > direct.checks.SOLVE_RESIDUAL_TOLERANCE
    assert lu.info["backward_error"] < direct.checks.BACKWARD_ERROR_TOLERANCE and not recwarn.list

    noise = np.random.default_rng(0).standard_normal(beam.nnz)
    other = sp.csr_matrix((beam.data * (1 + 1e-10 * noise), beam.indices, beam.indptr), beam.shape)
    with pytest.warns(InaccurateFactorizationWarning, match="more than rounding"):
        direct.factorize(other, "general", free, backend="scipy", matvec=lambda x: beam @ x)


# ------------------------------------------------------------------------------------------------- eigensolver


def diagonal_problem(eigenvalues):
    """A = diag(λ), M = I: the eigenvalues are known exactly."""
    return sp.diags(np.asarray(eigenvalues, complex), format="csr"), sp.identity(len(eigenvalues), complex, "csr")


def test_eigensolver_finds_the_modes_closest_to_the_shift_with_its_krylov_space():
    """ARPACK's vectors: twice the modes plus 20, at least 40, below the size; with 4 work vectors, complex."""
    a, m = diagonal_problem(np.arange(1, 101) + 0.01j)
    result = eigen.solve(a, m, shift=50.2, n_modes=4)
    assert result.eigenvalues.real == pytest.approx([50, 51, 49, 52])
    assert (result.residuals < 1e-12).all() and result.converged.all()

    assert [eigen.krylov_vectors(n, 1000) for n in (1, 6, 10, 11, 30)] == [40, 40, 40, 42, 80]
    assert eigen.krylov_vectors(6, 30) == 29
    assert eigen.krylov_gb(6, 9_300_000) == pytest.approx(6.55, abs=0.01)  # the Chen 2026 cavity
    info = eigen.solve(a, m, shift=50.2, n_modes=11).info
    assert info["krylov_vectors"] == 42 and info["krylov_gb"] == 46 * 100 * 16e-9


def test_a_mode_above_the_residual_limit_gets_one_more_solve_and_a_wrong_one_stays_flagged():
    """1e-9 of a shape 1e9 times stiffer lifts the residual of a good mode above the limit: one product with T
    removes it. The mode below the limit is not touched, and a vector that is no mode stays above it."""
    eigenvalues = np.array([1.0, 3.0, 5.0, 7.0, 1e9])
    a, m = diagonal_problem(eigenvalues)
    vectors = np.eye(5, 3, dtype=complex)
    vectors[4, 1] = 1e-9  # a good mode, λ = 3
    vectors[3, 2] = 1.0  # no mode: λ = 5 and 7 mixed
    before = vectors.copy()
    found, free = eigenvalues[:3], np.arange(5)
    residuals = eigen.eigen_residuals(a, m, free, vectors, found)
    assert (residuals > eigen.RESIDUAL_LIMIT).tolist() == [False, True, True]
    shifted = eigenvalues - 1.1
    changed = eigen._refine(a, m, free, vectors, found, residuals, 0.0, lambda x: m @ x, lambda b: b / shifted)
    assert changed == 2 and residuals[1] < 1e-8 and residuals[2] > eigen.RESIDUAL_LIMIT
    assert np.array_equal(vectors[:, 0], before[:, 0])


def test_search_radius_finds_every_mode_inside_it():
    a, m = diagonal_problem(np.arange(1, 301, dtype=float))
    result = eigen.solve(a, m, shift=150.3, n_modes=3, search_radius=20.5)
    found = np.sort(result.eigenvalues.real)
    assert set(range(131, 171)) <= set(np.round(found).astype(int))
    assert result.info["modes_in_radius"] == 41 and result.info["modes_asked"] > 41  # 130 to 170


def test_an_inaccurate_solve_warns_with_its_residual():
    """A singular matrix with a load outside its range: the warning is an InaccurateSolveWarning that carries
    |A x - b| / |b|, so that code which expects it reads the number, not the words of the message."""
    from phofo_sim.linalg import linear
    from phofo_sim.messages import InaccurateSolveWarning

    matrix = sp.csr_matrix(np.array([[1.0, -1.0], [-1.0, 1.0]]))
    with pytest.warns(InaccurateSolveWarning, match="The linear solve is inaccurate") as caught:
        _, info = linear.solve(matrix, np.array([1.0, 1.0]), "real_symmetric")
    assert caught[0].message.residual == info["residual"]
    assert info["residual"] > 0.1
    assert issubclass(InaccurateSolveWarning, SimulationWarning)


def test_a_factorization_that_returns_nan_is_not_used(monkeypatch):
    """A solver that breaks down without saying so returns NaN, and NaN is not above any tolerance: the test solve
    of `factorize` has to look for it. With backend="auto" the next backend is taken and the warning names the
    one that failed; a backend asked for by name raises. `linear.solve` raises too, if the NaN only comes later."""
    from phofo_sim.linalg import linear

    matrix = general()
    genuine = direct._factorize_with

    def breaks_down(name, *args, **kwargs):
        if name != "umfpack":
            return genuine(name, *args, **kwargs)
        return direct.Factorization(lambda rhs: np.full(np.shape(rhs), np.nan, dtype=complex), dict(backend=name))

    monkeypatch.setattr(direct, "_factorize_with", breaks_down)
    monkeypatch.setattr(direct, "NGSOLVE_BACKENDS", ("sparsecholesky",))  # the stand-in takes the scipy matrix
    monkeypatch.setattr(direct, "auto_backends", lambda: ("umfpack", "scipy"))
    with pytest.warns(SimulationWarning, match="umfpack: its test solve is not finite"):
        lu = direct.factorize(matrix, "general")
    assert lu.info["backend"] == "scipy" and lu.info["solve_residual"] < 1e-12
    with pytest.raises(RuntimeError, match="umfpack: its test solve is not finite"):
        direct.factorize(matrix, "general", backend="umfpack")

    with pytest.raises(FloatingPointError, match="not finite"):
        linear._refined(lambda x: matrix @ x, lambda b: np.full(len(b), np.nan), np.ones(60, dtype=complex))


def test_scipy_solves_a_complex_right_hand_side_on_a_real_matrix():
    """The Newton matrices of thermal.transient are real and declared general. SuperLU refuses a complex b on a real
    factor, and the test solve of `factorize` is complex: the scipy backend, the last one of a computer without MKL
    or Accelerate, solves the two parts."""
    rng = np.random.default_rng(3)
    matrix = sp.csr_matrix(sp.random(50, 50, density=0.1, random_state=rng) + 4 * sp.identity(50))
    assert not np.iscomplexobj(matrix.data)
    lu = direct.factorize(matrix, "general", backend="scipy")
    expected = rng.standard_normal(50) + 1j * rng.standard_normal(50)
    assert lu.solve(matrix @ expected) == pytest.approx(expected, rel=1e-10)
    assert lu.solve((matrix @ expected.real)) == pytest.approx(expected.real, rel=1e-10)
    assert lu.info["solve_residual"] < 1e-12


def test_accelerate_factorizes_a_matrix_in_small_units_with_its_largest_entry_at_one(monkeypatch):
    """Accelerate takes pivots below 2e-20 for zero, whatever the matrix's size: the heat capacity matrix of a 0.2 µm
    block in J/K is below that. The wrapper gives it A / max|A| and divides b by the same number. Checked with a
    stand-in for the shim that factorizes what it is given with scipy, so it runs on every computer."""
    import ctypes

    from scipy.sparse.linalg import splu

    class Shim:
        def phofo_accelerate_symbolic(self, size, starts, rows, kind, factorization, ordering, nesting, *out):
            self.size = size
            self.starts = np.array((ctypes.c_int64 * (size + 1)).from_address(starts))
            self.rows = np.array((ctypes.c_int32 * int(self.starts[-1])).from_address(rows))
            out[2]._obj.value = 0
            return 1

        def phofo_accelerate_numeric(self, handle, values, nesting):
            flat = np.array((ctypes.c_double * (2 * len(self.rows))).from_address(values))
            self.values = flat[0::2] + 1j * flat[1::2]
            self.lu = splu(sp.csc_matrix((self.values, self.rows, self.starts), shape=(self.size, self.size)))
            return 0

        def phofo_accelerate_solve(self, handle, solution, size, count, nested):
            block = (ctypes.c_double * (2 * size * count)).from_address(solution)
            flat = np.frombuffer(block, dtype=np.complex128)
            flat[:] = self.lu.solve(flat.reshape((size, count), order="F")).ravel(order="F")

        def phofo_accelerate_free(self, handle):
            pass

    shim = Shim()
    monkeypatch.setattr(accelerate, "load_accelerate", lambda: shim)
    matrix = 1e-19 * general()
    lu = accelerate.AppleAccelerate(matrix, "general")
    assert np.abs(shim.values).max() == pytest.approx(1.0, rel=1e-14)
    expected = np.random.default_rng(5).standard_normal(60) + 0.5j
    assert lu.solve(matrix @ expected) == pytest.approx(expected, rel=1e-10)
    both = np.column_stack([matrix @ expected, 2 * (matrix @ expected)])
    assert lu.solve(both)[:, 1] == pytest.approx(2 * expected, rel=1e-10)
    lu.close()
