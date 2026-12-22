"""Is a GPU direct solver (NVIDIA cuDSS) faster than MKL PARDISO on the matrices phofo_sim factorizes?

The eigensolver factorizes A - σM once and solves with it at every ARPACK step (linalg/eigen.py). This script
factorizes the same A - σM three ways and compares them:

  pardiso   MKL PARDISO through ``linalg.direct.factorize``, as phofo_sim does now.
  cuda64    cuDSS on the GPU in double precision, through ``linalg.direct.factorize(..., backend="cudss")``: the
            path phofo_sim takes (its times include the symmetry test and the solve residual of ``factorize``).
  cuda32    cuDSS in single precision (this script's own wrapper, `Cudss`), each solve refined in double
            precision (x += A⁻¹ r with r = b - A x in double) until |b - A x| / |b| < --refine-to. Consumer GPUs
            (GeForce, RTX A-series) compute in double at 1/64 of their single-precision speed: this is the variant
            that can win on them.

For each: the time of the analysis and the factorization, the GPU memory held after it, the time of a solve and
its residual; then, with --modes, phofo_sim's shift-invert ARPACK (linalg/eigen.py) with that solver: its time,
its number of solves, and each mode's frequency, Q, residual and distance from the nearest mode with PARDISO. The
variants run one after the other, each freed before the next, so that one GPU's memory holds only one
factorization.

The parts::

  smoke      a 50 x 50 complex-symmetric and a real symmetric indefinite matrix: does cuDSS run here at all.
  optics     A - σM of the optical problem near 194 THz, class x pec, y pec, z pmc: complex symmetric (the PML).
  mechanics  K - σM of the mechanical problem near 5.1 GHz, symmetric about all three planes: indefinite; complex
             symmetric where the mechanics has an absorbing layer (the nanobeams do), else real.

The device is run_perf_check.py's: --design three_holes, chan2012 or chen2026, meshed at --preset.

Setup, once, on the computer with the GPU, in the phofo_sim environment::

    pip install "nvmath-python[cu13]"        # NVIDIA driver 580 or newer (nvidia-smi); else nvmath-python[cu12]

Run from the repository root, in that environment::

    python validation/speed_check/run_gpu_check.py --test --threads 4                  # a test of this script
    python validation/speed_check/run_gpu_check.py --only smoke                        # does cuDSS run on this GPU
    python validation/speed_check/run_gpu_check.py --design chan2012 --preset smoke --threads 16 --modes 6
    python validation/speed_check/run_gpu_check.py --design chan2012 --preset medium --threads 16 --modes 6

Without nvmath-python the cuDSS variants are reported as missing and PARDISO still runs. A variant that fails (out
of GPU memory, say) is reported, and the next runs. Writes what it prints to
validation/speed_check/results/gpu_check_<arguments>_<computer>_<date>.txt (run_output.py). The numbers belong to
VALIDATION.md, "cuDSS as the direct solver".
"""

import argparse
import gc
import subprocess
import sys
import time
import traceback
from pathlib import Path

import numpy as np
import scipy.sparse as sp

PARTS = ("smoke", "optics", "mechanics")
VARIANTS = ("pardiso", "cuda64", "cuda32")


def gpu_memory_used_gb():
    """The memory used and the total memory of GPU 0, from nvidia-smi (``linalg.cudss.gpu_memory_gb`` gives the free
    memory instead).

    Returns
    -------
    used, total : float or None
        In GB; None if nvidia-smi does not answer.
    """
    try:
        output = subprocess.run(
            ["nvidia-smi", "--query-gpu=memory.used,memory.total", "--format=csv,noheader,nounits"],
            capture_output=True,
            text=True,
            timeout=30,
        ).stdout
        used, total = (float(value) / 1024 for value in output.splitlines()[0].split(","))
        return used, total
    except (OSError, IndexError, ValueError, subprocess.SubprocessError):
        return None, None


def describe_gpu():
    """One line on the GPU, its driver and nvmath-python, or why there is none."""
    try:
        output = subprocess.run(
            ["nvidia-smi", "--query-gpu=name,driver_version,memory.total", "--format=csv,noheader"],
            capture_output=True,
            text=True,
            timeout=30,
        ).stdout.strip()
    except (OSError, subprocess.SubprocessError):
        output = "no nvidia-smi"
    try:
        import nvmath

        version = f"nvmath-python {nvmath.__version__}"
    except ImportError:
        version = "nvmath-python is not installed: the cuDSS variants are skipped"
    return f"GPU: {output or 'none found'}; {version}"


def timed(function):
    """Run a function without arguments and return what it returned and how long it took, in s."""
    gc.collect()
    started = time.perf_counter()
    result = function()
    return result, time.perf_counter() - started


def residual(matrix, x, b):
    """|b - A x| / |b|."""
    return float(np.linalg.norm(b - matrix @ x) / np.linalg.norm(b))


class Cudss:
    """A matrix factorized by cuDSS (nvmath-python's DirectSolver), solved one right-hand side at a time: for cuda32,
    in single precision with refinement, which phofo_sim's own backend (linalg/cudss.py) does not do.

    Parameters
    ----------
    matrix : scipy.sparse.csr_matrix
        The full matrix, real or complex, in double precision.
    symmetric : bool
        Declare it symmetric (complex symmetric, not Hermitian, for complex values): cuDSS gets its upper
        triangle. Otherwise general, the full matrix.
    single : bool
        Factorize in single precision; `solve` then refines in double (`refine_to`).
    refine_to : float
        With `single`: refine until |b - A x| / |b| is below this.
    """

    MAX_STEPS = 30

    def __init__(self, matrix, symmetric, single, refine_to):
        from nvmath.sparse import advanced

        self.matrix, self.single, self.refine_to = matrix, single, refine_to
        complex_valued = np.iscomplexobj(matrix.data)
        self.dtype = (np.complex64 if complex_valued else np.float32) if single else matrix.dtype
        stored = sp.triu(matrix, format="csr") if symmetric else matrix
        stored = sp.csr_matrix(
            (stored.data.astype(self.dtype), stored.indices.astype(np.int32), stored.indptr.astype(np.int32)),
            shape=stored.shape,
        )
        self.rhs = np.zeros((matrix.shape[0], 1), dtype=self.dtype, order="F")
        kind = advanced.DirectSolverMatrixType.SYMMETRIC if symmetric else advanced.DirectSolverMatrixType.GENERAL
        view = advanced.DirectSolverMatrixViewType.UPPER if symmetric else advanced.DirectSolverMatrixViewType.FULL
        options = advanced.DirectSolverOptions(sparse_system_type=kind, sparse_system_view=view)
        self.solver = advanced.DirectSolver(stored, self.rhs, options=options)
        self.plan_info, self.plan_seconds = timed(self.solver.plan)
        self.factor_info, self.factor_seconds = timed(self.solver.factorize)
        self.solves, self.steps = 0, 0

    def _solve_once(self, b):
        """A⁻¹ b with the factorization as it is, in its precision."""
        self.rhs[:, 0] = b
        self.solver.reset_operands(b=self.rhs)
        self.solves += 1
        return np.asarray(self.solver.solve())[:, 0]

    def solve(self, b):
        """A⁻¹ b of a vector b, refined in double precision if the factorization is single.

        Parameters
        ----------
        b : ndarray
            A vector of the matrix's size, in double precision.

        Returns
        -------
        ndarray
            x of A x = b, in double precision.
        """
        b = np.asarray(b).reshape(-1)
        if np.iscomplexobj(b) and not np.iscomplexobj(self.matrix.data):  # a real factorization: two real solves
            return self.solve(b.real) + 1j * self.solve(b.imag)
        dtype = np.result_type(b.dtype, self.matrix.dtype)
        x = self._solve_once(b).astype(dtype)
        if not self.single:
            return x
        norm_b = np.linalg.norm(b)
        for _ in range(self.MAX_STEPS):
            r = b - self.matrix @ x
            norm_r = np.linalg.norm(r)
            if norm_r <= self.refine_to * norm_b:
                break
            x += self._solve_once(r / norm_r).astype(dtype) * norm_r  # scaled: no underflow in single precision
            self.steps += 1
        return x

    def close(self):
        """Free the factorization on the GPU."""
        self.solver.free()


def describe_cudss(lu):
    """What cuDSS says about its factorization, in one line."""
    info = lu.factor_info
    parts = []
    for name in ("lu_nnz", "npivots", "inertia"):
        try:
            value = getattr(info, name)
        except Exception as error:  # an attribute that this version of nvmath-python does not have
            value = f"({type(error).__name__})"
        parts.append(f"{name} {value}")
    try:
        parts.append(f"memory estimates {np.asarray(lu.plan_info.memory_estimates).tolist()}")
    except Exception as error:
        parts.append(f"memory estimates ({type(error).__name__})")
    return ", ".join(parts)


def factorize(variant, matrix, symmetry, refine_to):
    """Factorize `matrix` with one variant.

    Parameters
    ----------
    variant : {"pardiso", "cuda64", "cuda32"}
        The solver.
    matrix : scipy.sparse.csr_matrix
        The full matrix on the free DOF.
    symmetry : {"complex_symmetric", "real_symmetric", "general"}
        What it is.
    refine_to : float
        cuda32's refinement target.

    Returns
    -------
    solve : callable
        solve(b) for a vector b.
    close : callable
        Frees the factorization.
    lines : list of str
        What to print about it.
    """
    from phofo_sim.linalg import direct

    used_before, total = gpu_memory_used_gb()
    if variant in ("pardiso", "cuda64"):
        backend = "mkl" if variant == "pardiso" else "cudss"
        lu, seconds = timed(lambda: direct.factorize(matrix, symmetry, backend=backend))
        info = lu.info
        if info["backend"] != backend:  # cudss falls back to the CPU solvers, with a warning
            lu.close()
            raise RuntimeError(f"{backend} was not used ({info.get('fallback_reason')})")
        lines = [
            f"factorized in {seconds:.2f} s, factor {info['factor_gb']:.2f} GB, perturbed pivots "
            f"{info['perturbed_pivots']}, negative eigenvalues {info.get('negative_eigenvalues')}"
        ]
        if variant == "cuda64":
            used_after, _ = gpu_memory_used_gb()
            lines.append(
                f"{info['factorization']}, factor nonzeros {info['factor_nonzeros']}, GPU memory predicted "
                f"{info['gpu_predicted_gb']:.2f} GB, {used_after} of {total} GB used ({used_before} before)"
            )
        return lu.solve, lu.close, lines
    lu = Cudss(matrix, symmetry != "general", single=True, refine_to=refine_to)
    used_after, _ = gpu_memory_used_gb()
    held = "" if used_after is None else f", GPU memory {used_after:.2f} of {total:.2f} GB ({used_before:.2f} before)"
    lines = [
        f"analysed in {lu.plan_seconds:.2f} s, factorized in {lu.factor_seconds:.2f} s "
        f"(together {lu.plan_seconds + lu.factor_seconds:.2f} s){held}",
        describe_cudss(lu),
    ]
    return lu.solve, lu.close, lines


def eigenvalues(matrix_a, matrix_m, shift, solve, n_modes, tolerance):
    """The n_modes eigenvalues of A x = λ M x nearest `shift`, by phofo_sim's shift-invert ARPACK with `solve`.

    That is ``linalg.eigen._arpack_shift_invert``, the eigensolver's own loop: the eigenvalues μ of
    T = (A - σM)⁻¹ M in the Euclidean inner product (with a PML M is complex symmetric, not Hermitian, so scipy's
    generalized mode, which takes M as an inner product, gives wrong pairs).

    Returns
    -------
    values : ndarray
        The eigenvalues, nearest the shift first.
    residuals : ndarray
        |A x - λ M x| / |A x| of each.
    """
    from phofo_sim.linalg.eigen import _arpack_shift_invert

    values, vectors, _ = _arpack_shift_invert(
        lambda x: matrix_m @ x, solve, matrix_a.shape[0], shift, n_modes, tolerance, progress=None
    )
    applied = matrix_a @ vectors
    residuals = np.linalg.norm(applied - (matrix_m @ vectors) * values, axis=0) / np.linalg.norm(applied, axis=0)
    return values, residuals


def mode_lines(values, residuals, reference, frequency_of):
    """One line for each eigenvalue: its frequency and Q, its residual, and how far it is from the reference's
    nearest eigenvalue (so that a mode that one ARPACK run found and the other did not shows as such)."""
    lines = []
    for value, mode_residual in zip(values, residuals, strict=True):
        text = f"λ {value:.9e}" if frequency_of is None else ""
        if frequency_of is not None:
            f = complex(frequency_of(value))
            q = abs(f.real / (2 * f.imag)) if f.imag else float("inf")
            text = f"f {f.real:.9e} Hz, Q {q:.4g}"
        text += f", residual {mode_residual:.1e}"
        if reference is not None:
            nearest = np.min(np.abs(reference - value)) / abs(value)
            text += f", from the reference's nearest {nearest:.1e}"
        lines.append(text)
    return lines


def compare(name, matrix, symmetry, matrix_a, matrix_m, shift, args, frequency_of=None):
    """Run every variant on one matrix and print what each gives."""
    rng = np.random.default_rng(0)
    b = rng.standard_normal(matrix.shape[0])
    if np.iscomplexobj(matrix.data):
        b = b + 1j * rng.standard_normal(matrix.shape[0])
    reference = None
    for variant in args.variants:
        print(f"   {name}, {variant}:")
        close = None
        try:
            if variant != "pardiso":
                import nvmath  # noqa: F401
            solve, close, lines = factorize(variant, matrix, symmetry, args.refine_to)
            for line in lines:
                print(f"      {line}")
            lu = getattr(solve, "__self__", None)
            steps = (lambda: (lu.solves, lu.steps)) if isinstance(lu, Cudss) else (lambda: (0, 0))  # noqa: B023
            solves_before, steps_before = steps()
            x, seconds = timed(lambda: [solve(b) for _ in range(args.solves)][-1])  # noqa: B023
            solves_after, steps_after = steps()
            refined = (
                f", {steps_after - steps_before} refinement steps in all ({solves_after - solves_before} GPU solves)"
                if steps_after > steps_before
                else ""
            )
            print(
                f"      {args.solves} solves in {seconds:.2f} s ({seconds / args.solves * 1e3:.1f} ms each), "
                f"residual {residual(matrix, x, b):.1e}{refined}"
            )
            if args.modes and matrix_a is not None:
                count = [0]

                def counted(vector, solve=solve, count=count):
                    count[0] += 1
                    return solve(vector)

                (values, residuals), seconds = timed(
                    lambda: eigenvalues(matrix_a, matrix_m, shift, counted, args.modes, args.arpack_tol)  # noqa: B023
                )
                print(
                    f"      ARPACK: {len(values)} eigenvalues in {seconds:.2f} s, {count[0]} solves "
                    f"({seconds / max(count[0], 1) * 1e3:.1f} ms each, ARPACK's own work included)"
                )
                for line in mode_lines(values, residuals, reference, frequency_of):
                    print(f"         {line}")
                if reference is None:
                    reference = values
        except ImportError:
            print("      nvmath-python is not installed (pip install nvmath-python[cu13]): skipped")
        except Exception:  # report it and go on with the next variant
            traceback.print_exc(file=sys.stdout)
        finally:
            if close is not None:
                close()
            gc.collect()


def part_smoke(device, args):
    """A small complex-symmetric and real symmetric indefinite matrix, through every variant."""
    size = 50
    random_part = sp.random(size, size, density=0.1, random_state=1)
    real = sp.csr_matrix(random_part + random_part.T - 2 * sp.identity(size))  # symmetric, indefinite
    complex_valued = sp.csr_matrix((random_part + random_part.T) * (1 + 1j) + 10 * sp.identity(size))
    compare("complex symmetric 50 x 50", complex_valued, "complex_symmetric", None, None, None, args)
    compare("real symmetric indefinite 50 x 50", real, "real_symmetric", None, None, None, args)


def assembled(device, physics, symmetry_class, near):
    """A - σM, A and M of one physics on its free DOF, the shift and the symmetry to factorize with."""
    from phofo_sim.linalg.direct import real_symmetry
    from phofo_sim.linalg.operators import free_dof_indices, shifted_matrix, to_scipy
    from phofo_sim.solve.eigen.modes import model_forms

    problem = model_forms(device.model, physics, symmetry_class, device.order)
    if problem.constraint is not None:
        raise ValueError(f"the {physics} problem has a constraint: its matrices are not NGSolve's")
    a, m, free = problem.a.mat, problem.m.mat, free_dof_indices(problem.a.space)
    shift = complex(problem.eigenvalue_of(near))
    matrix = to_scipy(shifted_matrix(a, m, shift), free).tocsr()
    matrix_a, matrix_m = to_scipy(a, free).tocsr(), to_scipy(m, free).tocsr()
    symmetry = real_symmetry(matrix, problem.symmetry)
    if symmetry == "real_symmetric":
        matrix, matrix_a, matrix_m, shift = (
            matrix.real.tocsr(),
            matrix_a.real.tocsr(),
            matrix_m.real.tocsr(),
            shift.real,
        )
    print(f"   {physics}: {len(free):,} unknowns, {matrix.nnz:,} entries, {symmetry}")
    return matrix, symmetry, matrix_a, matrix_m, shift, problem.frequency_of


def part_optics(device, args):
    """A - σM of the optical problem."""
    from run_perf_check import OPTICAL_CLASS, OPTICAL_NEAR

    *matrices, frequency_of = assembled(device, "optics", OPTICAL_CLASS, OPTICAL_NEAR)
    compare("optics", *matrices, args, frequency_of)


def part_mechanics(device, args):
    """K - σM of the mechanical problem."""
    from run_perf_check import MECHANICAL_CLASS, MECHANICAL_NEAR

    *matrices, frequency_of = assembled(device, "mechanics", MECHANICAL_CLASS, MECHANICAL_NEAR)
    compare("mechanics", *matrices, args, frequency_of)


def main():
    """Run the chosen parts one after the other."""
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--only", nargs="+", choices=PARTS, help="run only these parts (default: all)")
    parser.add_argument("--design", choices=("three_holes", "chan2012", "chen2026"), default="three_holes")
    parser.add_argument("--preset", default="smoke", help="the mesh preset: smoke, medium or fine")
    parser.add_argument(
        "--variants", nargs="+", choices=VARIANTS, default=list(VARIANTS), help="the first is the reference"
    )
    parser.add_argument("--solves", type=int, default=20, help="solves timed with each factorization")
    parser.add_argument("--modes", type=int, default=0, help="eigenvalues for ARPACK with each solver (0: none)")
    parser.add_argument("--arpack-tol", type=float, default=1e-10, help="ARPACK's tolerance")
    parser.add_argument("--refine-to", type=float, default=1e-12, help="cuda32: refine each solve to this residual")
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--memory-gb", type=float, help="factorization limit (default: half the memory)")
    parser.add_argument("--test", action="store_true", help="a small version of every part: a test of this script")
    args = parser.parse_args()
    if args.test:
        args.design, args.preset, args.modes, args.solves = "three_holes", "smoke", 2, 3
    root = Path(__file__).resolve().parents[2]  # the repository: phofo_sim/ and tests/
    sys.path.insert(0, str(root / "tests"))
    sys.path.insert(0, str(root))
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # validation/: run_output
    sys.path.insert(0, str(Path(__file__).resolve().parent))  # run_perf_check

    import conftest  # noqa: F401  (the limits of the tests, until start_output sets those of this run)
    from run_output import start_output

    path = start_output("gpu_check", __file__, args.threads, args.memory_gb)
    print(describe_gpu())
    parts = args.only or PARTS
    device = None
    started = time.perf_counter()
    for part in parts:
        print(f"\n== {part}")
        part_started = time.perf_counter()
        try:
            if device is None and part != "smoke":
                from run_perf_check import Device

                device = Device(args)
            globals()[f"part_{part}"](device, args)
        except Exception:  # report it and go on with the next part
            traceback.print_exc(file=sys.stdout)
        print(f"   ({time.perf_counter() - part_started:.0f} s)")
    print(f"\n{time.perf_counter() - started:.0f} s; written to {path}")


if __name__ == "__main__":
    main()
