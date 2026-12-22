"""Times of the paths that were made faster on 7 December 2026, before and after, at a size you pick.

Each change was checked on the office desktop at smoke size for its numbers only (CHANGELOG.md, the entries marked
**speed**): what it gains has to be measured on a workstation, at the size of real runs. Each part runs the path as
it was (kept in this script) and as it is now on the same matrices and modes, in one process, and prints both times
and the largest difference of what they give. The parts::

  real        a real matrix (the stiffness of the cavity's mechanics, without the imaginary part a PML gives it)
              factorized in complex arithmetic (PARDISO type 6, before) and in real arithmetic (type -2).
  extension   g0's continuation of the displacement into the air: one complex vector Laplacian with its zeros
              stored (before) against one real scalar Laplacian for each set of held faces, on a stand-in field.
  coupling    g0 of each optical mode with the mechanical modes: a Coupling made and factorized for every call
              (before, as the run scripts did) against one shared (``g0(..., coupling=)``).
  sweep       (A - λM) x = b at --frequencies shifts of the optical problem: analysed and factorized anew for each
              (before, ``linalg.linear.solve``) against ``linalg.linear.ShiftedSolver`` (one ordering).
  shift       ``thermo_optic.shift_curve`` at --powers: ``static_shift`` with its own Coupling at each power
              (before) against the curve's one.
  sums        the forces and couplings of --thermal-modes thermal modes: one integral over the mesh for each mode
              (before) against one functional and a dot product for each (``om.thermal_mode_forces``,
              ``thermo_optic.mode_couplings``).
  memory      what the process holds when PARDISO starts on A - σM of the optical problem: with that matrix and
              its scipy copy alive (before) and through ``direct.factorize`` as ``linalg.eigen.solve`` calls it
              now; and the memory of ARPACK's vectors, which ``ps.limit_memory`` now counts.
  heat        ``thermal.heat`` of cold silicon (k ∝ T³) on the heated bar of benchmarks.heated_bar, element size
              --bar-size: the times of the code as it is. The path as it was is not in the code any more; the
              times of the earlier code are in VALIDATION.md.
  ortiz       ``benchmarks.ortiz2024``: the mesh and the optical mode, which ran twice and now run once, and the
              two heatings. Not in the default parts: 13 GB at smoke.

The device of every part but heat and ortiz is a nanobeam cavity: --design three_holes (the tests' short beam,
about 130k optical unknowns at smoke) or chan2012 (the published cavity: about 345k optical unknowns for each
class at smoke and 4 GB for a factorization; medium is for a workstation), meshed at --preset; or, for the part
memory at the size of the largest cavities, chen2026 (the Chen 2026 snowflake cavity as
snowflake_cavities/run_snowflake_cavities.py's chen-grading0.6-pe: 5.9 million optical unknowns at smoke, a
workstation with a few hundred GB only). The parts coupling, shift and sums solve --modes optical and mechanical
modes first; their time is printed and is not part of any comparison.

Run from the repository root, in the phofo_sim conda environment::

    python validation/speed_check/run_perf_check.py --test --threads 4                      # a test of this script
    python validation/speed_check/run_perf_check.py --design chan2012 --preset medium --threads 16 --memory-gb 100
    python validation/speed_check/run_perf_check.py --only sweep memory --design chan2012 --preset medium --threads 16
    python validation/speed_check/run_perf_check.py --only ortiz --ortiz-level full --threads 16 --memory-gb 100
    python validation/speed_check/run_perf_check.py --only memory --design chen2026 --threads 8 --memory-gb 250

A part that fails (or does not fit the memory limit) is reported, and the next runs. Writes what it prints to
validation/speed_check/results/perf_check_<arguments>_<computer>_<date>.txt (run_output.py). The numbers belong to
VALIDATION.md, "Faster paths of 7 December 2026".
"""

import argparse
import gc
import sys
import time
import traceback
import warnings
from pathlib import Path

PARTS = ("real", "extension", "coupling", "sweep", "shift", "sums", "memory", "heat")
OPTICAL_CLASS = {"x": "pec", "y": "pec", "z": "pmc"}
MECHANICAL_CLASS = {"x": "symmetric", "y": "symmetric", "z": "symmetric"}
OPTICAL_NEAR, MECHANICAL_NEAR = 194e12, 5.1e9


def timed(function):
    """Run a function and time it.

    Parameters
    ----------
    function : callable
        Called without arguments.

    Returns
    -------
    result : object
        What the function returned.
    seconds : float
        How long it took.
    """
    gc.collect()
    started = time.perf_counter()
    result = function()
    return result, time.perf_counter() - started


def difference(before, after):
    """The largest difference of two arrays, relative to the largest value of the first.

    Parameters
    ----------
    before, after : array_like
        The two results.

    Returns
    -------
    float
        ``max|before - after| / max|before|``.
    """
    import numpy as np

    before, after = np.asarray(before), np.asarray(after)
    return float(np.abs(before - after).max() / max(np.abs(before).max(), 1e-300))


def compare(what, before_seconds, after_seconds, relative):
    """Print the two times of one comparison and the largest difference of the results.

    Parameters
    ----------
    what : str
        What was timed.
    before_seconds, after_seconds : float
        The time of the path as it was, and as it is.
    relative : float
        The largest relative difference of the two results.
    """
    print(
        f"   {what}: before {before_seconds:.2f} s, after {after_seconds:.2f} s "
        f"(ratio {before_seconds / max(after_seconds, 1e-9):.2f}); largest difference {relative:.1e}"
    )


def chen2026_model(preset):
    """The Chen 2026 snowflake cavity meshed as run_snowflake_cavities.py's chen-grading0.6-pe.

    That run (a workstation, 7 December 2026) is the largest cavity solved: 5.9 million optical unknowns at smoke in the
    class x pec, y pec, z pmc (OPTICAL_CLASS), the one solved first.

    Parameters
    ----------
    preset : str
        The mesh preset; smoke for that run's size.

    Returns
    -------
    Model
        The meshed octant.
    """
    from phofo_sim.geom import snowflake
    from phofo_sim.mesh import Coarsening

    # the convex C-hole fillet at 40 nm and the mesh as before 13 November, as that run (FILLET_AS_BEFORE there)
    structure = snowflake.cavity(snowflake.published("Chen2026").replace(convex_fillet=0.040))
    structure.coarsening, structure.mesh_defaults = Coarsening(), {}
    return structure.mesh(settings=structure.mesh_settings(preset, grading=0.6), quiet=True)


class Device:
    """The meshed cavity, and its modes once a part asks for them.

    Parameters
    ----------
    args : argparse.Namespace
        The arguments of the run: design, preset and modes.
    """

    def __init__(self, args):
        from conftest import three_holes

        from phofo_sim.benchmarks import chan2012
        from phofo_sim.geom import nanobeam

        if args.design == "chen2026":
            self.model, seconds = timed(lambda: chen2026_model(args.preset))
        else:
            design = three_holes() if args.design == "three_holes" else nanobeam.published("Chan2012")
            structure = nanobeam.cavity(design, material=chan2012.chan_silicon())
            self.model, seconds = timed(lambda: structure.mesh(args.preset, quiet=True))
        self.order = self.model.settings.order
        print(
            f"device: {args.design} at {args.preset}, {self.model.mesh.ne:,} elements, order {self.order}, unknowns "
            f"{self.model.degrees_of_freedom()}, meshed in {seconds:.0f} s"
        )
        self.n_modes = args.modes
        self._modes = None

    def modes(self):
        """The optical and the mechanical modes, solved when first asked for.

        Returns
        -------
        optical, mechanical : ModeSet
            The modes nearest 194 THz of the class x pec, y pec, z pmc, and nearest 5.1 GHz of the class symmetric
            about all three planes.
        """
        from phofo_sim import mechanics, optics

        if self._modes is None:
            n = self.n_modes
            optical, seconds = timed(
                lambda: optics.solve(
                    self.model, near=OPTICAL_NEAR, n_modes=n, symmetry=OPTICAL_CLASS, q_min=0, quiet=True
                )
            )
            print(f"   {len(optical)} optical modes solved in {seconds:.0f} s (not part of a comparison)")
            mechanical, seconds = timed(
                lambda: mechanics.solve(
                    self.model, near=MECHANICAL_NEAR, n_modes=n, symmetry=MECHANICAL_CLASS, q_min=0, quiet=True
                )
            )
            print(f"   {len(mechanical)} mechanical modes solved in {seconds:.0f} s (not part of a comparison)")
            self._modes = optical, mechanical
        return self._modes


def part_real(device, args):
    """A real symmetric matrix in complex and in real arithmetic."""
    import numpy as np
    import scipy.sparse as sp

    from phofo_sim.linalg import direct
    from phofo_sim.linalg.operators import free_dof_indices, to_scipy
    from phofo_sim.solve.eigen.modes import model_forms

    problem = model_forms(device.model, "mechanics", MECHANICAL_CLASS, device.order)
    free = free_dof_indices(problem.a.space)
    stiffness = to_scipy(problem.a.mat, free)
    imaginary = abs(stiffness.imag).max() / abs(stiffness).max()
    stiffness = sp.csr_matrix(stiffness.real.astype(complex))  # real, stored in complex numbers as the forms give it
    del problem
    print(
        f"   stiffness of the mechanics: {len(free):,} unknowns, {stiffness.nnz:,} entries; imaginary part left out: {imaginary:.1e} of the largest"
    )
    rhs = np.random.default_rng(0).standard_normal(len(free))
    results = {}
    for name, symmetry in (("before", "complex_symmetric"), ("after", direct.real_symmetry(stiffness))):
        lu, seconds = timed(lambda: direct.factorize(stiffness, symmetry, backend=args.backend))
        solution, solve_seconds = timed(
            lambda: [lu.solve(rhs.astype(complex) if name == "before" else rhs) for _ in range(5)][-1]
        )
        info = lu.info
        print(
            f"   {name}: declared {symmetry}, PARDISO type {info.get('matrix_type')}, factorized in {seconds:.2f} s, "
            f"{info.get('factor_gb', float('nan')):.2f} GB, 5 solves {solve_seconds:.2f} s, residual "
            f"{info['solve_residual']:.1e}, perturbed pivots {info.get('perturbed_pivots')}"
        )
        results[name] = (np.asarray(solution), seconds)
        lu.close()
    compare(
        "factorization",
        results["before"][1],
        results["after"][1],
        difference(results["before"][0], results["after"][0]),
    )


class ExtensionBefore:
    """g0's Extension as it was: one complex symmetric matrix on the vector space, zeros stored.

    Parameters
    ----------
    model : Model
        The meshed structure.
    order : int
        The order of the displacement.
    backend : str, default "auto"
        The direct solver.
    """

    def __init__(self, model, order, backend="auto"):
        import numpy as np
        from ngsolve import BilinearForm, Grad, TaskManager, VectorH1, dx

        from phofo_sim.linalg import direct
        from phofo_sim.units import AXES

        mesh = model.mesh
        fixed = {axis: ["outer"] for axis in AXES}
        for name, plane in model.mirrors.items():
            fixed[plane.axis].append(f"sym_{name}")
        options = {f"dirichlet{axis}": "|".join(fixed[axis]) for axis in AXES}
        self.space = VectorH1(mesh, order=order, complex=True, **options)
        u, v = self.space.TnT()
        air = mesh.Materials("|".join(model.regions("air")))
        others = mesh.Materials("|".join(model.regions("solid", "pml_solid", "pml_air")))
        form = BilinearForm(self.space)
        form += sum(Grad(u)[i, j] * Grad(v)[i, j] for i in range(3) for j in range(3)) * dx(definedon=air)
        free = self.space.FreeDofs()
        free &= self.space.GetDofs(air)
        free &= ~self.space.GetDofs(others)
        self.solids = mesh.Materials("|".join(model.moving_regions()))
        self.free = np.flatnonzero(np.array(list(free), dtype=bool))
        with TaskManager():
            form.Assemble()
        self.matrix = form.mat
        self.factorization = direct.factorize(self.matrix, "complex_symmetric", free_dofs=self.free, backend=backend)

    def extend(self, displacement):
        """The displacement on the whole mesh: as given in the solids, harmonic in the air.

        Parameters
        ----------
        displacement : ngsolve.CoefficientFunction
            The displacement of the solids.

        Returns
        -------
        ngsolve.GridFunction
            The continued displacement.
        """
        from ngsolve import GridFunction, TaskManager

        field = GridFunction(self.space)
        residual = field.vec.CreateVector()
        with TaskManager():
            field.Set(displacement, definedon=self.solids)
            residual.data = self.matrix * field.vec
        values = field.vec.FV().NumPy()
        values[self.free] -= self.factorization.solve(residual.FV().NumPy()[self.free])
        return field


def part_extension(device, args):
    """The continuation of the displacement into the air, as it was and as it is."""
    import importlib

    from ngsolve import CF, sin, x, y, z

    from phofo_sim.physics.problem import apply_pml

    g0_module = importlib.import_module("phofo_sim.physics.optomechanics.g0")
    model = device.model
    apply_pml(model.mesh, model.pml("optics"))
    displacement = CF(
        (sin(2 * x) * (1 + y), y * z + 0.3 * x, z * sin(x) + 0.1 * y)
    )  # a stand-in: smooth, all components
    before, before_seconds = timed(lambda: ExtensionBefore(model, device.order, args.backend))
    info = before.factorization.info
    print(
        f"   before: {info['size']:,} unknowns in one factorization, {before.matrix.nze:,} stored entries, factor "
        f"{info.get('factor_gb', float('nan')):.2f} GB, residual {info['solve_residual']:.1e}"
    )
    old, old_seconds = timed(lambda: before.extend(displacement).vec.FV().NumPy().copy())
    before.factorization.close()
    before = None  # its factorization is closed: free the matrix too
    after, after_seconds = timed(lambda: g0_module.Extension(model, device.order, args.backend))
    sizes = ", ".join(f"{f.info['size']:,}" for f in after.factorizations)
    gb = sum(f.info.get("factor_gb", float("nan")) for f in after.factorizations)
    print(
        f"   after: {len(after.factorizations)} real factorizations of {sizes} unknowns, {after.matrix.nze:,} stored "
        f"entries, factors {gb:.2f} GB, largest residual {max(f.info['solve_residual'] for f in after.factorizations):.1e}"
    )
    new, new_seconds = timed(lambda: after.extend(displacement).vec.FV().NumPy().copy())
    after.close()
    compare("assembled and factorized", before_seconds, after_seconds, difference(old, new))
    compare("one displacement continued", old_seconds, new_seconds, difference(old, new))


def part_coupling(device, args):
    """g0 of each optical mode: a Coupling for every call, and one shared."""
    import numpy as np

    from phofo_sim.physics.optomechanics import Coupling, g0

    optical, mechanical = device.modes()

    def rows(tables):
        return np.array([[r["g_mb"], r["g_pe"], r["g_mb_surface"]] for table in tables for r in table.rows])

    before, before_seconds = timed(
        lambda: [g0(optical[i : i + 1], mechanical, quiet=True) for i in range(len(optical))]
    )

    def shared():
        coupling = Coupling.for_modes(optical, mechanical)
        try:
            return [g0(optical[i : i + 1], mechanical, quiet=True, coupling=coupling) for i in range(len(optical))]
        finally:
            coupling.close()

    after, after_seconds = timed(shared)
    print(f"   {len(optical)} calls of g0, {len(mechanical)} mechanical modes each")
    compare("g0 of every optical mode", before_seconds, after_seconds, difference(rows(before), rows(after)))


def part_sweep(device, args):
    """A sweep of shifts: each analysed and factorized anew, and with one ordering."""
    import numpy as np

    from phofo_sim.linalg import linear
    from phofo_sim.linalg.operators import free_dof_indices, shifted_matrix
    from phofo_sim.solve.eigen.modes import model_forms

    problem = model_forms(device.model, "optics", OPTICAL_CLASS, device.order)
    if problem.constraint is not None:
        print("   the optical problem has a constraint: its matrices are not NGSolve's, nothing to compare")
        return
    a, m, free = problem.a.mat, problem.m.mat, free_dof_indices(problem.a.space)
    rng = np.random.default_rng(0)
    rhs = rng.standard_normal(len(free)) + 1j * rng.standard_normal(len(free))
    frequencies = OPTICAL_NEAR * np.linspace(0.998, 1.002, args.frequencies)
    shifts = [complex(problem.eigenvalue_of(f)) for f in frequencies]
    print(f"   optics, {len(free):,} unknowns, declared {problem.symmetry}, {len(shifts)} shifts")

    def one_by_one():
        return [
            linear.solve(shifted_matrix(a, m, s), rhs, problem.symmetry, free, backend=args.backend) for s in shifts
        ]

    def with_one_ordering():
        solver = linear.ShiftedSolver(a, m, problem.symmetry, free, backend=args.backend)
        try:
            solved = [solver.solve(s, rhs) for s in shifts]
        finally:
            solver.close()
        again = solved[-1][1].get("refactorizations")
        print(
            f"   after: {again} of {len(shifts)} factorizations with the ordering of the first (None: another backend)"
        )
        return solved

    before, before_seconds = timed(one_by_one)
    after, after_seconds = timed(with_one_ordering)
    residual = max(float(info["residual"]) for _, info in after)
    compare(
        "the sweep",
        before_seconds,
        after_seconds,
        max(difference(x_before, x_after) for (x_before, _), (x_after, _) in zip(before, after)),
    )
    print(f"   largest residual after: {residual:.1e}")


def part_shift(device, args):
    """thermo_optic.shift_curve: a Coupling at each power, and the curve's one."""
    from phofo_sim import thermal
    from phofo_sim.physics.thermal import thermo_optic

    optical, _ = device.modes()
    mode = optical[0]
    source = thermal.absorption(device.model, mode)
    powers = list(args.powers)

    def one_by_one():
        heatings = [thermal.heat(device.model, source, power, quiet=True) for power in powers]
        return [thermo_optic.static_shift(device.model, heating, mode)["total"] for heating in heatings]

    before, before_seconds = timed(one_by_one)
    curve, after_seconds = timed(lambda: thermo_optic.shift_curve(device.model, source, mode, powers, quiet=True))
    after = [shift for power, shift in zip(curve.powers, curve.shifts) if power != 0]
    print(f"   {len(powers)} powers; shifts (rad/s) {', '.join(f'{s:.6g}' for s in after)}")
    compare("the curve", before_seconds, after_seconds, difference(before, after))


def part_sums(device, args):
    """The force and the coupling of each thermal mode: an integral each, and a dot product each."""
    import numpy as np

    from phofo_sim import thermal
    from phofo_sim.physics.optomechanics import thermal_force, thermal_mode_forces
    from phofo_sim.physics.thermal import thermo_optic

    optical, mechanical = device.modes()
    light, motion = optical[0], mechanical[0]
    source = thermal.absorption(device.model, light)
    modes, seconds = timed(lambda: thermal.modes(device.model, n_modes=args.thermal_modes, source=source, quiet=True))
    print(f"   {len(modes)} thermal modes solved in {seconds:.0f} s (not part of a comparison)")
    omega = 2 * np.pi * motion.frequency.real
    each, before_seconds = timed(
        lambda: [thermal_force(device.model, modes.field(k), motion) for k in range(len(modes))]
    )
    before = np.array([total for total, _ in each]) * modes.coefficients(omega)
    (after, _), after_seconds = timed(lambda: thermal_mode_forces(device.model, modes, motion, omega))
    compare("the forces of the thermal modes", before_seconds, after_seconds, difference(before, after))
    shifts, before_seconds = timed(
        lambda: np.array([modes.thermo_optic_shift(light, modes.field(k)).real for k in range(len(modes))])
    )
    (_, per_watt), after_seconds = timed(lambda: thermo_optic.mode_couplings(modes, light))
    compare(
        "the couplings of the thermal modes",
        before_seconds,
        after_seconds,
        difference(shifts * modes.weights * modes.taus, per_watt),
    )


def part_memory(device, args):
    """What the process holds when PARDISO starts on A - σM, and the eigensolver's vectors."""
    import phofo_sim as ps
    from phofo_sim.linalg import direct, eigen, pardiso
    from phofo_sim.linalg.operators import free_dof_indices, matvec_on_free_dofs, shifted_matrix, to_scipy
    from phofo_sim.solve.eigen.modes import model_forms

    if not pardiso.mkl_available():
        print("   MKL is not installed here: only PARDISO is given the matrix this way")
        return
    problem = model_forms(device.model, "optics", OPTICAL_CLASS, device.order)
    if problem.constraint is not None:
        print("   the optical problem has a constraint: its matrices are not NGSolve's, nothing to compare")
        return
    a, m, free = problem.a.mat, problem.m.mat, free_dof_indices(problem.a.space)
    shift = complex(problem.eigenvalue_of(OPTICAL_NEAR))
    gc.collect()
    print(
        f"   optics, {len(free):,} unknowns; the process holds {ps.environment.process_memory_gb():.2f} GB with A and M"
    )

    # before: A - σM and its scipy copy are alive while PARDISO works (its analysis only: the factor is the same)
    shifted = shifted_matrix(a, m, shift)
    full = to_scipy(shifted, free)
    analysis = pardiso.MklPardiso(full, problem.symmetry, analysis_only=True)
    before_held, predicted = analysis.held_gb, analysis.predicted_gb
    analysis.close()
    entries = full.nnz
    del shifted, full, analysis
    gc.collect()

    apply_a, apply_m = matvec_on_free_dofs(a, free), matvec_on_free_dofs(m, free)
    vectors = eigen.krylov_gb(6, len(free))
    lu, seconds = timed(
        lambda: direct.factorize(
            lambda: shifted_matrix(a, m, shift),
            problem.symmetry,
            free,
            backend="mkl",
            matvec=lambda x: apply_a(x) - shift * apply_m(x),
            reserve_gb=vectors,
        )
    )
    info = lu.info
    lu.close()
    print(f"   A - σM: {entries:,} entries, {entries * 20 / 1e9:.2f} GB as a scipy matrix (values and columns)")
    print(
        f"   before: {before_held:.2f} GB held when PARDISO starts, {predicted:.2f} GB predicted for the factorization"
    )
    print(
        f"   after:  {info['held_gb']:.2f} GB held, {info['predicted_gb']:.2f} GB predicted, {info['factor_gb']:.2f} GB "
        f"used; factorized in {seconds:.0f} s, residual {info['solve_residual']:.1e}"
    )
    print(
        f"   held less: {before_held - info['held_gb']:.2f} GB. ARPACK's vectors for up to 10 modes: {vectors:.2f} GB, "
        f"now counted by ps.limit_memory and ps.predict_memory"
    )


def part_heat(device, args):
    """thermal.heat of cold silicon on the heated bar; the times of the code as it is."""
    from phofo_sim import thermal
    from phofo_sim.benchmarks import heated_bar
    from phofo_sim.materials import Silicon

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")  # the photoelastic constants at 10 K: not used here
        cold = Silicon(T=10, casimir_length=0.3)
    model, seconds = timed(lambda: heated_bar.build_model(args.bar_size, 3, cold))
    source = thermal.uniform(model, ["si"])
    print(
        f"   heated bar, element size {args.bar_size} µm: {model.mesh.ne:,} elements, bath 10 K, meshed in {seconds:.0f} s"
    )
    for power in (2e-6, 2e-5):
        heating, seconds = timed(lambda: thermal.heat(model, source, power, quiet=True))
        print(
            f"   {power:g} W: {seconds:.2f} s, {len(heating.history)} Newton steps, converged {heating.converged}, "
            f"largest rise {heating.maximum():.12g} K, {len(heating.problem.free):,} unknowns"
        )
    print('   before: the times of the earlier code are in VALIDATION.md, "Faster paths of 7 December 2026"')


def part_ortiz(device, args):
    """benchmarks.ortiz2024: what ran twice and runs once now."""
    from phofo_sim.benchmarks import ortiz2024

    level = ortiz2024.LEVELS[args.ortiz_level]
    in_air, mesh_seconds = timed(lambda: ortiz2024.structure(True, level["air"]).mesh(level["preset"], quiet=True))
    print(f"   meshed in {mesh_seconds:.0f} s: {in_air.mesh.ne:,} elements, unknowns {in_air.degrees_of_freedom()}")
    mode, mode_seconds = timed(lambda: ortiz2024.optical_mode(in_air))
    print(f"   optical mode in {mode_seconds:.0f} s: {mode[0].frequency.real / 1e12:.6f} THz, Q {mode[0].Q:.4g}")
    heating_seconds = 0.0
    for label, model in (("in air", in_air), ("in vacuum", ortiz2024.in_vacuum(in_air, level["air"]))):
        (deformation, shift, peak, _), seconds = timed(lambda: ortiz2024.static_heating(model, mode))
        heating_seconds += seconds
        print(
            f"   {label}: {seconds:.0f} s; deformation {deformation:.6g} pm/K, shift {shift:.6g} rad/(s K), peak {peak:.6g} K/W"
        )
    after = mesh_seconds + mode_seconds + heating_seconds
    print(
        f"   the mesh and the mode once (after): {after:.0f} s; twice (before): {after + mesh_seconds + mode_seconds:.0f} s, "
        f"taking the second mesh and solve to cost what the first did"
    )


def main():
    """Run the chosen parts one after the other."""
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument(
        "--only", nargs="+", choices=(*PARTS, "ortiz"), help="run only these parts (default: all but ortiz)"
    )
    parser.add_argument("--design", choices=("three_holes", "chan2012", "chen2026"), default="three_holes")
    parser.add_argument("--preset", default="smoke", help="the mesh preset: smoke, medium or fine")
    parser.add_argument(
        "--modes", type=int, default=4, help="optical and mechanical modes for coupling, shift and sums"
    )
    parser.add_argument("--frequencies", type=int, default=8, help="shifts of the sweep")
    parser.add_argument("--powers", type=float, nargs="+", default=[1e-5, 2e-5, 4e-5], help="absorbed powers, in W")
    parser.add_argument("--thermal-modes", type=int, default=100)
    parser.add_argument("--bar-size", type=float, default=0.1, help="element size of the heated bar, in µm")
    parser.add_argument("--ortiz-level", choices=("smoke", "full"), default="smoke")
    parser.add_argument("--backend", default="auto", help="the direct solver: auto (MKL PARDISO called directly), ...")
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--memory-gb", type=float, help="factorization limit (default: half the memory)")
    parser.add_argument("--test", action="store_true", help="a small version of every part: a test of this script")
    args = parser.parse_args()
    if args.test:
        args.design, args.preset, args.modes, args.frequencies = "three_holes", "smoke", 2, 3
        args.powers, args.thermal_modes, args.bar_size = [1e-5, 2e-5], 20, 0.25
    root = Path(__file__).resolve().parents[2]  # the repository: phofo_sim/ and tests/
    sys.path.insert(0, str(root / "tests"))
    sys.path.insert(0, str(root))
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # validation/: run_output

    import conftest  # noqa: F401  (the limits of the tests, until start_output sets those of this run)
    from run_output import start_output

    path = start_output("perf_check", __file__, args.threads, args.memory_gb)
    print("times on an office desktop are not results: they are for a workstation, at the size of real runs")
    parts = args.only or PARTS
    device = None
    started = time.perf_counter()
    for part in parts:
        print(f"\n== {part}")
        part_started = time.perf_counter()
        try:
            if device is None and part not in ("heat", "ortiz"):
                device = Device(args)
            globals()[f"part_{part}"](device, args)
        except Exception:  # report it and go on with the next part
            traceback.print_exc(file=sys.stdout)
        print(f"   ({time.perf_counter() - part_started:.0f} s)")
    print(f"\n{time.perf_counter() - started:.0f} s; written to {path}")


if __name__ == "__main__":
    main()
