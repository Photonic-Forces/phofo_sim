"""Chan 2012 and Mie g0 at the full level, for a workstation.

The Chan 2012 cavity (modes and g0) and the exact Mie g0 check (TE and TM), on finer meshes than the test suite
uses: VALIDATION.md, "Chan 2012 cavity: modes and g0" (its full level) and "g0 against exact answers: Mie sphere
under a dilation".

Run in November 2026; it still runs on the current package (--check-only at smoke, 7 December 2026). Needs the
phofo_sim of this repository in a Python environment with requirements.txt. Run from the repository root::

    python validation/chan2012_mie_full/run_chan2012_mie_full.py --check-only     # sizes and memory only, minutes
    python validation/chan2012_mie_full/run_chan2012_mie_full.py                  # the runs

The results file records which checkout, branch and commit were used.

--check-only meshes each model and prints the unknowns and PARDISO's predicted memory per factorization,
without solving: check it fits before the real run. Other options: --threads (default: all cores),
--only cavity / mie, --level smoke (for a quick test of this script).

Writes everything it prints to validation/chan2012_mie_full/results/chan2012_mie_full_<arguments>_<computer>_<date>.txt
(run_output.py).
"""

import argparse
import os
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # validation/: run_output

from run_output import git_version, start_output  # noqa: E402


def check_sizes(level, out):
    """Mesh each model and print the unknowns and PARDISO's predicted memory, without solving.

    Parameters
    ----------
    level : {"smoke", "full"}
        The level of the meshes.
    out : callable
        Writes one line.
    """
    from phofo_sim import units
    from phofo_sim.benchmarks import chan2012, mie_sphere
    from phofo_sim.geom import nanobeam
    from phofo_sim.linalg.operators import free_dof_indices, shifted_matrix, to_scipy
    from phofo_sim.linalg.pardiso import predict_memory
    from phofo_sim.solve.eigen.modes import model_forms

    def report(name, model, physics, symmetry_class, frequency):
        problem = model_forms(model, physics, symmetry_class, model.settings.order)
        free = free_dof_indices(problem.space)
        shift = units.optical_eigenvalue(frequency) if physics == "optics" else units.mechanical_eigenvalue(frequency)
        matrix = to_scipy(shifted_matrix(problem.a.mat, problem.m.mat, shift), free)
        memory, _ = predict_memory(matrix, problem.symmetry)
        out(f"  {name}: {len(free):,} unknowns, predicted factorization memory {memory:.1f} GB")

    out(f"\n== sizes at level {level!r}")
    structure = nanobeam.cavity(nanobeam.published("Chan2012"), material=chan2012.chan_silicon())
    model = structure.mesh(chan2012.CAVITY_LEVELS[level], quiet=True)
    out(f"Chan 2012 cavity: {model.mesh.ne:,} elements; {model.report.status_line()}")
    report("optics, one class", model, "optics", {"x": "pec", **chan2012.OPTICAL_CLASS}, 194e12)
    report("mechanics", model, "mechanics", {"x": "symmetric", **chan2012.MECHANICAL_CLASS}, 5.1e9)
    del model
    out("Mie sphere octant (run_g0): the mesh is made inside the run; it is smaller than the cavity's")
    settings = mie_sphere.LEVELS[level]
    out(f"  element size in the sphere {settings['size_in_sphere']} µm, elsewhere {settings['size_elsewhere']} µm")


def main():
    """Check the sizes, then run the Chan 2012 cavity and the Mie g0 check and write the results."""
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--threads", type=int, default=os.cpu_count())
    parser.add_argument("--level", default="full", choices=("smoke", "full"))
    parser.add_argument("--only", choices=("cavity", "mie"))
    parser.add_argument("--check-only", action="store_true")
    args = parser.parse_args()

    import phofo_sim as ps

    code = Path(ps.__file__).resolve().parents[1]  # the folder of the checkout actually imported
    from phofo_sim.linalg import pardiso

    if not hasattr(pardiso, "predict_memory"):
        sys.exit(
            f"The phofo_sim in {code} ({git_version(code)}) is older than this script needs (it has no "
            f"pardiso.predict_memory). Update it."
        )

    start_output("chan2012_mie_full", __file__, args.threads, check_only=args.check_only)
    out = print
    out(f"phofo_sim, Chan 2012 and Mie g0, level {args.level}")
    environment = ps.check_environment(verbose=False)
    out(f"ngsolve {environment.get('ngsolve')}, problems: {environment.get('problems') or 'none'}")

    check_sizes(args.level, out)
    if args.check_only:
        out("\n--check-only: stopping before the solves.")
        return

    from phofo_sim.benchmarks import chan2012, mie_sphere

    if args.only in (None, "cavity"):
        out("\n== Chan 2012 cavity")
        started = time.perf_counter()
        report = chan2012.run_cavity(args.level)
        out(report.table())
        out(report.results["coupling"].table())
        out(report.results["optics"].table())
        out(f"({time.perf_counter() - started:.0f} s)")
    if args.only in (None, "mie"):
        for polarization in ("TM", "TE"):
            out(f"\n== Mie sphere g0, {polarization}")
            started = time.perf_counter()
            out(mie_sphere.run_g0(args.level, polarization=polarization).table())
            out(f"({time.perf_counter() - started:.0f} s)")


if __name__ == "__main__":
    main()
