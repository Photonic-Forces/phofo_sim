"""The driven benchmarks at a given level: VALIDATION.md, "Driven responses" and "Ports".

The cases::

    dipole     mie_sphere.run_dipole: a current element in free space against the exact power of a dipole
    driven     mie_sphere.run_driven: the Mie sphere's driven response across TE_5, decomposed by AAA and onto its
               eigenmodes, against the exact Mie root and the eigensolve
    straight   transmission.run_straight: a straight waveguide between two ports (T = 1, R = 0, phase βL)
    cavity     transmission.run_cavity: the Chan 2012 cavity between two waveguides against its eigenmode and
               coupled-mode theory (--mirror-holes: 1 as on the office desktop; 2 gives Q about 2e5)

"smoke" is what the office desktop ran on 17 November 2026; "full" is the finer level (the sphere's elements of
0.08 µm in place of 0.12, the waveguides on the medium preset in place of smoke), for a workstation.

Run from the repository root, in the phofo_sim conda environment::

    python validation/driven/run_driven_benchmarks.py --level full --threads 16 --memory-gb 100
    python validation/driven/run_driven_benchmarks.py --level full --only cavity --mirror-holes 2 --threads 16

Each case runs on its own: one that fails (or does not fit the memory limit) is reported, and the next runs. It
writes what it prints to validation/driven/results/driven_<arguments>_<computer>_<date>.txt (run_output.py). The
numbers belong to VALIDATION.md, "Driven responses: a dipole in free space, and the Mie sphere decomposed" and
"Ports: a straight waveguide, and the Chan 2012 cavity's transmission".
"""

import argparse
import sys
import time
import traceback
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tests"))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # validation/: run_output

import conftest  # noqa: E402, F401  (it puts the package on the path)
from run_output import start_output  # noqa: E402

CASES = ("dipole", "driven", "straight", "cavity")


def run(case, level, mirror_holes):
    """Run one driven benchmark.

    Parameters
    ----------
    case : {"dipole", "driven", "straight", "cavity"}
        The benchmark.
    level : {"smoke", "full"}
        The level to run it at.
    mirror_holes : int
        For cavity: the mirror holes on each side. Ignored by the other cases.

    Returns
    -------
    object
        The benchmark's report, with a ``table()`` method.
    """
    from phofo_sim.benchmarks import mie_sphere, transmission

    if case == "dipole":
        return mie_sphere.run_dipole(level)
    if case == "driven":
        return mie_sphere.run_driven(level)
    if case == "straight":
        return transmission.run_straight(level)
    return transmission.run_cavity(level, mirror_holes=mirror_holes)


def main():
    """Run the chosen cases one after the other and print each report."""
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--level", choices=("smoke", "full"), default="full")
    parser.add_argument("--only", nargs="+", choices=CASES, help="run only these cases")
    parser.add_argument("--mirror-holes", type=int, default=1, help="for cavity: mirror holes on each side")
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--memory-gb", type=float, help="factorization limit (default: half the memory)")
    args = parser.parse_args()
    path = start_output("driven", __file__, args.threads, args.memory_gb)
    for case in args.only or CASES:
        print(f"\n== {case}, level {args.level}" + (f", {args.mirror_holes} mirror holes" if case == "cavity" else ""))
        started = time.perf_counter()
        try:
            report = run(case, args.level, args.mirror_holes)
            print(report.table())
        except Exception:  # report it and go on with the next case
            traceback.print_exc(file=sys.stdout)
        print(f"({time.perf_counter() - started:.0f} s)")
    print(f"\nwritten to {path}")


if __name__ == "__main__":
    main()
