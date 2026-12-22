"""The complex coupling of quasinormal modes against exact answers on spheres.

dilation: the Mie sphere under a dilation (`mie_sphere.run_g0_complex`), dω̃/ω̃ = -1 exactly, so dκ/κ = -1.
coated: a coated sphere, a silicon core in a shell of ε = 2.1, with its outer face or its interface moving and the
photoelastic term of each layer (`mie_sphere.run_g0_coated`), against the layered Mie root.

Each for L = 3 and 5, TE and TM (4 cases each, 8 runs), on the octant with the PML 1.0 µm thick. At smoke each run took
6 to 12 s on the office desktop (4 threads, 11 December 2026, VALIDATION.md "Complex coupling: exact answers on
spheres"); full is the medium mesh with elements of 0.08 µm in the sphere. A run passes with Q within 2% (0.5% at full),
Re dω̃/ω̃ within 3e-3 of the exact one (an absolute error, per unit of the motion) and dκ/κ within 10%, 20% for the
surface form at smoke (references.toml, mie_sphere); at full the coated sphere's dκ/κ came within 0.24%, and the
dilation of TE_3 within 5.9%, which is the PML's reflection (VALIDATION.md, "Complex coupling: what g_κ needs").

Run from the repository root::

    python validation/qnm_g0/run_mie_complex.py --check-only   # unknowns and predicted memory of every case
    python validation/qnm_g0/run_mie_complex.py --level full --threads 16
    python validation/qnm_g0/run_mie_complex.py --level full --only coated --cases TM5 TE3

Runs the phofo_sim of this repository (run_output puts its root ahead of the installed package). Writes
validation/qnm_g0/results/qnm_mie_<arguments>_<computer>_<date>.txt (run_output.py) and .csv, a row per compared
quantity as each case ends.
"""

import argparse
import os
import sys
import time
import traceback
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # validation/: run_output

from run_output import append_row, print_memory, start_output  # noqa: E402 (before phofo_sim: its checkout's)

CASES = ["TM5", "TE5", "TM3", "TE3"]


def check(level, which, polarization, angular_number):
    """Mesh the model that the case solves and print its unknowns and the memory of its factorization."""
    from phofo_sim.benchmarks import mie_sphere as ms

    build = ms.octant_model if which == "dilation" else ms.coated_octant_model
    model = build(level, angular_number, polarization)
    print(f"{which} {polarization}{angular_number}: {model.mesh.ne} elements")
    order = ms.OctantSettings().resolved(level)["order"]
    print_memory(model, "optics", ms.G0_CLASS[polarization], model.structure.nominal["optics"], order=order)


def main():
    """Run the cases and write each report and its rows."""
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--threads", type=int, default=os.cpu_count())
    parser.add_argument("--memory-gb", type=float, default=None)
    parser.add_argument("--level", default="smoke", choices=("smoke", "full"))
    parser.add_argument("--check-only", action="store_true")
    parser.add_argument("--only", nargs="+", choices=("dilation", "coated"), default=["dilation", "coated"])
    parser.add_argument("--cases", nargs="+", choices=CASES, default=CASES)
    args = parser.parse_args()
    path = start_output("qnm_mie", __file__, args.threads, args.memory_gb, check_only=args.check_only)

    from phofo_sim.benchmarks import mie_sphere as ms

    table = path.with_suffix(".csv")
    for which in args.only:
        run = ms.run_g0_complex if which == "dilation" else ms.run_g0_coated
        for case in args.cases:
            polarization, angular_number = case[:2], int(case[2:])
            print(f"\n=== {which} {case}, {args.level} ===", flush=True)
            try:
                if args.check_only:
                    check(args.level, which, polarization, angular_number)
                    continue
                started = time.perf_counter()
                report = run(args.level, angular_number=angular_number, polarization=polarization)
                seconds = time.perf_counter() - started
                print(report.table())
                print(f"{which} {case}: {seconds:.0f} s", flush=True)
                for comparison in report.comparisons:
                    append_row(
                        table,
                        {
                            "run": which,
                            "case": case,
                            "level": args.level,
                            "quantity": comparison.quantity,
                            "ours": comparison.ours,
                            "reference": comparison.reference,
                            "tolerance": comparison.tolerance,
                            "passed": comparison.passed,
                            "elements": report.notes.get("elements"),
                            "seconds": round(seconds, 1),
                        },
                    )
            except Exception:  # noqa: BLE001 (a failed case is reported, and the next one runs)
                traceback.print_exc()
    print(f"\nwritten: {path}")


if __name__ == "__main__":
    main()
