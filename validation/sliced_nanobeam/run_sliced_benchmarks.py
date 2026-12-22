"""The sliced-beam benchmarks at a level: Leijssen 2017 on its pads and La Gala 2022 on its four notches.

Leijssen 2017: the optical mode, the flexural mode and g0 (benchmarks leijssen2017). La Gala 2022: unstressed, with
the 65 and the 70 nm slit (benchmarks lagala2022). VALIDATION.md, "Leijssen 2017 sliced nanobeam" and "La Gala 2022
sliced nanobeams on notches". La Gala's stress at a level is validation/sliced_nanobeam/run_lagala_stress.py --level.

Smoke is about 2.5 minutes (Leijssen, 521k optical and 617k mechanical unknowns) and 4 minutes (La Gala, both slits)
on an office desktop; full (the medium preset) is for a workstation. Run from the repository root::

    python validation/sliced_nanobeam/run_sliced_benchmarks.py                    # smoke
    python validation/sliced_nanobeam/run_sliced_benchmarks.py --check-only --level full --threads 16 --memory-gb 100
    python validation/sliced_nanobeam/run_sliced_benchmarks.py --level full --threads 16 --memory-gb 100
    python validation/sliced_nanobeam/run_sliced_benchmarks.py --level full --only lagala --threads 16 --memory-gb 100

Writes validation/sliced_nanobeam/results/sliced_benchmarks_<arguments>_<computer>_<date>.txt (run_output.py).
"""

import argparse
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # validation/: run_output

from run_output import print_memory, start_output  # noqa: E402

from phofo_sim.benchmarks import lagala2022, leijssen2017  # noqa: E402

GAPS = (0.065, 0.070)  # µm: the two slits of La Gala's layout


def check_sizes(level, only):
    """Mesh each model and print its unknowns and the memory its factorizations will need; solve nothing.

    Parameters
    ----------
    level : {"smoke", "full"}
        The level (a key of leijssen2017.LEVELS and lagala2022.LEVELS).
    only : sequence of {"leijssen", "lagala"}
        The benchmarks to size.
    """
    if "leijssen" in only:
        model = leijssen2017.structure().mesh(leijssen2017.LEVELS[level], quiet=True)
        print(f"Leijssen 2017, {level}: {model.degrees_of_freedom()}")
        print_memory(model, "optics", leijssen2017.OPTICAL_CLASSES[0], leijssen2017.OPTICAL_NEAR)
        print_memory(model, "mechanics", leijssen2017.MECHANICAL_CLASS, leijssen2017.MECHANICAL_NEAR)
    if "lagala" in only:
        for notch in lagala2022.NOTCHES:  # the slit hardly changes the size: the 65 nm one
            model = lagala2022.structure(notch, GAPS[0]).mesh(lagala2022.LEVELS[level], quiet=True)
            label = f"La Gala 2022, {notch:g} µm notch"
            print(f"{label}, {level}: {model.degrees_of_freedom()}")
            print_memory(model, "mechanics", lagala2022.DIFFERENTIAL, lagala2022.MECHANICAL_NEAR, label="mechanics")


def run(level, only):
    """Run the benchmarks and print the table of each and the time it took.

    Parameters
    ----------
    level : {"smoke", "full"}
        The level (a key of leijssen2017.LEVELS and lagala2022.LEVELS).
    only : sequence of {"leijssen", "lagala"}
        The benchmarks to run; La Gala's with each slit of GAPS.
    """
    if "leijssen" in only:
        start = time.perf_counter()
        report = leijssen2017.run(level, quiet=False)
        print(report.table())
        print(f"   {time.perf_counter() - start:.0f} s\n")
    if "lagala" in only:
        for gap in GAPS:
            start = time.perf_counter()
            report = lagala2022.run(level, gap=gap, quiet=False)
            print(report.table())
            print(f"   {time.perf_counter() - start:.0f} s\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--level", default="smoke", choices=sorted(leijssen2017.LEVELS))
    parser.add_argument("--only", nargs="*", default=["leijssen", "lagala"], choices=["leijssen", "lagala"])
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--memory-gb", type=float, default=None)
    parser.add_argument("--check-only", action="store_true", help="print the sizes and the memory, solve nothing")
    args = parser.parse_args()
    start_output("sliced_benchmarks", __file__, args.threads, args.memory_gb, check_only=args.check_only)
    if args.check_only:
        check_sizes(args.level, args.only)
    else:
        run(args.level, args.only)
