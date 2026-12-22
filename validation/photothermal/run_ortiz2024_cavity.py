"""Benchmark: static heating of the Si optomechanical crystal of Ortiz et al., PRA 109, 023504 (2024).

phofo_sim.benchmarks.ortiz2024, against their Fig. 7 slopes and the g0
of Table I.

In conducting air (the paper's model) and in vacuum; the benchmark's docstring says what is compared.

Not for an office computer: the optics alone factorizes in 13 GB at smoke (1 µm of air) and more at full (the
paper's 2.17 µm of air). Run it on a workstation, from the repository root::

    python validation/photothermal/run_ortiz2024_cavity.py --check-only          # the sizes and the predicted memory
    python validation/photothermal/run_ortiz2024_cavity.py --level smoke --threads 16
    python validation/photothermal/run_ortiz2024_cavity.py --level full --threads 16 --memory-gb 100

Writes validation/photothermal/results/ortiz2024_cavity_<arguments>_<computer>_<date>.txt (run_output.py). The
numbers are in VALIDATION.md, "Ortiz 2024 crystal".
"""

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # validation/: run_output

from run_output import print_memory, start_output  # noqa: E402

from phofo_sim.benchmarks import ortiz2024  # noqa: E402

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--level", default="smoke", choices=sorted(ortiz2024.LEVELS))
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--memory-gb", type=float, default=None)
    parser.add_argument("--check-only", action="store_true", help="print the sizes and the memory, solve nothing")
    parser.add_argument("--no-g0", action="store_true", help="leave out the mechanics and g0")
    args = parser.parse_args()
    start_output("ortiz2024_cavity", __file__, args.threads, args.memory_gb, check_only=args.check_only)
    settings = ortiz2024.LEVELS[args.level]
    if args.check_only:
        for conducts in (True, False):
            model = ortiz2024.structure(conducts, settings["air"]).mesh(settings["preset"], quiet=True)
            print(f"air conducts {conducts}, {args.level}: {model.degrees_of_freedom()}")
            print_memory(model, "optics", ortiz2024.OPTICAL_CLASSES[0], ortiz2024.OPTICAL_NEAR)
    else:
        report = ortiz2024.run(args.level, quiet=False, with_g0=not args.no_g0)
        print(report.table())
