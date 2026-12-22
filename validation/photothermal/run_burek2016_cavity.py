"""Benchmark: the angle-etched diamond cavity of Burek et al., Optica 3, 1404 (2016), heated as in Ortiz et al. 2024.

phofo_sim.benchmarks.burek2016: the optical, flapping and swelling modes, g0 and x_zpf against Burek's simulation,
and the static heating beside Ortiz's Fig. 7 (notes). Its docstring says what is compared.

Smoke runs on an office computer in about a minute (0.3 M optical unknowns); full is for a workstation. Run from
the repository root::

    python validation/photothermal/run_burek2016_cavity.py --check-only --level full   # sizes, memory
    python validation/photothermal/run_burek2016_cavity.py --level smoke --threads 16
    python validation/photothermal/run_burek2016_cavity.py --level full --threads 16 --memory-gb 100

Writes validation/photothermal/results/burek2016_cavity_<arguments>_<computer>_<date>.txt (run_output.py).
The numbers are in VALIDATION.md, "Burek 2016 diamond crystal".
"""

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # validation/: run_output

from run_output import print_memory, start_output  # noqa: E402

from phofo_sim.benchmarks import burek2016  # noqa: E402

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--level", default="smoke", choices=sorted(burek2016.LEVELS))
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--memory-gb", type=float, default=None)
    parser.add_argument("--check-only", action="store_true", help="print the sizes and the memory, solve nothing")
    parser.add_argument("--no-heat", action="store_true", help="leave out the static heating")
    args = parser.parse_args()
    start_output("burek2016_cavity", __file__, args.threads, args.memory_gb, check_only=args.check_only)
    if args.check_only:
        model = burek2016.meshed(args.level)
        print(f"{args.level}: {model.degrees_of_freedom()}")
        print_memory(model, "optics", burek2016.OPTICAL_CLASS[0], burek2016.OPTICAL_NEAR)
        print_memory(model, "mechanics", burek2016.MECHANICAL_CLASS, burek2016.MODES["swelling"])
    else:
        report = burek2016.run(args.level, quiet=False, with_heat=not args.no_heat)
        print(report.table())
