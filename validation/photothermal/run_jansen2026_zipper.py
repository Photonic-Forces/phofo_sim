"""Benchmark: the photothermal force on the YF4 zipper of Jansen, Kersul & Verhagen 2026 against the paper.

phofo_sim.benchmarks.jansen2026 against the paper:

1. phofo_sim.benchmarks.jansen2026.run_thermal: the thermal mode times at A = -1 against SI Fig. S5.
2. jansen2026.run: at each tether position A the optical mode, the bowing mode, g0 and the photothermal force;
   Ωτ_eff and δΓ per photon (the Fig. 2f recipe) against the paper.

The comparison of each thermal mode's force and thermo-optic coupling with the group's earlier model, in
VALIDATION.md as well, needs that model's tables, which are not public; it is not included here.

Run from the repository root::

    python validation/photothermal/run_jansen2026_zipper.py                    # smoke, A = -1, 0, +1 (7 GB)
    python validation/photothermal/run_jansen2026_zipper.py --level full --threads 16
    python validation/photothermal/run_jansen2026_zipper.py --tethers -1       # one position
    python validation/photothermal/run_jansen2026_zipper.py --level full --check-only   # sizes and memory only

Writes validation/photothermal/results/jansen2026_zipper_<arguments>_<computer>_<date>.txt (run_output.py). The
numbers are in VALIDATION.md, "Jansen 2026 zipper".
"""

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # validation/: run_output

from run_output import print_memory, start_output  # noqa: E402

from phofo_sim.benchmarks import jansen2026  # noqa: E402

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--level", default="smoke", choices=sorted(jansen2026.LEVELS))
    parser.add_argument("--tethers", type=float, nargs="*", default=[-1.0, 0.0, 1.0])
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--memory-gb", type=float, default=None)
    parser.add_argument("--check-only", action="store_true", help="print the sizes and the memory, solve nothing")
    args = parser.parse_args()
    start_output("jansen2026_zipper", __file__, args.threads, args.memory_gb, check_only=args.check_only)
    if args.check_only:
        settings = jansen2026.LEVELS[args.level]
        model = jansen2026.structure(args.tethers[0], settings["optical_holes"]).mesh(settings["preset"], quiet=True)
        print(f"A = {args.tethers[0]:+g}, {args.level}: {model.degrees_of_freedom()}")
        print_memory(model, "optics", jansen2026.BONDING, jansen2026.OPTICAL_NEAR)
        print_memory(model, "mechanics", jansen2026.MIRROR_IMAGE, jansen2026.MECHANICAL_NEAR)
        sys.exit(0)
    print(jansen2026.run_thermal(args.level).table())
    report = jansen2026.run(args.level, tethers=args.tethers, quiet=False)
    print()
    print(report.table())
