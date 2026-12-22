r"""The corrugated nanobeam cell of Pennec et al., AIP Advances 1, 041901 (2011): the band-gap benchmark at a level.

The benchmark is phofo_sim.benchmarks.pennec2011, run with [100] along the beam and, beside it, [110] along the beam
(the papers do not give the orientation).

The full phononic gap against Oudich et al. 2014 (3.54-4.11 GHz) and the lower edge of Pennec's "oe" photonic gap
(0.270 a/λ); the module's docstring says what is compared and why the upper edge is not. Smoke takes seconds on any
computer; full (the "fine" preset) belongs on a workstation. Run from the repository root::

    python validation/corrugated/run_pennec2011_cell.py --level smoke
    python validation/corrugated/run_pennec2011_cell.py --check-only --level full
    python validation/corrugated/run_pennec2011_cell.py --level full --threads 16 --memory-gb 100

Writes validation/corrugated/results/pennec2011_cell_<arguments>_<computer>_<date>.txt (run_output.py). The numbers
belong to VALIDATION.md, "Pennec 2011 corrugated cell: band gaps".
"""

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # validation/: run_output

from run_output import print_memory, start_output  # noqa: E402

from phofo_sim.benchmarks import pennec2011  # noqa: E402
from phofo_sim.geom import corrugated_nanobeam  # noqa: E402

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--level", default="smoke", choices=sorted(pennec2011.LEVELS))
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--memory-gb", type=float, default=None)
    parser.add_argument("--check-only", action="store_true", help="print the sizes and the memory, solve nothing")
    args = parser.parse_args()
    start_output("pennec2011_cell", __file__, args.threads, args.memory_gb, check_only=args.check_only)
    if args.check_only:
        cell = corrugated_nanobeam.unit_cell(pennec2011.design(), "mirror", material=pennec2011.material())
        model = cell.mesh(pennec2011.LEVELS[args.level]["preset"], quiet=True)
        print(f"{args.level}: {model.degrees_of_freedom()}")
        print_memory(model, "optics", pennec2011.OPTICAL_CLASS, 0.27 * 2.99792458e8 / 0.5e-6, k="X")
        print_memory(model, "mechanics", {"y": "symmetric", "z": "symmetric"}, pennec2011.GAP_CENTRE, k="X")
    else:
        for orientation in (0.0, 45.0):
            report = pennec2011.run_unit_cell(args.level, silicon=pennec2011.material(orientation))
            print(report.table())
            print()
