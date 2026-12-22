"""The Safavi-Naeini 2014 snowflake crystal at full level.

The numbers are in VALIDATION.md, "Safavi-Naeini 2014 crystal at full level".

safavi_naeini2014.run_unit_cell("full"): the fine mesh (order 3), 8 wavevectors per leg of Γ-M-K-Γ for the optics
and 10 for the mechanics, r = 200 nm (the paper's Fig. 1) pass/fail against the paper's photonic pseudo-gap
185-235 THz (tolerance 3%) and full phononic gap 6.9-9.5 GHz (tolerance 4%: the one to check, VALIDATION.md "The
snowflake cell"; smoke is 10% high on the lower edge), and r = 210 nm (the text's radius) reported beside it.
One small rhombic cell: tens of thousands of unknowns, a few GB.

Run from the repository root::

    python validation/safavi_naeini_full/run_safavi_naeini_full.py --threads 16 --memory-gb 16

Writes validation/safavi_naeini_full/results/safavi_naeini_full_<arguments>_<computer>_<date>.txt (run_output.py).
"""

import argparse
import os
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # validation/: run_output

from run_output import start_output  # noqa: E402


def main():
    """Run the crystal benchmark at the chosen level and write its table."""
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--threads", type=int, default=os.cpu_count())
    parser.add_argument("--memory-gb", type=float, default=16.0, help="limit factorizations to this many GB")
    parser.add_argument("--level", default="full", choices=["smoke", "full"], help="smoke: a quick test of this script")
    args = parser.parse_args()
    from phofo_sim.benchmarks import safavi_naeini2014

    start_output("safavi_naeini_full", __file__, args.threads, args.memory_gb)
    print(f"Safavi-Naeini 2014 crystal, {args.level} level")
    print()
    started = time.perf_counter()
    report = safavi_naeini2014.run_unit_cell(args.level, text_radius=True)
    print(report.table())
    print(f"{time.perf_counter() - started:.0f} s")


if __name__ == "__main__":
    main()
