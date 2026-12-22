"""The analytic photothermal benchmarks at smoke and full level, to have their numbers from a workstation.

The analytic photothermal benchmarks, at smoke and full level, so that their numbers are on record
from a workstation too::

    phofo_sim.benchmarks.heated_bar: the static and driven temperature of a bar and its thermal modes, against
        the exact 1D solution
    phofo_sim.benchmarks.thermoelastic_damping: Q⁻¹ of three clamped beams against Lifshitz & Roukes

The rest of the analytic checks (the thermal release of a box, the static thermal displacement as a sum over
mechanical modes, a cooled string, backaction) are exact identities in the default test suite
(tests/test_thermal.py, tests/test_photothermal.py) and run in seconds anywhere.

Run from the repository root::

    python validation/photothermal/run_photothermal_analytic.py                     # smoke and full, minutes
    python validation/photothermal/run_photothermal_analytic.py --levels full --threads 16

Writes validation/photothermal/results/photothermal_analytic_<arguments>_<computer>_<date>.txt (run_output.py).
The numbers are in VALIDATION.md, "Heat against exact answers".
"""

import argparse
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # validation/: run_output

from run_output import start_output  # noqa: E402

from phofo_sim.benchmarks import heated_bar, thermoelastic_damping  # noqa: E402

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--levels", nargs="*", default=["smoke", "full"], choices=sorted(heated_bar.LEVELS))
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--memory-gb", type=float, default=None)
    args = parser.parse_args()
    start_output("photothermal_analytic", __file__, args.threads, args.memory_gb)
    for level in args.levels:
        for benchmark in (heated_bar, thermoelastic_damping):
            start = time.perf_counter()
            report = benchmark.run(level)
            print()
            print(report.table())
            print(f"({time.perf_counter() - start:.0f} s)")
            sys.stdout.flush()
