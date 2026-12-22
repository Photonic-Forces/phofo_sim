"""The heating of Hauer et al.'s cold silicon claw (PRA 99, 053803 (2019), App. E): phofo_sim.benchmarks.hauer2019.

From 4.2 K by 6 µW on the inner face of the arc, with k and C_p growing as T³: the steady temperature along the arc
(thermal.heat, Newton along the curve, checked against Kirchhoff's transform) and the rise time τ, against the paper.

Run from the repository root::

    python validation/photothermal/run_hauer2019_claw.py                    # smoke, 20 s on an office computer
    python validation/photothermal/run_hauer2019_claw.py --level full --threads 16

Writes validation/photothermal/results/hauer2019_claw_<arguments>_<computer>_<date>.txt (run_output.py). The
numbers are in VALIDATION.md, "Hauer 2019 claw".
"""

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # validation/: run_output

from run_output import start_output  # noqa: E402

from phofo_sim.benchmarks import hauer2019  # noqa: E402

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--level", default="smoke", choices=sorted(hauer2019.LEVELS))
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--memory-gb", type=float, default=None)
    args = parser.parse_args()
    start_output("hauer2019_claw", __file__, args.threads, args.memory_gb)
    print(hauer2019.run(args.level, quiet=False).table())
