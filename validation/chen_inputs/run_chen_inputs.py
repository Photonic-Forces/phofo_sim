"""Which model inputs move the Chen 2026 cavity towards the paper's simulation: an experiment, 13 November 2026.

phofo_sim and the group's earlier model agree on the Chen 2026 cavity (f_o +0.02%, f_m +4.8 MHz, g0 -0.1% against
beam25), and both differ from the paper (195.02 THz, 10.18 GHz, 997 kHz) by f_o -0.5%, f_m +0.3%, g0 -1.1%. The
paper does not give its material constants, and two parts of the builder's geometry are a reading of its Fig. S1a
(which corners get r1 = 40 and r2 = 25 nm, and which half of the nearest snowflakes is stretched). This script
changes one input at a time on the defect unit cell, `snowflake.unit_cell(design, "defect")` with 3 rows, and
reports the shift of the optical band edge at X (y PEC, z PMC: the strip mode the cavity's optical mode comes
from) and of the mechanical band at Γ (symmetric in y and z: the guided band of the breathing mode).

The mesh is coarse (smoke, curvature_safety 1, grading 0.6, about 12k elements) and the optics use HCurl type1:
only the shifts between cases are meant. A unit cell gives no g0. Seconds per case, on any computer. The numbers
are in VALIDATION.md, "Which inputs move Chen 2026 towards the paper".

Run from the repository root::

    python validation/chen_inputs/run_chen_inputs.py

type1 is switched on by replacing HCurl in phofo_sim's optical forms for this process only. Writes
validation/chen_inputs/results/chen_inputs_<arguments>_<computer>_<stamp>.txt (run_output.py).
"""

import argparse
import importlib
import platform
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # validation/: run_output

from run_output import start_output  # noqa: E402

ROWS = 3
MESH = dict(curvature_safety=1.0, grading=0.6)
OPTICAL_WINDOW = (180e12, 212e12)
MECHANICAL_WINDOW = (9.6e9, 10.9e9)


def frequencies(bands):
    """The frequencies of all symmetry classes of a band solve, sorted.

    Parameters
    ----------
    bands : Bands
        The bands at one wavevector.

    Returns
    -------
    ndarray of float
        The frequencies of every class, in Hz, in ascending order.
    """
    return np.sort(np.concatenate([np.ravel(bands.frequencies(label)) for label in bands.labels]))


def cases():
    """The cases: the base design and one changed input at a time.

    Returns
    -------
    list of tuple
        One (name, design, material, optics, mechanics) per case: the name in the report, the snowflake design, the
        Silicon material, and whether to solve the optical and the mechanical band.
    """
    from phofo_sim.geom import snowflake
    from phofo_sim.materials import Silicon
    from phofo_sim.materials.silicon import silicon_elastic_constants

    # the base these runs vary: 40 nm, the C-hole convex fillet of published("Chen2026") until 13 November
    base = snowflake.published("Chen2026").replace(rows=ROWS, convex_fillet=0.040)
    crystal = base.crystal
    # (name, design, material, optics, mechanics)
    return [
        ("base", base, Silicon(), True, True),
        ("n 3.449 (Frey below 20 K, for 3.4788)", base, Silicon(permittivity=3.449**2), True, False),
        ("slab 245 nm (for 250)", base.replace(crystal=crystal.replace(thickness=0.245)), Silicon(), True, True),
        ("C_ij at 4 K (Hall)", base, Silicon(stiffness=silicon_elastic_constants(4.0)), False, True),
        ("no stretch (1.0, for 1.2)", base.replace(stretch=1.0), Silicon(), True, True),
        (
            "snowflake tip fillet 25 nm (for 40)",
            base.replace(crystal=crystal.replace(tip_fillet=0.025)),
            Silicon(),
            True,
            True,
        ),
        ("C-hole convex fillet 32.5 nm (for 40)", base.replace(convex_fillet=0.0325), Silicon(), True, True),
        ("C-hole convex fillet 25 nm (for 40)", base.replace(convex_fillet=0.025), Silicon(), True, True),
        (
            "C-hole fillets swapped (convex 25, concave 40)",
            base.replace(convex_fillet=0.025, concave_fillet=0.040),
            Silicon(),
            True,
            True,
        ),
    ]


def main():
    """Solve the defect cell for each case and write the band shifts against the base case."""
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--computer", default=platform.node().split(".")[0], help="name in the output file")
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()

    from phofo_sim import bloch
    from phofo_sim.geom import snowflake

    forms = importlib.import_module("phofo_sim.physics.optics.forms")
    full = forms.HCurl
    forms.HCurl = lambda *a, **k: full(*a, type1=True, **k)

    start_output("chen_inputs", __file__, args.threads, computer=args.computer)
    print("Chen 2026 inputs on the defect cell")
    print(f"{ROWS} rows, smoke, {MESH}, HCurl type1; optics y PEC at X, mechanics symmetric at Γ\n")
    print(f"{'case':<48} {'elements':>9} {'f_o (THz)':>10} {'shift':>8} {'f_m (GHz)':>10} {'shift':>8}")
    started = time.perf_counter()
    reference = {}
    try:
        for name, design, material, optics, mechanics in cases():
            model = snowflake.unit_cell(design, "defect", material=material).mesh("smoke", quiet=True, **MESH)
            row = {}
            if optics:
                bands = bloch.solve(
                    model, k="X", physics="optics", symmetry={"y": "pec", "z": "pmc"}, window=OPTICAL_WINDOW, quiet=True
                )
                row["o"] = frequencies(bands)
            if mechanics:
                bands = bloch.solve(
                    model,
                    k="Γ",
                    physics="mechanics",
                    symmetry={"y": "symmetric", "z": "symmetric"},
                    window=MECHANICAL_WINDOW,
                    quiet=True,
                )
                row["m"] = frequencies(bands)
            if name == "base":
                reference = {key: values[0] for key, values in row.items()}

            def column(key, scale):
                if key not in row:
                    return f"{'':>10} {'':>8}"
                f = row[key][np.argmin(abs(row[key] - reference[key]))]  # the band nearest the base case's
                return f"{f / scale:>10.4f} {100 * (f / reference[key] - 1):>+7.2f}%"

            print(f"{name:<48} {model.mesh.ne:>9,} {column('o', 1e12)} {column('m', 1e9)}")
            extra = {key: values for key, values in row.items() if len(values) > 1}
            for key, values in extra.items():
                print(f"{'':<48} all {key}: " + ", ".join(f"{v / (1e12 if key == 'o' else 1e9):.4f}" for v in values))
    finally:
        print(f"\n{time.perf_counter() - started:.0f} s")


if __name__ == "__main__":
    main()
