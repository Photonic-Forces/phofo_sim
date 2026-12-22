"""What could close the Ren 2020 g0 gap: an experiment, 13 November 2026.

The group's earlier model gives the Ren 2020 cavity g0 = 1084 kHz (PE 401), and the group's earlier code 1079 kHz; the
paper's simulation gives 1.4 MHz (-23%). Mesh and solver are ruled out (BENCHMARK_DATA.md, Ren 2020). This script
changes one input at a time on a cut-down Ren 2020 cavity,
`snowflake.cavity(published("Ren2020").replace(rows=2, right_cells=2))`, and reports f_o, the main mechanical mode,
g0 with its MB and PE parts, and sqrt(sum g0^2) over the mechanical modes within 200 MHz of the main one:

- the slot ho - hi at the back of the defect C-hole: 60 nm (and 55 nm), the bound Ren's thesis says the
  optimizer's optima sit on, against the 66.2 nm of the digitized design, by a longer pad (hi) or a shorter
  C (ho)
- the gap lWav and the strip hCell, measured on the paper's Fig. 1d (+-10 nm)
- every length except t scaled by 0.991 (the optimizer's last step; it moves f_o to about 194 THz)
- the C-hole fillets (not published)
- the photoelastic set

The cavity has 2 snowflake rows and 2 mirror cells (Q_o about 3e3), the mesh is coarse (smoke, curvature_safety 1,
grading 0.6, about 72k elements), and the optics use HCurl type1 in the x PEC class (where the fundamental is):
only the shifts between cases are meant. About 1 minute and 5 GB per case. The numbers are in VALIDATION.md,
"What could close the Ren 2020 g0 gap".

Run from the repository root::

    python validation/ren2020_inputs/run_ren2020_inputs.py

type1 is switched on by replacing HCurl in phofo_sim's optical forms for this process only. Each case runs in a
process of its own (the memory goes back between cases). Writes
validation/ren2020_inputs/results/ren2020_inputs_<arguments>_<computer>_<date>.txt (run_output.py), with each
case's tables, and the summary table at the end.
"""

import argparse
import math
import platform
import subprocess
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # validation/: run_output

from run_output import start_output  # noqa: E402

ROWS, MIRROR_CELLS = 2, 2
MESH = dict(curvature_safety=1.0, grading=0.6)
NEAR_OPTICS = 192.2e12  # the group's beam25
MECHANICAL_WINDOW = (9.2e9, 10.5e9)  # down to 9.2 GHz: a longer pad lowers the breathing mode by up to 0.5 GHz
RSS_WINDOW = 0.2  # GHz


def cases():
    """The cases: the cut-down base cavity and one changed input at a time.

    Returns
    -------
    dict of str to tuple
        By case name, (design, material): the snowflake cavity design and the Silicon material, or None for the
        default material.
    """
    from dataclasses import replace

    from phofo_sim.geom import snowflake
    from phofo_sim.geom.snowflake_designs import CHole
    from phofo_sim.materials import Silicon

    base = snowflake.published("Ren2020").replace(rows=ROWS, right_cells=MIRROR_CELLS)
    d = base.defect

    def scaled(design, s):
        c = design.crystal
        crystal = c.replace(
            lattice=c.lattice * s,
            radius=c.radius * s,
            width=c.width * s,
            tip_fillet=c.tip_fillet * s,
            notch_fillet=c.notch_fillet * s,
        )
        hole = lambda h: CHole(*(v * s for v in (h.pad_width, h.pad_length, h.arm_width, h.arm_length)))  # noqa: E731
        return design.replace(
            crystal=crystal,
            period=design.period * s,
            strip=design.strip * s,
            gap=design.gap * s,
            defect=hole(design.defect),
            right=hole(design.right),
            convex_fillet=design.convex_fillet * s,
            concave_fillet=design.concave_fillet * s,
        )

    # a CHole copies arm_length into arm_length_right when it is made: replace both, or the C-hole is asymmetric
    return {
        "base": (base, None),
        "slot 60 nm by ho (lArm 174.2 -> 168.0)": (
            base.replace(defect=replace(d, arm_length=0.1680, arm_length_right=0.1680)),
            None,
        ),
        "slot 60 nm by hi (lPad 108 -> 114.2)": (base.replace(defect=replace(d, pad_length=0.1142)), None),
        "slot 55 nm by hi (lPad 108 -> 119.2)": (base.replace(defect=replace(d, pad_length=0.1192)), None),
        "gap lWav 165 nm (for 175)": (base.replace(gap=0.165), None),
        "gap lWav 185 nm (for 175)": (base.replace(gap=0.185), None),
        "strip hCell 699 nm (for 709)": (base.replace(strip=0.699), None),
        "strip hCell 719 nm (for 709)": (base.replace(strip=0.719), None),
        "every length but t scaled by 0.991": (scaled(base, 0.991), None),
        "C-hole convex fillet 25 nm (for 36.1)": (base.replace(convex_fillet=0.025), None),
        "C-hole concave fillet 15 nm (for 25)": (base.replace(concave_fillet=0.015), None),
        "photoelastic 1550_combined": (base, Silicon(photoelastic="1550_combined")),
        "photoelastic biegelsen1975_1550": (base, Silicon(photoelastic="biegelsen1975_1550")),
    }


def run_case(name, threads):
    """Solve one case and print its tables and a RESULT line: f_o f_m g0 MB PE rss.

    The RESULT line gives the frequencies in Hz and g0, its MB and PE parts and rss as g/2π in Hz.

    Parameters
    ----------
    name : str
        A key of `cases`.
    threads : int
        The number of threads.
    """
    import importlib

    import numpy as np

    import phofo_sim as ps
    from phofo_sim import mechanics, optics
    from phofo_sim.geom import snowflake
    from phofo_sim.physics.optomechanics import g0
    from phofo_sim.results.coupling import CouplingTable

    ps.limit_threads(threads)
    forms = importlib.import_module("phofo_sim.physics.optics.forms")
    full = forms.HCurl
    forms.HCurl = lambda *a, **k: full(*a, type1=True, **k)

    design, material = cases()[name]
    started = time.perf_counter()
    model = snowflake.cavity(design, material=material).mesh("smoke", quiet=True, **MESH)
    print(f"{model.mesh.ne:,} elements; {model.report.status_line()}")
    optical = optics.solve(
        model, near=NEAR_OPTICS, n_modes=6, symmetry={"x": "pec", "y": "pec", "z": "pmc"}, quiet=True
    )
    print(optical.table())
    candidates = optical.select(q_min=1e3, envelope_order=0, defect_fraction=(0.5, 1.0))
    if not len(candidates):
        print("NO confined fundamental optical mode: taking the highest Q")
        candidates = optical
    best = int(np.argmax(candidates.quality_factors))
    mode = candidates[best : best + 1]
    mechanical = mechanics.solve(
        model,
        window=MECHANICAL_WINDOW,
        n_modes=24,
        symmetry={"x": "symmetric", "y": "symmetric", "z": "symmetric"},
        quiet=True,
    )
    print(mechanical.table())
    coupling = g0(mode, mechanical, quiet=True)
    print(coupling.table())
    rows = list(coupling.rows)
    main = max(rows, key=CouplingTable.g0)
    f_main = main["mechanical_frequency"].real
    rss = math.sqrt(
        sum(CouplingTable.g0(r) ** 2 for r in rows if abs(r["mechanical_frequency"].real - f_main) <= RSS_WINDOW * 1e9)
    )
    f_o = mode.frequencies[0].real
    mb, pe = (abs(main[key]) / (2 * np.pi) for key in ("g_mb", "g_pe"))  # same sign in every case here
    print(f"RESULT {f_o:.6e} {f_main:.6e} {CouplingTable.g0(main):.6e} {mb:.6e} {pe:.6e} {rss:.6e}")
    print(f"{time.perf_counter() - started:.0f} s")


def main():
    """Run each case in a process of its own (or, with --case, one case here) and write the tables and the summary."""
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--computer", default=platform.node().split(".")[0], help="name in the output file")
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--case", help=argparse.SUPPRESS)  # one case, in a process of its own
    args = parser.parse_args()
    if args.case:
        run_case(args.case, args.threads)
        return

    start_output("ren2020_inputs", __file__, args.threads, computer=args.computer)
    print("Ren 2020 inputs on a cut-down cavity")
    print(
        f"{ROWS} rows, {MIRROR_CELLS} mirror cells, smoke, {MESH}, HCurl type1, optics x PEC; mechanics "
        f"{MECHANICAL_WINDOW[0] / 1e9:g}-{MECHANICAL_WINDOW[1] / 1e9:g} GHz, symmetric"
    )
    results = {}
    started = time.perf_counter()
    for name in cases():
        print(f"\n== {name}")
        case_started = time.perf_counter()
        run = subprocess.run(
            [sys.executable, "-W", "ignore", __file__, "--case", name, "--threads", str(args.threads)],
            capture_output=True,
            text=True,
        )
        print(run.stdout.rstrip())  # the case's tables and its RESULT line
        result = [line for line in run.stdout.splitlines() if line.startswith("RESULT")]
        if result:
            results[name] = [float(v) for v in result[0].split()[1:]]
        else:
            print(run.stderr.rstrip())  # its traceback
            print(
                f"   FAILED after {time.perf_counter() - case_started:.0f} s: "
                + (run.stderr.strip().splitlines() or ["?"])[-1]
            )
    summary = [
        "",
        "== summary (kHz; rss: sqrt(sum g0^2) within 200 MHz of the main mode)",
        f"{'case':<42} {'f_o THz':>8} {'f_m GHz':>8} {'g0':>7} {'MB':>6} {'PE':>6} {'rss':>7} "
        f"{'g0':>7} {'rss':>7} {'f_m MHz':>8}",
    ]
    base = results.get("base")
    for name, (f_o, f_m, g, mb, pe, rss) in results.items():
        change = (
            (f"{100 * (g / base[2] - 1):>+6.1f}% {100 * (rss / base[5] - 1):>+6.1f}% {(f_m - base[1]) / 1e6:>+8.0f}")
            if base
            else ""
        )
        summary.append(
            f"{name:<42} {f_o / 1e12:>8.3f} {f_m / 1e9:>8.4f} {g / 1e3:>7.1f} {mb / 1e3:>6.1f} "
            f"{pe / 1e3:>6.1f} {rss / 1e3:>7.1f} {change}"
        )
    if base:
        doubled = base[3] + 2 * base[4]
        summary.append(
            f"{'base with g_PE doubled (MB + 2 PE)':<42} {'':>8} {'':>8} {doubled / 1e3:>7.1f} "
            f"{'':>6} {'':>6} {'':>7} {100 * (doubled / base[2] - 1):>+6.1f}%"
        )
    summary.append(f"\n{time.perf_counter() - started:.0f} s")
    print("\n".join(summary))


if __name__ == "__main__":
    main()
