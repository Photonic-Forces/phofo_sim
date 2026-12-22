"""Weaver 2024: do the mesh and the element order move the OMC's breathing mode? The OMC alone, mechanics only.

The whole beam puts the cavity's breathing mode at 5.40 GHz at smoke, 7.1% above the measured 5.043
(VALIDATION.md, "Weaver 2024: the LiNbO3 block on MoRe"). This solves the OMC alone (`geom.nanobeam.cavity`
with `weaver2024.taper()`, Si with [100] along the beam: `weaver2024.silicon()`) in its x-, y- and z-symmetric class
on the smoke and medium meshes at orders 2 and 3, and prints the breathing mode: of the modes in 4.8-6.2 GHz, the
one with the largest share of its energy in the defect. What it gave (VALIDATION.md, same section): 5.405 to 5.408
GHz on both meshes at both orders.

Mechanics only: the optics' air and PML are meshed but not solved. Run from the repository root::

    python validation/piezo_devices/run_weaver_omc_mesh.py --check-only
    python validation/piezo_devices/run_weaver_omc_mesh.py
    python validation/piezo_devices/run_weaver_omc_mesh.py --presets medium --orders 3 --threads 16 --memory-gb 100

Writes validation/piezo_devices/results/weaver_omc_mesh_<arguments>_<computer>_<date>.txt (run_output.py).
"""

import argparse
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # validation/: run_output

from run_output import print_memory, start_output  # noqa: E402

CLASS = {"x": "symmetric", "y": "symmetric", "z": "symmetric"}
WINDOW = (4.8e9, 6.2e9)
N_MODES = 12  # modes per solve in WINDOW: the breathing mode and the next four, with room
NEAR = 5.4e9  # Hz, where the memory prediction looks: the breathing mode on the smoke mesh
MEASURED = 5.043e9  # Hz, Weaver's hybrid mode


def structure():
    """The OMC alone: Weaver's taper (`weaver2024.taper`) in Si with [100] along the beam, an octant."""
    from phofo_sim.benchmarks import weaver2024
    from phofo_sim.geom import nanobeam

    return nanobeam.cavity(weaver2024.taper(), material=weaver2024.silicon())


def run(presets, orders, check_only):
    """Mesh the OMC at each preset and solve its breathing mode at each order.

    Parameters
    ----------
    presets : sequence of str
        Mesh presets, e.g. "smoke", "medium".
    orders : sequence of int
        Element orders of the mechanics.
    check_only : bool
        Print the unknowns and the factorization's memory only.
    """
    from phofo_sim.physics import mechanics

    cavity = structure()
    rows = []
    for preset in presets:
        started = time.perf_counter()
        model = cavity.mesh(preset, quiet=True)
        print(
            f"{preset}: {model.mesh.ne:,} elements, {model.report.status_line()} "
            f"({time.perf_counter() - started:.0f} s)"
        )
        for order in orders:
            print_memory(model, "mechanics", CLASS, NEAR, label=f"mechanics, order {order}", order=order)
            if check_only:
                continue
            started = time.perf_counter()
            modes = mechanics.solve(model, window=WINDOW, n_modes=N_MODES, symmetry=CLASS, order=order, quiet=True)
            if not modes:
                print(f"  order {order}: no mode in {WINDOW[0] / 1e9:.1f}-{WINDOW[1] / 1e9:.1f} GHz", flush=True)
                continue
            shares = [cavity.selectors["defect_fraction"](model, mode) for mode in modes]
            for mode, share in sorted(zip(modes, shares, strict=True), key=lambda pair: pair[0].frequency.real):
                f, q = mode.frequency.real, abs(mode.frequency.real / (2 * mode.frequency.imag))
                print(f"    {f / 1e9:.4f} GHz, Q {q:.1e}, in the defect {share:.2f}")
            best = max(range(len(modes)), key=lambda i: shares[i])
            f = modes[best].frequency.real
            rows.append((preset, order, f, shares[best]))
            print(f"  order {order}: breathing mode {f / 1e9:.4f} GHz ({f / MEASURED - 1:+.1%} against 5.043), "
                  f"in the defect {shares[best]:.2f} ({time.perf_counter() - started:.0f} s)", flush=True)  # fmt: skip
    if rows:
        first = rows[0][2]
        print("\npreset  order  breathing mode (GHz)  against the first  against 5.043 GHz")
        for preset, order, f, _ in rows:
            print(f"{preset:7} {order:5}  {f / 1e9:20.4f}  {f / first - 1:+16.2%}  {f / MEASURED - 1:+17.1%}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--presets", nargs="*", default=["smoke", "medium"])
    parser.add_argument("--orders", type=int, nargs="*", default=[2, 3])
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--memory-gb", type=float, default=None)
    parser.add_argument("--check-only", action="store_true", help="print the sizes and the memory, solve nothing")
    args = parser.parse_args()
    start_output("weaver_omc_mesh", __file__, args.threads, args.memory_gb, check_only=args.check_only)
    run(args.presets, args.orders, args.check_only)
