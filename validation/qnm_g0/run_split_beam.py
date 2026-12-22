"""The split beam of Primo et al. 2020, Fig. 3, against their simulation (VALIDATION.md, "Primo 2020 split beam").

For each offset of the halves along z: the cavity's optical mode (class y: pec, near Primo's frequency for that
offset), the moving half's first cantilever mode (y: symmetric, near 7.16 MHz), and g0(..., dissipative=True). Out:
G_ω and G_κ = g_omega / x_zpf and g_kappa / x_zpf in GHz/nm beside Primo's (reference/primo2020_fig3.csv), with Q,
f_m and m_eff. x_zpf is that of the point that moves most, as Primo's (dispmax): the cantilever's tip, at the slot.

Signs: phofo_sim's g0 is +dω/dx and g_kappa = +dκ/dx·x_zpf; Primo plots G_ω = Re(g/x_zpf), G_κ = -2 Im(g/x_zpf)
with their conventions, and the sign of x (which way the tip moves) is the eigensolver's in both. So the table
compares |G_ω|, and G_κ / G_ω, whose sign does not depend on x.

Beside them, the rigid shift: g0 again with the moving half moved by +z as a whole (the offset grows), so that G is
dω/d(offset) and dκ/d(offset), signs included, set beside the slopes of Primo's own f_opt and f_opt / Q over the
offset (a cubic fit over their 21 offsets). That compares g0 with their finite differences, apart from their
perturbation formula and their cantilever's mode shape (linear elements: 7.16 MHz where the converged one is 6.9).

Sizes (11 December 2026, the office desktop, meshing only): at smoke with grading 0.6 and Coarsening() 75k elements,
0.76 million optical unknowns at order 2 and 1.9 million at order 3; plain smoke 175k elements, 1.7 and 4.4 million.
Not for the desktop. Run --check-only first.

Run from the repository root::

    python validation/qnm_g0/run_split_beam.py --check-only --threads 16
    python validation/qnm_g0/run_split_beam.py --threads 16 --offsets 0 50 100
    python validation/qnm_g0/run_split_beam.py --threads 16 --preset medium --order 3 --offsets 50

The model, its silicon and the choice of the modes are phofo_sim.benchmarks.primo2020's. Writes
validation/qnm_g0/results/qnm_split_<arguments>_<computer>_<date>.txt (run_output.py) and .csv, a row per offset
as it ends.
"""

import argparse
import csv
import os
import sys
import time
import traceback
import warnings
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # validation/: run_output

from run_output import append_row, print_memory, start_output  # noqa: E402 (before phofo_sim: its checkout's)

REFERENCE = Path(__file__).resolve().parent / "reference" / "primo2020_fig3.csv"


def reference():
    """Primo's values by offset (nm)."""
    rows = list(csv.DictReader(line for line in open(REFERENCE, encoding="utf-8") if not line.startswith("#")))
    return {round(float(r["offset_nm"]), 3): {k: float(v) for k, v in r.items()} for r in rows}


def offset_slopes(published, offset_nm):
    """Primo's own finite differences: the slopes of their f_opt and f_opt / Q over the offset at `offset_nm`, from
    a cubic fit over all their offsets (their frequencies are rounded to 1 GHz), in GHz/nm."""
    offsets = np.array(sorted(published))
    f = np.array([published[o]["f_opt_THz"] * 1e3 for o in offsets])
    kappa = f / np.array([published[o]["Q"] for o in offsets])
    return tuple(float(np.polyval(np.polyder(np.polyfit(offsets, y, 3)), offset_nm)) for y in (f, kappa))


def main():
    """Mesh, solve and couple each offset; one .csv row per offset."""
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--threads", type=int, default=os.cpu_count())
    parser.add_argument("--memory-gb", type=float, default=None)
    parser.add_argument("--check-only", action="store_true")
    parser.add_argument("--offsets", type=float, nargs="+", default=[0, 25, 50, 75, 100], help="nm")
    parser.add_argument("--preset", default="smoke")
    parser.add_argument("--order", type=int, default=3)
    parser.add_argument("--grading", type=float, default=0.6)
    parser.add_argument("--no-coarsening", action="store_true")
    parser.add_argument("--air", type=float, default=1.0, help="µm beside, above and below the beams")
    parser.add_argument("--pml-size", type=float, default=0.17, help="µm: the largest element in the PML")
    parser.add_argument("--optical-modes", type=int, default=4)
    args = parser.parse_args()
    path = start_output("qnm_split", __file__, args.threads, args.memory_gb, check_only=args.check_only)

    import phofo_sim as ps
    from phofo_sim.benchmarks import primo2020
    from phofo_sim.mesh.measurements import pml_attenuation, pml_resolution
    from phofo_sim.physics.optomechanics.g0 import g0

    published = reference()
    table = path.with_suffix(".csv")
    options = {"grading": args.grading}
    if not args.no_coarsening:
        options["coarsening"] = ps.Coarsening()
    for offset_nm in args.offsets:
        print(f"\n=== offset {offset_nm:g} nm ===", flush=True)
        try:
            structure = primo2020.split_structure(offset_nm * 1e-3, air=args.air, pml_size=args.pml_size)
            started = time.perf_counter()
            model = structure.mesh(args.preset, quiet=True, **options)
            guess = primo2020.split_optical_guess(offset_nm * 1e-3)
            print(f"{model.mesh.ne:,} elements in {time.perf_counter() - started:.0f} s")
            print(
                f"PML: 2 k Im(a) d = {pml_attenuation(model, 'optics', guess):.1f} (12 needed), "
                f"k Im(a) h = {pml_resolution(model, 'optics', guess):.2f} (1.5 at most)"
            )
            if args.check_only:
                print_memory(model, "optics", primo2020.SPLIT_OPTICS, guess, order=args.order)
                print_memory(
                    model, "mechanics", primo2020.CANTILEVER, primo2020.SPLIT_MECHANICAL_NEAR, order=args.order
                )
                continue
            started = time.perf_counter()
            light, sound = primo2020.split_modes(
                model, guess, order=args.order, n_modes=args.optical_modes, quiet=False
            )
            solved = time.perf_counter() - started
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                coupling = g0(light, sound, quiet=True, dissipative=True)
            for warning in caught:
                print(f"  warning: {warning.message}")
            row = coupling[0]
            per_nm = 1 / row["x_zpf"] / (2 * np.pi) / 1e18  # rad/s per zero-point amplitude -> GHz/nm
            g_omega, g_kappa = row["g_omega"] * per_nm, row["g_kappa"] * per_nm
            # The moving half shifted rigidly by +z (the offset grows): G is then dω/d(offset) itself, sign included,
            # to set beside the slopes of Primo's own frequencies over the offset.
            for component, value in zip(sound[0].field.components, (0.0, 0.0, 1.0)):
                component.Set(value, definedon=model.mesh.Materials("si"))
            rigid = g0(light, sound, quiet=True, dissipative=True)[0]
            per_nm = 1 / rigid["x_zpf"] / (2 * np.pi) / 1e18
            slope_omega, slope_kappa = offset_slopes(published, offset_nm)
            primo = published.get(round(offset_nm, 3), {})
            result = {
                "offset_nm": offset_nm,
                "preset": args.preset,
                "order": args.order,
                "air": args.air,
                "elements": model.mesh.ne,
                "f_opt_THz": light[0].frequency.real / 1e12,
                "Q": light[0].Q,
                "f_m_MHz": sound[0].frequency.real / 1e6,
                "m_eff_pg": row["effective_mass"] * 1e15,
                "G_omega": g_omega,
                "G_kappa": g_kappa,
                "kappa_over_omega": g_kappa / g_omega,
                "phase_ambiguity": row.get("phase_ambiguity"),
                "primo_f_opt_THz": primo.get("f_opt_THz"),
                "primo_Q": primo.get("Q"),
                "primo_G_omega": primo.get("G_omega_QNM"),
                "primo_G_kappa": primo.get("G_kappa_QNM"),
                "primo_kappa_over_omega": primo["G_kappa_QNM"] / primo["G_omega_QNM"] if primo else None,
                "G_omega_rigid": rigid["g_omega"] * per_nm,
                "G_kappa_rigid": rigid["g_kappa"] * per_nm,
                "primo_slope_omega": slope_omega,
                "primo_slope_kappa": slope_kappa,
                "seconds": round(time.perf_counter() - started, 1),
                "solve_seconds": round(solved, 1),
            }
            for key, value in result.items():
                print(f"  {key}: {value:.6g}" if isinstance(value, float) else f"  {key}: {value}")
            append_row(table, result)
        except Exception:  # noqa: BLE001 (a failed offset is reported, and the next one runs)
            traceback.print_exc()
    print(f"\nwritten: {path}")


if __name__ == "__main__":
    main()
