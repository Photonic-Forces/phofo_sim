"""The ring beside an absorber of Primo et al. 2020, Fig. 2, against their simulation.

The numbers are in VALIDATION.md, "Primo 2020 ring beside an absorber".

For each gap between the GaAs ring and the doped GaAs ring: the whispering-gallery mode (m = 35, near 200 THz,
the mode with most of its energy in the ring), the ring's breathing mode (4.09 GHz), and g0(..., dissipative=True).
The model, its materials and the choice of the modes are phofo_sim.benchmarks.primo2020's. The absorber's
ε = 3.46² + iσ/(ε₀ω) is taken at Primo's optical frequency for that gap (199.99 to 202.68 THz), as their model has
it; until 13 December 2026 it was taken at 200 THz for every gap, which lowered Q by up to 0.5% (150 nm).
Out: g_ω and g_κ of the moving boundary and the photoelastic term, with the dispersion term of the absorber in the
denominator and without it, beside Primo's moving-mesh finite differences (MM) and their QNM values
(reference/primo2020_fig2.csv).

Signs. phofo_sim: g̃ = dω̃/dx x_zpf with ω̃ = ω - iκ/2 (e^{-iωt}); g_omega = Re g̃, g_kappa = -2 Im g̃ = dκ/dx x_zpf.
Primo (e^{iωt}): g_ω = -Re g0, g_κ = 2 Im g0 with g0 = dω̃/dx x_zpf, ω̃ = ω + iκ/2. For the same x:
g_omega = -g_ω, g_kappa = g_κ. The sign of x is each eigensolver's own, so Primo's values are multiplied by
s = ±1, the sign that makes the photoelastic g_ω (the largest number) agree; the same s for every column.

Sizes (12 December 2026, the office desktop): smoke, order 2, 4.8k elements, 44k optical unknowns, 0.4 GB; a gap
in under a minute.

Run from the repository root::

    python validation/qnm_g0/run_ring_absorber.py --threads 4
    python validation/qnm_g0/run_ring_absorber.py --threads 4 --preset coarse --order 3 --every 1

Writes validation/qnm_g0/results/qnm_ring_<arguments>_<computer>_<date>.txt (run_output.py) and .csv, a row per
gap as it ends.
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

REFERENCE = Path(__file__).resolve().parent / "reference" / "primo2020_fig2.csv"
KHZ = 1 / (2 * np.pi) / 1e3


def reference():
    """Primo's rows, in gap order."""
    lines = [line for line in open(REFERENCE, encoding="utf-8") if not line.startswith("#")]
    return [{k: float(v) for k, v in row.items()} for row in csv.DictReader(lines)]


def main():
    """Mesh, solve and couple each gap; one .csv row per gap."""
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--threads", type=int, default=os.cpu_count())
    parser.add_argument("--memory-gb", type=float, default=None)
    parser.add_argument("--check-only", action="store_true")
    parser.add_argument("--preset", default="smoke")
    parser.add_argument("--order", type=int, default=2)
    parser.add_argument("--every", type=int, default=7, help="every n-th of Primo's 50 gaps (and the last)")
    parser.add_argument("--gaps", type=float, nargs="+", default=None,
                        help="nm, instead of Primo's; each is set beside Primo's nearest gap (primo_gap_nm)")  # fmt: skip
    args = parser.parse_args()
    path = start_output("qnm_ring", __file__, args.threads, args.memory_gb, check_only=args.check_only)

    from phofo_sim.benchmarks import primo2020
    from phofo_sim.physics.optomechanics.g0 import g0

    published = reference()
    if args.gaps:
        rows = [(g, min(published, key=lambda r, g=g: abs(r["gap_nm"] - g))) for g in args.gaps]
    else:
        chosen = published[:: args.every] + ([published[-1]] if (len(published) - 1) % args.every else [])
        rows = [(r["gap_nm"], r) for r in chosen]
    table = path.with_suffix(".csv")
    for gap_nm, primo in rows:
        print(f"\n=== gap {gap_nm:.4g} nm ===", flush=True)
        if abs(primo["gap_nm"] - gap_nm) > 0.05:
            print(f"  not one of Primo's gaps: set beside their {primo['gap_nm']:.4g} nm")
        try:
            started = time.perf_counter()
            near = primo["f_opt_THz"] * 1e12
            model = primo2020.ring_structure(gap_nm * 1e-3, frequency=near).mesh(args.preset, quiet=True)
            print(f"{model.mesh.ne:,} elements in {time.perf_counter() - started:.0f} s")
            if args.check_only:
                print_memory(model, "optics", primo2020.WHISPERING, near, order=args.order)
                print_memory(model, "mechanics", primo2020.BREATHING, primo2020.RING_MECHANICAL_NEAR, order=args.order)
                continue
            light, sound = primo2020.ring_modes(model, near, order=args.order, quiet=False)
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                row = g0(light, sound, quiet=True, dissipative=True)[0]
            for warning in caught:
                print(f"  warning: {str(warning.message)[:200]}")
            share = row["dispersion_share"]
            ours = {}
            for term, key in (("MB", "g_mb_qnm"), ("PE", "g_pe_qnm")):
                for label, g in (("", row[key]), ("_nodisp", row[key] / (1 - share))):
                    ours[f"g_omega_{term}{label}"] = g.real * KHZ
                    ours[f"g_kappa_{term}{label}"] = -2 * g.imag * KHZ
            sign = float(np.sign(ours["g_omega_PE"] / -primo["g_omega_PE_MM"]))
            result = {
                "gap_nm": gap_nm,
                "primo_gap_nm": primo["gap_nm"],
                "preset": args.preset,
                "order": args.order,
                "elements": model.mesh.ne,
                "f_opt_THz": light[0].frequency.real / 1e12,
                "Q": light[0].Q,
                "f_m_GHz": sound[0].frequency.real / 1e9,
                "m_eff_pg": row["effective_mass"] * 1e15,
                "x_zpf_fm": row["x_zpf"] * 1e15,
                **ours,
                "g_omega_MB_surface": row["g_mb_surface_qnm"].real * KHZ,
                "g_kappa_MB_surface": -2 * row["g_mb_surface_qnm"].imag * KHZ,
                "dispersion_share_real": share.real,
                "dispersion_share_imag": share.imag,
                "sign": sign,
                "primo_f_opt_THz": primo["f_opt_THz"],
                "primo_Q": primo["Q"],
            }
            for term in ("MB", "PE"):
                for kind in ("MM", "QNM"):
                    result[f"primo_g_omega_{term}_{kind}"] = -sign * primo[f"g_omega_{term}_{kind}"]
                    result[f"primo_g_kappa_{term}_{kind}"] = sign * primo[f"g_kappa_{term}_{kind}"]
            for term in ("MB", "PE"):
                for part in ("omega", "kappa"):
                    reference_value = result[f"primo_g_{part}_{term}_MM"]
                    for label in ("", "_nodisp"):
                        result[f"error_{part}_{term}{label}"] = result[f"g_{part}_{term}{label}"] / reference_value - 1
            result["seconds"] = round(time.perf_counter() - started, 1)
            for key, value in result.items():
                print(f"  {key}: {value:.6g}" if isinstance(value, float) else f"  {key}: {value}")
            append_row(table, result)
        except Exception:  # noqa: BLE001 (a failed gap is reported, and the next one runs)
            traceback.print_exc()
    print(f"\nwritten: {path}")


if __name__ == "__main__":
    main()
