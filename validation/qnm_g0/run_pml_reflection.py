"""What g_κ needs: the PML's reflection against the dissipative coupling of the Mie sphere.

The dilation of the Mie sphere has dκ/κ = -1 exactly. On the desktop (11 December 2026, VALIDATION.md "Complex coupling:
what g_κ needs") its error came out set by the PML alone: refining the mesh in the sphere, the air or the PML, or
raising the order, left it unchanged, while the air gap swung it between -7% and +9% (TE_3, PML 1j over 1.0 µm) and a
PML of 2j took it to 6e-5. The light that reaches the PML's outer wall comes back weakened by R = exp(-2 k₀ Im(α) d);
its phase shifts with the mode's frequency, so dκ/dx takes up the reflection far more than κ itself does.

Three parts:

* ``strength``: L = 3, 5, 7, TE and TM, the PML strength α in STRENGTHS (1.0 µm thick) times the radius in AIR_RADII
  where the PML starts (the air gap around the sphere sets the reflection's phase); 6 x 5 x 6 = 180 runs at smoke
  level, 85k to 145k unknowns and up to 3 GB each.
* ``mesh``: TE_3 and TM_7, the strong PMLs of MESH_STRENGTHS with the PML's elements of MESH_SIZES: whether a strong
  PML needs a finer mesh (its field decays over 1/(k₀ Im α), 0.05 µm for TM_7 at 3j); 18 runs, up to 0.64 million
  unknowns and 15 GB (its --check-only on the desktop).
* ``air``: L = 5 and 7, TE and TM, PML 2j: the air and the PML both meshed with AIR_SIZES, at order 3 and 4. At Q of
  10⁴ and up the error of dκ/κ was set by the mesh outside the sphere (TE_7: 3.4e-2 at smoke, 1e-3 with the air and
  PML at 0.15 µm), not by the sphere's mesh; 24 runs. Order 3 at 0.1 µm is 0.74 million unknowns and 14 GB, order 4
  at 0.15 µm 0.62 million and 13 GB; order 4 at 0.1 µm (31k elements, about 1.5 million unknowns) was not sized: its
  --check-only took 9 GB on the desktop before it was stopped. Run --check-only here first.

A setting that two parts share runs once, in the first of them: 4 of the 18 of ``mesh`` and 4 of the 24 of ``air``
are the level's own mesh with a PML that ``strength`` has too, so the three parts together are 214 runs.

Run from the repository root::

    python validation/qnm_g0/run_pml_reflection.py --check-only --threads 16
    python validation/qnm_g0/run_pml_reflection.py --threads 16                  # all three parts
    python validation/qnm_g0/run_pml_reflection.py --threads 16 --part strength --cases TE3 TM3

Runs the phofo_sim of this repository (run_output puts its root ahead of the installed package). Writes
validation/qnm_g0/results/qnm_pml_<arguments>_<computer>_<date>.txt (run_output.py) and .csv, a row per run as it
ends.

The .csv's columns of errors say what they hold: ours minus exact, as it is for Re dω̃/ω̃ ("absolute error", per unit
of the dilation) and over the exact value for Q and dκ/κ ("relative error"). The tables written before 14 December
2026 hold the same numbers under shorter names ("Q", "MB volume, Re dω̃/ω̃", "MB volume, dκ/κ", ...).
"""

import argparse
import math
import os
import sys
import time
import traceback
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # validation/: run_output

from run_output import append_row, print_memory, start_output  # noqa: E402 (before phofo_sim: its checkout's)

CASES = ["TE3", "TM3", "TE5", "TM5", "TE7", "TM7"]
STRENGTHS = [0.5j, 1j, 1.5j, 2j, 3j]
AIR_RADII = [1.0, 1.1, 1.2, 1.3, 1.4, 1.5]  # µm: where the PML starts (the sphere's radius is 0.5 µm)
MESH_CASES = ["TE3", "TM7"]
MESH_STRENGTHS = [2j, 3j, 4j]
MESH_SIZES = [0.25, 0.15, 0.1]  # µm: the largest element in the PML
AIR_CASES = ["TE5", "TM5", "TE7", "TM7"]
AIR_SIZES = [0.25, 0.15, 0.1]  # µm: the largest element in the air and in the PML
AIR_ORDERS = [3, 4]
# The compared terms: how a column of the .csv starts, and the term's key in the results of mie_sphere.run_g0_complex
TERMS = {
    "MB volume": ("dilation", "moving_boundary_qnm"),
    "MB surface (E·E)": ("dilation", "moving_boundary_surface_qnm"),
    "PE (E·E)": ("dilation", "photoelastic_qnm"),
}


def runs(parts, cases):
    """(case, OctantSettings keywords) of every run of the parts, each distinct setting once.

    Two parts can give the same run (TM7 with the PML 2j and the level's mesh is in all three): the settings are
    compared with the level's values filled in, and the first one stays.
    """
    from phofo_sim.benchmarks import mie_sphere as ms

    planned = []
    if "strength" in parts:
        for case in cases:
            for strength in STRENGTHS:
                for air_radius in AIR_RADII:
                    planned.append((case, dict(pml_strength=strength, air_radius=air_radius)))
    if "mesh" in parts:
        for case in [c for c in MESH_CASES if c in cases]:
            for strength in MESH_STRENGTHS:
                for size in MESH_SIZES:
                    planned.append((case, dict(pml_strength=strength, size_in_pml=size)))
    if "air" in parts:
        for case in [c for c in AIR_CASES if c in cases]:
            for order in AIR_ORDERS:
                for size in AIR_SIZES:
                    planned.append((case, dict(pml_strength=2j, size_in_air=size, size_in_pml=size, order=order)))
    distinct = {}
    for case, settings in planned:
        resolved = ms.OctantSettings(**settings).resolved("smoke")
        distinct.setdefault((case, *resolved.items()), (case, settings))
    return list(distinct.values())


def row_of(case, octant_settings, report, seconds, wavenumber):
    """One .csv row: the settings, R, the modes found and the errors of Q and of each term's Re dω̃/ω̃ and dκ/κ.

    The errors are ours minus exact: absolute for Re dω̃/ω̃, relative for Q and dκ/κ, as the columns' names say.
    R = exp(-2 k₀ Im(α) d) from the model's own PML (``mesh.measurements.pml_attenuation``).
    """
    resolved = octant_settings.resolved("smoke")
    results = report.results
    row = {
        "case": case,
        "air_radius": resolved["air_radius"],
        "pml_strength": resolved["pml_strength"].imag,
        "pml_thickness": resolved["pml_thickness"],
        "size_in_air": resolved["size_in_air"],
        "size_in_pml": resolved["size_in_pml"],
        "order": resolved["order"],
        "k0": wavenumber.real,
        "R": math.exp(-results["pml_attenuation"]),
        "elements": report.notes.get("elements"),
        "seconds": round(seconds, 1),
        "modes": results["modes_found"],
        "Q, relative error": results["quality_factor"] / results["exact_quality_factor"] - 1,
    }
    for column, term in TERMS.items():
        values = results["terms"][term]
        row[f"{column}, Re dω̃/ω̃, absolute error"] = values["shift"].real - values["exact_shift"].real
        row[f"{column}, dκ/κ, relative error"] = (values["kappa_ratio"] - values["exact_kappa_ratio"]) / abs(
            values["exact_kappa_ratio"]
        )
    return row


def main():
    """Run the planned settings and write each run's row."""
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--threads", type=int, default=os.cpu_count())
    parser.add_argument("--memory-gb", type=float, default=None)
    parser.add_argument("--check-only", action="store_true")
    parser.add_argument("--part", nargs="+", choices=("strength", "mesh", "air"), default=["strength", "mesh", "air"])
    parser.add_argument("--cases", nargs="+", choices=CASES, default=CASES)
    args = parser.parse_args()
    path = start_output("qnm_pml", __file__, args.threads, args.memory_gb, check_only=args.check_only)

    from phofo_sim.benchmarks import mie_sphere as ms

    table = path.with_suffix(".csv")
    planned = runs(args.part, args.cases)
    print(f"{len(planned)} runs")
    for index, (case, settings) in enumerate(planned, 1):
        polarization, angular_number = case[:2], int(case[2:])
        octant_settings = ms.OctantSettings(**settings)
        print(f"\n=== {index}/{len(planned)} {case} {settings} ===", flush=True)
        try:
            if args.check_only:
                model = ms.octant_model("smoke", angular_number, polarization, octant_settings)
                print(f"{model.mesh.ne} elements")
                order = octant_settings.resolved("smoke")["order"]
                print_memory(model, "optics", ms.G0_CLASS[polarization], model.structure.nominal["optics"], order=order)
                continue
            _, wavenumber, _ = ms.exact_resonance(angular_number, polarization)
            started = time.perf_counter()
            report = ms.run_g0_complex(
                "smoke", angular_number=angular_number, polarization=polarization, octant_settings=octant_settings
            )
            seconds = time.perf_counter() - started
            print(report.table())
            append_row(table, row_of(case, octant_settings, report, seconds, wavenumber))
            print(f"{seconds:.0f} s", flush=True)
        except Exception:  # noqa: BLE001 (a failed run is reported, and the next one runs)
            traceback.print_exc()
    print(f"\nwritten: {path}")


if __name__ == "__main__":
    main()
