"""PML study on the Chan 2012 cavity: what do the PML shape, its mesh and the air around the beam change?

Twelve runs: PML shape and mesh (box or cylinder, tetrahedra or swept prism layers) times
the air between the beam and the PML (0.5, 0.75, 1.0 µm). All with a longer mirror (total_holes = 14) than the
published design, so that the optical Q is not set by the mirror alone and can show the PML's effect.

Run from the repository root::

    python validation/pml_study/run_pml_study.py --check-only   # sizes and predicted memory of each run, minutes
    python validation/pml_study/run_pml_study.py                # smoke level (about half a minute each on 64 threads)
    python validation/pml_study/run_pml_study.py --level full   # the medium mesh (5 to 15 minutes and up to 25 GB each)
    python validation/pml_study/run_pml_study.py --only box/swept cylinder/swept   # some PML variants (shape/mesh)
    python validation/pml_study/run_pml_study.py --pml-check    # PML strength and thickness, swept cylinder (4 runs)
    python validation/pml_study/run_pml_study.py --pml-check --level full

The PML check: the Mie sphere's Q came out right only with a gentle, thick PML (1j over 1.0 µm), not with a strong,
thin one (VALIDATION.md, "Mie sphere Q: what sets its error"). The cavity's optical PML is 2j over 0.5 µm. The check runs the
swept cylinder with 0.75 µm of air and the PMLs in PML_CHECK, with layers of 0.1 µm.

Run in November 2026; it still runs on the current package (--check-only at smoke, 7 December 2026). Writes
validation/pml_study/results/pml_study_<arguments>_<computer>_<date>.txt (run_output.py) and .csv, a row as each run
ends. The numbers belong to VALIDATION.md, "Swept PML layers around a cylinder".
"""

import argparse
import csv
import itertools
import os
import sys
import time
import traceback
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # validation/: run_output

from run_output import git_version, start_output  # noqa: E402

VARIANTS = [("box", "tetrahedra"), ("cylinder", "tetrahedra"), ("box", "swept"), ("cylinder", "swept")]
AIR = [0.5, 0.75, 1.0]  # µm between the beam and the PML
DESIGN_CHANGES = {"total_holes": 14}
PML_CHECK = [(2j, 0.5), (1j, 1.0), (2j, 1.0), (1j, 0.5)]  # (optical strength, thickness in µm); the first: default
PML_CHECK_AIR = 0.75  # µm


def append_row(path, row):
    """Append one row to a .csv, its header first when the file is new.

    Parameters
    ----------
    path : pathlib.Path
        The .csv.
    row : dict
        The row; its keys are the columns.
    """
    new = not path.exists()
    with open(path, "a", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(row))
        if new:
            writer.writeheader()
        writer.writerow(row)


def main():
    """Run the PML variants (or the PML check) on the cavity and write the results and the summary."""
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--threads", type=int, default=os.cpu_count())
    parser.add_argument("--level", default="smoke", choices=("smoke", "full"))
    parser.add_argument("--check-only", action="store_true")
    parser.add_argument("--pml-check", action="store_true", help="PML strength and thickness on the swept cylinder")
    parser.add_argument(
        "--only", nargs="+", choices=[f"{s}/{m}" for s, m in VARIANTS], help="run only these PML variants"
    )
    args = parser.parse_args()
    variants = [tuple(v.split("/")) for v in args.only] if args.only else VARIANTS
    if args.pml_check:
        runs = [
            (
                f"cylinder, swept, air {PML_CHECK_AIR} µm, PML {strength.imag:g}j over {thickness} µm",
                dict(
                    pml_shape="cylinder",
                    pml_mesh="swept",
                    air=PML_CHECK_AIR,
                    pml_strength=strength,
                    pml=thickness,
                    pml_layers=round(thickness / 0.1),
                ),
            )
            for strength, thickness in PML_CHECK
        ]
    else:
        runs = [
            (f"{shape}, {mesh_kind}, air {air} µm", dict(pml_shape=shape, pml_mesh=mesh_kind, air=air))
            for (shape, mesh_kind), air in itertools.product(variants, AIR)
        ]

    import inspect

    import phofo_sim as ps
    from phofo_sim.geom import nanobeam

    code = Path(ps.__file__).resolve().parents[1]
    from phofo_sim.mesh import meshing

    if "pml_strength" not in inspect.signature(nanobeam.cavity).parameters or not hasattr(meshing, "_sweep_radially"):
        sys.exit(
            f"The phofo_sim in {code} ({git_version(code)}) is older than this script needs (the PML options of "
            f"nanobeam.cavity). Update it."
        )
    from phofo_sim import units
    from phofo_sim.benchmarks import chan2012
    from phofo_sim.linalg.operators import free_dof_indices, shifted_matrix, to_scipy
    from phofo_sim.linalg.pardiso import predict_memory
    from phofo_sim.solve.eigen.modes import model_forms

    path = start_output("pml_study", __file__, args.threads, check_only=args.check_only)
    table = path.with_suffix(".csv")
    table.unlink(missing_ok=True)  # a row is appended as each run ends
    out = print
    out(f"PML study, level {args.level}; design: Chan 2012 with {DESIGN_CHANGES}")
    design = nanobeam.published("Chan2012").replace(**DESIGN_CHANGES)

    rows = []
    for label, options in runs:
        if args.check_only:
            structure = nanobeam.cavity(design, material=chan2012.chan_silicon(), **options)
            model = structure.mesh(chan2012.CAVITY_LEVELS[args.level], quiet=True)
            problem = model_forms(model, "optics", {"x": "pec", **chan2012.OPTICAL_CLASS}, model.settings.order)
            free = free_dof_indices(problem.space)
            matrix = to_scipy(shifted_matrix(problem.a.mat, problem.m.mat, units.optical_eigenvalue(194e12)), free)
            out(
                f"{label:48} {model.mesh.ne:>9,} elements, {len(free):>10,} optical unknowns, "
                f"{predict_memory(matrix, problem.symmetry)[0]:5.1f} GB; {model.report.status_line()}"
            )
            continue
        out(f"\n== {label}")
        started = time.perf_counter()
        try:
            report = chan2012.run_cavity(args.level, design_changes=DESIGN_CHANGES, quiet=False, **options)
        except Exception as error:  # keep going with the other runs
            traceback.print_exc()
            out(f"FAILED after {time.perf_counter() - started:.0f} s: {type(error).__name__}: {error}")
            continue
        seconds = time.perf_counter() - started
        coupling, optical, mechanical = (report.results[k] for k in ("coupling", "optics", "mechanics"))
        row = max(coupling.rows, key=coupling.g0)
        optical_mode = next(m for m in optical if m.number == row["optical"])
        mechanical_mode = next(m for m in mechanical if m.number == row["mechanical"])
        result = {
            "pml_shape": options["pml_shape"],
            "pml_mesh": options["pml_mesh"],
            "air_um": options["air"],
            "pml_strength": str(options.get("pml_strength", 2j)),
            "pml_um": options.get("pml", 0.5),
            "f_optical_THz": row["optical_frequency"].real / 1e12,
            "Q_optical": optical_mode.Q,
            "pml_share_optical": optical_mode.pml_share,
            "f_mechanical_GHz": row["mechanical_frequency"].real / 1e9,
            "Q_mechanical": mechanical_mode.Q,
            "g0_kHz": coupling.g0(row) / 1e3,
            "g_PE_kHz": abs(row["g_pe"]) / (2 * 3.141592653589793) / 1e3,
            "g_MB_kHz": abs(row["g_mb"]) / (2 * 3.141592653589793) / 1e3,
            "optical_unknowns": optical.runs[0]["unknowns"],
            "seconds": seconds,
            "mesh": report.notes.get("mesh", ""),
        }
        rows.append(result)
        append_row(table, result)
        out(", ".join(f"{k} {v:.6g}" if isinstance(v, float) else f"{k} {v}" for k, v in result.items()))

    if rows:
        out("\nsummary")
        out(
            f"{'variant':48} {'f_o (THz)':>10} {'Q_o':>10} {'f_m (GHz)':>10} {'Q_m':>10} {'g0 (kHz)':>9} {'unknowns':>10} {'s':>6}"
        )
        for r in rows:
            variant = f"{r['pml_shape']}, {r['pml_mesh']}, air {r['air_um']}, PML {r['pml_strength']} x {r['pml_um']}"
            out(
                f"{variant:48} {r['f_optical_THz']:>10.4f} "
                f"{r['Q_optical']:>10.4g} {r['f_mechanical_GHz']:>10.5f} {r['Q_mechanical']:>10.4g} {r['g0_kHz']:>9.1f} "
                f"{r['optical_unknowns']:>10,} {r['seconds']:>6.0f}"
            )


if __name__ == "__main__":
    main()
