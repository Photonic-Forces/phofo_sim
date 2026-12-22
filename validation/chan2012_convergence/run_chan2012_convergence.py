"""Mesh convergence on the Chan 2012 cavity: the data for calibrating phofo_sim's mesh targets.

The published Chan 2012 cavity (nanobeam.cavity's defaults: a cylindrical PML with swept layers, 0.75 µm of air)
solved as chan2012.run_cavity does, on a ladder of meshes::

    smoke, medium, fine     the three presets
    medium, then one target changed at a time, to see which target the results depend on:
        order 3             element order 3 (and curved geometry of order 3) at the same points per wavelength,
                            i.e. larger elements of higher order
        optics ppw 12       points per wavelength for the light, 8 -> 12
        mechanics ppw 12    points per wavelength for the sound, 8 -> 12
        across 4            elements across every feature (webs, thickness, width), 3 -> 4
        perimeter 32        elements around each hole, 24 -> 32
        PML layers 7        elements through the PML, 5 -> 7

For each: f_o, Q_o, f_m, m_eff, g_PE, g_MB (volume and surface forms) and g0, with the unknowns and the time; the
summary gives each quantity's change against medium and against fine. (Q_o is set by the short published mirror,
not by the mesh: VALIDATION.md, "Chan 2012 cavity: modes and g0", full level.)

Run from the repository root::

    python validation/chan2012_convergence/run_chan2012_convergence.py --check-only   # sizes and memory, minutes
    python validation/chan2012_convergence/run_chan2012_convergence.py                # all runs, smallest first
    python validation/chan2012_convergence/run_chan2012_convergence.py --only smoke medium fine
    python validation/chan2012_convergence/run_chan2012_convergence.py --only medium  # f, Q, residuals at medium
    python validation/chan2012_convergence/run_chan2012_convergence.py --test         # the smoke run only

Writes validation/chan2012_convergence/results/chan2012_convergence_<arguments>_<computer>_<date>.txt
(run_output.py) and .csv, a row as each run ends. The numbers belong to VALIDATION.md, "Chan 2012 cavity: mesh
convergence" (and "Mesh targets").
"""

import argparse
import csv
import os
import sys
import time
import traceback
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # validation/: run_output

from run_output import start_output  # noqa: E402

# name: (preset, overrides of its targets)
RUNS = {
    "smoke": ("smoke", {}),
    "medium": ("medium", {}),
    "medium, optics ppw 12": ("medium", {"points_per_wavelength": {"optics": 12}}),
    "medium, mechanics ppw 12": ("medium", {"points_per_wavelength": {"mechanics": 12}}),
    "medium, across 4": ("medium", {"across": {"default": 4}}),
    "medium, perimeter 32": ("medium", {"perimeter": 32}),
    "medium, PML layers 7": ("medium", {"pml_layers": 7}),
    "medium, order 3": ("medium", {"order": 3}),
    "fine": ("fine", {}),
}
QUANTITIES = ["f_optical_THz", "f_mechanical_GHz", "m_eff_fg", "g_PE_kHz", "g_MB_kHz", "g_MB_surface_kHz", "g0_kHz"]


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


def solve_cavity(model, quiet=True):
    """The modes and g0 as chan2012.run_cavity finds them, on a given mesh.

    Parameters
    ----------
    model : Model
        The meshed Chan 2012 cavity.
    quiet : bool, default True
        No progress lines from the solvers.

    Returns
    -------
    optical : ModeSet
        All optical modes found near chan2012.CAVITY_OPTICAL, in the classes x = pec and x = pmc.
    optical_mode : ModeSet
        The confined fundamental optical mode: of the modes with Q above 1e3, defect fraction 0.5 to 1 and envelope
        order 0, the one of highest Q.
    mechanical : ModeSet
        The mechanical modes from 4.5 to 5.7 GHz, x-symmetric, with Q above 1e3 and defect fraction 0.5 to 1.
    coupling : CouplingTable
        The g0 of the optical mode with each mechanical mode.
    row : dict
        The row of ``coupling`` with the largest g0.

    Raises
    ------
    RuntimeError
        If no confined fundamental optical mode is found.
    """
    import numpy as np

    from phofo_sim import mechanics, optics
    from phofo_sim.benchmarks import chan2012
    from phofo_sim.physics.optomechanics import g0
    from phofo_sim.results.coupling import CouplingTable

    classes = [{"x": x, **chan2012.OPTICAL_CLASS} for x in ("pec", "pmc")]
    optical = optics.solve(model, near=chan2012.CAVITY_OPTICAL, n_modes=6, symmetry=classes, quiet=quiet)
    candidates = optical.select(q_min=1e3, defect_fraction=(0.5, 1.0), envelope_order=0)
    if not len(candidates):
        raise RuntimeError("No confined fundamental optical mode found:\n" + optical.table())
    best = int(np.argmax(candidates.quality_factors))
    optical_mode = candidates[best : best + 1]
    mechanical = mechanics.solve(
        model,
        window=(4.5e9, 5.7e9),
        n_modes=8,
        symmetry={"x": "symmetric", **chan2012.MECHANICAL_CLASS},
        quiet=quiet,
    ).select(q_min=1e3, defect_fraction=(0.5, 1.0))
    coupling = g0(optical_mode, mechanical, quiet=quiet)
    return optical, optical_mode, mechanical, coupling, max(coupling.rows, key=CouplingTable.g0)


def main():
    """Mesh the cavity on each run of the ladder, solve it, and write the results and the summary."""
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--threads", type=int, default=os.cpu_count())
    parser.add_argument("--memory-fraction", type=float, default=0.9, help="ps.limit_memory fraction (default 0.9)")
    parser.add_argument("--only", nargs="+", choices=list(RUNS), metavar="RUN", help=f"run only these: {list(RUNS)}")
    parser.add_argument("--check-only", action="store_true", help="sizes and predicted memory only")
    parser.add_argument("--test", action="store_true", help="the smoke run only, to test this script")
    args = parser.parse_args()
    names = ["smoke"] if args.test else (args.only or list(RUNS))

    import phofo_sim as ps
    from phofo_sim.benchmarks import chan2012
    from phofo_sim.geom import nanobeam
    from phofo_sim.mesh import meshing
    from phofo_sim.results.coupling import CouplingTable, khz

    path = start_output("chan2012_convergence", __file__, args.threads, check_only=args.check_only)
    table = path.with_suffix(".csv")
    table.unlink(missing_ok=True)  # a row is appended as each run ends
    out = print
    out("Chan 2012 cavity mesh convergence")
    structure = nanobeam.cavity(nanobeam.published("Chan2012"), material=chan2012.chan_silicon())

    rows = []
    for name in names:
        preset, overrides = RUNS[name]
        settings = meshing.preset(preset, **overrides)
        out(
            f"\n== {name}: order {settings.order}, curve {settings.order}, across {settings.across}, "
            f"perimeter {settings.perimeter}, ppw {settings.points_per_wavelength}, PML layers {settings.pml_layers}"
        )
        started = time.perf_counter()
        try:
            model = structure.mesh(quiet=True, settings=settings)
            meshed = time.perf_counter() - started
            out(f"{model.mesh.ne:,} elements ({meshed:.0f} s); {model.report.status_line()}")
            if args.check_only:
                for label, physics, symmetry, frequency in (
                    ("optics, one class", "optics", {"x": "pec", **chan2012.OPTICAL_CLASS}, chan2012.CAVITY_OPTICAL),
                    (
                        "mechanics",
                        "mechanics",
                        {"x": "symmetric", **chan2012.MECHANICAL_CLASS},
                        chan2012.CAVITY_MECHANICAL,
                    ),
                ):
                    unknowns, gb, _ = ps.predict_memory(model, physics, symmetry, frequency)
                    out(f"  {label}: {unknowns:,} unknowns, predicted factorization {gb:.1f} GB")
                continue
            ps.limit_memory(None, fraction=args.memory_fraction)
            optical, optical_mode, mechanical, coupling, row = solve_cavity(model)
            seconds = time.perf_counter() - started
            out(optical.table())
            out(coupling.table())
            worst = model.report.worst_per_group()
            result = {
                "run": name,
                "elements": model.mesh.ne,
                "optical_unknowns": optical.runs[0]["unknowns"],
                "mechanical_unknowns": mechanical.runs[0]["unknowns"],
                "f_optical_THz": row["optical_frequency"].real / 1e12,
                "Q_optical": abs(optical_mode[0].Q),
                "f_mechanical_GHz": row["mechanical_frequency"].real / 1e9,
                "m_eff_fg": row["effective_mass"] * 1e18,
                "g_PE_kHz": khz(row["g_pe"]),
                "g_MB_kHz": khz(row["g_mb"]),
                "g_MB_surface_kHz": khz(row["g_mb_surface"]),
                "g0_kHz": CouplingTable.g0(row) / 1e3,
                "MB_PE_add": CouplingTable.same_sign(row),
                # PARDISO refines only after perturbed pivots since 11 November (iparm[7] = 0): the residuals and
                # ARPACK solves to set beside VALIDATION.md, "PARDISO scaling and matching on `mtype 6`"
                "max_optical_residual": max(m.residual for m in optical),
                "max_mechanical_residual": max(m.residual for m in mechanical),
                "optical_solves": sum(r["solves"] for r in optical.runs),
                "worst_across": "; ".join(f"{g} {m.elements:.2f}/{m.target:g}" for g, (m, _, _) in worst.items()),
                "seconds": seconds,
            }
            rows.append(result)
            append_row(table, result)
            out(", ".join(f"{k} {v:.7g}" if isinstance(v, float) else f"{k} {v}" for k, v in result.items()))
        except Exception as error:  # keep going with the other runs
            traceback.print_exc()
            out(f"FAILED after {time.perf_counter() - started:.0f} s: {type(error).__name__}: {error}")
        finally:
            ps.limit_memory(float("inf"))

    if not rows:
        return

    out("\nsummary")
    out(
        f"{'run':26} {'opt. unk.':>10} {'mech. unk.':>10} {'Q_o':>9} "
        + " ".join(f"{q.rsplit('_', 1)[0]:>12}" for q in QUANTITIES)
        + f" {'s':>6}"
    )
    for r in rows:
        out(
            f"{r['run']:26} {r['optical_unknowns']:>10,} {r['mechanical_unknowns']:>10,} {r['Q_optical']:>9.3g} "
            + " ".join(f"{r[q]:>12.7g}" for q in QUANTITIES)
            + f" {r['seconds']:>6.0f}"
        )
    by_name = {r["run"]: r for r in rows}
    for reference in ("medium", "fine"):
        if reference not in by_name:
            continue
        out(f"\nrelative change against {reference}")
        out(f"{'run':26} " + " ".join(f"{q.rsplit('_', 1)[0]:>12}" for q in QUANTITIES))
        for r in rows:
            if r["run"] == reference:
                continue
            out(f"{r['run']:26} " + " ".join(f"{r[q] / by_name[reference][q] - 1:>+12.2e}" for q in QUANTITIES))


if __name__ == "__main__":
    main()
