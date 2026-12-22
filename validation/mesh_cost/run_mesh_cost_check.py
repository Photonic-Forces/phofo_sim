"""What makes the snowflake cavity's optics so large, and what can go: an experiment, 11 November 2026.

The Chen 2026 octant at smoke has 962k elements and 9.3M optical unknowns, 195 GB per factorization. On the
mirror cell (4 rows, smoke) three things were found on the office desktop:

- netgen refines every rounded corner to radius / curvature_safety (2): 12.5 nm on the 25 nm fillets, through
  the whole slab. curvature_safety 0.5 gives 10k elements instead of 79k, 1.9 GB instead of 23.4 GB, and the
  optics at X move by 0.2% at most (but the cell, which is not graded, keeps 18 folded elements);
- 68% of the elements are in the air (62 points per wavelength against a target of 5): grading 0.3 is gentle;
- the optics use the full second-order HCurl space (10 unknowns per element). Nédélec's first kind
  (HCurl type1=True, the same curl space) has 6.8 per element: half the memory on the same mesh.

On the Chan 2012 cavity at smoke, type1 keeps f_o, f_m and g0 to 0.13% but gives Q_o 3x higher and the surface form
of g_MB 10% lower. This script checks it where the reference fits: part "chan" runs the Chan 2012 cavity
benchmark at smoke and full level (medium mesh, 16 GB) in both spaces; part "cell" solves the optics (both y
classes) and the mechanics at X on the mirror cell for each case; part "cavity" meshes the Chen octant for some
cases and predicts the factorization (no solve).

Run from the repository root::

    python validation/mesh_cost/run_mesh_cost_check.py --threads 16 --memory-gb 100              # all three parts
    python validation/mesh_cost/run_mesh_cost_check.py --only cell --threads 16 --memory-gb 100
    python validation/mesh_cost/run_mesh_cost_check.py --test     # small versions of every part: a test of this script

type1 is switched on by replacing HCurl in phofo_sim's optical forms for this process only: not an option of
phofo_sim. Writes validation/mesh_cost/results/mesh_cost_check_<arguments>_<computer>_<stamp>.txt (run_output.py).
The numbers belong to VALIDATION.md, "Chen 2026 and Kersul 2023 cavities against the group's earlier models" (the item
"What the cavity mesh costs").
"""

import argparse
import datetime
import importlib
import os
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # validation/: run_output

from run_output import start_output  # noqa: E402

# (curvature_safety, grading, optical space); the first is the default and the reference
CELL_CASES = [
    (2.0, 0.3, "full"),
    (2.0, 0.3, "type1"),
    (2.0, 0.6, "full"),
    (2.0, 0.6, "type1"),
    (1.0, 0.3, "full"),
    (1.0, 0.3, "type1"),
    (0.5, 0.3, "full"),
    (0.5, 0.3, "type1"),
    (0.5, 0.6, "type1"),
]
# not (2.0, 0.3, ...): the default mesh, whose optical matrices alone fill most of a 64 GB computer
# (snowflake_cavities/run_snowflake_cavities.py runs it, on a larger one)
CAVITY_CASES = [(1.0, 0.3, "type1"), (0.5, 0.3, "type1"), (1.0, 0.6, "type1"), (1.0, 0.3, "full")]
ROWS = 4
OPTICAL_WINDOW = (150e12, 215e12)
MECHANICAL_WINDOW = (9e9, 11.2e9)

# published("Chen2026") has a 32.5 nm convex C-hole fillet since 13 November; this script's runs, and the
# group's earlier models they are compared with, have 40 nm.
FILLET_AS_BEFORE = {"convex_fillet": 0.040}  # Chen2026


def as_before_13_november(structure):
    """The mesh of snowflake.cavity as before 13 November, when this script's runs were made.

    Before 13 November: radius / 2 on the fillets, netgen's grading 0.3, no floor on them beyond the core. The
    default since is radius / 3 in the core, a floor beyond and grading 0.6. A run's own overrides still apply
    on top.

    Parameters
    ----------
    structure : Structure
        A structure from snowflake.cavity.

    Returns
    -------
    Structure
        The same structure, changed in place: no coarsening and no mesh defaults.
    """
    from phofo_sim.mesh import Coarsening

    structure.coarsening, structure.mesh_defaults = Coarsening(), {}
    return structure


def use_space(space):
    """Switch phofo_sim's optical forms to the full HCurl space or to type1, for this process.

    Parameters
    ----------
    space : {"full", "type1"}
        The second-order HCurl space: the full one, or Nédélec's first kind (``HCurl(..., type1=True)``).
    """
    forms = importlib.import_module("phofo_sim.physics.optics.forms")
    if not hasattr(forms, "_full_hcurl"):
        forms._full_hcurl = forms.HCurl
    full = forms._full_hcurl
    forms.HCurl = full if space == "full" else (lambda *a, **k: full(*a, type1=True, **k))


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
    import numpy as np

    return np.sort(np.concatenate([np.ravel(bands.frequencies(label)) for label in bands.labels]))


def run_cell(ps, args):
    """Part "cell": the optics and the mechanics at X on the Chen 2026 mirror cell, for each of CELL_CASES.

    An optical class whose predicted factorization does not fit below ``--memory-gb`` is skipped.

    Parameters
    ----------
    ps : module
        The phofo_sim package.
    args : argparse.Namespace
        The command-line arguments: memory_gb, and test (one row in place of ROWS).
    """
    from phofo_sim import bloch
    from phofo_sim.geom import snowflake

    rows = 1 if args.test else ROWS
    design = snowflake.published("Chen2026").replace(rows=rows, **FILLET_AS_BEFORE)
    print(
        f"== cell: Chen2026 mirror cell, {rows} rows, smoke; optics at X {OPTICAL_WINDOW[0] / 1e12:g}-"
        f"{OPTICAL_WINDOW[1] / 1e12:g} THz, mechanics at X {MECHANICAL_WINDOW[0] / 1e9:g}-{MECHANICAL_WINDOW[1] / 1e9:g} GHz"
    )
    for safety, grading, space in CELL_CASES:
        use_space(space)
        started = time.perf_counter()
        model = snowflake.unit_cell(design, "mirror").mesh(
            "smoke", quiet=True, curvature_safety=safety, grading=grading
        )
        regions = {}
        for element in model.mesh.Elements():
            regions[element.mat] = regions.get(element.mat, 0) + 1
        print(
            f"\n-- curvature_safety {safety:g}, grading {grading:g}, HCurl {space}: {model.mesh.ne:,} elements "
            f"{regions} ({time.perf_counter() - started:.0f} s); {model.report.status_line()}"
        )
        for y in ("pec", "pmc"):
            symmetry = {"y": y, "z": "pmc"}
            unknowns, gb, _ = ps.predict_memory(model, "optics", symmetry, 195e12, k="Γ")
            if not gb < args.memory_gb:
                print(f"   optics y {y.upper()}: {unknowns:,} unknowns, {gb:.1f} GB: does not fit, skipped")
                continue
            t = time.perf_counter()
            bands = bloch.solve(model, k="X", physics="optics", symmetry=symmetry, window=OPTICAL_WINDOW, quiet=True)
            print(
                f"   optics y {y.upper()}: {unknowns:,} unknowns, {gb:.1f} GB, {time.perf_counter() - t:.0f} s: "
                + ", ".join(f"{f / 1e12:.3f}" for f in frequencies(bands))
                + " THz"
            )
        t = time.perf_counter()
        bands = bloch.solve(
            model,
            k="X",
            physics="mechanics",
            symmetry={"y": "symmetric", "z": "symmetric"},
            window=MECHANICAL_WINDOW,
            quiet=True,
        )
        print(
            f"   mechanics: {time.perf_counter() - t:.0f} s: "
            + ", ".join(f"{f / 1e9:.4f}" for f in frequencies(bands))
            + " GHz"
        )


def run_cavity(ps, args):
    """Part "cavity": mesh the Chen 2026 octant for each of CAVITY_CASES and predict its optical factorization.

    Nothing is solved.

    Parameters
    ----------
    ps : module
        The phofo_sim package.
    args : argparse.Namespace
        The command-line arguments: test (a small cavity, one row, two defect cells and one cell on the right).
    """
    from phofo_sim.geom import snowflake

    design = snowflake.published("Chen2026").replace(**FILLET_AS_BEFORE)
    if args.test:
        design = design.replace(rows=1, defect_cells=2, right_cells=1)
    print(
        f"\n== cavity: snowflake.cavity(Chen2026{', test size' if args.test else ''}), smoke, graded (the default); "
        "predicted factorization only"
    )
    for safety, grading, space in CAVITY_CASES:
        use_space(space)
        started = time.perf_counter()
        print(
            f"\n-- curvature_safety {safety:g}, grading {grading:g}, HCurl {space}: meshing, started "
            f"{datetime.datetime.now():%H:%M}"
        )
        model = as_before_13_november(snowflake.cavity(design)).mesh(
            "smoke", quiet=True, curvature_safety=safety, grading=grading
        )
        regions = {}
        for element in model.mesh.Elements():
            regions[element.mat] = regions.get(element.mat, 0) + 1
        print(
            f"   {model.mesh.ne:,} elements {regions} ({time.perf_counter() - started:.0f} s); "
            f"{model.report.status_line()}"
        )
        try:
            unknowns, gb, _ = ps.predict_memory(model, "optics", {"x": "pec", "y": "pec", "z": "pmc"}, 194e12)
            print(f"   optics, x pec: {unknowns:,} unknowns, predicted factorization {gb:.1f} GB")
        except MemoryError:
            print("   optics: out of memory while assembling")
        del model
        import gc

        gc.collect()


def run_chan(ps, args):
    """Part "chan": the Chan 2012 cavity benchmark at smoke and full level, in the full HCurl space and in type1.

    A run that does not fit the memory limit is skipped.

    Parameters
    ----------
    ps : module
        The phofo_sim package (not used).
    args : argparse.Namespace
        The command-line arguments: test (smoke only).
    """
    from phofo_sim.benchmarks import chan2012

    print("\n== chan: chan2012.run_cavity at smoke and full (medium mesh), full HCurl against type1")
    print("   office desktop, smoke: full f_o 193.515 THz, Q_o 6.29e5, g0 1038.3 kHz, g_MB surface 68.1 kHz;")
    print("                          type1 193.479 THz, Q_o 1.91e6, g0 1037.0 kHz, g_MB surface 61.2 kHz")
    for level in ("smoke",) if args.test else ("smoke", "full"):
        for space in ("full", "type1"):
            use_space(space)
            started = time.perf_counter()
            try:
                report = chan2012.run_cavity(level)
            except MemoryError as error:  # MemoryLimitExceeded too
                print(f"\n-- {level}, HCurl {space}: skipped, {error}")
                continue
            print(f"\n-- {level}, HCurl {space} ({time.perf_counter() - started:.0f} s)")
            print(report.table())
    use_space("full")


def main():
    """Run the chosen parts and write what they print."""
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--threads", type=int, default=os.cpu_count())
    parser.add_argument("--memory-gb", type=float, default=36.0, help="solve only what is predicted below this")
    parser.add_argument("--test", action="store_true", help="small versions of every part: a test of this script")
    parser.add_argument("--only", nargs="+", choices=["chan", "cell", "cavity"], default=["chan", "cell", "cavity"])
    args = parser.parse_args()
    import phofo_sim as ps

    start_output("mesh_cost_check", __file__, args.threads, args.memory_gb)
    print("Mesh cost check")
    started = time.perf_counter()
    try:
        if "chan" in args.only:
            run_chan(ps, args)
        if "cell" in args.only:
            run_cell(ps, args)
        if "cavity" in args.only:
            run_cavity(ps, args)
    finally:
        print(f"\n{time.perf_counter() - started:.0f} s")


if __name__ == "__main__":
    main()
