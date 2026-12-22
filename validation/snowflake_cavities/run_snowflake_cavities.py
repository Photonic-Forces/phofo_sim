"""The snowflake C-hole cavities at size: the Chen 2026, Kersul 2023 and Ren 2020 cavities and their mirror cells.

The runs (CAVITY_RUNS and BAND_RUNS)::

    chen            Chen 2026 cavity, smoke, graded: against the paper (1537.24 nm, 10.18 GHz, g0 997 kHz) and the
                    group's earlier model, mesh beam25 (193.958 THz, 10.2105 GHz, 986 kHz)
    kersul          Kersul 2023 cavity, smoke, graded: sqrt(sum g0^2) over the mechanical modes within 200 MHz of
                    the main one, against the paper's g0 (about 1.0 MHz) and the group's beam25/beam18 (1011/1010 kHz;
                    the main mode alone 733/774 kHz)
    chen-uniform    chen with a uniform mesh (coarsening=False). Pass: graded within 0.2 MHz in f_m and 0.1% in
                    g0 of uniform, as the group's earlier graded mesh against fine
    chen-across3, chen-perimeter24, chen-optics-ppw8, chen-order3, chen-medium
                    the mesh convergence of chen: one target of smoke raised to medium's at a time, element order
                    3 on smoke's sizes, and medium itself (all graded). Changes against medium and against
                    chen; ps.convergence's verdict (1e-3) on smoke
    bands           optical bands at X of the Chen 2026 and Ren 2020 mirror cells (4 snowflake rows), TE-like, both
                    y classes: the gap against Chen's 170.8-203 THz and Ren's 190-210 THz
    bands-chen-8rows
                    bands for the Chen 2026 mirror cell with 8 snowflake rows: with 4 the row modes stop at 161 THz,
                    below the top of the crystal's first band (172.1 THz); with 8 they should reach it, which would
                    make the lower gap edge Chen's 170.8 THz. About 1.5M optical unknowns per class
    chen-grading0.6, kersul-grading0.6, chen-curvature1
                    chen and kersul with mesh grading 0.6 instead of 0.3, and chen with curvature_safety 1 instead
                    of 2: cheaper meshes. On the Chen 2026 mirror cell grading 0.6 halved the memory and moved the
                    optical bands at X by 0.03% and the mechanical edge by 0.07%; curvature_safety 1 moved the
                    mechanics by 0.5% (mesh_cost/run_mesh_cost_check.py, 11 November). chen at its default mesh
                    (195 GB) did not fit on the workstation used, with the matrices the process holds besides (about
                    45 GB)
    chen-grading0.6-type1, chen-type1
                    chen-grading0.6 and chen with Nédélec's first kind for the optics (HCurl type1: the same curl
                    space, 0.67 times the unknowns, half the memory): type1 against full on the grading 0.6 mesh,
                    then grading 0.3 (the default, which does not fit with the full space) against 0.6. f_o, f_m
                    and g0 only: type1's Q_o is not converged (Chan 2012)
    chen-grading0.6-across3, -perimeter24, -optics-ppw8, -pml5, -order3, -medium
                    the mesh convergence of chen-grading0.6, as chen-across3 and the others for chen: one target
                    of smoke raised to medium's at a time, element order 3, and medium (all grading 0.6).
                    --check-only first: medium and order 3 may not fit
    chen-grading0.6-uniform-type1
                    chen-grading0.6-type1 with a uniform mesh (coarsening=False): the coarsening away from the
                    core against none, at the same grading and space. Pass as chen-uniform: within 0.2 MHz in
                    f_m and 0.1% in g0 (the mechanics does not depend on type1)
    chen-grading0.6-medium-type1, chen-grading0.6-order3-type1
                    medium and element order 3 in type1, against chen-grading0.6-type1: the smoke-against-medium
                    verdict (1e-3) in f_o, f_m and g0, where the full space does not fit (order 3 does not fit in
                    type1 either: 262 GB with what the process holds). Both medium runs add MEDIUM_ON_TARGET_06
                    (webs and pads 4 across, 7 PML layers): at grading 0.6 plain medium missed its own targets
                    (webs 2.7, pads 2.6 against 3; 4.1 PML layers against 5)
    chen-grading0.6-curvature3-type1
                    the fillet refinement one step finer (curvature_safety 3: radius / 3 instead of / 2), against
                    chen-grading0.6-type1. It sets the elements in the snowflake rows; across 3, perimeter 24 and
                    8 points per wavelength changed the mesh by under 2% (check of 12 November)
    chen-grading0.6-curvature3-floor-type1, chen-grading0.6-curvature3-strip-floor-type1
                    radius / 3 in the core only, against chen-grading0.6-curvature3-type1 (radius / 3 everywhere,
                    which lowered f_m 9.6 MHz and doubled the mesh): beyond the core the fillet refinement gets a
                    floor, the group's (FILLET_FLOOR: 40, 50, 100 nm). The core as snowflake.cavity's
                    (strip and nearest row) or as the group's models' (the strip, "core": "strip")
    chen-grading0.6-curvature4-type1, chen-curvature3-type1
                    one step finer: radius / 4 at grading 0.6, and radius / 3 at grading 0.3 (against
                    chen-grading0.6-curvature3-type1 and chen-type1). --check-only first
    chen-grading0.6-strip-length0.5-floor-type1, chen-grading0.6-strip-length0.5-floor
                    the cheapest mesh of the count of 12 November (mesh_cost/run_cavity_mesh_regions.py; 0.49 times
                    the unknowns): the strip as the core, Coarsening(length=0.5), the fillet floor from the nearest
                    row on; in type1 against chen-grading0.6-type1, and in the full space against chen-grading0.6
                    and the group's models
    chen-default, kersul-default
                    phofo_sim's default mesh for snowflake.cavity since 13 November (radius / 3 in the core,
                    the group's floor on the fillets beyond, grading 0.6: chen-grading0.6-curvature3-floor-type1 as
                    the package's own), in the full space: Q_o and absolute g0 against the group's beam25 and beam18,
                    and against the grading 0.6 runs of 11 November
    chen-grading0.6-pe, chen-grading0.6-fillet32.5
                    chen-grading0.6 again, and with the C-hole's convex fillet at 32.5 nm instead of 40 (on the
                    defect cell it moved f_o +0.60% and f_m -0.29%, about what separates phofo_sim from the
                    paper), on the same mesh and space; g0 of both also with the photoelastic sets
                    biegelsen1975_1550 and 1550_combined, on the same modes
    ren-default, ren-7rows-default
                    the Ren 2020 cavity at size, on the default mesh, full space, both x classes: against the group's
                    beam25 (192.226 THz, 10.170 GHz, 1084 kHz, of it PE 401) and the paper (1.4 MHz), with the
                    MB/PE split; and with Ren's seven rows and seven mirror cells

Every run but the -default ones meshes as phofo_sim did before 13 November (curvature_safety 2, grading 0.3, no
floor, unless the run sets them), so that its numbers stay those written up in VALIDATION.md.

A cavity run solves as the group's earlier models do: the optics in the TE-like classes (y PEC, z PMC) with x PEC and
x PMC, the fundamental optical mode (envelope order 0, confined in the defect, highest Q); the mechanics symmetric in
x, y and z (the only modes with g0 != 0 to that optical mode), every mode within 300 MHz of that model's main mode; g0
of each, the main mode being the one of largest g0. The first run of a design solves both x classes; later runs of that
design only the class that held the fundamental.

Sizes (smoke): chen graded 0.97M elements, 9.5M optical unknowns per class, 1.7M mechanical; uniform 2.2M elements
and 21.6M optical unknowns. The optical factorization sets the memory: these runs are for a workstation with a few
hundred GB. So run --check-only first: it meshes every run and prints PARDISO's predicted memory of each
factorization, without factorizing. A run whose factorization does not fit stops at once with the memory it needs
(ps.limit_memory) and the script goes on with the next.

Run from the repository root::

    python validation/snowflake_cavities/run_snowflake_cavities.py --check-only --only chen   # one cavity's size
    python validation/snowflake_cavities/run_snowflake_cavities.py --check-only    # every run's size (meshing only)
    python validation/snowflake_cavities/run_snowflake_cavities.py --threads 16 --memory-gb 100   # every run
    python validation/snowflake_cavities/run_snowflake_cavities.py --only chen kersul               # some of them
    python validation/snowflake_cavities/run_snowflake_cavities.py --test   # tiny cavities and cells: a test of this

On a computer that others use as well, give the limit in GB (--memory-gb): the default, 0.9 of the physical
memory, does not know what the other runs take, and Windows then swaps instead of failing.

Writes validation/snowflake_cavities/results/snowflake_cavities_<arguments>_<computer>_<date>.txt (run_output.py)
and .csv, a row as each run ends (--save: also a run folder per cavity with the modes and g0, for field plots;
large). The numbers belong to VALIDATION.md, "Snowflake C-hole cavities and cells": "The cavities on the new default
mesh", "Where the Chen 2026 cavity needs its fine fillets", "The Chen 2026 cavity's mesh convergence", "Chen 2026 and
Kersul 2023 cavities against the group's earlier models", "Chen 2026 mirror cell with 8 rows" and "C-hole mirror cells:
optical bands at X".
"""

import argparse
import csv
import datetime
import gc
import math
import os
import platform
import sys
import time
import traceback
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # validation/: run_output

from run_output import COMPUTER, start_output  # noqa: E402

C = 299_792_458.0
PAPER = {  # the papers' simulations
    "Chen2026": dict(f_opt=C / 1537.24e-9, f_mech=10.18e9, g0=997e3),
    "Kersul2023": dict(f_opt=None, f_mech=10.102e9, g0=1.0e6),  # g0 read off Fig. 3c (sqrt(sum g0^2), see below)
    "Ren2020": dict(f_opt=194e12, f_mech=10.27e9, g0=1.4e6),
}
GROUP = {  # the group's earlier models (BENCHMARK_DATA.md)
    "Chen2026": {"beam25": dict(f_opt=193.958e12, f_mech=10.2105e9, g0=986e3, rss=986e3)},
    "Kersul2023": {
        "beam25": dict(f_opt=196.233e12, f_mech=10.0288e9, g0=733.1e3, rss=1011e3),
        "beam18": dict(f_opt=None, f_mech=10.0241e9, g0=774e3, rss=1010e3),
    },
    "Ren2020": {"beam25": dict(f_opt=192.226e12, f_mech=10.170e9, g0=1084e3, g_pe=401e3)},  # MB 683
}
# published("Chen2026") has a 32.5 nm convex C-hole fillet since 13 November; this script's runs, and the
# group's earlier models they are compared with, have 40 nm.
FILLET_AS_BEFORE = {"Chen2026": {"convex_fillet": 0.040}}
OPTICAL_BASE = {"y": "pec", "z": "pmc"}  # TE-like, E_y even about y = 0
MECHANICAL_CLASS = {"x": "symmetric", "y": "symmetric", "z": "symmetric"}
MECHANICAL_HALF_WINDOW = 0.3e9  # Hz, around the earlier model's main mode
RSS_WINDOW = 0.2e9  # Hz: sqrt(sum g0^2) over the modes within this of the main one
MEDIUM = {"across": {"default": 3}, "perimeter": 24, "points_per_wavelength": {"optics": 8}}
# what medium needs on top at grading 0.6 to meet its own targets: the check of 12 November had webs at 2.7 and
# pads at 2.6 against 3, and 4.1 PML layers against 5. Webs and pads at 4 gave 4.3 and 4.0; 6 PML layers gave 4.6
# (11:27 check), so 7 for medium's 5
MEDIUM_ON_TARGET_06 = {"across": {"web": 4, "gap": 4}, "pml_layers": 7}

# g0 also with these photoelastic sets (phofo_sim.materials.PHOTOELASTIC_SETS), on the same modes
PHOTOELASTIC_SETS = ("biegelsen1975_1550", "1550_combined")

# name: (design, preset, overrides of its targets)
CAVITY_RUNS = {
    "chen": ("Chen2026", "smoke", {}),
    "kersul": ("Kersul2023", "smoke", {}),
    "chen-uniform": ("Chen2026", "smoke", {"coarsening": False}),
    "chen-across3": ("Chen2026", "smoke", {"across": MEDIUM["across"]}),
    "chen-perimeter24": ("Chen2026", "smoke", {"perimeter": MEDIUM["perimeter"]}),
    "chen-optics-ppw8": ("Chen2026", "smoke", {"points_per_wavelength": MEDIUM["points_per_wavelength"]}),
    "chen-order3": ("Chen2026", "smoke", {"order": 3}),
    "chen-medium": ("Chen2026", "medium", {}),
    "chen-grading0.6": ("Chen2026", "smoke", {"grading": 0.6}),
    "kersul-grading0.6": ("Kersul2023", "smoke", {"grading": 0.6}),
    "chen-curvature1": ("Chen2026", "smoke", {"curvature_safety": 1.0}),
    # HCurl type1 ("hcurl", not a mesh setting: this script replaces HCurl in the optical forms): half the memory
    "chen-grading0.6-type1": ("Chen2026", "smoke", {"grading": 0.6, "hcurl": "type1"}),
    "chen-type1": ("Chen2026", "smoke", {"hcurl": "type1"}),
    # the mesh targets on the grading 0.6 mesh: one smoke target raised to medium's at a time, then medium
    "chen-grading0.6-across3": ("Chen2026", "smoke", {"grading": 0.6, "across": MEDIUM["across"]}),
    "chen-grading0.6-perimeter24": ("Chen2026", "smoke", {"grading": 0.6, "perimeter": MEDIUM["perimeter"]}),
    "chen-grading0.6-optics-ppw8": (
        "Chen2026",
        "smoke",
        {"grading": 0.6, "points_per_wavelength": MEDIUM["points_per_wavelength"]},
    ),
    "chen-grading0.6-pml5": ("Chen2026", "smoke", {"grading": 0.6, "pml_layers": 5}),
    "chen-grading0.6-order3": ("Chen2026", "smoke", {"grading": 0.6, "order": 3}),
    "chen-grading0.6-medium": ("Chen2026", "medium", {"grading": 0.6, **MEDIUM_ON_TARGET_06}),
    # in type1, where the full space does not fit: uniform against graded, medium and order 3
    "chen-grading0.6-uniform-type1": ("Chen2026", "smoke", {"grading": 0.6, "coarsening": False, "hcurl": "type1"}),
    "chen-grading0.6-medium-type1": ("Chen2026", "medium", {"grading": 0.6, **MEDIUM_ON_TARGET_06, "hcurl": "type1"}),
    "chen-grading0.6-order3-type1": (
        "Chen2026",
        "smoke",
        {"grading": 0.6, "order": 3, "hcurl": "type1"},
    ),
    # the fillet refinement, radius / curvature_safety: it sets the elements in the snowflake rows, where the
    # smoke targets (across, perimeter, points per wavelength) are already exceeded (check of 12 November)
    "chen-grading0.6-curvature3-type1": (
        "Chen2026",
        "smoke",
        {"grading": 0.6, "curvature_safety": 3.0, "hcurl": "type1"},
    ),
    # where the fillets at radius / 3 matter (12 November): only in the core, with FILLET_FLOOR
    # beyond it; the core as snowflake.cavity's (strip and nearest row) or the strip only
    "chen-grading0.6-curvature3-floor-type1": (
        "Chen2026",
        "smoke",
        {"grading": 0.6, "curvature_safety": 3.0, "fillet_floor": True, "hcurl": "type1"},
    ),
    "chen-grading0.6-curvature3-strip-floor-type1": (
        "Chen2026",
        "smoke",
        {"grading": 0.6, "curvature_safety": 3.0, "core": "strip", "fillet_floor": True, "hcurl": "type1"},
    ),
    # one step finer still (12 November): radius / 4, and grading 0.3 with radius / 3
    "chen-grading0.6-curvature4-type1": (
        "Chen2026",
        "smoke",
        {"grading": 0.6, "curvature_safety": 4.0, "hcurl": "type1"},
    ),
    "chen-curvature3-type1": ("Chen2026", "smoke", {"curvature_safety": 3.0, "hcurl": "type1"}),
    # the cheapest mesh of the count of 12 November (0.49 times the unknowns of chen-grading0.6): the
    # strip as the core, the size factor growing over 0.5 µm, FILLET_FLOOR on the fillets from the nearest row on;
    # radius / 2 in the strip. In type1 against chen-grading0.6-type1, and in the full space against chen-grading0.6
    # and the group's models: what that mesh costs, for the longer device models
    "chen-grading0.6-strip-length0.5-floor-type1": (
        "Chen2026",
        "smoke",
        {"grading": 0.6, "core": "strip", "coarsening": {"length": 0.5}, "fillet_floor": True, "hcurl": "type1"},
    ),
    "chen-grading0.6-strip-length0.5-floor": (
        "Chen2026",
        "smoke",
        {"grading": 0.6, "core": "strip", "coarsening": {"length": 0.5}, "fillet_floor": True},
    ),
    # phofo_sim's default mesh for snowflake.cavity since 13 November, in the full space
    "chen-default": ("Chen2026", "smoke", {"mesh": "default"}),
    "kersul-default": ("Kersul2023", "smoke", {"mesh": "default"}),
    # the C-hole's convex fillet at 32.5 nm on chen-grading0.6's mesh, and g0 with two more photoelastic sets
    # "design": changes to the published design (CHoleCavity.replace)
    "chen-grading0.6-pe": ("Chen2026", "smoke", {"grading": 0.6, "photoelastic_sets": PHOTOELASTIC_SETS}),
    "chen-grading0.6-fillet32.5": (
        "Chen2026",
        "smoke",
        {"grading": 0.6, "design": {"convex_fillet": 0.0325}, "photoelastic_sets": PHOTOELASTIC_SETS},
    ),
    # the Ren 2020 cavity at size, as published and with Ren's seven rows and mirror cells
    "ren-default": ("Ren2020", "smoke", {"mesh": "default"}),
    "ren-7rows-default": ("Ren2020", "smoke", {"mesh": "default", "design": {"rows": 7, "right_cells": 7}}),
}
CONVERGENCE = ["chen", "chen-across3", "chen-perimeter24", "chen-optics-ppw8", "chen-order3", "chen-medium"]
CONVERGENCE_06 = [
    "chen-grading0.6",
    "chen-grading0.6-across3",
    "chen-grading0.6-perimeter24",
    "chen-grading0.6-optics-ppw8",
    "chen-grading0.6-pml5",
    "chen-grading0.6-order3",
    "chen-grading0.6-medium",
]
CONVERGENCE_06_TYPE1 = [
    "chen-grading0.6-type1",
    "chen-grading0.6-curvature3-type1",
    "chen-grading0.6-curvature4-type1",
    "chen-grading0.6-order3-type1",
    "chen-grading0.6-medium-type1",
]
GRADED_UNIFORM = [  # (graded, uniform)
    ("chen", "chen-uniform"),
    ("chen-grading0.6-type1", "chen-grading0.6-uniform-type1"),
]
BAND_CELLS = {"Chen2026": (170.8e12, 203e12), "Ren2020": (190e12, 210e12)}  # the papers' TE-like gaps at X
BAND_WINDOW = (150e12, 215e12)  # down to 150 THz: below Chen's lower gap edge (170.8 THz)
BAND_ROWS = 4
BAND_RUNS = {"bands": (BAND_CELLS, None), "bands-chen-8rows": ({"Chen2026": BAND_CELLS["Chen2026"]}, 8)}
RUNS = [*BAND_RUNS, *CAVITY_RUNS]
# --test: a short cavity (1 row, 2 taper and 1 mirror C-holes per side) on a coarse mesh of order 1, small enough
# for an office desktop (its numbers mean nothing)
TEST = dict(rows=1, defect_cells=2, right_cells=1)
TEST_MESH = {"points_per_wavelength": {"optics": 3, "mechanics": 3}, "perimeter": 8, "order": 1}
QUANTITIES = ["f_optical_THz", "Q_optical", "f_mechanical_GHz", "g0_kHz", "rss_g0_kHz"]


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


def available_memory_gb():
    """The memory not in use right now, in GB (Windows), or None: on a shared computer, less than the total.

    Returns
    -------
    float or None
        The available physical memory, in GB; None when not on Windows or when it cannot be read.
    """
    if sys.platform != "win32":
        return None
    import ctypes

    class MemoryStatus(ctypes.Structure):  # MEMORYSTATUSEX of the Windows API
        _fields_ = [("length", ctypes.c_ulong), ("load", ctypes.c_ulong)] + [
            (name, ctypes.c_ulonglong)
            for name in ("total", "available", "page_total", "page_free", "virtual_total", "virtual_free", "extended")
        ]

    status = MemoryStatus()
    status.length = ctypes.sizeof(MemoryStatus)
    return status.available / 1e9 if ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(status)) else None


def memory_limit(args):
    """The factorization limit in GB: --memory-gb, else --memory-fraction of the physical memory.

    Parameters
    ----------
    args : argparse.Namespace
        The command-line arguments: memory_gb and memory_fraction.

    Returns
    -------
    float
        The limit, in GB; nan when the physical memory cannot be read.
    """
    from phofo_sim.environment import total_memory_gb

    return args.memory_gb or args.memory_fraction * (total_memory_gb() or float("nan"))


def fits(gb, held, args):
    """Whether a predicted factorization, with what the process holds besides, fits under the run's limit.

    Parameters
    ----------
    gb : float
        The predicted factorization, in GB.
    held : float
        What the process holds besides, in GB (nan: not known, left out).
    args : argparse.Namespace
        The command-line arguments, for `memory_limit`.

    Returns
    -------
    str
        The text to append to the size line, e.g. " + 3.0 GB held = 45.0 GB: fits (200 GB limit)"; empty when the
        prediction or the limit is not finite.
    """
    limit = memory_limit(args)
    if not math.isfinite(gb) or not math.isfinite(limit):
        return ""
    text = f" + {held:.1f} GB held = {gb + held:.1f} GB" if math.isfinite(held) else ""
    gb += held if math.isfinite(held) else 0.0
    return text + (f": fits ({limit:.0f} GB limit)" if gb <= limit else f": DOES NOT FIT ({limit:.0f} GB limit)")


def solve_cavity(model, design_name, x_classes, out, quiet=True):
    """The fundamental optical mode, the mechanical modes near the earlier model's main one, and g0 of each pair.

    When no mode is confined, the highest-Q mode is taken instead (and reported), so that the rest still runs.

    Parameters
    ----------
    model : Model
        The meshed cavity.
    design_name : str
        The published design, a key of GROUP: its beam25 run sets where the searches start.
    x_classes : list of str
        The optical x classes to solve, "pec" and/or "pmc".
    out : callable
        Writes one line.
    quiet : bool, default True
        No progress lines from the solvers.

    Returns
    -------
    optical : ModeSet
        All optical modes found.
    optical_mode : ModeSet
        The fundamental: of the modes with Q above 1e3, envelope order 0 and defect fraction 0.5 to 1, the one of
        highest Q.
    mechanical : ModeSet
        The mechanical modes within MECHANICAL_HALF_WINDOW of the earlier model's main mode, symmetric in x, y and z.
    coupling : CouplingTable
        The g0 of the fundamental with each mechanical mode.
    confined : bool
        Whether a confined fundamental was found.
    shared : Coupling
        The Coupling that g0 used, with its extension into the air factorized: for `coupling_with`. Close it after.

    Raises
    ------
    RuntimeError
        If there is no mechanical mode in the window.
    """
    import numpy as np

    from phofo_sim import mechanics, optics
    from phofo_sim.physics.optomechanics import Coupling, g0

    reference = GROUP[design_name]["beam25"]
    classes = [{"x": x, **OPTICAL_BASE} for x in x_classes]
    optical = optics.solve(model, near=reference["f_opt"], n_modes=6, symmetry=classes, quiet=quiet)
    out(optical.table())
    candidates = optical.select(q_min=1e3, envelope_order=0, defect_fraction=(0.5, 1.0))
    confined = len(candidates) > 0
    if not confined:  # report and go on with the best guess, so that the rest still runs (and --test works)
        out("NO confined fundamental optical mode (Q > 1e3, envelope order 0, defect fraction > 0.5): taking the")
        out("highest-Q mode instead. The numbers below are not the cavity's.")
        candidates = optical
    best = int(np.argmax(candidates.quality_factors))
    optical_mode = candidates[best : best + 1]
    f_c = reference["f_mech"]
    mechanical = mechanics.solve(
        model,
        window=(f_c - MECHANICAL_HALF_WINDOW, f_c + MECHANICAL_HALF_WINDOW),
        n_modes=24,
        symmetry=MECHANICAL_CLASS,
        quiet=quiet,
    )
    out(mechanical.table())
    if not len(mechanical):
        raise RuntimeError("No mechanical mode in the window.")
    shared = Coupling.for_modes(optical_mode, mechanical)
    coupling = g0(optical_mode, mechanical, quiet=quiet, coupling=shared)
    out(coupling.table())
    return optical, optical_mode, mechanical, coupling, confined, shared


def coupling_with(model, optical_mode, mechanical, photoelastic, shared=None):
    """The g0 of the same modes with the silicon's photoelastic set replaced (the regions si and si_pml).

    The model's materials are put back afterwards.

    Parameters
    ----------
    model : Model
        The meshed cavity the modes were solved on.
    optical_mode : ModeSet
        The fundamental optical mode.
    mechanical : ModeSet
        The mechanical modes.
    photoelastic : str
        The photoelastic set, a key of phofo_sim.materials.PHOTOELASTIC_SETS.
    shared : Coupling, optional
        The Coupling of `solve_cavity`, used again if the replaced silicon has the model's permittivity and density
        (the photoelastic constants are read for each pair). Default: g0 makes its own.

    Returns
    -------
    CouplingTable
        The g0 of the optical mode with each mechanical mode.
    """
    from phofo_sim.materials import Silicon
    from phofo_sim.physics.optomechanics import g0

    saved = dict(model.materials)
    try:
        for region in ("si", "si_pml"):
            model.materials[region] = Silicon(photoelastic=photoelastic)
        same = all(
            (model.materials[r].permittivity, model.materials[r].density) == (saved[r].permittivity, saved[r].density)
            for r in ("si", "si_pml")
        )
        return g0(optical_mode, mechanical, quiet=True, coupling=shared if same else None)
    finally:
        model.materials.update(saved)


def summarize_coupling(coupling):
    """The main mechanical mode, and the coupling of the modes near it.

    Parameters
    ----------
    coupling : CouplingTable
        The g0 of the optical fundamental with each mechanical mode.

    Returns
    -------
    main : dict
        The row of largest g0.
    rss : float
        The root sum square, sqrt(sum g0^2), over the modes within RSS_WINDOW of the main one, in Hz.
    n_eff : float
        The effective number of modes that share that sum.
    strong : list of dict
        The rows within RSS_WINDOW whose g0 is at least 10% of the main one's.
    """
    from phofo_sim.results.coupling import CouplingTable

    rows = list(coupling.rows)
    main = max(rows, key=CouplingTable.g0)
    f_main = main["mechanical_frequency"].real
    near = [r for r in rows if abs(r["mechanical_frequency"].real - f_main) <= RSS_WINDOW]
    squares = [CouplingTable.g0(r) ** 2 for r in near]
    rss = math.sqrt(sum(squares))
    n_eff = sum(squares) ** 2 / sum(s**2 for s in squares)
    largest = CouplingTable.g0(main)
    strong = [r for r in near if CouplingTable.g0(r) >= 0.1 * largest]
    return main, rss, n_eff, strong


def use_space(space):
    """Set the optical HCurl space of the next solves.

    Replaces HCurl in phofo_sim's optical forms, for this process only.

    Parameters
    ----------
    space : {"full", "type1"}
        "full" (phofo_sim's, second kind) or "type1" (Nédélec's first kind: the same curl space, 0.67 times the
        unknowns).
    """
    import importlib

    forms = importlib.import_module("phofo_sim.physics.optics.forms")
    if not hasattr(forms, "_full_hcurl"):
        forms._full_hcurl = forms.HCurl
    full = forms._full_hcurl
    forms.HCurl = full if space == "full" else (lambda *a, **k: full(*a, type1=True, **k))


# The smallest element sizes in the snowflake bands of the group's earlier model: 40 nm to the middle of row 2 (the
# nearest row is row 0), 50 nm to the middle of row 4, 100 nm beyond. Here a floor on the fillet refinement
# (meshing.curvature_points) from the edge of the run's core on, as mesh_cost/run_cavity_mesh_regions.py does.
# (The package has such a floor itself since 13 November, Coarsening.curvature_floor; this one reproduces the
# runs of 12 and 13 November.)
FILLET_FLOOR = ((2, 0.040), (4, 0.050), (None, 0.100))  # (up to the middle of row ..., floor in µm)


def fillet_floor(points, design, start):
    """The floor on the fillet refinement at each point: none for |y| < start, then FILLET_FLOOR.

    Parameters
    ----------
    points : ndarray of float, shape (N, 3)
        The points, in µm.
    design : CHoleCavity
        The cavity design: its strip and row pitch place the bands of FILLET_FLOOR.
    start : float
        The core's edge, in µm.

    Returns
    -------
    ndarray of float, shape (N,)
        The floor at each point, in µm (0 where there is none).
    """
    import numpy as np

    y = np.abs(points[:, 1])
    strip, pitch = design.strip / 2, design.row_pitch
    floor = np.zeros(len(points))
    low = start
    for row, size in FILLET_FLOOR:
        high = np.inf if row is None else strip + pitch / 2 + row * pitch
        floor[(y >= low) & (y < high)] = size
        low = max(low, high)
    return floor


def use_fillet_floor(design, start=None):
    """Put the floor on meshing.curvature_points from |y| = start on, for this process only.

    Parameters
    ----------
    design : CHoleCavity or None
        The cavity design (see `fillet_floor`); None takes the floor off.
    start : float, optional
        The core's edge, in µm.
    """
    import numpy as np

    from phofo_sim.mesh import meshing

    if not hasattr(meshing, "_curvature_points"):
        meshing._curvature_points = meshing.curvature_points
    original = meshing._curvature_points
    if design is None:
        meshing.curvature_points = original
        return

    def with_floor(structure, settings):
        points = original(structure, settings)
        if len(points):
            points[:, 3] = np.maximum(points[:, 3], fillet_floor(points[:, :3], design, start))
        return points

    meshing.curvature_points = with_floor


def run_cavity(ps, name, args, x_class_of, out):
    """Mesh one cavity run and solve it (or, with --check-only, only predict the memory).

    Parameters
    ----------
    ps : module
        The phofo_sim package.
    name : str
        A key of CAVITY_RUNS.
    args : argparse.Namespace
        The command-line arguments.
    x_class_of : dict of str to str
        The x class of the optical fundamental per design, kept between runs: set by the first run of a design
        that finds it, after which that design's runs solve only that class.
    out : callable
        Writes one line.

    Returns
    -------
    dict or None
        The run's row for the .csv and the summary; None with --check-only.
    """
    from phofo_sim.geom import snowflake
    from phofo_sim.results.coupling import CouplingTable, khz

    design_name, preset, overrides = CAVITY_RUNS[name]
    overrides = dict(overrides)
    space = overrides.pop("hcurl", "full")
    core = overrides.pop("core", "default")  # "strip": the C-hole strip only, as the group's earlier graded meshes
    floor = overrides.pop("fillet_floor", False)  # FILLET_FLOOR from the core's edge on
    package_mesh = overrides.pop("mesh", "as before") == "default"  # phofo_sim's own default mesh, as it is now
    changes = overrides.pop("design", {})  # to the published design
    photoelastic_sets = overrides.pop("photoelastic_sets", ())
    use_space(space)  # for this run's prediction and solve; the next run sets its own
    design = snowflake.published(design_name).replace(**{**FILLET_AS_BEFORE.get(design_name, {}), **changes})
    if args.test:
        design = design.replace(**TEST)
        overrides = {**TEST_MESH, **overrides}
    structure = snowflake.cavity(design)
    if not package_mesh:  # the mesh as before 13 November, when these runs were written up
        from phofo_sim.mesh import Coarsening

        structure.coarsening, structure.mesh_defaults = Coarsening(), {}
    if core == "strip":
        structure.core = [((None, -design.strip / 2, None), (None, design.strip / 2, None))]
    core_edge = structure.core[0][1][1]
    settings = structure.mesh_settings(preset, **overrides)
    floors = ", ".join(f"{s * 1e3:.0f} nm" + (f" to row {r}" if r is not None else " beyond") for r, s in FILLET_FLOOR)
    out(
        f"\n== {name}: {structure.name}{' with ' + str(changes) if changes else ''}"
        f"{' (test size)' if args.test else ''}, preset {preset}, order "
        f"{settings.order}, across {settings.across}, perimeter {settings.perimeter}, ppw "
        f"{settings.points_per_wavelength}, PML layers {settings.pml_layers}, grading {settings.grading:g}, "
        f"curvature_safety {settings.curvature_safety:g}, HCurl {space}, "
        f"{'graded ' + str(settings.coarsening) if settings.coarsening else 'uniform'}, core |y| < {core_edge:.3f} µm"
        + (f", fillet floor from the core's edge: {floors}" if floor else "")
    )
    out(f"meshing, started {datetime.datetime.now():%H:%M} (a published octant: several minutes at smoke)")
    started = time.perf_counter()
    use_fillet_floor(design if floor else None, core_edge)
    try:
        model = structure.mesh(settings=settings, quiet=False)  # its progress line shows that it is still working
    finally:
        use_fillet_floor(None)
    meshed = time.perf_counter() - started
    out(f"{model.mesh.ne:,} elements, {model.mesh.nv:,} vertices ({meshed:.0f} s to mesh)")
    out(model.report.status_line())
    reference = GROUP[design_name]["beam25"]
    if args.check_only:
        x = x_class_of.get(design_name, "pec")
        for label, physics, symmetry, frequency in (
            (f"optics, x {x}", "optics", {"x": x, **OPTICAL_BASE}, reference["f_opt"]),
            ("mechanics, symmetric", "mechanics", MECHANICAL_CLASS, reference["f_mech"]),
        ):
            try:
                unknowns, gb, held = ps.predict_memory(model, physics, symmetry, frequency)
            except MemoryError as error:  # the matrices themselves do not fit: say so, and check the other physics
                out(f"  {label}: out of memory while assembling the matrices ({error}): far beyond this computer")
                continue
            finally:
                gc.collect()
            out(f"  {label}: {unknowns:,} unknowns, predicted factorization {gb:.1f} GB{fits(gb, held, args)}")
        return None
    x_classes = [x_class_of[design_name]] if design_name in x_class_of else ["pec", "pmc"]
    ps.limit_memory(memory_limit(args))
    try:
        optical, optical_mode, mechanical, coupling, confined, shared = solve_cavity(
            model, design_name, x_classes, out, quiet=False
        )
    finally:
        ps.limit_memory(float("inf"))
    seconds = time.perf_counter() - started
    fundamental = optical_mode[0]
    if confined and design_name not in x_class_of:
        x_class_of[design_name] = fundamental.symmetry["x"]
        out(
            f"the fundamental optical mode is in the x {fundamental.symmetry['x']} class: later runs of "
            f"{design_name} solve only that one"
        )
    main, rss, n_eff, strong = summarize_coupling(coupling)
    other_sets = []
    for photoelastic in photoelastic_sets:  # g0 of the same modes with another photoelastic set: no new solve
        alternative = coupling_with(model, optical_mode, mechanical, photoelastic, shared)
        row = list(alternative.rows)[list(coupling.rows).index(main)]  # the same main mechanical mode
        _, rss_set, _, _ = summarize_coupling(alternative)
        out(
            f"photoelastic {photoelastic}: main mode g0 {CouplingTable.g0(row) / 1e3:.1f} kHz (PE "
            f"{khz(row['g_pe']):.1f}, MB {khz(row['g_mb']):.1f}); sqrt(sum g0^2) {rss_set / 1e3:.1f} kHz"
        )
        other_sets.append(f"{photoelastic}: g0 {CouplingTable.g0(row) / 1e3:.1f}, PE {khz(row['g_pe']):.1f}")
    shared.close()
    out(
        f"main mechanical mode {main['mechanical_frequency'].real / 1e9:.5f} GHz, g0 {CouplingTable.g0(main) / 1e3:.1f}"
        f" kHz; within {RSS_WINDOW / 1e6:.0f} MHz: sqrt(sum g0^2) {rss / 1e3:.1f} kHz over {len(strong)} strong "
        f"modes (g0 >= 10% of the main), N_eff {n_eff:.2f}"
    )
    for r in strong:
        out(f"  {r['mechanical_frequency'].real / 1e9:.5f} GHz, g0 {CouplingTable.g0(r) / 1e3:7.1f} kHz")
    if args.save:
        folder = Path(__file__).with_name(f"snowflake_cavities_{platform.node()}_{args.stamp}_runs") / name
        ps.save(folder, optical=optical_mode, mechanical=mechanical, coupling=coupling, notes=name, overwrite=True)
        out(f"saved to {folder}")
    worst = model.report.worst_per_group()
    return {
        "run": name,
        "design": design_name,
        "elements": model.mesh.ne,
        "optical_unknowns": optical.runs[0]["unknowns"],
        "mechanical_unknowns": mechanical.runs[0]["unknowns"],
        "confined": confined,
        "optical_x_class": fundamental.symmetry["x"],
        "f_optical_THz": fundamental.frequency.real / 1e12,
        "wavelength_nm": C / fundamental.frequency.real * 1e9,
        "Q_optical": abs(fundamental.Q),
        "f_mechanical_GHz": main["mechanical_frequency"].real / 1e9,
        "m_eff_fg": main["effective_mass"] * 1e18,
        "g_PE_kHz": khz(main["g_pe"]),
        "g_MB_kHz": khz(main["g_mb"]),
        "g0_kHz": CouplingTable.g0(main) / 1e3,
        "rss_g0_kHz": rss / 1e3,
        "N_eff": n_eff,
        "strong_modes": len(strong),
        "mechanical_modes": len(mechanical),
        "worst_across": "; ".join(f"{g} {m.elements:.2f}/{m.target:g}" for g, (m, _, _) in worst.items()),
        "photoelastic_sets": "; ".join(other_sets),
        "seconds": seconds,
    }


def run_bands(ps, args, out, cells=BAND_CELLS, rows=None):
    """The optical bands at X of the mirror cells, against the papers' gaps.

    Parameters
    ----------
    ps : module
        The phofo_sim package.
    args : argparse.Namespace
        The command-line arguments: check_only, test, and the memory limit.
    out : callable
        Writes one line.
    cells : dict of str to (float, float), default BAND_CELLS
        {design: the paper's gap (low, high) in Hz}.
    rows : int, optional
        The snowflake rows of the cells; default BAND_ROWS.
    """
    import numpy as np

    from phofo_sim import bloch
    from phofo_sim.geom import snowflake
    from phofo_sim.solve.eigen.modes import share_in

    use_space("full")
    preset = "smoke"
    overrides = TEST_MESH if args.test else {}
    rows = TEST["rows"] if args.test else (rows or BAND_ROWS)
    for design_name, (low, high) in cells.items():
        design = snowflake.published(design_name).replace(rows=rows, **FILLET_AS_BEFORE.get(design_name, {}))
        started = time.perf_counter()
        model = snowflake.unit_cell(design, "mirror").mesh(preset, quiet=False, **overrides)
        out(f"\n== bands: {design_name} mirror cell, {rows} rows, {preset}: {model.mesh.ne:,} elements")
        if args.check_only:
            unknowns, gb, held = ps.predict_memory(model, "optics", {"y": "pec", "z": "pmc"}, 195e12, k="Γ")
            out(
                f"  optics, y pec (Γ, real): {unknowns:,} unknowns, predicted factorization {gb:.1f} GB"
                f"{fits(gb, held, args)}"
            )
            continue
        ps.limit_memory(memory_limit(args))
        # where each mode lives: the C-hole strip (|y| < strip/2), the snowflake rows beyond, and each row
        edge = design.strip / 2
        measures = {"strip": share_in(high=(None, edge, None)), "rows": share_in(low=(None, edge, None))}
        for k in range(rows):
            measures[f"row {k}"] = share_in(
                low=(None, edge + k * design.row_pitch, None), high=(None, edge + (k + 1) * design.row_pitch, None)
            )
        intervals, guided_intervals = [], []
        try:
            for label, symmetry in {"y PEC": {"y": "pec", "z": "pmc"}, "y PMC": {"y": "pmc", "z": "pmc"}}.items():
                bands = bloch.solve(
                    model,
                    k="X",
                    physics="optics",
                    symmetry=symmetry,
                    window=BAND_WINDOW,
                    measures=measures,
                    quiet=False,
                )
                frequencies = bands.frequencies()[0]
                share = {name: bands.measured(name)[0] for name in measures}
                out(f"  {label}: modes at X, and where their energy is")
                out(f"    {'f (THz)':>9} {'strip':>6} {'rows':>6}  most in")
                for i in np.argsort(frequencies):
                    if not math.isfinite(frequencies[i]):
                        continue
                    row = max(range(rows), key=lambda k: share[f"row {k}"][i])
                    kind = "strip" if share["strip"][i] > 0.5 else f"row {row} ({share[f'row {row}'][i]:.2f})"
                    out(f"    {frequencies[i] / 1e12:9.2f} {share['strip'][i]:6.2f} {share['rows'][i]:6.2f}  {kind}")
                free = bands.free_interval(195e12)
                guided = bands.free_interval(195e12, ignore=("rows", 0.5))  # without the modes of the snowflake rows
                intervals.append(free)
                guided_intervals.append(guided)
                text = lambda f: "a mode at 195 THz" if f is None else f"{f[0] / 1e12:.2f}-{f[1] / 1e12:.2f} THz"  # noqa: E731
                out(f"    free around 195 THz: {text(free)}; of the strip modes alone: {text(guided)}")
        finally:
            ps.limit_memory(float("inf"))

        def compare(label, interval):
            out(
                f"  {label}: {interval[0] / 1e12:.2f}-{interval[1] / 1e12:.2f} THz, paper {low / 1e12:.1f}-"
                f"{high / 1e12:.1f} THz ({100 * (interval[0] / low - 1):+.1f}%, {100 * (interval[1] / high - 1):+.1f}%)"
            )

        if all(intervals):
            compare("both classes, every mode", (max(i[0] for i in intervals), min(i[1] for i in intervals)))
        if all(guided_intervals):
            compare("y PEC, strip modes", guided_intervals[0])
            compare(
                "both classes, strip modes",
                (max(i[0] for i in guided_intervals), min(i[1] for i in guided_intervals)),
            )
        out(f"  {time.perf_counter() - started:.0f} s")


def report(rows, out):
    """Write the summary, the comparison with the papers and the group's models, and the mesh checks of the runs.

    Parameters
    ----------
    rows : list of dict
        One row per cavity run, from `run_cavity` or an earlier run's .csv.
    out : callable
        Writes one line.
    """
    by_name = {r["run"]: r for r in rows}
    out("\n\nsummary")
    out(
        f"{'run':30} {'elements':>10} {'opt. unk.':>11} {'mech. unk.':>11} {'f_o THz':>10} {'λ nm':>9} {'Q_o':>9} "
        f"{'f_m GHz':>10} {'g0 kHz':>8} {'√Σg0² kHz':>10} {'N_eff':>6} {'s':>7}"
    )
    for r in rows:
        out(
            f"{r['run']:30} {r['elements']:>10,} {r['optical_unknowns']:>11,} {r['mechanical_unknowns']:>11,} "
            f"{r['f_optical_THz']:>10.4f} {r['wavelength_nm']:>9.2f} {r['Q_optical']:>9.3g} "
            f"{r['f_mechanical_GHz']:>10.5f} {r['g0_kHz']:>8.1f} {r['rss_g0_kHz']:>10.1f} {r['N_eff']:>6.2f} "
            f"{r['seconds']:>7.0f}" + ("" if r["confined"] else "  NOT CONFINED")
        )

    def against(r, label, ref):
        parts = []
        if ref.get("f_opt"):
            parts.append(f"f_o {(r['f_optical_THz'] * 1e12 / ref['f_opt'] - 1) * 100:+.2f}%")
        parts.append(f"f_m {(r['f_mechanical_GHz'] * 1e9 - ref['f_mech']) / 1e6:+.1f} MHz")
        if "rss" in ref and r["design"] == "Kersul2023":
            parts.append(f"main g0 {(r['g0_kHz'] * 1e3 / ref['g0'] - 1) * 100:+.1f}%")
            parts.append(f"√Σg0² {(r['rss_g0_kHz'] * 1e3 / ref['rss'] - 1) * 100:+.1f}%")
        elif r["design"] == "Kersul2023":
            parts.append(f"√Σg0² against g0 {(r['rss_g0_kHz'] * 1e3 / ref['g0'] - 1) * 100:+.1f}%")
        else:
            parts.append(f"g0 {(r['g0_kHz'] * 1e3 / ref['g0'] - 1) * 100:+.1f}%")
        if ref.get("g_pe"):
            parts.append(f"g_PE {(abs(r['g_PE_kHz']) * 1e3 / ref['g_pe'] - 1) * 100:+.1f}%")
        out(f"  {r['run']} against {label}: " + ", ".join(parts))

    out("\nagainst the papers and the group's earlier models")
    for r in rows:  # every run: chen-grading0.6 and the convergence runs too, not only chen and kersul
        if r["design"] in PAPER:
            against(r, "the paper", PAPER[r["design"]])
            for mesh, ref in GROUP[r["design"]].items():
                against(r, f"group {mesh}", ref)

    for graded, uniform in GRADED_UNIFORM:
        if graded not in by_name or uniform not in by_name:
            continue
        g, u = by_name[graded], by_name[uniform]
        df_m = (g["f_mechanical_GHz"] - u["f_mechanical_GHz"]) * 1e3
        dg0 = (g["g0_kHz"] / u["g0_kHz"] - 1) * 100
        verdict = "PASS" if abs(df_m) <= 0.2 and abs(dg0) <= 0.1 else "FAIL"
        out(f"\ngraded against uniform, Chen 2026, {graded} against {uniform} (pass: 0.2 MHz in f_m and 0.1% in g0)")
        out(
            f"  f_o {(g['f_optical_THz'] / u['f_optical_THz'] - 1):+.2e}, Q_o {(g['Q_optical'] / u['Q_optical'] - 1):+.2e}, "
            f"f_m {df_m:+.3f} MHz, g0 {dg0:+.3f}%, √Σg0² {(g['rss_g0_kHz'] / u['rss_g0_kHz'] - 1) * 100:+.3f}%: {verdict}"
        )

    ladders = (
        ("chen", "chen-medium", CONVERGENCE),
        ("chen-grading0.6", "chen-grading0.6-medium", CONVERGENCE_06),
        ("chen-grading0.6-type1", "chen-grading0.6-medium-type1", CONVERGENCE_06_TYPE1),
    )
    for base, medium, names in ladders:
        ladder = [by_name[n] for n in names if n in by_name]
        if len(ladder) < 2:
            continue
        out(f"\nmesh convergence, Chen 2026, {base} and one target raised at a time: relative change")
        for reference in (medium, base):
            if reference not in by_name:
                continue
            ref = by_name[reference]
            out(f"against {reference}")
            out(f"{'run':30} " + " ".join(f"{q.rsplit('_', 1)[0]:>14}" for q in QUANTITIES))
            for r in ladder:
                if r is not ref:
                    out(f"{r['run']:30} " + " ".join(f"{r[q] / ref[q] - 1:>+14.2e}" for q in QUANTITIES))
        if medium in by_name and base in by_name:
            changes = {q: abs(by_name[base][q] / by_name[medium][q] - 1) for q in QUANTITIES if q != "Q_optical"}
            ok = all(c <= 1e-3 for c in changes.values())
            out(
                f"smoke against medium, tolerance 1e-3: {'CONVERGED' if ok else 'NOT CONVERGED'} ("
                + ", ".join(f"{q} {c:.1e}" for q, c in changes.items())
                + ")"
            )

    pairs = (
        ("chen-grading0.6-type1", "chen-grading0.6", "HCurl type1 against full, grading 0.6"),
        ("chen-type1", "chen-grading0.6-type1", "grading 0.3 against 0.6, HCurl type1"),
        (
            "chen-grading0.6-curvature3-floor-type1",
            "chen-grading0.6-curvature3-type1",
            "radius / 3 in the core only (strip and nearest row; a floor beyond) against everywhere",
        ),
        (
            "chen-grading0.6-curvature3-strip-floor-type1",
            "chen-grading0.6-curvature3-type1",
            "radius / 3 in the strip only (a floor from the nearest row on) against everywhere",
        ),
        ("chen-grading0.6-curvature4-type1", "chen-grading0.6-curvature3-type1", "radius / 4 against / 3"),
        ("chen-curvature3-type1", "chen-grading0.6-curvature3-type1", "grading 0.3 against 0.6, at radius / 3"),
        ("chen-curvature3-type1", "chen-type1", "radius / 3 against / 2, at grading 0.3"),
        ("chen-default", "chen-grading0.6", "the default mesh against radius / 2 everywhere, grading 0.6, full space"),
        ("chen-default", "chen-grading0.6-curvature3-floor-type1", "full space against type1, the default mesh"),
        (
            "kersul-default",
            "kersul-grading0.6",
            "the default mesh against radius / 2 everywhere, grading 0.6, full space",
        ),
        ("chen-grading0.6-pe", "chen-grading0.6", "the same run again (11 November against now)"),
        ("chen-grading0.6-fillet32.5", "chen-grading0.6-pe", "C-hole convex fillet 32.5 nm against 40 nm"),
        ("chen-grading0.6-fillet32.5", "chen-grading0.6", "C-hole convex fillet 32.5 nm against 40 nm (11 November)"),
        ("ren-7rows-default", "ren-default", "Ren 2020 with 7 rows and 7 mirror cells against the published"),
        (
            "chen-grading0.6-strip-length0.5-floor-type1",
            "chen-grading0.6-type1",
            "the cheapest mesh (strip core, length 0.5, floor) against the default coarsening, type1",
        ),
        (
            "chen-grading0.6-strip-length0.5-floor",
            "chen-grading0.6",
            "the cheapest mesh (strip core, length 0.5, floor) against the default coarsening, full space",
        ),
    )
    for name, reference, label in pairs:
        if name in by_name and reference in by_name:
            r, ref = by_name[name], by_name[reference]
            out(f"\n{label}: {name} against {reference}, relative change (type1's Q_o is not converged)")
            out("  " + ", ".join(f"{q.rsplit('_', 1)[0]} {r[q] / ref[q] - 1:+.2e}" for q in QUANTITIES))


def parse_value(text):
    """A value of a run's .csv as it was in the row: int, float, bool or text.

    Parameters
    ----------
    text : str
        The cell.

    Returns
    -------
    bool, int, float or str
        True or False for "True" and "False", an int or a float if it reads as one, else the text.
    """
    if text in ("True", "False"):
        return text == "True"
    for kind in (int, float):
        try:
            return kind(text)
        except ValueError:
            pass
    return text


def main():
    """Run the chosen runs (or report an earlier run's .csv) and write the results and the comparisons."""
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--threads", type=int, default=os.cpu_count())
    parser.add_argument("--memory-fraction", type=float, help="ps.limit_memory fraction (default 0.9; with --test 0.5)")
    parser.add_argument(
        "--memory-gb",
        type=float,
        help="limit factorizations to this many GB (a shared computer); overrides the fraction",
    )
    parser.add_argument("--only", nargs="+", choices=RUNS, metavar="RUN", help=f"run only these: {RUNS}")
    parser.add_argument("--check-only", action="store_true", help="mesh, and print sizes and predicted memory only")
    parser.add_argument("--save", action="store_true", help="save each cavity's modes and g0 in a run folder")
    parser.add_argument("--test", action="store_true", help="tiny cavities and cells: a quick test of this script")
    parser.add_argument("--report", metavar="CSV", help="print the summary and comparisons of an earlier run's .csv")
    args = parser.parse_args()
    if args.report:
        with open(args.report, newline="", encoding="utf-8") as handle:
            rows = [{k: parse_value(v) for k, v in row.items()} for row in csv.DictReader(handle)]
        report(rows, print)
        return
    args.memory_fraction = args.memory_fraction or (0.5 if args.test else 0.9)
    names = args.only or (["bands", "chen", "kersul"] if args.test else RUNS)
    names = [n for n in RUNS if n in names]  # the order above

    import phofo_sim as ps

    path = start_output("snowflake_cavities", __file__, args.threads, check_only=args.check_only)
    args.stamp = COMPUTER.search(path.stem)["stamp"]  # the date in the file's name, for the --save folders
    table = path.with_suffix(".csv")
    table.unlink(missing_ok=True)  # a row is appended as each run ends
    kind = "test" if args.test else "check" if args.check_only else "run"
    out = print
    out(
        f"Snowflake cavities ({kind}), {available_memory_gb() or float('nan'):.0f} GB free, limit "
        f"{memory_limit(args):.0f} GB for each solve"
    )
    out(f"runs: {', '.join(names)}")

    rows, x_class_of = [], {}
    for name in names:
        started = time.perf_counter()
        try:
            if name in BAND_RUNS:
                run_bands(ps, args, out, *BAND_RUNS[name])
                continue
            row = run_cavity(ps, name, args, x_class_of, out)
            if row:
                rows.append(row)
                append_row(table, row)
                out(", ".join(f"{k} {v:.7g}" if isinstance(v, float) else f"{k} {v}" for k, v in row.items()))
        except Exception as error:  # keep going with the other runs
            traceback.print_exc()
            out(f"FAILED after {time.perf_counter() - started:.0f} s: {type(error).__name__}: {error}")

    if rows:
        report(rows, out)


if __name__ == "__main__":
    main()
