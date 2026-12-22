r"""Benchmark: the series resonances of fully electroded PZT-5H disks against their diameter-to-thickness ratio.

Kunkel, Locke & Pikeroen, IEEE TUFFC 37, 316 (1990): PZT-5H disks 2.54 mm thick, poled along z, electrodes on both
faces, d/t from 0.2 to 10, computed with an axisymmetric finite-element code. Frequencies are given as
Ω = f / f0, f0 = sqrt(c44^E / ρ) / 2t = 344.7 kHz. Their constants (Table I) are `PZT("PZT-5H")`'s.

Here a 3D octant of the disk (mirror planes x, y, z = 0; the top electrode on z = t/2, the bottom one its image across
the z plane), in the class that couples to the electrodes. The series resonances are its modes with the electrodes
shorted that move when they are opened (`pzt_cube.active_modes`): the modes of the class with cos 4θ and higher carry
no net charge and stay put.

The reference values (BENCHMARK_DATA.md, "PZT-5H disks"): mode 1 at d/t = 0.2, Ω = 1.538, printed; modes 1 and 2 at
d/t = 1 to 5 read off their Fig. 2 (to about ±0.012 in Ω). Their mesh (linear triangles, 6 × 22 for every d/t) they
estimate puts their frequencies 1.5 to 2 % high at d/t = 7. Ours, converged to 1e-4: mode 1 within 1.1 % of theirs
(below, but for +1.1 % at d/t = 3); mode 2 below theirs by 3.3 % at d/t = 2, where it is the strongly coupled mixture
of the length expander and the radial mode, falling to 0.7 % at d/t = 5. The tolerance, 4 %, holds their mesh and the
reading.
"""

from __future__ import annotations

import time
from typing import TYPE_CHECKING

import numpy as np

from ..materials.piezoelectric import PZT_GRADES
from . import BenchmarkReport, Comparison, references
from .pzt_cube import active_modes, coupled_frequencies
from .shared import name_octant_faces

if TYPE_CHECKING:
    from ..model import Model

THICKNESS = 2540.0  # µm
DENSITY, C44 = PZT_GRADES["PZT-5H"]["density"], PZT_GRADES["PZT-5H"]["stiffness"][4]  # kg/m³, Pa: Kunkel's Table I
F0 = np.sqrt(C44 / DENSITY) / (2 * THICKNESS * 1e-6)  # Hz: Kunkel's f0, 344.7 kHz
LOWEST = 0.05  # Ω: the bottom of the window, below every mode of the class (the lowest at d/t 5 is Ω 0.43)
ABOVE = 1.15  # the top of the window, over the highest Ω compared: the mode and its Fig. 2 reading's error inside

LEVELS = {
    "smoke": dict(order=3, per=2),  # elements of the smaller of radius and half thickness
    "full": dict(order=4, per=4),
}


def disk_octant(ratio: float, per: float, order: int) -> Model:
    """The octant of a PZT-5H disk of d/t = `ratio`: ``sym_x``, ``sym_y``, ``sym_z``, ``electrode_top``, ``free``.

    Parameters
    ----------
    ratio : float
        The diameter over the thickness.
    per : float
        Elements across the smaller of the radius and the half thickness.
    order : int
        The element order, to which the mesh is curved.

    Returns
    -------
    Model
        Region "pzt", with its mirror planes x, y and z.
    """
    from netgen.occ import Box, Cylinder, OCCGeometry, Pnt, Z
    from ngsolve import Mesh

    from ..materials import PZT
    from ..model import Model

    radius, half = ratio * THICKNESS / 2, THICKNESS / 2
    shape = (Cylinder(Pnt(0, 0, 0), Z, radius, half) * Box(Pnt(0, 0, 0), Pnt(radius, radius, half))).mat("pzt")
    name_octant_faces(shape).faces.Max(Z).name = "electrode_top"
    mesh = Mesh(OCCGeometry(shape).GenerateMesh(maxh=min(radius, half) / per))
    mesh.Curve(order)
    return Model.from_mesh(
        mesh, {"pzt": PZT("PZT-5H")}, mirrors=("x", "y", "z"), nominal={"mechanics": 1e5}, name="disk"
    )


def series_resonances(ratio: float, top: float, order: int, per: float, backend: str = "auto") -> np.ndarray:
    """Ω of the disk's series resonances below Ω = `top`, rising: the shorted modes that move when the electrodes
    open (all of them when every open one lies above the window).

    Parameters
    ----------
    ratio : float
        The diameter over the thickness.
    top : float
        The top of the window, in Ω.
    order : int
        The element order.
    per : float
        Elements across the smaller of the radius and the half thickness.
    backend : str, default "auto"
        The direct solver.

    Returns
    -------
    ndarray of float
        Ω = f / f0.
    """
    model = disk_octant(ratio, per, order)
    window = (LOWEST * F0, top * F0)
    shorted, opened = (coupled_frequencies(model, c, window, order, backend) for c in ("grounded", "floating"))
    return active_modes(shorted, opened)[0] / F0


def run(level: str = "smoke", ratios: list[float] | None = None, backend: str = "auto") -> BenchmarkReport:
    """The disks' lowest series resonances against Kunkel et al.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        The mesh.
    ratios : list of float, optional
        The d/t to run, from those of the reference; default all.
    backend : str, default "auto"
        The direct solver.

    Returns
    -------
    BenchmarkReport
        Ω of modes 1 and 2 against the reference, per d/t.

    Raises
    ------
    ValueError
        For a d/t that the reference does not have.
    """
    reference = references("pzt_disks")
    settings = LEVELS[level]
    known = {p[0] for p in reference["points"]}
    unknown = sorted(set(ratios or ()) - known)
    if unknown:
        raise ValueError(f"No reference for d/t {unknown}: the reference has {sorted(known)}.")
    points = [p for p in reference["points"] if ratios is None or p[0] in ratios]
    report = BenchmarkReport("pzt_disks", level)
    started = time.perf_counter()
    for ratio in sorted({p[0] for p in points}):
        wanted = [p for p in points if p[0] == ratio]
        top = ABOVE * max(p[2] for p in wanted)
        ours = series_resonances(ratio, top, settings["order"], settings["per"], backend)
        for _, mode, published, how in wanted:
            value = ours[mode - 1] if len(ours) >= mode else float("nan")
            report.comparisons.append(
                Comparison(f"d/t {ratio:g}, mode {mode} (Ω)", value, published, reference["rel_tol"], f"Kunkel {how}")
            )
        report.notes[f"d/t {ratio:g}"] = "series Ω " + ", ".join(f"{w:.4f}" for w in ours)
    report.notes["f0"] = f"{F0 / 1e3:.1f} kHz"
    report.notes["seconds"] = f"{time.perf_counter() - started:.1f}"
    return report
