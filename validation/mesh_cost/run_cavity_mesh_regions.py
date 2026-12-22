"""Where the snowflake cavity's elements and optical unknowns are: an experiment, 12 November 2026.

The Chen 2026 octant at smoke has 63% of its elements in the air and 18% in the PML (79k, where the mirror cell has
651). On the mirror cell 91% of the air elements were inside the holes or within 100 nm of the slab, so a smaller
air box saves little; the PML is not understood. This script meshes the cavity (no solve) and counts, per part of
the model, the elements, their mean size and the optical unknowns (second-order HCurl, the full space and type1)::

    air       in the holes (below the slab top), in the end gap beside the slab's end, and above the slab in
              layers 0-0.1, 0.1-0.25, 0.25-0.5 and beyond 0.5 µm
    PML       the end (x beyond the air), the side (y beyond it), the top (z beyond it), and their edges and
              corners; each beside the slab (z below its top) or above it
    silicon   the core (|y| below the core's edge), the next 2 µm, beyond; and the silicon in the PML
    the air in the holes and up to 0.5 µm above is split in y the same way (the coarsening grows away from the core)
    and with --along-x a second table: the unknowns in 1 µm slices along the line (x), by part and in the core

The bands in y are the same for every variant: the C-hole strip (|y| < hCell/2), the nearest snowflake row (where
snowflake.cavity's core ends), the next 2 µm of rows, and beyond. The variants (VARIANTS) change where the
coarsening starts and how fast it grows, after the group's earlier graded meshes (the strip fine, the snowflake
rows in bands at 175, 200 and 300 nm)::

    default                     snowflake.cavity's core (strip and nearest row), Coarsening() (length 1, up to 3x)
    strip-core                  the core is the strip only
    strip-core-length0.5        and the factor grows twice as fast (1 + d / 0.5 µm)
    strip-core-length0.5-max4   and up to 4x: the fillet refinement then reaches 50 nm in the outer rows
    strip-core-floor            strip-core with a floor on the fillet refinement, FILLET_FLOOR: 40 nm to the
                                middle of row 2, 50 nm to row 4, 100 nm beyond
    strip-core-length0.5-floor  strip-core-length0.5 with that floor
    curvature3                  the fillets at radius / 3 instead of / 2 (curvature_safety 3), everywhere
    curvature3-floor            and the floor from the default core's edge on: radius / 3 in the strip and the
                                nearest row, that floor beyond
    curvature3-strip-core-floor the same with the strip as the core: the floor from the nearest row on

Run from the repository root::

    python validation/mesh_cost/run_cavity_mesh_regions.py --threads 16       # Chen 2026, grading 0.6, every variant
    python validation/mesh_cost/run_cavity_mesh_regions.py --threads 16 --grading 0.3 --variants default --along-x
    python validation/mesh_cost/run_cavity_mesh_regions.py --threads 16 --design Kersul2023
    python validation/mesh_cost/run_cavity_mesh_regions.py --test            # a tiny cavity: a test of this script

Meshing only: a few GB of memory, about 10 minutes per mesh. Writes
validation/mesh_cost/results/cavity_mesh_regions_<arguments>_<computer>_<date>.txt (run_output.py). Its counts
chose the meshes compared in VALIDATION.md, "Where the Chen 2026 cavity needs its fine fillets" (the strip core,
Coarsening(length=0.5) and the fillet floor), and "Chen 2026 and Kersul 2023 cavities against the group's earlier
models" (where the air's elements are).
"""

import argparse
import dataclasses
import datetime
import os
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # validation/: run_output

from run_output import start_output  # noqa: E402

AIR_LAYERS = (0.1, 0.25, 0.5)  # µm above the slab top
FAR = 2.0  # µm beyond the default core in y: where the default coarsening reaches 3x
# the coarsening variants: core "default" (the C-hole strip and the nearest snowflake row, snowflake.cavity's) or
# "strip" (the strip only, |y| < hCell/2, as the group's earlier graded meshes), and Coarsening parameters changed
VARIANTS = {  # name: (core, Coarsening changes, fillet floor, other mesh settings)
    "default": ("default", {}, False, {}),
    "strip-core": ("strip", {}, False, {}),
    "strip-core-length0.5": ("strip", {"length": 0.5}, False, {}),
    "strip-core-length0.5-max4": ("strip", {"length": 0.5, "max_factor": 4.0}, False, {}),
    "strip-core-floor": ("strip", {}, True, {}),
    "strip-core-length0.5-floor": ("strip", {"length": 0.5}, True, {}),
    # the fillets at radius / 3 (f_m moved 9.6 MHz with them, 12 November): everywhere, and only in the core
    "curvature3": ("default", {}, False, {"curvature_safety": 3.0}),
    "curvature3-floor": ("default", {}, True, {"curvature_safety": 3.0}),
    "curvature3-strip-core-floor": ("strip", {}, True, {"curvature_safety": 3.0}),
}
# The smallest element sizes in the snowflake bands of the group's earlier model: 40 nm from the strip to the middle of
# row 2 (the nearest row is row 0), 50 nm to the middle of row 4, 100 nm beyond. Here only as a floor on the fillet
# refinement (meshing.curvature_points), from the edge of the variant's core on; there they bound every element
# of the band.
FILLET_FLOOR = ((2, 0.040), (4, 0.050), (None, 0.100))  # (up to the middle of row ..., floor in µm)


def fillet_floor(points, design, start):
    """The floor on the fillet refinement at each point: none inside the core's edge, then FILLET_FLOOR.

    Parameters
    ----------
    points : ndarray of float, shape (N, 3)
        The points, in µm.
    design : CHoleCavity
        The cavity design: its strip and row pitch place the bands of FILLET_FLOOR.
    start : float
        The core's edge, in µm: no floor for |y| < start.

    Returns
    -------
    ndarray of float, shape (N,)
        The floor at each point, in µm (0 where there is none).
    """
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
        The cavity design (see `fillet_floor`); None takes the floor off again.
    start : float, optional
        The core's edge, in µm.
    """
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


# published("Chen2026") has a 32.5 nm convex C-hole fillet since 13 November; this script's runs, and the
# group's earlier models they are compared with, have 40 nm.
FILLET_AS_BEFORE = {"Chen2026": {"convex_fillet": 0.040}}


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


def element_table(mesh):
    """The region, vertices, centroid and volume of each volume element.

    Parameters
    ----------
    mesh : ngsolve.Mesh
        A tetrahedral mesh.

    Returns
    -------
    regions : ndarray of str, shape (n,)
        The region name of each element.
    corners : ndarray of int, shape (n, 4)
        The vertex numbers of each element.
    centroids : ndarray of float, shape (n, 3)
        The centroid of each element, in µm.
    volumes : ndarray of float, shape (n,)
        The volume of each element as a straight tetrahedron, in µm³ (the curving moves only the boundary ones, a
        little).
    """
    from ngsolve import VOL

    points = np.array([vertex.point for vertex in mesh.vertices])
    regions, corners = [], []
    for element in mesh.Elements(VOL):
        regions.append(element.mat)
        corners.append([vertex.nr for vertex in element.vertices])
    corners = np.array(corners)
    p = points[corners]  # (n, 4, 3): straight tetrahedra (the curving moves only the boundary ones, a little)
    volumes = np.abs(np.einsum("ij,ij->i", p[:, 1] - p[:, 0], np.cross(p[:, 2] - p[:, 0], p[:, 3] - p[:, 0]))) / 6
    return np.array(regions), corners, p.mean(axis=1), volumes


def y_band(y, design):
    """Which band in y each point is in, the same for every variant.

    The bands are the C-hole strip, the nearest snowflake row (the default core ends there), the next FAR µm of rows,
    and beyond.

    Parameters
    ----------
    y : ndarray of float
        The y of each point, in µm, at or above 0.
    design : CHoleCavity
        The cavity design.

    Returns
    -------
    ndarray of str
        The band of each point: "strip", "nearest row", "rows to +2 µm" (for FAR 2) or "beyond".
    """
    strip, core = design.strip / 2, design.strip / 2 + design.row_pitch
    return np.select(
        [y < strip, y < core, y < core + FAR], ["strip", "nearest row", f"rows to +{FAR:g} µm"], default="beyond"
    )


def classify(regions, centroids, structure, design):
    """A label per element: which part of the model it is in.

    Parameters
    ----------
    regions : ndarray of str, shape (n,)
        The region name of each element (si, si_pml, air, pml).
    centroids : ndarray of float, shape (n, 3)
        The centroid of each element, in µm.
    structure : Structure
        The cavity structure: where its PML starts.
    design : CHoleCavity
        The cavity design.

    Returns
    -------
    labels : ndarray of object, shape (n,)
        The part of each element, e.g. "air, in the holes, strip" or "pml end+top, above the slab".
    beyond_y : ndarray of str, shape (n,)
        The band in y of each element (`y_band`).
    """
    t = design.thickness
    top = t / 2
    air_end, side, z_air = structure.pml.start
    x_high = design.extent()[1]
    x, y, z = centroids.T
    beyond_y = y_band(y, design)
    labels = np.empty(len(regions), dtype=object)
    for i, (region, xi, yi, zi) in enumerate(zip(regions, x, y, z)):
        if region == "si":
            labels[i] = f"si, {beyond_y[i]}"
        elif region == "si_pml":
            labels[i] = "si_pml"
        elif region == "air":
            if zi < top:
                labels[i] = f"air, in the holes, {beyond_y[i]}" if xi <= x_high else "air, end gap beside the slab"
            else:
                above = zi - top
                layer = next(
                    (f"{low:g}-{high:g}" for low, high in zip((0,) + AIR_LAYERS, AIR_LAYERS) if above < high), None
                )
                labels[i] = (
                    f"air, {layer} µm above, {beyond_y[i]}" if layer else f"air, beyond {AIR_LAYERS[-1]:g} µm above"
                )
        elif region == "pml":
            parts = [
                name for name, beyond in (("end", xi > air_end), ("side", yi > side), ("top", zi > z_air)) if beyond
            ]
            part = "+".join(parts) or "inside?"
            labels[i] = f"pml {part}, {'beside the slab' if zi < top else 'above the slab'}"
        else:
            labels[i] = region
    return labels, beyond_y


def element_dofs(space, mesh):
    """For each volume element, the numbers of the HCurl unknowns it touches.

    Parameters
    ----------
    space : ngsolve.HCurl
        The finite-element space on ``mesh``.
    mesh : ngsolve.Mesh
        The mesh.

    Returns
    -------
    list of tuple of int
        The unknown numbers of each volume element, in element order.
    """
    from ngsolve import VOL, ElementId

    return [space.GetDofNrs(ElementId(VOL, k)) for k in range(mesh.ne)]


def report(labels, volumes, dofs_full, dofs_type1, total_full, total_type1, out=print):
    """The table per part: elements, mean element size and unknowns of both spaces, each with its share.

    An unknown on a face or edge between two parts counts in both.

    Parameters
    ----------
    labels : ndarray of object, shape (n,)
        The part of each element (`classify`).
    volumes : ndarray of float, shape (n,)
        The volume of each element, in µm³.
    dofs_full : list of tuple of int
        The unknowns of each element in the full HCurl space (`element_dofs`).
    dofs_type1 : list of tuple of int
        The same in the type1 space.
    total_full : int
        The number of unknowns of the full space.
    total_type1 : int
        The number of unknowns of the type1 space.
    out : callable, default print
        Writes one line.
    """
    order = sorted(set(labels), key=lambda s: (s.split(",")[0].split(" ")[0], s))
    out(
        f"  {'part':40} {'elements':>9} {'share':>6} {'mean h (nm)':>11} {'unknowns, full':>15} {'share':>6} "
        f"{'type1':>10} {'share':>6}"
    )
    n = len(labels)
    for label in order:
        mask = labels == label
        h = (6 * np.sqrt(2) * volumes[mask].mean()) ** (1 / 3) * 1e3  # edge of a regular tetrahedron, nm
        full = len(np.unique(np.concatenate([dofs_full[k] for k in np.flatnonzero(mask)])))
        type1 = len(np.unique(np.concatenate([dofs_type1[k] for k in np.flatnonzero(mask)])))
        out(
            f"  {label:40} {mask.sum():>9,} {mask.sum() / n:>6.1%} {h:>11.0f} {full:>15,} {full / total_full:>6.1%} "
            f"{type1:>10,} {type1 / total_type1:>6.1%}"
        )
    out("  (an unknown on a face or edge between two parts counts in both)")


def group_of(label):
    """The coarse part of a label, for the table along x.

    Parameters
    ----------
    label : str
        The part of an element (`classify`).

    Returns
    -------
    str
        "air in the holes", "air to 0.25 µm", "air beyond", "si" or "pml" (pml and si_pml).
    """
    if label.startswith("air, in the holes"):
        return "air in the holes"
    if label.startswith(("air, 0-0.1", "air, 0.1-0.25")):
        return "air to 0.25 µm"
    if label.startswith("air"):
        return "air beyond"
    if label.startswith("si,"):
        return "si"
    return "pml"  # pml and si_pml


def report_x(labels, centroids, beyond_y, dofs_full, total_full, design, out=print):
    """Unknowns (full space) in 1 µm slices along the line, by part, and how many of them lie in the core in y.

    Parameters
    ----------
    labels : ndarray of object, shape (n,)
        The part of each element (`classify`).
    centroids : ndarray of float, shape (n, 3)
        The centroid of each element, in µm.
    beyond_y : ndarray of str, shape (n,)
        The band in y of each element (`y_band`).
    dofs_full : list of tuple of int
        The unknowns of each element in the full HCurl space.
    total_full : int
        The number of unknowns of the full space.
    design : CHoleCavity
        The cavity design: where the slab ends and where its C-holes are.
    out : callable, default print
        Writes one line.
    """
    x_high = design.extent()[1]
    edges = [float(e) for e in range(int(np.ceil(x_high)))] + [x_high, np.inf]
    x = centroids[:, 0]
    groups = np.array([group_of(label) for label in labels])
    names = ["air in the holes", "air to 0.25 µm", "air beyond", "si", "pml"]
    holes = ", ".join(f"{n} {xc:.2f}" for n, xc, _ in design.line() if xc >= 0)
    out(f"\n  along x (C-hole number and its x in µm: {holes}); unknowns of the full space")

    def unknowns(mask):
        indices = np.flatnonzero(mask)
        return len(np.unique(np.concatenate([dofs_full[k] for k in indices]))) if len(indices) else 0

    out(
        f"  {'x (µm)':>12} {'elements':>9} {'unknowns':>10} {'share':>6} {'in the core':>11} "
        + " ".join(f"{name:>16}" for name in names)
    )
    for low, high in zip(edges[:-1], edges[1:]):
        in_slice = (x >= low) & (x < high)
        span = f"{low:.2f}-{high:.2f}" if np.isfinite(high) else f"beyond {low:.2f}"
        everything = unknowns(in_slice)
        out(
            f"  {span:>12} {in_slice.sum():>9,} {everything:>10,} {everything / total_full:>6.1%} "
            f"{unknowns(in_slice & np.isin(beyond_y, ['strip', 'nearest row'])):>11,} "
            + " ".join(f"{unknowns(in_slice & (groups == name)):>16,}" for name in names)
        )
    out("  (in the core: the strip and the nearest row, the default core; pml includes si_pml)")


def run(ps, args, grading, variant):
    """Mesh the cavity for one variant and grading, and report where its elements and unknowns are.

    Parameters
    ----------
    ps : module
        The phofo_sim package (not used).
    args : argparse.Namespace
        The command-line arguments: design, test (a tiny cavity) and along_x (also the table along x).
    grading : float
        Netgen's grading.
    variant : str
        A key of VARIANTS.

    Returns
    -------
    dict
        The row for the summary: variant, grading, elements, full and type1 (unknowns of the two spaces), bands (the
        unknowns of the full space in each band in y) and status (the mesh report's status line).
    """
    from ngsolve import HCurl

    from phofo_sim.geom import snowflake
    from phofo_sim.mesh.meshing import Coarsening

    design = snowflake.published(args.design).replace(**FILLET_AS_BEFORE.get(args.design, {}))
    overrides = {"grading": grading}
    if args.test:
        design = design.replace(rows=1, defect_cells=2, right_cells=1)
        overrides.update(points_per_wavelength={"optics": 3, "mechanics": 3}, perimeter=8)
    structure = as_before_13_november(snowflake.cavity(design))  # the variants are measured from it
    core, changes, floor, settings = VARIANTS[variant]
    if core == "strip":
        structure.core = [((None, -design.strip / 2, None), (None, design.strip / 2, None))]
    overrides["coarsening"] = dataclasses.replace(Coarsening(), **changes)
    overrides.update(settings)
    core_edge = structure.core[0][1][1]
    floors = ", ".join(
        f"{size * 1e3:.0f} nm" + (f" to row {row}" if row is not None else " beyond") for row, size in FILLET_FLOOR
    )
    print(
        f"\n== {structure.name}{' (test size)' if args.test else ''}, smoke, grading {grading:g}, variant {variant}: "
        f"core |y| < {core_edge:.3f} µm, {overrides['coarsening']}"
        + (f", curvature_safety {settings['curvature_safety']:g}" if "curvature_safety" in settings else "")
        + (f", fillet floor from the core's edge: {floors}" if floor else "")
    )
    print(f"meshing, started {datetime.datetime.now():%H:%M}")
    started = time.perf_counter()
    use_fillet_floor(design if floor else None, core_edge)
    try:
        model = structure.mesh("smoke", quiet=True, **overrides)
    finally:
        use_fillet_floor(None)
    for line in str(model.report).splitlines():
        if "straightened" in line or "quality" in line:
            print("  " + line.strip())
    mesh = model.mesh
    print(
        f"{mesh.ne:,} elements, {mesh.nv:,} vertices ({time.perf_counter() - started:.0f} s); {model.report.status_line()}"
    )
    for line in str(model.report).splitlines():
        if "PML along" in line or "points per wavelength" in line:
            print("  " + line.strip())
    air_end, side, z_air = structure.pml.start
    print(
        f"air box: x up to {air_end:.3f}, y up to {side:.3f}, z up to {z_air:.3f} µm (slab top {design.thickness / 2:.3f});"
        f" PML {structure.pml.thickness:g} µm; strip |y| < {design.strip / 2:.3f} µm, nearest row to "
        f"{design.strip / 2 + design.row_pitch:.3f} µm; slab ends at x = {design.extent()[1]:.3f} µm"
    )
    started = time.perf_counter()
    regions, _, centroids, volumes = element_table(mesh)
    labels, beyond_y = classify(regions, centroids, structure, design)
    full = HCurl(mesh, order=model.settings.order, complex=True)
    type1 = HCurl(mesh, order=model.settings.order, complex=True, type1=True)
    dofs_full, dofs_type1 = element_dofs(full, mesh), element_dofs(type1, mesh)
    print(
        f"HCurl order {model.settings.order}: {full.ndof:,} unknowns (full), {type1.ndof:,} (type1), before the mirror "
        f"and PEC conditions; counted in {time.perf_counter() - started:.0f} s"
    )
    report(labels, volumes, dofs_full, dofs_type1, full.ndof, type1.ndof)
    if args.along_x:
        report_x(labels, centroids, beyond_y, dofs_full, full.ndof, design)
    by_band = {}
    for band in ("strip", "nearest row", f"rows to +{FAR:g} µm", "beyond"):
        indices = np.flatnonzero(beyond_y == band)
        by_band[band] = len(np.unique(np.concatenate([dofs_full[k] for k in indices]))) if len(indices) else 0
    return dict(
        variant=variant,
        grading=grading,
        elements=mesh.ne,
        full=full.ndof,
        type1=type1.ndof,
        bands=by_band,
        status=model.report.status_line(),
    )


def summary(rows):
    """The variants side by side: elements, unknowns, and the unknowns in each band in y (full space).

    Parameters
    ----------
    rows : list of dict
        One row per mesh, from `run`. Nothing is written when it is empty.
    """
    if not rows:
        return
    bands = list(rows[0]["bands"])
    print(
        "\n== summary: unknowns of the full space (type1 0.67 times), in all and in each band in y (with the air above)"
    )
    print(
        f"  {'variant':28} {'grading':>7} {'elements':>9} {'unknowns':>10} {'type1':>10} "
        + " ".join(f"{b:>14}" for b in bands)
        + "  against the first"
    )
    reference = rows[0]
    for r in rows:
        print(
            f"  {r['variant']:28} {r['grading']:>7g} {r['elements']:>9,} {r['full']:>10,} {r['type1']:>10,} "
            + " ".join(f"{r['bands'][b]:>14,}" for b in bands)
            + f"  {r['full'] / reference['full']:.2f}x"
        )
    for r in rows:
        print(f"  {r['variant']}, grading {r['grading']:g}: {r['status']}")


def main():
    """Mesh the cavity for each grading and variant, and write the tables and the summary."""
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--threads", type=int, default=os.cpu_count())
    parser.add_argument("--design", default="Chen2026", help="a published cavity: Chen2026, Kersul2023, Ren2020")
    parser.add_argument("--grading", type=float, nargs="+", default=[0.6], help="netgen's grading, one mesh each")
    parser.add_argument("--variants", nargs="+", choices=list(VARIANTS), default=list(VARIANTS), help="see above")
    parser.add_argument("--along-x", action="store_true", help="also the table along x (1 µm slices)")
    parser.add_argument("--test", action="store_true", help="a tiny cavity: a quick test of this script")
    args = parser.parse_args()
    import phofo_sim as ps

    start_output("cavity_mesh_regions", __file__, args.threads)
    print("Cavity mesh regions")
    started = time.perf_counter()
    rows = []
    try:
        for grading in args.grading:
            for variant in args.variants:
                rows.append(run(ps, args, grading, variant))
    finally:
        summary(rows)
        print(f"\n{time.perf_counter() - started:.0f} s")


if __name__ == "__main__":
    main()
