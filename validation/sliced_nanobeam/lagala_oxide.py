"""La Gala's sliced nanobeam (phofo_sim.benchmarks.lagala2022) standing on the buried oxide that the release leaves.

The stress of the thermal oxide, rather than a stress of the device layer, is what tensions the beam.

Before release the BOX lies under the whole device layer with the compressive stress of a thermal oxide, held by
the handle. The HF release etches it isotropically, coming in through every opening of the device layer: at depth
d below the device layer the oxide is gone within sqrt(R² - d²) of an opening, R being the undercut at the device
layer. The beam, notch, arms and corner squares come free, and the oxide is left as a pedestal under the bulk strip
between two rows of beams, its sides quarter circles, its corners rounded where the outline of the silicon turns
in. Its freed sides relax; the pedestal's top spreads, carrying the strip and the arms with it, and the beam between
them is pulled taut, by an amount that depends on where the oxide remains and how stiff the supports are.

The model (lengths in µm): mirror planes x = 0 and y = 0; from y = 0 to the middle of the bulk strip (y = 15,
halfway to the next row of beams, 30 µm pitch), where the oxide is far from any etch front and is held by the handle,
so the cut is clamped; the device layer z = 0 to t, the oxide -h to 0, and a block of the handle below it, clamped on
its bottom and far side.

Used by run_lagala_oxide.py, run_leijssen_oxide.py and plot_lagala_release.py next to it; the results belong to
VALIDATION.md, "La Gala 2022 sliced nanobeams on notches". From Python, with validation/sliced_nanobeam on the path::

    structure(notch=10, undercut=4.0)           a Structure (mesh it with .mesh(preset))

Run from the repository root (pictures of the geometry, nothing solved; written to validation/sliced_nanobeam/results/)::

    python validation/sliced_nanobeam/lagala_oxide.py --notch 10 --undercut 4
"""

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))  # the repository root: its phofo_sim first

import numpy as np  # noqa: E402

from phofo_sim.benchmarks import lagala2022 as lg  # noqa: E402
from phofo_sim.benchmarks.shared import isotropic_silicon  # noqa: E402
from phofo_sim.geom import primitives as P  # noqa: E402
from phofo_sim.materials import Isotropic  # noqa: E402

BOX = 3.0  # µm, La Gala 2022, Sec. 5: "the 3 μm thick buried oxide layer"
UNDERCUT = 4.0  # µm at the device layer [assumed: at least the BOX, to clear it under the beam; to be measured]
HANDLE = 10.0  # µm of the handle modelled under the oxide
HANDLE_BEYOND = 10.0  # µm of handle beyond the end of the bulk strip
MIDDLE = lg.ARM_REACH + lg.BULK / 2  # y of the middle of the bulk strip: 15 µm
# Pa, biaxial, before release: the buried oxide of an SOI wafer. A thermal oxide on silicon is quoted at -200 to
# -400 MPa; the expansion mismatch from where the oxide stops flowing (Okada & Tokumaru 1984 for silicon, E 72 GPa
# and nu 0.17 for the oxide) gives -257, -290 and -325 MPa from 900, 1000 and 1100 C; a Smart Cut wafer annealed
# at 1100 C, -380 MPa (Microsyst. Nanoeng. 12, 132 (2026), from a model of the process). What La Gala's modes ask
# for at a 4 um undercut (VALIDATION.md): -370 to -388 MPa with isotropic silicon, -441 to -459 with [100] along the
# beam; the undercut was not measured, and trades against the stress. The one default of the oxide-release scripts.
OXIDE_STRESS = -380e6
ZONES = {"strip": 0.5, "sio2": 1.0, "handle": 3.0}  # µm, the largest elements away from the device


def thermal_oxide(film_stress=OXIDE_STRESS):
    """Thermal SiO2 with its film stress before release.

    E = 72 GPa, ν = 0.17, ρ = 2200 kg/m³, n = 1.444 [typical values for a thermal oxide].

    Parameters
    ----------
    film_stress : float, default OXIDE_STRESS
        The film stress before release, in Pa: biaxial in the plane, compressive (negative).

    Returns
    -------
    Isotropic
        The material "SiO2 (thermal)".
    """
    return Isotropic("SiO2 (thermal)", n=1.444, E=72e9, nu=0.17, rho=2200, film_stress=film_stress)


def rectangles(notch, notch_width=lg.NOTCH_WIDTH):
    """The device layer of the whole device as rectangles (x0, y0, x1, y1), the beam without its holes.

    Parameters
    ----------
    notch : float
        The length of the notch between the beam and each arm, in µm; 0 for none.
    notch_width : float, default lg.NOTCH_WIDTH
        The width of the notch, in µm (the layout's 1/3 of the beam's width).

    Returns
    -------
    rects : list of tuple of float
        The rectangles (x0, y0, x1, y1) in µm: the beam, the notches, the arms and their corner squares, and last the
        bulk strips on both sides.
    reach : float
        The x where the strip ends, in µm.
    """
    half, w = lg.HALF_LENGTH, lg.WIDTH
    pieces, _ = lg.supports(notch)
    reach = half + notch + lg.ARM_WIDTH
    beam = [(-half, -w / 2, half, w / 2)]
    n = notch_width / 2
    notches = [(half, -n, half + notch, n), (-half - notch, -n, -half, n)] if notch else []
    y0, y1 = lg.ARM_REACH, lg.ARM_REACH + lg.BULK
    strips = [(-reach, y0, reach, y1), (-reach, -y1, reach, -y0)]
    return beam + notches + list(pieces) + strips, reach


def footprint(notch, notch_width=lg.NOTCH_WIDTH):
    """The device layer as a shapely polygon (the beam without its holes), and the x where the strip ends.

    Parameters
    ----------
    notch : float
        The length of the notch between the beam and each arm, in µm; 0 for none.
    notch_width : float, default lg.NOTCH_WIDTH
        The width of the notch, in µm.

    Returns
    -------
    shape : shapely.geometry.Polygon
        The device layer of the whole device, in µm.
    reach : float
        The x where the strip ends, in µm.
    """
    rects, reach = rectangles(notch, notch_width)
    return _union(rects), reach


def _union(rects):
    """The rectangles (x0, y0, x1, y1) as one shapely polygon."""
    from shapely.geometry import box
    from shapely.ops import unary_union

    return unary_union([box(*r) for r in rects])


def oxide_outline(notch, undercut=UNDERCUT, depth=0.0):
    """What is left of the oxide at a depth below the device layer, as a shapely polygon.

    Parameters
    ----------
    notch : float
        The length of the notch between the beam and each arm, in µm; 0 for none.
    undercut : float, default UNDERCUT
        The undercut R at the device layer, in µm.
    depth : float, default 0.0
        The depth d below the device layer, in µm.

    Returns
    -------
    shapely.geometry.Polygon or shapely.geometry.MultiPolygon
        The device layer shrunk by sqrt(R² - d²), the distance the etch reached there; the device layer itself if the
        etch did not reach that depth.
    """
    shape, _ = footprint(notch)
    reach = np.sqrt(max(undercut**2 - depth**2, 0.0))
    return shape.buffer(-reach, quad_segs=32) if reach > 0 else shape


def _edges_and_inner_corners(polygon):
    """The straight edges of a polygon's outline and of its holes (collinear pieces merged), as pairs of points,
    and its re-entrant corners (where the outline turns away from the inside), where the etch, coming round an
    opening's corner, reaches in as a sphere rather than along an edge."""
    from shapely.geometry.polygon import orient

    parts = polygon.geoms if polygon.geom_type == "MultiPolygon" else [polygon]
    edges, corners = [], []
    for part in parts:
        part = orient(part.simplify(0), 1.0)  # the inside on the left of every ring
        for ring in (part.exterior, *part.interiors):
            points = np.asarray(ring.coords)[:-1]
            for i, b in enumerate(points):
                a, c = points[i - 1], points[(i + 1) % len(points)]
                edges.append((b, c))
                turn = (b - a)[0] * (c - b)[1] - (b - a)[1] * (c - b)[0]
                if turn < 0:
                    corners.append(b)
    return edges, corners


def _near(points, low, high, distance):
    """Whether a set of 2D points comes within `distance` of the rectangle low-high."""
    points = np.atleast_2d(points)
    return (
        points[:, 0].min() < high[0] + distance
        and points[:, 0].max() > low[0] - distance
        and (points[:, 1].min() < high[1] + distance and points[:, 1].max() > low[1] - distance)
    )


def oxide_solid(notch, undercut=UNDERCUT, box_thickness=BOX, notch_width=lg.NOTCH_WIDTH):
    """The oxide left by an isotropic etch from the openings of the device layer, in the modelled quarter.

    That is the oxide under the device layer, less every point within `undercut` of an opening (the openings lie at
    z = 0, so the edges of the device layer swept by a ball of that radius: a cylinder along each edge, a sphere at
    each corner).

    Parameters
    ----------
    notch : float
        The length of the notch between the beam and each arm, in µm; 0 for none.
    undercut : float, default UNDERCUT
        The undercut at the device layer, in µm.
    box_thickness : float, default BOX
        The thickness of the buried oxide, in µm.
    notch_width : float, default lg.NOTCH_WIDTH
        The width of the notch, in µm.

    Returns
    -------
    netgen.occ.Solid or None
        The oxide, from z = -box_thickness to 0; None if no oxide is left.

    Raises
    ------
    ValueError
        If the undercut is less than sqrt((w/2)² + h²) and so leaves oxide under the beam: the beam would not be
        released.
    """
    if undercut < np.hypot(lg.WIDTH / 2, box_thickness):
        raise ValueError(
            f"An undercut of {undercut} µm leaves oxide under the beam (it needs sqrt((w/2)² + h²) = "
            f"{np.hypot(lg.WIDTH / 2, box_thickness):.2f} µm to clear it): the beam would not be released."
        )
    rects, reach = rectangles(notch, notch_width)
    return pedestal(_union(rects), rects, undercut, box_thickness, reach, MIDDLE)


def pedestal(shape, rects, undercut, box_thickness, x_far, y_far):
    """The oxide an isotropic etch leaves under a device layer, in the quarter 0 < x < x_far, 0 < y < y_far.

    Under each rectangle the etch has not cleared, a block of the BOX less every point within `undercut` of an
    opening.

    Parameters
    ----------
    shape : shapely.geometry.Polygon
        The outline of the device layer; the openings are where it is not.
    rects : sequence of tuple of float
        The device layer drawn as rectangles (x0, y0, x1, y1), in µm.
    undercut : float
        The undercut at the device layer, in µm.
    box_thickness : float
        The thickness of the buried oxide, in µm.
    x_far : float
        The x where the quarter ends, in µm.
    y_far : float
        The y where the quarter ends, in µm.

    Returns
    -------
    netgen.occ.Solid or None
        The oxide, from z = -box_thickness to 0; None if no oxide is left.
    """
    from netgen.occ import Cylinder, Pnt, Sphere, Vec
    from shapely.geometry import box

    reach = np.sqrt(max(undercut**2 - box_thickness**2, 0.0))
    left = shape.buffer(-reach, quad_segs=32) if reach > 0 else shape  # the widest the oxide is, at the handle
    oxide, kept = None, []
    for x0, y0, x1, y1 in rects:
        x0, y0, x1, y1 = max(x0, 0.0), max(y0, 0.0), min(x1, x_far), min(y1, y_far)
        # only where oxide is left: under the beam, the notch, the arms and the squares the etch took all of it
        if x1 - x0 > 1e-9 and y1 - y0 > 1e-9 and box(x0, y0, x1, y1).intersection(left).area > 1e-6:
            block = P.box((x0, y0, -box_thickness), (x1, y1, 0.0))
            oxide = block if oxide is None else oxide + block
            kept.append(((x0, y0), (x1, y1)))
    if oxide is None:
        return None
    edges, corners = _edges_and_inner_corners(shape)
    cutter = []
    for p, q in edges:
        if any(_near(np.array([p, q]), low, high, undercut) for low, high in kept):
            cutter.append(Cylinder(Pnt(p[0], p[1], 0.0), Vec(q[0] - p[0], q[1] - p[1], 0.0), undercut,
                                   float(np.hypot(*(q - p)))))  # fmt: skip
    for p in corners:
        if any(_near(p, low, high, undercut) for low, high in kept):
            cutter.append(Sphere(Pnt(p[0], p[1], 0.0), undercut))
    for piece in cutter:
        oxide = oxide - piece
    return oxide


def silicon_solid(notch, gap=0.065, notch_width=lg.NOTCH_WIDTH):
    """The device layer in the modelled quarter, as two solids and the x where the strip ends.

    Two solids, so that the strip, which only carries the oxide's pull to the arm, can be meshed coarser than the
    device.

    Parameters
    ----------
    notch : float
        The length of the notch between the beam and each arm, in µm; 0 for none.
    gap : float, default 0.065
        The width of the slit, in µm.
    notch_width : float, default lg.NOTCH_WIDTH
        The width of the notch, in µm.

    Returns
    -------
    silicon : netgen.occ.Solid
        The beam with its slit and holes, the notch, the arm and the corner square.
    strip : netgen.occ.Solid
        The bulk strip.
    reach : float
        The x where the strip ends, in µm.
    """
    design = lg.design(gap)
    t = design.thickness
    low, high = design.ends()
    void = design.void()
    outline = [("line", p, q) for p, q in zip(void, np.roll(void, -1, axis=0))]
    silicon = P.box((low, -design.width / 2, 0), (high, design.width / 2, t))
    silicon = silicon - P.extrude(P.face_from_segments(outline), -t, 2 * t)
    rects, reach = rectangles(notch, notch_width)
    for x0, y0, x1, y1 in rects[1:-2]:  # the beam is drawn above, with its holes; the strips are the last two
        silicon = silicon + P.box((x0, y0, 0), (x1, y1, t))
    quarter = P.box((0, 0, 0), (reach, MIDDLE, t))
    strip = P.box((0, lg.ARM_REACH, 0), (reach, MIDDLE, t))
    return silicon * quarter, strip, reach


def structure(
    notch=10.0,
    undercut=UNDERCUT,
    gap=0.065,
    box_thickness=BOX,
    handle=HANDLE,
    oxide_stress=OXIDE_STRESS,
    orientation=0.0,
    notch_width=lg.NOTCH_WIDTH,
):
    """The beam on its notches, arms and bulk strip, the oxide pedestal under the strip and a block of the handle.

    Parameters
    ----------
    notch : float, default 10.0
        The length of the notch between the beam and each arm, in µm; 0 for none.
    undercut : float, default UNDERCUT
        The undercut of the release at the device layer, in µm.
    gap : float, default 0.065
        The width of the slit, in µm.
    box_thickness : float, default BOX
        The thickness of the buried oxide, in µm.
    handle : float, default HANDLE
        The thickness of the block of the handle modelled under the oxide, in µm.
    oxide_stress : float, default OXIDE_STRESS
        The stress of the oxide before release, in Pa, biaxial. The device layer carries no stress before release.
    orientation : float or None, default 0
        The angle in degrees of the crystal's [100] from the beam's axis for cubic silicon (materials.Silicon: 0, the
        group's orientation, is [100] along the beam, 45 is [110]), the device layer and the handle alike; None for
        the isotropic silicon of Leijssen 2017's simulation (E = 170 GPa, close to E along [110]; the default until 16
        December 2026).
    notch_width : float, default lg.NOTCH_WIDTH
        The width of the notch, in µm: the layout's 1/3 of the beam's width (217 nm); the SEM of the paper's Fig. 4
        suggests about 0.24 µm.

    Returns
    -------
    Structure
        The regions si (the beam, notch, arm and square), strip (the bulk strip), sio2 and handle. Clamped ("outer"):
        the cut through the middle of the strip (y = 15), the bottom and far side of the handle.

    Notes
    -----
    Element sizes: the device two elements through its thickness (the smoke target); the strip, the oxide and the
    handle at most ZONES, the strip with one element through its thickness.
    """
    from netgen.occ import Glue

    from phofo_sim.model import Structure

    silicon, strip, reach = silicon_solid(notch, gap, notch_width)
    oxide = oxide_solid(notch, undercut, box_thickness, notch_width)
    x_end = reach + HANDLE_BEYOND
    base = P.box((0, 0, -box_thickness - handle), (x_end, MIDDLE, -box_thickness))
    silicon.mat("si")
    strip.mat("strip")
    oxide.mat("sio2")
    base.mat("handle")
    shape = Glue([silicon, strip, oxide, base])
    P.name_outside_faces(
        shape,
        mirrors=("x", "y"),
        outer={"y": MIDDLE, "z": -box_thickness - handle, "x": x_end},
    )
    for face in shape.faces:
        if not face.name:
            face.name = "free"
    if orientation is None:
        si, base_si = isotropic_silicon(), isotropic_silicon()
    else:
        from phofo_sim.materials import Silicon

        si = base_si = Silicon(orientation=orientation)
    return Structure(
        geometry=shape,
        materials={"si": si, "strip": si, "sio2": thermal_oxide(oxide_stress), "handle": base_si},
        mirrors=("x", "y"),
        features=features(notch, gap, box_thickness, oxide is not None, notch_width),
        zones=dict(ZONES),
        nominal={"mechanics": lg.MECHANICAL_NEAR},
        name=f"La Gala 2022 on its oxide: notch {notch:g} µm, undercut {undercut:g} µm"
        + (f", cubic Si with [100] at {orientation:g}° from the beam" if orientation is not None else "")
        + (f", notch {notch_width * 1e3:.0f} nm wide" if notch and abs(notch_width - lg.NOTCH_WIDTH) > 1e-9 else ""),
    )


def features(notch, gap=0.065, box_thickness=BOX, with_oxide=True, notch_width=lg.NOTCH_WIDTH):
    """The dimensions the mesh must resolve.

    Parameters
    ----------
    notch : float
        The length of the notch between the beam and each arm, in µm; 0 for none (no notch feature).
    gap : float, default 0.065
        The width of the slit, in µm.
    box_thickness : float, default BOX
        The thickness of the buried oxide, in µm.
    with_oxide : bool, default True
        Whether there is oxide, and so an oxide-thickness feature.
    notch_width : float, default lg.NOTCH_WIDTH
        The width of the notch, in µm.

    Returns
    -------
    list of Feature
        The device layer's thickness, the strand's rail and teeth at every hole, the notch and the arm across, and the
        oxide's thickness, as made by ``phofo_sim.model.features.across``.
    """
    from phofo_sim.model import features as ft

    design = lg.design(gap)
    t, w = design.thickness, design.width
    x, long, short = (np.asarray(getattr(design, k)) for k in ("position", "hole_halfwidth", "hole_edgehalfwidth"))
    floor, tip, z = design.hole_width / 2, design.gap / 2, t / 2
    y_rail, y_tooth = (floor + w / 2) / 2, (tip + floor) / 2
    right = np.flatnonzero(x > 0)
    rails = [((x[i], floor, z), (x[i], w / 2, z)) for i in right]
    teeth = [
        ((x[i] + (long[i] + short[i]) / 2, y_tooth, z), (x[j] - (long[j] + short[j]) / 2, y_tooth, z))
        for i, j in zip(right[:-1], right[1:])
    ]
    start = lg.HALF_LENGTH + notch
    found = [
        ft.across(
            "device layer thickness",
            [((x[right[0]], y_rail, 0.0), (x[right[0]], y_rail, t))],
            group="thickness",
            region="si",
            whole_region=True,
        ),  # fmt: skip
        ft.across("rail", rails, group="width", region="si"),
        ft.across("teeth", teeth, group="web", region="si"),
        ft.across("arm", [((start, 3.0, z), (start + lg.ARM_WIDTH, 3.0, z))], group="width", region="si"),
    ]
    if notch:
        found.append(ft.across("notch", [((start - notch / 2, 0.0, z), (start - notch / 2, notch_width / 2, z))],
                               group="width", region="si", mirrored=True))  # fmt: skip
    if with_oxide:
        found.append(ft.across("oxide thickness", [((1.0, MIDDLE - 1.0, -box_thickness), (1.0, MIDDLE - 1.0, 0.0))],
                               group="thickness", region="sio2"))  # fmt: skip
    return found


# ---------------------------------------------------------------------------------------------------- pictures


def _plot_polygon(ax, polygon, **style):
    from matplotlib.patches import PathPatch
    from matplotlib.path import Path as MplPath

    parts = polygon.geoms if polygon.geom_type == "MultiPolygon" else [polygon]
    for number, part in enumerate(parts):
        if part.is_empty:
            continue
        if number:
            style = {**style, "label": None}
        rings = [part.exterior, *part.interiors]
        vertices = np.concatenate([np.asarray(r.coords) for r in rings])
        codes = np.concatenate(
            [[MplPath.MOVETO] + [MplPath.LINETO] * (len(r.coords) - 2) + [MplPath.CLOSEPOLY] for r in rings]
        )
        ax.add_patch(PathPatch(MplPath(vertices, codes), **style))


def top_view(notch, undercut, path):
    """The device layer and the oxide left under it, at the device layer and at the handle, from above.

    Parameters
    ----------
    notch : float
        The length of the notch between the beam and each arm, in µm; 0 for none.
    undercut : float
        The undercut at the device layer, in µm.
    path : str or pathlib.Path
        The PNG file to write.
    """
    import matplotlib.pyplot as plt

    shape, reach = footprint(notch)
    fig, axes = plt.subplots(1, 2, figsize=(15, 6.5), gridspec_kw={"width_ratios": [2.2, 1]})
    corner = lg.HALF_LENGTH + notch - lg.CORNER
    windows = [((-reach - 2, reach + 2), (-MIDDLE - 1, MIDDLE + 9)), ((corner - 4, reach + 1.5), (2.5, 16))]
    for ax, (xlim, ylim) in zip(axes, windows):
        _plot_polygon(ax, shape, facecolor="#c8c8c8", edgecolor="#555", lw=0.8, label="device layer (220 nm Si)")
        for depth, colour, label in ((0.0, "#d9822b", "oxide at the device layer (z = 0)"),
                                     (BOX, "#3a7dc9", f"oxide at the handle (z = -{BOX:g})")):  # fmt: skip
            outline = oxide_outline(notch, undercut, depth)
            _plot_polygon(ax, outline, facecolor="none", edgecolor=colour, lw=1.6, label=label)
        ax.add_patch(
            plt.Rectangle((0, 0), reach, MIDDLE, fill=False, ls="--", lw=1.2, ec="k", label="modelled quarter")
        )
        ax.set_xlim(*xlim)
        ax.set_ylim(*ylim)
        ax.set_aspect("equal")
        ax.set_xlabel("x (µm)")
        ax.set_ylabel("y (µm)")
    axes[0].set_title(f"La Gala 2022, {notch:g} µm notch: the oxide an isotropic undercut of {undercut:g} µm leaves "
                      f"(BOX {BOX:g} µm)", fontsize=10)  # fmt: skip
    axes[1].set_title("the end of the strip, the corner square and the arm", fontsize=10)
    axes[0].legend(loc="upper center", ncol=2, fontsize=9, frameon=True)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def sections(notch, undercut, path):
    """Cross-sections of the modelled quarter, from the meshed geometry, with the device layer, oxide and handle.

    Two across the strip (x fixed) and two along it (y fixed).

    Parameters
    ----------
    notch : float
        The length of the notch between the beam and each arm, in µm; 0 for none.
    undercut : float
        The undercut at the device layer, in µm.
    path : str or pathlib.Path
        The PNG file to write.
    """
    import matplotlib.pyplot as plt
    from matplotlib.collections import PolyCollection

    grid = _grid(notch, undercut)
    reach = footprint(notch)[1]
    colours = {"si": "#9a9a9a", "sio2": "#e3a35a", "handle": "#5a6f8a"}
    cuts = [
        ("x", 0.5 * (lg.HALF_LENGTH + notch), "across the strip and the beam"),
        ("x", lg.HALF_LENGTH + notch + 0.4, "across the strip, through the arm"),
        ("y", lg.ARM_REACH + 1.75, "along the strip, through the corner square"),
        ("y", MIDDLE - 0.01, "along the middle of the strip (the clamped cut)"),
    ]
    fig, axes = plt.subplots(len(cuts), 1, figsize=(11, 2.6 * len(cuts)))
    for ax, (axis, value, label) in zip(axes, cuts):
        normal = (1, 0, 0) if axis == "x" else (0, 1, 0)
        origin = (value, 0, 0) if axis == "x" else (0, value, 0)
        cut = grid.slice(normal=normal, origin=origin)
        across = 1 if axis == "x" else 0
        for name, colour in colours.items():
            part = cut.extract_cells(np.flatnonzero(cut.cell_data["region"] == list(colours).index(name)))
            if part.n_cells == 0:
                continue
            surface = part.extract_surface(algorithm=None).triangulate()
            faces = surface.faces.reshape(-1, 4)[:, 1:]
            points = surface.points[:, [across, 2]]
            ax.add_collection(PolyCollection(points[faces], facecolor=colour, edgecolor=colour, lw=0.2))
        ax.set_xlim(-0.5, (MIDDLE if axis == "x" else reach + HANDLE_BEYOND) + 0.5)
        ax.set_ylim(-BOX - 3.5, 1.0)
        ax.set_aspect("equal")
        ax.set_title(f"{axis} = {value:.2f} µm: {label}", fontsize=10)
        ax.set_xlabel(("y" if axis == "x" else "x") + " (µm)")
        ax.set_ylabel("z (µm)")
    handles = [plt.Rectangle((0, 0), 1, 1, color=c) for c in colours.values()]
    axes[0].legend(handles, ["device layer Si", "thermal oxide", "handle Si"], loc="lower right", fontsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def view_3d(notch, undercut, path):
    """The modelled quarter in 3D, the device layer opaque and the oxide beneath it.

    Parameters
    ----------
    notch : float
        The length of the notch between the beam and each arm, in µm; 0 for none.
    undercut : float
        The undercut at the device layer, in µm.
    path : str or pathlib.Path
        The PNG file to write.
    """
    import pyvista as pv

    grid = _grid(notch, undercut)
    plotter = pv.Plotter(off_screen=True, window_size=(1600, 1000))
    colours = {0: "#9a9a9a", 1: "#e3a35a", 2: "#5a6f8a"}
    for index, colour in colours.items():
        part = grid.extract_cells(np.flatnonzero(grid.cell_data["region"] == index))
        if part.n_cells:
            plotter.add_mesh(part.extract_surface(algorithm=None), color=colour, opacity=1.0 if index != 2 else 0.35)
    plotter.set_scale(zscale=2.0)
    plotter.camera_position = [(-12, -28, 22), (14, 8, -2), (0, 0, 1)]
    plotter.add_text("device layer (grey), oxide (orange), handle (blue, see-through); z scaled by 2", font_size=11)
    plotter.screenshot(str(path))
    plotter.close()


_GRIDS = {}


def _grid(notch, undercut):
    """The modelled quarter meshed coarsely by netgen, as a pyvista grid with the region of each cell."""

    key = (notch, undercut)
    if key not in _GRIDS:
        _GRIDS[key] = preview_grid(structure(notch, undercut).geometry)
        print(f"notch {notch:g} µm, undercut {undercut:g} µm: {_GRIDS[key].n_cells:,} tetrahedra in the preview mesh")
    return _GRIDS[key]


def preview_grid(shape, maxh=1.0):
    """A shape meshed coarsely by netgen, as a pyvista grid with the region of each cell.

    Parameters
    ----------
    shape : netgen.occ.TopoDS_Shape
        The geometry, with the regions named by their material ("sio2", "handle", ...).
    maxh : float, default 1.0
        The largest element size, in µm.

    Returns
    -------
    pyvista.UnstructuredGrid
        The tetrahedra, with cell data "region": 1 the oxide (sio2), 2 the handle, 0 every other region (the device
        layer).
    """
    import pyvista as pv
    from netgen.occ import OCCGeometry

    ngmesh = OCCGeometry(shape).GenerateMesh(maxh=maxh)
    points = np.array([p.p for p in ngmesh.Points()])
    tets = np.array([[v.nr - 1 for v in el.vertices] for el in ngmesh.Elements3D()])
    names = [ngmesh.GetMaterial(i + 1) for i in range(len(set(el.index for el in ngmesh.Elements3D())))]
    index = {"sio2": 1, "handle": 2}
    region = np.array([index.get(names[el.index - 1], 0) for el in ngmesh.Elements3D()])
    cells = np.hstack([np.full((len(tets), 1), 4), tets]).ravel()
    grid = pv.UnstructuredGrid(cells, np.full(len(tets), pv.CellType.TETRA), points)
    grid.cell_data["region"] = region
    return grid


def main():
    """Write the top view, cross-sections and 3D view of the geometry to results/ next to this script; nothing is
    solved."""
    parser = argparse.ArgumentParser(description="Pictures of the geometry; nothing is solved.")
    parser.add_argument("--notch", type=float, default=10.0)
    parser.add_argument("--undercut", type=float, default=UNDERCUT)
    args = parser.parse_args()
    here = Path(__file__).parent / "results"
    here.mkdir(exist_ok=True)
    stem = f"lagala_oxide_n{args.notch:g}_u{args.undercut:g}"
    top_view(args.notch, args.undercut, here / f"{stem}_top.png")
    sections(args.notch, args.undercut, here / f"{stem}_sections.png")
    view_3d(args.notch, args.undercut, here / f"{stem}_3d.png")
    print("written:", ", ".join(f"{stem}_{k}.png" for k in ("top", "sections", "3d")))


if __name__ == "__main__":
    main()
