"""Leijssen 2017's sliced nanobeam standing on the oxide pillars the release leaves under its pads.

The beam is that of phofo_sim.benchmarks.leijssen2017. The device is anchored beyond the ends of the beam, where La
Gala's (lagala_oxide.py) stands on a pedestal alongside it.

The device layer is one slab, 54 x 15 µm, etched free all round: in its middle an opening the beam spans, closed
above and below by the 1 µm bars along the beam; on each side a slot, 9 µm long, behind a 0.4 µm bar the beam ends
on; beyond it a pad. The slot's width and the undercut are those of the SEM of the same structure in Leijssen's
thesis, Fig. 3.17a, where the pillars show as dark squares (references.toml, leijssen2017): slots 2.3 µm wide (the
group's earlier model has 3 µm), the pillars' edges 4.2 µm in from the slab's edges and the slots (4.0 to 4.5; the
model's anchors are 3.8 µm in). The undercut clears everything but a pillar under each pad, 7.7 x 6.6 µm at the
device layer (in the SEM 7.5 to 7.75 x 6.75 to 6.9 µm; the earlier model's 3 µm slot and 3.8 µm undercut would give
7.8 x 7.4). Before release the BOX lies under the whole slab with the compressive stress of a thermal oxide; after
it, each pillar's top spreads outwards from its centre, so its side facing the beam moves towards the beam, and the
beam and the bars beside it are pushed together: compressed, where La Gala's pedestal, spreading along the strip,
pulls its arms apart.

The model (lengths in µm): mirror planes x = 0 and y = 0; the device layer z = 0 to t, the oxide -h to 0 (only the
pillar is left), and a block of the handle under the whole slab and 10 µm beyond it, clamped on its bottom and far
sides. The thickness and the BOX (250 nm on 3 µm) are those of Leijssen's thesis, Sec. 5.4.

Used by run_leijssen_oxide.py next to it; the results belong to VALIDATION.md, "Leijssen 2017 sliced nanobeam".
Pictures of the geometry, nothing solved, written to validation/sliced_nanobeam/results/; run from the repository
root::

    python validation/sliced_nanobeam/leijssen_oxide.py --undercut 4.2

.. For readers of the code; the site lists these itself.

    structure
        A Structure (mesh it with .mesh(preset)).
"""

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))  # the repository root: its phofo_sim first

import lagala_oxide as lo  # noqa: E402
import numpy as np  # noqa: E402

from phofo_sim.benchmarks import leijssen2017 as L  # noqa: E402
from phofo_sim.benchmarks import references  # noqa: E402
from phofo_sim.benchmarks.shared import isotropic_silicon  # noqa: E402
from phofo_sim.geom import primitives as P  # noqa: E402

BOX = 3.0  # µm, Leijssen's thesis, Sec. 5.4: 250 nm of silicon on 3 µm of oxide
UNDERCUT = references("leijssen2017")["sem_undercut_um"]  # 4.2 µm, from the SEM
SLOT = references("leijssen2017")["sem_slot_um"]  # 2.3 µm, from the SEM: the slot's width along the beam
HANDLE = 10.0  # µm of the handle modelled under the oxide
HANDLE_BEYOND = 10.0  # µm of handle beyond the slab, in x and in y
HALF = L.LENGTH / 2  # 8: where the beam ends on the bar
PAD_END = HALF + L.PAD_HOLE[0] + 2 * L.BAR + L.PAD  # 26.8: the far end of the slab (in the SEM too)
Y_SLAB = L.PAD / 2  # 7.5: the slab's half width
OXIDE_STRESS = lo.OXIDE_STRESS  # Pa, biaxial, before release (lagala_oxide.py says where it comes from)
ZONES = {"pad": 0.5, "sio2": 1.0, "handle": 3.0}  # µm, the largest elements away from the beam


def rectangles():
    """The device layer of the whole device as rectangles and holes.

    Returns
    -------
    rectangles : list of (float, float, float, float)
        (x0, y0, x1, y1) in µm: the beam without its holes, the two pads (each with its bar in front) and the two bars
        along the beam.
    holes : list of (float, float, float, float)
        (x0, y0, x1, y1) in µm, x0 < x1: the two slots.
    """
    w, slot_y = L.WIDTH, L.PAD_HOLE[1] / 2
    supports, _, _ = L.supports()
    holes = [(side * HALF + side * L.BAR, -slot_y, side * (HALF + L.BAR + SLOT), slot_y) for side in (1, -1)]
    return [(-HALF, -w / 2, HALF, w / 2), *supports], [(min(h[0], h[2]), h[1], max(h[0], h[2]), h[3]) for h in holes]


def footprint():
    """The device layer as a shapely polygon.

    Returns
    -------
    shapely.geometry.Polygon
        The device layer of the whole device in µm, the beam without its holes, the slots cut out.
    """
    from shapely.geometry import box
    from shapely.ops import unary_union

    rects, holes = rectangles()
    return unary_union([box(*r) for r in rects]).difference(unary_union([box(*h) for h in holes]))


def oxide_outline(undercut=UNDERCUT, depth=0.0):
    """What is left of the oxide at `depth` below the device layer, as a shapely polygon.

    Parameters
    ----------
    undercut : float, default UNDERCUT
        The isotropic undercut at the device layer, in µm.
    depth : float, default 0.0
        The depth below the device layer, in µm.

    Returns
    -------
    shapely.geometry.Polygon
        The oxide left at that depth, in µm: the device layer shrunk by sqrt(undercut² - depth²).
    """
    reach = np.sqrt(max(undercut**2 - depth**2, 0.0))
    return footprint().buffer(-reach, quad_segs=32) if reach > 0 else footprint()


def oxide_solid(undercut=UNDERCUT, box_thickness=BOX):
    """The pillar under the pad in the modelled quarter (lagala_oxide.pedestal).

    Parameters
    ----------
    undercut : float, default UNDERCUT
        The isotropic undercut at the device layer, in µm.
    box_thickness : float, default BOX
        The thickness of the oxide, in µm.

    Returns
    -------
    netgen.occ.Shape or None
        The pillar, z = -box_thickness to 0; None if the undercut leaves no oxide.

    Raises
    ------
    ValueError
        If the undercut leaves oxide under the beam: it must reach hypot(w / 2, box_thickness).
    """
    clear = np.hypot(L.WIDTH / 2, box_thickness)
    if undercut < clear:
        raise ValueError(f"An undercut of {undercut} µm leaves oxide under the beam (it needs {clear:.2f} µm).")
    return lo.pedestal(footprint(), rectangles()[0], undercut, box_thickness, PAD_END, Y_SLAB)


def silicon_solids():
    """The device layer in the modelled quarter as two solids, so that the pad can be meshed coarser.

    Returns
    -------
    beam : netgen.occ.Shape
        The beam with its slit and holes and the bar along it.
    pad : netgen.occ.Shape
        The pad with its slot and the bar in front of it.
    """
    design = L.design()
    w, t = design.width, design.thickness
    low, high = design.ends()
    void = design.void()
    outline = [("line", p, q) for p, q in zip(void, np.roll(void, -1, axis=0))]
    beam = P.box((low, -w / 2, 0), (high, w / 2, t)) - P.extrude(P.face_from_segments(outline), -t, 2 * t)
    _, crutch_y0, _, crutch_y1 = L.supports()[0][2]  # the bar along the beam at +y
    beam = beam + P.box((-HALF, crutch_y0, 0), (HALF, crutch_y1, t))
    beam = beam * P.box((0, 0, 0), (HALF, Y_SLAB, t))
    hole_x0, hole_x1 = HALF + L.BAR, HALF + L.BAR + SLOT
    pad = P.box((HALF, 0, 0), (PAD_END, Y_SLAB, t)) - P.box((hole_x0, 0, -t), (hole_x1, L.PAD_HOLE[1] / 2, 2 * t))
    return beam, pad


def structure(
    undercut=UNDERCUT, box_thickness=BOX, handle=HANDLE, oxide_stress=OXIDE_STRESS, device_stress=None, orientation=None
):
    """The beam, the bars and the pad, the pillar under the pad and a block of the handle, as a Structure.

    Parameters
    ----------
    undercut : float, default UNDERCUT
        The isotropic undercut at the device layer, in µm.
    box_thickness : float, default BOX
        The thickness of the oxide, in µm.
    handle : float, default HANDLE
        The thickness of the handle modelled under the oxide, in µm.
    oxide_stress : float, default OXIDE_STRESS
        The stress the oxide carries before release, in Pa, biaxial.
    device_stress : float, optional
        A stress of the device layer's own before release (the beam, the bars and the pad, not the handle), in Pa,
        biaxial. None (the default): the device layer carries no stress before release.
    orientation : float, optional
        None for the isotropic silicon of the paper's simulation (E = 170 GPa, close to E along [110]); or the angle
        in degrees of the crystal's [100] from the beam's axis for cubic silicon (materials.Silicon: 0 is [100] along
        the beam, 45 is [110]), the device layer and the handle alike.

    Returns
    -------
    Structure
        Regions si (the beam and the bar along it), pad (the pad with its slot and the bar in front of it), sio2 and
        handle, mirrored in x and y. Clamped ("outer"): the bottom and the far sides of the handle.
    """
    from netgen.occ import Glue

    from phofo_sim.model import Structure

    beam, pad = silicon_solids()
    oxide = oxide_solid(undercut, box_thickness)
    x_end, y_end = PAD_END + HANDLE_BEYOND, Y_SLAB + HANDLE_BEYOND
    base = P.box((0, 0, -box_thickness - handle), (x_end, y_end, -box_thickness))
    beam.mat("si")
    pad.mat("pad")
    oxide.mat("sio2")
    base.mat("handle")
    shape = Glue([beam, pad, oxide, base])
    P.name_outside_faces(shape, mirrors=("x", "y"), outer={"x": x_end, "y": y_end, "z": -box_thickness - handle})
    for face in shape.faces:
        if not face.name:
            face.name = "free"
    if orientation is None:
        si, base_si = isotropic_silicon(film_stress=device_stress), isotropic_silicon()
    else:
        from phofo_sim.materials import Silicon

        si, base_si = Silicon(orientation=orientation, film_stress=device_stress), Silicon(orientation=orientation)
    return Structure(
        geometry=shape,
        materials={"si": si, "pad": si, "sio2": lo.thermal_oxide(oxide_stress), "handle": base_si},
        mirrors=("x", "y"),
        features=features(box_thickness),
        zones=dict(ZONES),
        nominal={"mechanics": L.MECHANICAL_NEAR},
        name=f"Leijssen 2017 on its oxide pillars: undercut {undercut:g} µm"
        + (f", device layer {device_stress / 1e6:g} MPa" if device_stress else "")
        + (f", cubic Si with [100] at {orientation:g}° from the beam" if orientation is not None else ""),
    )


def features(box_thickness=BOX):
    """The dimensions the mesh must resolve.

    Parameters
    ----------
    box_thickness : float, default BOX
        The thickness of the oxide, in µm.

    Returns
    -------
    list of Feature
        The device layer's thickness, the strand's rail and teeth at every hole, the bar along the beam, the bar the
        beam ends on, and the oxide's thickness.
    """
    from phofo_sim.model import features as ft

    design = L.design()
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
    _, crutch_y0, _, crutch_y1 = L.supports()[0][2]
    pillar = (HALF + L.BAR + SLOT + PAD_END) / 2
    return [
        ft.across(
            "device layer thickness",
            [((x[right[0]], y_rail, 0.0), (x[right[0]], y_rail, t))],
            group="thickness",
            region="si",
            whole_region=True,
        ),  # fmt: skip
        ft.across("rail", rails, group="width", region="si"),
        ft.across("teeth", teeth, group="web", region="si"),
        ft.across(
            "bar along the beam", [((HALF / 2, crutch_y0, z), (HALF / 2, crutch_y1, z))], group="width", region="si"
        ),  # fmt: skip
        ft.across("bar the beam ends on", [((HALF, 2.0, z), (HALF + L.BAR, 2.0, z))], group="width", region="pad"),
        ft.across(
            "oxide thickness", [((pillar, 0.5, -box_thickness), (pillar, 0.5, 0.0))], group="thickness", region="sio2"
        ),  # fmt: skip
    ]


# ---------------------------------------------------------------------------------------------------- pictures


def top_view(undercut, path):
    """The device layer and the pillar left under each pad, at the device layer and at the handle, from above.

    Parameters
    ----------
    undercut : float
        The isotropic undercut at the device layer, in µm.
    path : str or pathlib.Path
        The PNG to write.
    """
    import matplotlib.pyplot as plt

    shape = footprint()
    fig, ax = plt.subplots(figsize=(15, 5.5))
    lo._plot_polygon(ax, shape, facecolor="#c8c8c8", edgecolor="#555", lw=0.8, label="device layer (250 nm Si)")
    for depth, colour, label in ((0.0, "#d9822b", "oxide at the device layer (z = 0)"),
                                 (BOX, "#3a7dc9", f"oxide at the handle (z = -{BOX:g})")):  # fmt: skip
        lo._plot_polygon(ax, oxide_outline(undercut, depth), facecolor="none", edgecolor=colour, lw=1.6, label=label)
    ax.add_patch(plt.Rectangle((0, 0), PAD_END, Y_SLAB, fill=False, ls="--", lw=1.2, ec="k", label="modelled quarter"))
    ax.set_xlim(-PAD_END - 1, PAD_END + 1)
    ax.set_ylim(-Y_SLAB - 1, Y_SLAB + 4.5)
    ax.set_aspect("equal")
    ax.set_xlabel("x (µm)")
    ax.set_ylabel("y (µm)")
    ax.set_title(f"Leijssen 2017: the oxide an isotropic undercut of {undercut:g} µm leaves (BOX {BOX:g} µm)")
    ax.legend(loc="upper center", ncol=4, fontsize=9)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def view_3d(undercut, path):
    """The modelled quarter in 3D, the device layer opaque and the pillar beneath it.

    Parameters
    ----------
    undercut : float
        The isotropic undercut at the device layer, in µm.
    path : str or pathlib.Path
        The PNG to write.
    """
    import pyvista as pv

    grid = lo.preview_grid(structure(undercut).geometry)
    plotter = pv.Plotter(off_screen=True, window_size=(1600, 1000))
    for index, colour in {0: "#9a9a9a", 1: "#e3a35a", 2: "#5a6f8a"}.items():
        part = grid.extract_cells(np.flatnonzero(grid.cell_data["region"] == index))
        if part.n_cells:
            plotter.add_mesh(part.extract_surface(algorithm=None), color=colour, opacity=1.0 if index != 2 else 0.35)
    plotter.set_scale(zscale=2.0)
    plotter.camera_position = [(-10, -26, 20), (16, 5, -2), (0, 0, 1)]
    plotter.add_text("device layer (grey), oxide (orange), handle (blue, see-through); z scaled by 2", font_size=11)
    plotter.screenshot(str(path))
    plotter.close()


def main():
    """Draw the geometry for one undercut (--undercut, µm); nothing is solved.

    Writes leijssen_oxide_u<undercut>_top.png and _3d.png to results/ next to this script.
    """
    parser = argparse.ArgumentParser(description="Pictures of the geometry; nothing is solved.")
    parser.add_argument("--undercut", type=float, default=UNDERCUT)
    args = parser.parse_args()
    here = Path(__file__).parent / "results"
    here.mkdir(exist_ok=True)
    stem = f"leijssen_oxide_u{args.undercut:g}"
    top_view(args.undercut, here / f"{stem}_top.png")
    view_3d(args.undercut, here / f"{stem}_3d.png")
    print("written:", ", ".join(f"{stem}_{k}.png" for k in ("top", "3d")))


if __name__ == "__main__":
    main()
