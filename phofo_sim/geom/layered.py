"""A layered Bloch cell for piezoelectric waves: a stack of layers, metal fingers on top, vacuum above and below.

A cell of a surface or plate wave, or of an IDT: periodic along x (one finger, or a fraction of a wavelength) and y
(thin, the wave uniform along it), a stack of layers bottom to top (a substrate, a film), fingers across the whole
cell along y on the top layer, and vacuum above and below the stack:

>>> from phofo_sim.geom import layered
>>> cell = layered.cell(
...     (4.0, 0.2), [("sapphire", 24.0, sapphire), ("ln", 0.225, lithium_niobate)], origin=(0.0, 0.0, -24.0),
...     fingers=[(1.0, 3.0, 0.2, "electrode")], finger_material=electrode_metal("Al"), vacuum=(0.0, 8.0),
...     nominal={"mechanics": 0.7e9})

The ends of the stack: with vacuum on a side, the vacuum's far wall is ``outer`` (grounded, or insulating with
``Electrodes(outer="insulating")``); without, the stack's face is `bottom` or `top`: ``"outer"`` (clamped and
grounded), an electrode's name (free, at the electrode's potential: a shorted surface), or None (free and
insulating). Along y the faces are ``periodic_y``, or with `mirror_y` both ``sym_y`` (the plane y = 0 and its copy a
period away: a wave of one parity about both).

Regions: the layers', ``al`` (`finger_region`) for the fingers, ``vacuum``. Features: each layer's thickness and
each finger's height, unless `features` is False.

No recipe: the layers' materials are objects that a run folder does not save.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

from . import primitives as P

if TYPE_CHECKING:
    from collections.abc import Mapping, Sequence

    from ..materials import Material
    from ..model import Structure


def cell(
    periods: tuple[float, float],
    layers: Sequence[tuple[str, float, Material]],
    nominal: Mapping[str, float],
    origin: tuple[float, float, float] = (0.0, 0.0, 0.0),
    fingers: Sequence[tuple[float, float, float, str]] = (),
    finger_material: Material | None = None,
    finger_region: str = "al",
    vacuum: tuple[float, float] = (0.0, 0.0),
    bottom: str | None = "outer",
    top: str | None = None,
    mirror_y: bool = False,
    vacuum_maxh: float | None = None,
    zones: Mapping[str, float] | None = None,
    features: bool = True,
    name: str = "layered cell",
) -> Structure:
    """A Bloch cell of layers with fingers on top, periodic along x and y.

    Parameters
    ----------
    periods : (float, float)
        The cell's lengths along x and y, in µm: its lattice ``{"x": a, "y": b}`` (``{"x": a}`` with `mirror_y`).
    layers : sequence of (str, float, Material)
        (region, thickness in µm, material) of each layer, from the bottom up.
    nominal : dict of str to float
        The frequencies you expect (Hz), for the mesh, e.g. ``{"mechanics": 0.7e9}``.
    origin : (float, float, float), default (0.0, 0.0, 0.0)
        The cell's low corner in x and y, and the z of the stack's bottom (µm).
    fingers : sequence of (float, float, float, str), default ()
        (x0, x1, height, electrode) of each finger: from x0 to x1 (µm, within the cell), across the cell along y,
        `height` µm on the top layer; its faces named `electrode` (``"electrode"``, ``"electrode_a"``: physics/piezo).
    finger_material : Material, optional
        The fingers' material (region `finger_region`); needed with fingers.
    finger_region : str, default "al"
        The fingers' region.
    vacuum : (float, float), default (0.0, 0.0)
        The vacuum (region ``vacuum``) below the stack and above it (over the fingers), in µm; 0: none.
    bottom : str or None, default "outer"
        Without vacuum below, the name of the stack's bottom face: ``"outer"`` (clamped), an electrode's name
        (free, an electrode), or None (free, insulating).
    top : str or None, default None
        Without vacuum above, the name of the stack's top face, as `bottom`.
    mirror_y : bool, default False
        The faces y = y0 and y0 + b mirror planes (``sym_y``) instead of periodic: the wave even or odd about
        both. Needs the cell's low y at 0 (`origin`).
    vacuum_maxh : float, optional
        The largest element in the vacuum (µm), the size the mesher is given (OCC's ``maxh`` of its solids). With
        an optical frequency in `nominal`, which sizes the vacuum too, it is a ``Structure.zones`` entry as well
        (``vacuum_maxh / MESHER_SIZE_FACTOR``, or the `zones` entry of the vacuum if smaller): the smaller of the
        two wins, as in ``chain.unit_cell``.
    zones : dict of str to float, optional
        ``Structure.zones``: the largest element in each region (µm).
    features : bool, default True
        Declare each layer's thickness (throughout the layer) and each finger's height.
    name : str, default "layered cell"
        The Structure's name.

    Returns
    -------
    Structure
        The cell. Glued in the order layers, fingers, vacuum above, vacuum below.

    Raises
    ------
    ValueError
        If there are no layers; if a period, thickness or height is not positive; if a finger lies outside the cell
        or there is no `finger_material` for the fingers; if a vacuum thickness is negative; or if `mirror_y` is
        asked of a cell whose low y is not 0.
    """
    from netgen.occ import Glue

    from ..materials import Vacuum
    from ..mesh.meshing import MESHER_SIZE_FACTOR
    from ..model import Structure
    from ..model import features as ft

    a, b = (float(v) for v in periods)
    x0, y0, z0 = (float(v) for v in origin)
    below, above = (float(v) for v in vacuum)
    if not layers:
        raise ValueError("A layered cell needs at least one layer.")
    if min(a, b) <= 0 or min(t for _, t, _ in layers) <= 0:
        raise ValueError(f"The periods and the layers' thicknesses must be positive, not {periods} and {layers}.")
    if min(below, above) < 0:
        raise ValueError(f"The vacuum below and above must not be negative, not {vacuum}.")
    if mirror_y and y0 != 0.0:
        raise ValueError(f"mirror_y needs the cell's low y at 0 (the mirror plane y = 0), not {y0}.")
    if fingers and finger_material is None:
        raise ValueError("Give the fingers' material (finger_material).")
    x1, y1 = x0 + a, y0 + b

    solids, materials, z = [], {}, z0
    for region, thickness, material in layers:
        solids.append(P.box((x0, y0, z), (x1, y1, z + thickness)).mat(region))
        materials[region] = material
        z += thickness
    stack_top = z
    metal = []
    for f0, f1, height, electrode in fingers:
        if not (x0 <= f0 < f1 <= x1) or height <= 0:
            raise ValueError(
                f"A finger must lie within x = {x0:g} to {x1:g} µm and have a height, not {(f0, f1, height)}."
            )
        finger = P.box((f0, y0, stack_top), (f1, y1, stack_top + height)).mat(finger_region)
        for face in finger.faces:
            face.name = electrode
        metal.append(finger)
    if metal:
        materials[finger_region] = finger_material
    solids += metal
    low, high = z0 - below, stack_top + above
    if above > 0:
        air = P.box((x0, y0, stack_top), (x1, y1, high))
        for finger in metal:
            air = air - finger
        solids.append(air.mat("vacuum"))
    if below > 0:
        solids.append(P.box((x0, y0, low), (x1, y1, z0)).mat("vacuum"))
    zones = dict(zones or {})
    if above > 0 or below > 0:
        materials["vacuum"] = Vacuum()
        if vacuum_maxh is not None:
            for solid in solids:
                if solid.name == "vacuum":
                    solid.maxh = vacuum_maxh  # kept where no target sizes the vacuum (the mechanics alone)
            if nominal.get("optics"):  # the mesher sets the vacuum's size for the light: the smaller one, as a zone
                target = vacuum_maxh / MESHER_SIZE_FACTOR  # a zone is a target; maxh is that times the factor
                zones["vacuum"] = min(zones.get("vacuum", target), target)
    shape = Glue(solids) if len(solids) > 1 else solids[0]

    periodic = {"x": a} if mirror_y else {"x": a, "y": b}
    mirrors = ("y",) if mirror_y else ()
    walls = [low] if below > 0 or bottom == "outer" else []
    walls += [high] if above > 0 or top == "outer" else []
    P.name_outside_faces(shape, mirrors=mirrors, periodic=periodic, outer={"z": tuple(walls)} if walls else None)
    for face in shape.faces:
        if mirror_y and P.on_plane(face, 1, y1):
            face.name = "sym_y"  # the far face: a second mirror of the same parity
        if below == 0 and bottom not in (None, "outer") and P.on_plane(face, 2, z0):
            face.name = bottom
        if above == 0 and top not in (None, "outer") and P.on_plane(face, 2, stack_top):
            face.name = top

    declared = []
    if features:
        xc, yc, z = x0 + a / 2, y0 + b / 2, z0
        for region, thickness, _ in layers:
            declared.append(
                ft.across(f"{region} thickness", [((xc, yc, z), (xc, yc, z + thickness))], group="thickness",
                          region=region, whole_region=True)
            )  # fmt: skip
            z += thickness
        for i, (f0, f1, height, _) in enumerate(fingers):
            xf = (f0 + f1) / 2
            declared.append(
                ft.across(f"finger {i} height", [((xf, yc, stack_top), (xf, yc, stack_top + height))],
                          group="thickness", region=finger_region)
            )  # fmt: skip
    return Structure(
        shape,
        materials,
        mirrors=mirrors,
        periodic=periodic,
        features=declared,
        nominal=dict(nominal),
        zones=zones,
        name=name,
    )


__all__ = ["cell"]
