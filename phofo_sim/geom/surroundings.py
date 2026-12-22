"""The air around a device and the PML around that: the shapes, the PMLSpec and the probe lines of their thickness.

For a beam along x (`air_and_pml`): a box or a cylinder about the x axis, in the octant x, y, z > 0 or on both sides
of the planes that are not mirror planes; `light_in_the_centre` for a whole device whose light needs only its centre
(the silicon beyond the optical PML bare); `pml_spec` and `pml_features` for the PML's PMLSpec and the probe lines of
its thickness. For a planar device in a box with its silicon running on through the PML: `in_a_box`.

Shared by the builders of geom.nanobeam, geom.sliced_nanobeam, geom.slab and geom.snowflake, and open to a project's
own builder.
"""

from __future__ import annotations

from collections.abc import Mapping
from typing import TYPE_CHECKING, NamedTuple

import numpy as np

from ..model import PMLSpec
from ..model import features as ft
from . import primitives as P

if TYPE_CHECKING:
    from collections.abc import Sequence
    from typing import Any

    from netgen.occ import TopoDS_Shape

    from ..materials import Material
    from ..model.features import Feature


class Surroundings(NamedTuple):
    """The air around a beam and the PML around that (air_and_pml).

    Parameters
    ----------
    inner : netgen.occ.TopoDS_Shape
        The shape of the air, the beam's place included.
    everything : netgen.occ.TopoDS_Shape
        That and the PML shell around it.
    radius : float
        The air's radius, for a cylinder, in µm.
    air_edge : (float, float)
        (y, z) where the air ends and the PML starts, in µm.
    outer : (float, float, float)
        (x, y, z) of the PML's outer walls, in µm.
    """

    inner: TopoDS_Shape  # the shape of the air, the beam's place included
    everything: TopoDS_Shape  # that and the PML shell around it
    radius: float  # the air's radius, for a cylinder
    air_edge: tuple[float, float]  # (y, z) where the air ends and the PML starts
    outer: tuple[float, float, float]  # (x, y, z) of the PML's outer walls


def air_and_pml(
    pml_shape: str,
    x_pml: float,
    y_high: float,
    t: float,
    air: float,
    pml: float,
    swept: bool = False,
    x_far: float | None = None,
    mirrors: Sequence[str] = ("x", "y", "z"),
) -> Surroundings:
    """The air around a beam and that with its PML shell, in x, y, z > 0 (on the side of each mirror plane).

    Parameters
    ----------
    pml_shape : {"box", "cylinder"}
        A box, or a cylinder around the x axis whose radius is the distance to the beam's far corner (y_high, t/2)
        plus `air`, so that there is at least `air` all round.
    x_pml : float
        Where the air ends along x (µm).
    y_high : float
        The beam's outer side (µm).
    t : float
        The beam's thickness (µm).
    air : float
        Air beyond the beam before the PML (µm).
    pml : float
        The PML's thickness (µm).
    swept : bool, default False
        The PML will be grown from the air's curved face, which is then named "outer" (cavity, pml_mesh).
    x_far : float, optional
        How far the cylinders' quadrant reaches along x, for a model that goes on beyond the PML.
    mirrors : sequence of str, default ("x", "y", "z")
        The model's mirror planes, of x = 0, y = 0 and z = 0. Without the plane x = 0 the air and the PML are there
        on both sides, -x_pml < x < x_pml with a PML at each end; without y = 0 likewise in y, and without z = 0 in z
        (a beam between -t/2 and t/2 that is not symmetric about z = 0, such as a triangular one).

    Returns
    -------
    Surroundings
        The air, the air with its PML, and where they end.

    Raises
    ------
    ValueError
        If `pml_shape` is neither "box" nor "cylinder".
    """
    from netgen.occ import Cylinder, Pnt, X

    if pml_shape not in ("box", "cylinder"):
        raise ValueError(f'pml_shape must be "box" or "cylinder", not {pml_shape!r}.')
    radius = float(np.hypot(y_high, t / 2) + air)
    y_air, z_air = (radius, radius) if pml_shape == "cylinder" else (y_high + air, t / 2 + air)
    outer = (x_pml + pml, y_air + pml, z_air + pml)
    low_x, low_y, low_z = (0 if axis in mirrors else -1 for axis in "xyz")  # times the high side: the low side
    if pml_shape == "box":
        inner = P.box((low_x * x_pml, low_y * y_air, low_z * z_air), (x_pml, y_air, z_air))
        everything = P.box((low_x * outer[0], low_y * outer[1], low_z * outer[2]), outer)
    else:
        x_far = x_far or outer[0]
        quadrant = P.box((low_x * x_far, low_y * outer[1], low_z * outer[2]), (x_far, outer[1], outer[2]))
        inner = Cylinder(Pnt(low_x * x_pml, 0, 0), X, radius, (1 - low_x) * x_pml)
        if swept:
            inner.faces.name = "outer"  # the swept PML grows from the curved face (and the end)
        everything = Cylinder(Pnt(low_x * outer[0], 0, 0), X, radius + pml, (1 - low_x) * outer[0])
        everything.faces.name = "outer"  # the curved face keeps this name through the cuts that follow
        inner, everything = inner * quadrant, everything * quadrant
    return Surroundings(inner, everything, radius, (y_air, z_air), outer)


def light_in_the_centre(
    device: TopoDS_Shape | Mapping[str, TopoDS_Shape],
    around: Surroundings,
    mirrors: Sequence[str],
    clamps: Sequence[float],
    walls: Mapping[str, float | tuple[float, float]] | None = None,
    far_vacuum: TopoDS_Shape | None = None,
) -> TopoDS_Shape:
    """A whole device whose light needs only the centre, as one shape with its faces named.

    The regions are the device inside the air (si), inside the optical PML (si_pml) and beyond it (si_far), the air
    and the PML shell. Beyond the optical PML the device has no air around it and no optical field, and its surface
    is a free surface ("free"). The PML ends on a wall across the beam, at both ends without the mirror plane x = 0.

    A device of several materials (a nanobeam joined to a piezoelectric transducer) is given as ``{region: shape}``:
    each region r becomes r, r_pml and r_far where it has a part (``"si"`` gives the names above). List every
    ``*_far`` region in ``Structure.mechanics_only`` (`far_regions`), and every ``*_pml`` one in the PMLSpec's regions
    (`pml_spec`); `device_materials` gives each region its material.

    A transducer's electrodes need vacuum around them for the potential, out where there is no light:
    `far_vacuum`, a shape around the whole device (a box), less the air, the PML and the device, becomes the
    region "vacuum_far". It carries the potential and nothing else: list it in ``Structure.mechanics_only`` too
    (which leaves a region out of the optics; it is no solid, so the mechanics never had it). Its faces are named
    "vacuum_far" (their outside ones "outer" by `walls`), so that the PML's outer surface, now inside the mesh, is
    not an "outer" wall: the optical field ends there on the natural condition, absorbed before it gets there. The
    PML's end walls across the beam are named "free" afterwards, with or without it (below).

    Parameters
    ----------
    device : netgen.occ.TopoDS_Shape, or dict of str to netgen.occ.TopoDS_Shape
        The device layer, all of it (of any material, region "si"), or ``{region: shape}`` for each material (any
        mapping).
    around : Surroundings
        The air and the optical PML (`air_and_pml`).
    mirrors : sequence of str
        The model's mirror planes.
    clamps : sequence of float
        The x of the end faces where the device is anchored ("outer": clamped).
    walls : dict of str to float or (float, float), optional
        {axis: coordinate} of the flat outer walls: a box PML's in y and z, or `far_vacuum`'s.
    far_vacuum : netgen.occ.TopoDS_Shape, optional
        A shape around the whole device whose part outside the air and the PML is the region "vacuum_far".

    Returns
    -------
    netgen.occ.TopoDS_Shape
        The device, the air, the PML (and the far vacuum) glued, with their faces named.
    """
    from netgen.occ import Glue

    inner, everything, outer = around.inner, around.everything, around.outer
    parts = dict(device) if isinstance(device, Mapping) else {"si": device}
    whole = None  # every part together
    for shape in parts.values():
        whole = shape if whole is None else whole + shape
    pieces = []
    for region, shape in parts.items():
        for suffix, piece in (
            ("", shape * inner),
            ("_pml", shape * (everything - inner)),
            ("_far", shape - everything),
        ):
            if not piece.solids:  # the material has no part there
                continue
            piece = piece.mat(region + suffix)
            if suffix == "_far":
                piece.faces.name = "free"
            pieces.append(piece)
    air_box = (inner - whole).mat("air")
    pml_shell = (everything - inner - whole).mat("pml")
    pieces += [air_box, pml_shell]
    if far_vacuum is not None:
        vacuum = (far_vacuum - everything - whole).mat("vacuum_far")
        vacuum.faces.name = "vacuum_far"
        pieces.append(vacuum)
    shape = Glue(pieces)
    if far_vacuum is not None:
        for solid in shape.solids:
            if solid.name == "vacuum_far":
                solid.faces.name = "vacuum_far"  # after gluing: the faces it shares with the PML and the device too
    P.name_outside_faces(shape, mirrors=mirrors, outer=walls)
    caps = [outer[0]] + ([] if "x" in mirrors else [-outer[0]])  # the ends of the optical PML
    far = {region + "_far" for region in parts}
    in_pml = {region + "_pml" for region in parts}
    for solid in shape.solids:
        for face in solid.faces:
            if solid.name in far and any(P.on_plane(face, 0, value) for value in clamps):
                face.name = "outer"  # where the device is anchored: clamped
            elif solid.name in in_pml and any(P.on_plane(face, 0, value) for value in caps):
                face.name = "beam_exit"  # inside: where the beam leaves the optical PML, not a wall
            elif solid.name == "pml" and any(P.on_plane(face, 0, value) for value in caps):
                # The optical PML's end wall, around the beam: a metal wall for the light, but not "outer". A clamped
                # wall fixes its edges too, and its edge here is the outline of the beam passing through: that would
                # clamp the beam. "free" is PEC for the optics and imposes nothing on the mechanics.
                face.name = "free"
    return shape


LIGHT_REGIONS = ("air", "pml", "vacuum_far")
"""The regions `light_in_the_centre` adds around a device: the air, the optical PML and the far vacuum."""


def device_materials(shape: TopoDS_Shape, materials: Mapping[str, Material]) -> dict[str, Material]:
    """The material of each region of a `light_in_the_centre` shape.

    Parameters
    ----------
    shape : netgen.occ.TopoDS_Shape
        The shape `light_in_the_centre` made.
    materials : dict of str to Material
        ``{region: material}`` of the device's regions as they were given to it (``"si"``, ``"ln"``, ...).

    Returns
    -------
    dict of str to Material
        Each region r, r_pml and r_far of the shape with the material of r; `LIGHT_REGIONS` with vacuum.

    Raises
    ------
    KeyError
        For a region of the shape whose material is not given.
    """
    from ..materials import Vacuum

    found = {}
    for solid in shape.solids:
        region = solid.name
        if region in found:
            continue
        if region in LIGHT_REGIONS:
            found[region] = Vacuum()
            continue
        device = region.removesuffix("_far").removesuffix("_pml")
        if device not in materials:
            raise KeyError(f"No material for the region {region!r}: give one for {device!r}.")
        found[region] = materials[device]
    return found


def far_regions(shape: TopoDS_Shape) -> tuple[str, ...]:
    """The regions beyond the optical PML of a `light_in_the_centre` shape, sorted: its ``Structure.mechanics_only``.

    Parameters
    ----------
    shape : netgen.occ.TopoDS_Shape
        The shape `light_in_the_centre` made.

    Returns
    -------
    tuple of str
        The regions whose name ends in ``_far`` (``vacuum_far`` included).
    """
    return tuple(sorted({solid.name for solid in shape.solids if solid.name.endswith("_far")}))


def pml_spec(
    pml_shape: str,
    x_pml: float,
    around: Surroundings,
    thickness: float,
    optical_strength: complex,
    layers: int | None = None,
    regions: Sequence[str] = ("pml", "si_pml"),
    mirrors: Sequence[str] = ("x", "y", "z"),
    **others: Any,
) -> PMLSpec:
    """The PMLSpec of a beam's PML: beyond the air's box, or beyond its cylinder and its end at x_pml.

    Parameters
    ----------
    pml_shape : {"box", "cylinder"}
        As for `air_and_pml`.
    x_pml : float
        Where the air ends along x (µm).
    around : Surroundings
        The air and the PML (`air_and_pml`).
    thickness : float
        The PML's thickness (µm).
    optical_strength : complex
        The optical PML's stretching α.
    layers : int, optional
        Prism layers of a swept PML, grown from the air's outside and from the beam's end.
    regions : sequence of str, default ("pml", "si_pml")
        The PML's regions: the shell and the device in it (each material's ``*_pml`` from `light_in_the_centre`).
    mirrors : sequence of str, default ("x", "y", "z")
        The model's mirror planes, as for `air_and_pml`: without one the PML is on its low side too.
    **others
        Further fields of the PMLSpec, e.g. ``mechanical_strength=0``.

    Returns
    -------
    PMLSpec
        The PML's regions, where it starts and how strong it is.
    """
    cylinder = pml_shape == "cylinder"
    high = (x_pml, None, None) if cylinder else (x_pml, *around.air_edge)
    low = tuple(None if axis in mirrors or value is None else -value for axis, value in zip("xyz", high))
    if any(value is not None for value in low):
        others.setdefault("start_low", low)
    return PMLSpec(
        regions=tuple(regions),
        thickness=thickness,
        start=high,
        radius=around.radius if cylinder else None,
        axis="x" if cylinder else None,
        layers=layers,
        grown_from=None if layers is None else {"outer": "pml", "outer_solid": "si_pml"},
        optical_strength=optical_strength,
        **others,
    )


def pml_features(
    x_pml: float, y_high: float, t: float, around: Surroundings, pml_shape: str, y_in_pml: float
) -> list[Feature]:
    """The PML thickness as probe lines along x, y and z through the air's PML, and along x through the beam in it.

    Parameters
    ----------
    x_pml : float
        Where the beam enters the PML (µm).
    y_high : float
        The beam's outer side (µm).
    t : float
        The beam's thickness (µm).
    around : Surroundings
        The air and the PML (`air_and_pml`).
    pml_shape : {"box", "cylinder"}
        As for `air_and_pml`.
    y_in_pml : float
        The y of the line through the beam in the PML (µm).

    Returns
    -------
    list of Feature
        Four features of the group "pml".
    """
    (y_air, z_air), outer = around.air_edge, around.outer
    if pml_shape == "cylinder":  # radial lines just off the mirror planes; the x line beside the beam
        middle, beside = (x_pml / 2, 0.01, 0.01), ((y_high + y_air) / 2, 0.01)
        # just inside the PML: its outer surface is faceted, between the columns a little inside the cylinder
        thickness = outer[1] - y_air
        pml_y = pml_z = (y_air + 0.01 * thickness, y_air + 0.98 * thickness)
    else:
        middle = (x_pml / 2, (y_high + y_air) / 2, z_air / 2 + t / 4)
        beside = middle[1:]  # where the line along x crosses the end PML
        pml_y, pml_z = (y_air, outer[1]), (z_air, outer[2])
    return [
        ft.across("PML along x", [((x_pml, *beside), (outer[0], *beside))], group="pml", region="pml"),
        ft.across(
            "PML along y",
            [((middle[0], pml_y[0], middle[2]), (middle[0], pml_y[1], middle[2]))],
            group="pml",
            region="pml",
        ),
        ft.across(
            "PML along z",
            [((middle[0], middle[1], pml_z[0]), (middle[0], middle[1], pml_z[1]))],
            group="pml",
            region="pml",
        ),
        ft.across(
            "PML in the beam", [((x_pml, y_in_pml, t / 4), (outer[0], y_in_pml, t / 4))], group="pml", region="si_pml"
        ),
    ]


def in_a_box(
    silicon: TopoDS_Shape,
    blocks: Sequence[TopoDS_Shape],
    air: tuple[Sequence[float], Sequence[float]],
    outer: tuple[Sequence[float], Sequence[float]],
) -> TopoDS_Shape:
    """A planar device in a box of air inside a box of PML, its silicon running on through the PML in `blocks`.

    The air is the box `air` less the silicon; the PML is the box `outer` less the air's box and the blocks. Their
    regions: the silicon's and the blocks' as given (``.mat``), "air" and "pml". The caller names the outside faces
    (``primitives.name_outside_faces``), which depend on its mirror planes.

    Parameters
    ----------
    silicon : TopoDS_Shape
        The device layer inside the air, its region set.
    blocks : sequence of TopoDS_Shape
        The silicon in the PML where the device continues, each with its region set (empty: none).
    air : tuple of two sequences of 3 float
        The lowest and the highest corner of the air's box, µm.
    outer : tuple of two sequences of 3 float
        The lowest and the highest corner of the PML's outer box, µm.

    Returns
    -------
    TopoDS_Shape
        The glued shape: the silicon, the blocks, the air and the PML shell.
    """
    from netgen.occ import Glue

    inner = P.box(tuple(air[0]), tuple(air[1]))
    air_box = (inner - silicon).mat("air")
    pml_shell = P.box(tuple(outer[0]), tuple(outer[1])) - inner
    for block in blocks:
        pml_shell = pml_shell - block
    return Glue([silicon, *blocks, air_box, pml_shell.mat("pml")])


__all__ = ["Surroundings", "air_and_pml", "in_a_box", "light_in_the_centre", "pml_features", "pml_spec"]
