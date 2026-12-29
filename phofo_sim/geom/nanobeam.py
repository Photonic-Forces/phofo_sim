"""Silicon nanobeams with elliptical holes: the unit cell, the cavity, and the zipper.

A nanobeam is a suspended silicon beam (width w, thickness t) with a row of elliptical holes along x. The
cavity sits at x = 0: the holes there are smaller and closer together ("defect"), and grow smoothly into the
periodic "mirror" holes on both sides.

>>> design = nanobeam.published("Chan2012")
>>> design = design.replace(hole_halfwidth=0.090)
>>> cell = nanobeam.unit_cell(design, "mirror")           # a Structure, periodic along x
>>> cavity = nanobeam.cavity(design)                      # a Structure: one octant, air, PML
>>> beam = nanobeam.from_fab_json("design.json")          # the hole list of a design file
>>> nanobeam.to_fab_json(design, "new_design.json")       # and back: an nb_dict for the layout code
>>> zipper = nanobeam.zipper(design, gap=0.1)             # two beams 100 nm apart: a quarter, air, PML
>>> beam, gap = nanobeam.zipper_from_fab_json("zipper.json", structure=3)   # a fabricated zipper
>>> parts = nanobeam.zipper_parts_from_fab_json("zipper.json", structure=3) # its gap, notch blocks and tethers
>>> device = nanobeam.tethered_zipper(beam, **parts)      # the whole device: light in its centre only
>>> through = nanobeam.in_line(design, waveguide=1.5)     # between two waveguides with ports: transmission

The designs (ChanDesign, HoleList, the published one, design files in JSON) are in geom.nanobeam_designs, which
explains their parameters; every name there is here too (``nanobeam.published``, ``nanobeam.from_fab_json``, ...).
This file draws them: `unit_cell`, `cavity`, `zipper`, `tethered_zipper` and `in_line`, with their mode selectors and
the features that the mesh must resolve.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from ..materials import Silicon, Vacuum
from ..model import Structure
from ..model import features as ft
from ..units import SPEED_OF_LIGHT
from . import primitives as P
from . import registry
from . import surroundings as S
from .nanobeam_designs import (
    PUBLISHED,
    ChanDesign,
    HoleList,
    chan_holes,
    from_fab_json,
    published,
    to_fab_json,
    zipper_from_fab_json,
    zipper_parts_from_fab_json,
)
from .primitives import PERIMETER_INSET

if TYPE_CHECKING:
    from collections.abc import Callable, Mapping, Sequence
    from typing import Literal

    from netgen.occ import TopoDS_Shape

    from ..materials import Material
    from ..model import Model
    from ..model.features import Feature
    from ..results import Mode, ModeSet

# Nominal frequencies scale as 1 / size. Reference: Chan et al. 2012 (194 THz optical, 5.1 GHz mechanical, a = 436 nm).
_REFERENCE = dict(period=0.436, optics=194e12, mechanics=5.1e9)


def _nominal(period: float) -> dict[str, float]:
    scale = _REFERENCE["period"] / period
    return {"optics": _REFERENCE["optics"] * scale, "mechanics": _REFERENCE["mechanics"] * scale}


# ------------------------------------------------------------------------------------------------- unit cell


def _cell_parameters(design: ChanDesign | HoleList, which: str | int) -> tuple[float, float, float]:
    if which == "mirror":
        return design.mirror_cell()
    if which == "defect":
        return design.defect_cell()
    if isinstance(which, (int, np.integer)):
        x, sx, sy, a = design.holes().positive_side()
        if not 0 <= which < len(x):
            raise ValueError(f"Hole {which} does not exist; the beam has holes 0 to {len(x) - 1} from the centre.")
        return a[which], sx[which], sy[which]
    raise ValueError(f'which must be "mirror", "defect" or a hole number, not {which!r}.')


@registry.builder("nanobeam.unit_cell")
def unit_cell(
    design: ChanDesign | HoleList,
    which: Literal["mirror", "defect"] | int = "mirror",
    air: float = 1.0,
    material: Material | None = None,
    nominal: Mapping[str, float] | None = None,
) -> Structure:
    """One period of the beam, repeated along x: a Structure for Bloch bands.

    The cell spans -a/2 < x < a/2 and is centred on the silicon between two holes ("web"): half a hole sits on
    each periodic face. Bands do not depend on where the cell starts. Only y > 0 and z > 0 are modelled, with
    the mirror planes sym_y and sym_z: each band calculation chooses a symmetry class for them.

    Parameters
    ----------
    design : ChanDesign or HoleList
        The beam whose cell is drawn.
    which : {"mirror", "defect"} or int, default "mirror"
        The cell: ``"mirror"``, ``"defect"``, or the number of a hole counted from the centre (0 = centre hole).
    air : float, default 1.0
        Air beside (y) and above (z) the beam, up to a metal lid ("outer"), in µm.
    material : Material, optional
        The beam's material. Default: ``Silicon()``.
    nominal : dict of str to float, optional
        ``{"optics": Hz, "mechanics": Hz}`` for the mesh sizes. Default: scaled from Chan 2012 by the period.

    Returns
    -------
    Structure
        The cell, periodic along x.

    Raises
    ------
    ValueError
        If `which` is not ``"mirror"``, ``"defect"`` or the number of a hole of the beam; or if the hole does not
        fit in the beam's width or in the cell's period.
    """
    from netgen.occ import Glue

    a, hx, hy = (float(v) for v in _cell_parameters(design, which))
    w, t = design.width, design.thickness
    if 2 * hy >= w:
        raise ValueError(f"The hole (2 x {hy} µm across) does not fit in the beam ({w} µm wide).")
    if 2 * hx >= a:
        raise ValueError(f"The hole (2 x {hx} µm long) does not fit in the cell (period {a} µm).")
    material = material or Silicon()
    slab = P.box((-a / 2, 0, 0), (a / 2, w / 2, t / 2))
    for xc in (-a / 2, a / 2):
        slab = slab - P.extrude(P.ellipse_face(xc, 0.0, hx, hy), -t / 2, t)
    silicon = slab.mat("si")
    lid = (w / 2 + air, t / 2 + air)
    air_box = (P.box((-a / 2, 0, 0), (a / 2, lid[0], lid[1])) - silicon).mat("air")
    shape = Glue([silicon, air_box])
    P.name_outside_faces(shape, mirrors=("y", "z"), periodic={"x": a}, outer={"y": lid[0], "z": lid[1]})

    y_probe, z_probe = 1e-3 * w, t / 4
    features = _cell_features(a, hx, hy, w, t, y_probe, z_probe)
    label = which if isinstance(which, str) else f"hole {which}"
    return Structure(
        geometry=shape,
        materials={"si": material, "air": Vacuum()},
        mirrors=("y", "z"),
        periodic={"x": a},
        features=features,
        nominal=nominal or _nominal(a),
        views=[("z", 0.0), ("y", 0.0)],
        recipe={"builder": "nanobeam.unit_cell", "design": P.recipe_of(design), "which": which, "air": air},
        name=f"nanobeam.unit_cell({design.name}, {label})",
    )


# ------------------------------------------------------------------------------------------------- cavity


@registry.builder("nanobeam.cavity")
def cavity(
    design: ChanDesign | HoleList,
    air: float = 0.75,
    pml: float = 0.5,
    beam_past_holes: float | None = None,
    material: Material | None = None,
    nominal: Mapping[str, float] | None = None,
    pml_shape: Literal["box", "cylinder"] = "cylinder",
    pml_mesh: Literal["tetrahedra", "swept"] = "swept",
    pml_layers: int = 5,
    pml_strength: complex = 2j,
    gap: float | None = None,
    mirror_x: bool | None = None,
) -> Structure:
    """The nanobeam cavity: one octant (x, y, z > 0) with air around it and a PML, as a Structure.

    The beam runs on through the PML at its end (region si_pml), as a beam clamped far away would.
    A beam that is not mirror symmetric about x = 0 (a one-sided cavity, its mirror longer on one side) is
    modelled as a quarter (y, z > 0) instead, both its ends running into the PML.
    The defaults come from the PML study (VALIDATION.md, "Swept PML layers around a cylinder").

    Parameters
    ----------
    design : ChanDesign or HoleList
        The beam; its hole centres about the cavity's centre at x = 0.
    air : float, default 0.75
        Air between the beam (and its last hole) and the PML, in y, z and along x (µm).
    pml : float, default 0.5
        PML thickness (µm).
    beam_past_holes : float, optional
        Plain beam after the last hole before it enters the PML (µm). Default: one period. Without the mirror plane
        x = 0 the air is as long on both sides, so the beam's shorter side has more plain beam before the PML.
    material : Material, optional
        The beam's material. Default: ``Silicon()``.
    nominal : dict of str to float, optional
        ``{"optics": Hz, "mechanics": Hz}`` for the mesh sizes. Default: scaled from Chan 2012 by the mirror period.
    pml_shape : {"cylinder", "box"}, default "cylinder"
        ``"box"``: air and PML are boxes around the beam. ``"cylinder"``: a cylinder around the beam axis, with the
        air radius the beam's corner distance plus `air`, so at least `air` all round.
    pml_mesh : {"swept", "tetrahedra"}, default "swept"
        ``"tetrahedra"``, or ``"swept"``: at least `pml_layers` prism layers of equal thickness (more if the mesh
        preset asks for them), swept outward from the surface where the PML starts (the air's outside and the
        beam's end).
    pml_layers : int, default 5
        The least number of prism layers of a swept PML.
    pml_strength : complex, default 2j
        The optical PML's stretching α (the mechanical one stays PMLSpec's default).
    gap : float, optional
        Distance (µm) between two such beams side by side: the zipper cavity, which `zipper` explains. Default: one
        beam.
    mirror_x : bool, optional
        Model the mirror plane x = 0 (an octant) or not (a quarter, the whole length of the beam). Default: if the
        beam is mirror symmetric about x = 0. A symmetric beam modelled whole has the modes of both classes of
        that plane in one solve.

    Returns
    -------
    Structure
        The octant of the cavity (the quarter of a zipper, with `gap`; the quarter y, z > 0 without the plane x =
        0), with its mode selectors ``defect_fraction`` and ``envelope_order``.

    Raises
    ------
    ValueError
        If `pml_mesh` is not ``"tetrahedra"`` or ``"swept"``; if `pml_shape` is not ``"box"`` or ``"cylinder"``; if
        `mirror_x` is asked for a beam that is not mirror symmetric about x = 0, or a zipper is asked for one; or if
        a hole is wider than the beam.

    Notes
    -----
    What a cavity (``gap=None``) and a zipper share: half of a beam (x > 0, 0 < z < t/2) in air, running on into a
    PML at its end. The two differ in where the mirror plane y = 0 lies. In a cavity it runs along the beam's axis,
    so half the beam's width and half of each hole are modelled. In a zipper it runs through the middle of the gap,
    and the whole width of one beam lies beside it.

    Without the plane x = 0 the defect is where the period differs from the mirror's on each side (`defect_end`
    for each), and ``defect_fraction`` the share between the two ends.
    """
    from netgen.occ import Glue

    holes = design.holes()
    symmetric = holes.is_symmetric()
    mirror_x = symmetric if mirror_x is None else mirror_x
    if mirror_x:
        holes, x, sx, sy, periods = half_of(design, "an octant" if gap is None else "a quarter")
    elif gap is not None:
        raise ValueError("A zipper is modelled with the mirror plane x = 0: its beam must be mirror symmetric.")
    else:
        x, sx, sy, periods = (np.asarray(v, dtype=float) for v in (holes.x, holes.semi_x, holes.semi_y, holes.period))
        if np.any(2 * sy >= holes.width):
            raise ValueError("A hole is wider than the beam.")
    w, t = holes.width, holes.thickness
    if pml_mesh not in ("tetrahedra", "swept"):
        raise ValueError(f'pml_mesh must be "tetrahedra" or "swept", not {pml_mesh!r}.')
    swept = pml_mesh == "swept"
    y_low, y_high = (0.0, w / 2) if gap is None else (gap / 2, gap / 2 + w)  # the sides of the beam modelled
    y_holes = 0.0 if gap is None else (y_low + y_high) / 2  # the line the holes are centred on
    material = material or Silicon()
    if mirror_x:
        beam_past_holes = periods[-1] if beam_past_holes is None else beam_past_holes
        x_pml = float(x[-1] + periods[-1] / 2 + beam_past_holes)  # the beam enters the PML here
    else:  # the air as long on both sides: the longer side sets it
        beam_past_holes = max(periods[0], periods[-1]) if beam_past_holes is None else beam_past_holes
        x_pml = float(holes_end(x, periods) + beam_past_holes)
    mirrors = ("x", "y", "z") if mirror_x else ("y", "z")
    ends = (x_pml,) if mirror_x else (-x_pml, x_pml)

    silicon = _drilled_slab(x, sx, sy, (y_low, y_high), y_holes, x_pml, t, 0.0 if mirror_x else -x_pml)
    silicon = silicon.mat("si")
    around = S.air_and_pml(pml_shape, x_pml, y_high, t, air, pml, swept, mirrors=mirrors)
    (y_air, z_air), outer = around.air_edge, around.outer
    air_box = (around.inner - silicon).mat("air")
    if swept:  # no PML solids: the mesher grows the layers (PMLSpec.layers)
        shape = Glue([silicon, air_box])
        walls = x_pml if mirror_x else (-x_pml, x_pml)
        P.name_outside_faces(shape, mirrors=mirrors, outer={"x": walls, "y": y_air, "z": z_air})
        for solid in shape.solids:
            if solid.name == "si":
                for face in solid.faces:
                    if any(P.on_plane(face, 0, end) for end in ends):
                        face.name = "outer_solid"  # the beam's end: grows into si_pml
    else:
        silicon_pml = P.box((x_pml, y_low, 0), (outer[0], y_high, t / 2))
        if not mirror_x:
            silicon_pml = silicon_pml + P.box((-outer[0], y_low, 0), (-x_pml, y_high, t / 2))
        silicon_pml = silicon_pml.mat("si_pml")
        pml_shell = (around.everything - around.inner - silicon_pml).mat("pml")
        shape = Glue([silicon, silicon_pml, air_box, pml_shell])
        walls = dict(zip("xyz", outer)) if mirror_x else {"x": (-outer[0], outer[0]), "y": outer[1], "z": outer[2]}
        P.name_outside_faces(shape, mirrors=mirrors, outer=walls)

    if gap is None:
        builder, name, views = "nanobeam.cavity", f"nanobeam.cavity({holes.name})", [("z", 0.0), ("y", 0.0)]
    else:
        builder, name = "nanobeam.zipper", f"nanobeam.zipper({holes.name}, gap {gap * 1e3:.0f} nm)"
        views = [("z", 0.0), ("y", y_holes), ("x", _web_x(x, sx, x_pml))]
    return Structure(
        geometry=shape,
        materials={"si": material, "si_pml": material, "air": Vacuum(), "pml": Vacuum()},
        mirrors=mirrors,
        pml=S.pml_spec(
            pml_shape, x_pml, around, pml, pml_strength, layers=pml_layers if swept else None, mirrors=mirrors
        ),
        features=_beam_features(
            x, sx, sy, t, (y_low, y_high), y_holes, x_pml, around, pml_shape, gap, mirror_x=mirror_x
        ),
        nominal=nominal or _nominal(float(periods[-1])),
        selectors=_cavity_selectors(x, t, _defect_ends(x, periods, mirror_x), (y_low, y_high)),
        views=views,
        recipe={
            "builder": builder,
            "design": P.recipe_of(design),
            **({} if gap is None else {"gap": gap}),
            # only off its default (the design's symmetry): a recipe saved before mirror_x existed is the same
            **({} if mirror_x == symmetric else {"mirror_x": mirror_x}),
            "air": air,
            "pml": pml,
            "beam_past_holes": beam_past_holes,
            "pml_shape": pml_shape,
            "pml_mesh": pml_mesh,
            "pml_layers": pml_layers,
            "pml_strength": pml_strength,
        },
        name=name,
    )


# ------------------------------------------------------------------------------------------------- zipper


@registry.builder("nanobeam.zipper")
def zipper(
    design: ChanDesign | HoleList,
    gap: float,
    air: float = 0.75,
    pml: float = 0.5,
    beam_past_holes: float | None = None,
    material: Material | None = None,
    nominal: Mapping[str, float] | None = None,
    pml_shape: Literal["box", "cylinder"] = "cylinder",
    pml_mesh: Literal["tetrahedra", "swept"] = "swept",
    pml_layers: int = 5,
    pml_strength: complex = 2j,
) -> Structure:
    """A zipper cavity: two identical nanobeams side by side, `gap` µm apart, as a Structure.

    The mirror plane y = 0 runs through the middle of the gap; the beam modelled lies at gap/2 < y < gap/2 + w.
    With x = 0 and z = 0 that makes one quarter of a beam, half the gap, air and a PML. The symmetry class of the
    plane y = 0 picks the supermode of the pair:

    optics
        ``"pec"``: E_y the same sign in both beams (bonding, most light in the gap; the class that couples
        strongly to the gap), ``"pmc"``: opposite signs (antibonding).
    mechanics
        ``"symmetric"``: the beams move in opposite directions (differential: the gap opens and closes),
        ``"antisymmetric"``: they move together (common).

    The beams run on into the PML at their ends as in `cavity`, which has the same options (`air`, `pml`, ...): the
    notch blocks and tethers that join the fabricated beams 10 µm or more beyond the mirror are left out. That
    keeps the air (and the unknowns) to the cavity region; the modes confined by the mirror do not reach them.
    The layout code draws the second beam as a copy of the first, so the beams are identical here too.

    For the modes of the beams as a whole (the MHz flexural modes), which their supports set: `tethered_zipper`.

    Parameters
    ----------
    design : ChanDesign or HoleList
        One of the two beams, as for `cavity`.
    gap : float
        Distance (µm) between the beams' facing sides.
    air : float, default 0.75
        Air around the beam (µm), as for `cavity`.
    pml : float, default 0.5
        PML thickness (µm), as for `cavity`.
    beam_past_holes : float, optional
        Plain beam after the last hole (µm), as for `cavity`.
    material : Material, optional
        The beams' material, as for `cavity`.
    nominal : dict of str to float, optional
        ``{"optics": Hz, "mechanics": Hz}`` for the mesh sizes, as for `cavity`.
    pml_shape : {"cylinder", "box"}, default "cylinder"
        As for `cavity`.
    pml_mesh : {"swept", "tetrahedra"}, default "swept"
        As for `cavity`.
    pml_layers : int, default 5
        As for `cavity`.
    pml_strength : complex, default 2j
        As for `cavity`.

    Returns
    -------
    Structure
        One quarter of the pair: the beam at y > 0, half the gap, air and a PML.

    Raises
    ------
    ValueError
        If `gap` is not positive.

    See Also
    --------
    cavity : One beam; it builds the zipper too and explains the options.
    tethered_zipper : The zipper with its notch blocks and tethers.
    """
    if gap <= 0:
        raise ValueError(f"The gap must be positive, not {gap} µm.")
    return cavity(
        design,
        gap=gap,
        air=air,
        pml=pml,
        beam_past_holes=beam_past_holes,
        material=material,
        nominal=nominal,
        pml_shape=pml_shape,
        pml_mesh=pml_mesh,
        pml_layers=pml_layers,
        pml_strength=pml_strength,
    )


@registry.builder("nanobeam.tethered_zipper")
def tethered_zipper(
    design: ChanDesign | HoleList,
    gap: float,
    notch_length: float = 0.5,
    tether_length: float = 10.0,
    tether_width: float = 0.5,
    optical_holes: int | None = None,
    miniteth_length: float = 0.0,
    miniteth_width: float = 0.2,
    miniteth_disp: float = 0.0,
    air: float = 0.75,
    pml: float = 0.5,
    material: Material | None = None,
    nominal: Mapping[str, float] | None = None,
    pml_shape: Literal["box", "cylinder"] = "cylinder",
    pml_strength: complex = 2j,
) -> Structure:
    """A zipper cavity with what holds its beams: the whole device as the layout code draws it.

    A Structure for the modes of the beams as a whole (the MHz flexural modes), which the beams' supports set.

    One quarter is modelled, as in `zipper` (the mirror planes x = 0, z = 0, and y = 0 in the middle of the gap):
    the beam with all its holes up to its end, a notch block across the gap (`notch_length` long), and a tether
    along the middle of the gap (`tether_length` long, `tether_width` wide), clamped at its far end. Lengths in µm.

    The light needs only the centre: the air and the optical PML end `optical_holes` holes from the centre
    (default: as many as leave one period of beam before its end); beyond, the silicon (region si_far) has no air
    around it and no optical field, and its surface is a free surface ("free"). The beam inside the optical PML
    is ordinary silicon for the mechanics (no mechanical PML). The PML is meshed with tetrahedra, since the beam
    runs on through it.

    The class of the plane y = 0 picks two distinct families of mechanical modes: the notch blocks and tethers
    join the beams, so a mode in which they bow towards each other ("symmetric") and one in which they move
    together ("antisymmetric") differ in frequency.

    The parts of a fabricated device: `zipper_parts_from_fab_json`.

    Parameters
    ----------
    design : ChanDesign or HoleList
        One of the two beams, as for `cavity`.
    gap : float
        Distance (µm) between the beams' facing sides.
    notch_length : float, default 0.5
        Length (µm, along x) of the notch block across the gap, which joins the two beams beyond their ends.
    tether_length : float, default 10.0
        Length (µm) of the tether along the middle of the gap, from the notch block to where it is clamped.
    tether_width : float, default 0.5
        Width (µm) of the tether.
    optical_holes : int, optional
        The air and the optical PML end this many holes from the centre. Default: as many as leave one period of
        beam between the optical PML and the beam's end.
    miniteth_length : float, default 0.0
        Above 0 (µm): an offset zipper. The beam does not touch its notch block: a narrow
        mini-tether (`miniteth_width` wide, `miniteth_length` long, miniteth_periods periods) joins
        them. The other beam's is its mirror image.
    miniteth_width : float, default 0.2
        Width (µm) of the mini-tether.
    miniteth_disp : float, default 0.0
        Where the mini-tether is placed across the beam's width: from the edge facing the gap (-1) through the
        centre line (0) to the outer edge (+1).
    air : float, default 0.75
        Air around the beam (µm), as for `cavity`.
    pml : float, default 0.5
        PML thickness (µm), as for `cavity`.
    material : Material, optional
        The device's material, as for `cavity`.
    nominal : dict of str to float, optional
        ``{"optics": Hz, "mechanics": Hz}`` for the mesh sizes, as for `cavity`.
    pml_shape : {"cylinder", "box"}, default "cylinder"
        As for `cavity`.
    pml_strength : complex, default 2j
        As for `cavity`.

    Returns
    -------
    Structure
        One quarter of the device: the beam, the notch block and the tether, with air and an optical PML around the
        centre only.

    Raises
    ------
    ValueError
        If `gap` is not positive; if the beam is not mirror symmetric about x = 0; if a hole is wider than the
        beam; if the tether is wider than the pair of beams; if the mini-tether is wider than the beam or
        `miniteth_disp` lies outside -1 to 1; if the beam is too short for an optical PML before its end; if
        `optical_holes` puts the optical PML beyond the beam's end; or if `pml_shape` is not ``"box"`` or
        ``"cylinder"``.
    """
    if gap <= 0:
        raise ValueError(f"The gap must be positive, not {gap} µm.")
    holes, x, sx, sy, periods = half_of(design, "a quarter")
    w, t = holes.width, holes.thickness
    if tether_width > gap + 2 * w:
        raise ValueError(f"The tether ({tether_width} µm) must be narrower than the pair of beams.")
    if miniteth_length and not (0 < miniteth_width <= w and -1 <= miniteth_disp <= 1):
        raise ValueError(f"The mini-tether must be 0 < miniteth_width <= {w} µm wide with -1 <= miniteth_disp <= 1.")
    material = material or Silicon()
    beam_end = float(x[-1] + periods[-1] / 2)  # the design file's beam_length_right
    notch_start = beam_end + miniteth_length
    notch_end, tether_end = notch_start + notch_length, notch_start + notch_length + tether_length
    if optical_holes is None:  # as many as leave one period of beam between the optical PML and the beam's end
        fits = [n for n in range(len(x)) if x[n] + periods[n] / 2 + pml <= beam_end - periods[-1]]
        if not fits:
            raise ValueError("The beam is too short for an optical PML before its end; lower pml or add holes.")
        optical_holes = fits[-1]
    x_pml = float(x[optical_holes] + periods[optical_holes] / 2)  # the light's domain ends here
    if x_pml + pml > beam_end:
        raise ValueError(f"optical_holes={optical_holes} puts the optical PML beyond the beam's end; use fewer.")
    y_low, y_high = gap / 2, gap / 2 + w
    y_beam = (y_low + y_high) / 2

    notch = P.box((notch_start, 0, 0), (notch_end, y_high, t / 2))  # the block that joins the two beams
    tether = P.box((notch_end, 0, 0), (tether_end, tether_width / 2, t / 2))
    silicon = _drilled_slab(x, sx, sy, (y_low, y_high), y_beam, beam_end, t) + notch + tether
    if miniteth_length:  # offset zipper: a narrow bridge from the beam's end to the notch block
        bridge_y = y_beam + miniteth_disp * (w - miniteth_width) / 2  # positive: towards the outer edge
        bridge = P.box(
            (beam_end, bridge_y - miniteth_width / 2, 0), (notch_start, bridge_y + miniteth_width / 2, t / 2)
        )
        silicon = silicon + bridge
    around = S.air_and_pml(pml_shape, x_pml, y_high, t, air, pml, x_far=tether_end)
    walls = None if pml_shape == "cylinder" else {"y": around.outer[1], "z": around.outer[2]}
    shape = S.light_in_the_centre(silicon, around, ("x", "y", "z"), clamps=[tether_end], walls=walls)

    z_probe = t / 4
    inside = int(np.sum(x + sx < x_pml))  # the holes in the light's domain carry its features
    # the beam in the optical PML has holes on its centre line: probe it in the strip beside them
    y_strip = y_high - 0.25 * (w / 2 - float(np.max(sy)))
    features = _beam_features(
        x[:inside], sx[:inside], sy[:inside], t, (y_low, y_high), y_beam, x_pml, around, pml_shape, gap, y_strip
    )
    x_notch, x_tether = notch_start + notch_length / 2, notch_end + tether_length / 2
    features.append(ft.thickness("slab thickness, beyond the light", x_notch, y_high / 2, t, "si_far"))
    if miniteth_length:
        x_bridge, half = (beam_end + notch_start) / 2, miniteth_width / 2
        across_bridge = ((x_bridge, bridge_y - half, z_probe), (x_bridge, bridge_y + half, z_probe))
        features.append(ft.across("mini-tether width", [across_bridge], group="width", region="si_far"))
    across_tether = ((x_tether, 0.0, z_probe), (x_tether, tether_width / 2, z_probe))
    features.append(ft.across("tether width", [across_tether], group="width", region="si_far", mirrored=True))
    return Structure(
        geometry=shape,
        materials={"si": material, "si_pml": material, "si_far": material, "air": Vacuum(), "pml": Vacuum()},
        mirrors=("x", "y", "z"),
        # mechanical_strength 0: the beam in the optical PML is real silicon for the mechanics
        pml=S.pml_spec(pml_shape, x_pml, around, pml, pml_strength, mechanical_strength=0),
        features=features,
        nominal=nominal or _nominal(float(periods[-1])),
        selectors=_cavity_selectors(x, t, _defect_ends(x, periods, mirror_x=True), (y_low, y_high)),
        views=[("z", 0.0), ("y", y_beam), ("x", _web_x(x, sx, x_pml))],
        recipe={
            "builder": "nanobeam.tethered_zipper",
            "design": P.recipe_of(design),
            "gap": gap,
            "notch_length": notch_length,
            "tether_length": tether_length,
            "tether_width": tether_width,
            "optical_holes": optical_holes,  # the number used, also when it was left to the default
            "miniteth_length": miniteth_length,
            "miniteth_width": miniteth_width,
            "miniteth_disp": miniteth_disp,
            "air": air,
            "pml": pml,
            "pml_shape": pml_shape,
            "pml_strength": pml_strength,
        },
        mechanics_only=("si_far",),
        name=f"nanobeam.tethered_zipper({holes.name}, gap {gap * 1e3:.0f} nm"
        + (f", mini-tethers {miniteth_width * 1e3:.0f} nm at {miniteth_disp:+g}" if miniteth_length else "")
        + ")",
    )


# ------------------------------------------------------------------------------------------ in line


@registry.builder("nanobeam.in_line")
def in_line(
    design: ChanDesign | HoleList | None = None,
    waveguide: float = 2.0,
    width: float | None = None,
    thickness: float = 0.220,
    air: float = 0.75,
    pml: float = 0.5,
    material: Material | None = None,
    nominal: Mapping[str, float] | None = None,
    pml_strength: complex = 2j,
    port_length: float | None = None,
    mirror: bool = False,
    port_window: Mapping[str, tuple[float | None, float | None]] | None = None,
    port_solver: str = "slab",
) -> Structure:
    """A nanobeam between two straight waveguides, for its transmission (driven.ports).

    The whole beam along x, with a port in each waveguide, as a Structure. The air is a cylinder around the beam,
    with the PML around that and at both ends, meshed with tetrahedra.

    Parameters
    ----------
    design : ChanDesign or HoleList, optional
        The beam: all its holes, on both sides (no mirror plane at x = 0: light enters on one side). Default: a
        straight waveguide of `width` x `thickness` µm, 2 `waveguide` long.
    waveguide : float, default 2.0
        Plain beam on each side of the holes, before the beam runs on into the PML at its ends (µm).
    width : float, optional
        Width (µm) of the straight waveguide, needed when no `design` is given. A design has its own.
    thickness : float, default 0.220
        Thickness (µm) of the straight waveguide when no `design` is given. A design has its own.
    air : float, default 0.75
        Air around the beam (µm), as for `cavity`.
    pml : float, default 0.5
        PML thickness (µm), as for `cavity`.
    material : Material, optional
        The beam's material, as for `cavity`.
    nominal : dict of str to float, optional
        ``{"optics": Hz, "mechanics": Hz}`` for the mesh sizes. Default: scaled from Chan 2012 by the mirror
        period; for a straight waveguide 194 THz and 5.0 GHz.
    pml_strength : complex, default 2j
        The optical PML's stretching α, as for `cavity`.
    port_length : float, optional
        Length (µm) of each port's slab, in the middle of each waveguide. Default: ``ports.suggested_length``,
        β·length near 2.5π at the nominal frequency.
    mirror : bool, default False
        False: one quarter (y, z > 0, the planes y = 0 and z = 0 as mirrors), with the ports port1 (x < 0,
        launching along +x) and port2 (x > 0). True: one octant (x > 0 too), half the unknowns, with port1
        at x > 0 only: solve it in both classes of the plane x = 0 and combine them into the two-port's
        transmission and reflection with ``driven.ports.mirror_two_port`` (the design must be symmetric).
    port_window : dict of str to (float, float), optional
        The part of the cross-section that the ports take, ``{"y": (low, high), "z": (low, high)}`` in µm, as
        ``driven.ports.add`` takes it. Default: all of it.
    port_solver : {"slab", "2d"}, default "slab"
        How the ports' modes are found, as ``driven.ports.add`` takes it.

    Returns
    -------
    Structure
        The beam between its waveguides, with its ports.

    Raises
    ------
    ValueError
        If neither `design` nor `width` is given; if a hole is wider than the beam; if `mirror` is asked of a design
        that is not mirror symmetric about x = 0; or if the ports are longer than the waveguides.
    """
    from netgen.occ import Glue

    from ..solve.driven import ports

    material = material or Silicon()
    if design is None:
        if width is None:
            raise ValueError("A straight waveguide needs its width (µm).")
        x = sx = sy = periods = np.zeros(0)
        w, t, holes_end, name = float(width), float(thickness), 0.0, f"waveguide {width * 1e3:.0f} nm"
    else:
        holes = design.holes()
        x, sx, sy, periods = (np.asarray(v, float) for v in (holes.x, holes.semi_x, holes.semi_y, holes.period))
        w, t, name = holes.width, holes.thickness, holes.name
        if np.any(2 * sy >= w):
            raise ValueError("A hole is wider than the beam.")
        holes_end = float(x[-1] + periods[-1] / 2)
        if not holes.is_symmetric():
            if mirror:
                raise ValueError("The beam is not mirror symmetric about x = 0, so it cannot be modelled as an octant.")
            # the waveguides start past the holes of the longer side (the features stay those of the side x > 0)
            holes_end = max(holes_end, float(periods[0] / 2 - x[0]))
    x_pml = holes_end + waveguide
    mirrors = ("x", "y", "z") if mirror else ("y", "z")
    if mirror and len(x):
        x, sx, sy, periods = holes.positive_side()  # the centre hole at x = 0 is cut in half by the plane
    silicon = P.box((0 if mirror else -x_pml - pml, 0, 0), (x_pml + pml, w / 2, t / 2))
    for xc, hx, hy in zip(x, sx, sy):
        silicon = silicon - P.extrude(P.ellipse_face(float(xc), 0.0, float(hx), float(hy)), -t / 2, t)
    around = S.air_and_pml("cylinder", x_pml, w / 2, t, air, pml, mirrors=mirrors)
    inner, everything = around.inner, around.everything
    shape = Glue(
        [
            (silicon * inner).mat("si"),
            (silicon * (everything - inner)).mat("si_pml"),
            (inner - silicon).mat("air"),
            (everything - inner - silicon).mat("pml"),
        ]
    )
    P.name_outside_faces(shape, mirrors=mirrors)
    nominal = nominal or (_nominal(float(periods[-1])) if len(periods) else {"optics": 194e12, "mechanics": 5.0e9})

    if len(x):
        xp, sxp, syp, _ = holes.positive_side()
        half = _beam_features(xp, sxp, syp, t, (0.0, w / 2), 0.0, x_pml, around, "cylinder")
    else:
        half = [
            ft.thickness("slab thickness", holes_end + waveguide / 4, w / 4, t, "si"),
            ft.across(
                "beam width", [((waveguide / 4, 0.0, t / 4), (waveguide / 4, w / 2, t / 4))], group="width", region="si"
            ),
        ] + S.pml_features(x_pml, w / 2, t, around, "cylinder", w / 4)
    features = half if mirror else half + [_mirrored_in_x(f) for f in half]

    index = float(np.sqrt(np.real(material.permittivity)))
    port_length = port_length or ports.suggested_length(SPEED_OF_LIGHT / nominal["optics"] * 1e6, index)
    if port_length > waveguide:
        raise ValueError(f"The ports ({port_length} µm) must fit in the waveguides ({waveguide} µm).")
    structure = Structure(
        geometry=shape,
        materials={"si": material, "si_pml": material, "air": Vacuum(), "pml": Vacuum()},
        mirrors=mirrors,
        pml=S.pml_spec(
            "cylinder", x_pml, around, pml, pml_strength, start_low=(None if mirror else -x_pml, None, None)
        ),
        features=features,
        nominal=nominal,
        views=[("z", 0.0), ("y", 0.0)],
        recipe={
            "builder": "nanobeam.in_line",
            "design": None if design is None else P.recipe_of(design),
            "waveguide": waveguide,
            "width": width,
            "thickness": thickness,
            "air": air,
            "pml": pml,
            "pml_strength": pml_strength,
            "port_length": port_length,
            "mirror": mirror,
            "port_window": port_window and dict(port_window),
            "port_solver": port_solver,
        },
        name=f"nanobeam.in_line({name}{', octant' if mirror else ''})",
    )
    middle = holes_end + waveguide / 2
    return ports.add(
        structure, (middle,) if mirror else (-middle, middle), port_length, windows=port_window, solver=port_solver
    )


def _mirrored_in_x(feature: Feature) -> Feature:
    """A feature's copy mirrored in the plane x = 0."""
    import dataclasses

    flip = np.array([-1.0, 1.0, 1.0])
    if feature.kind == "perimeter":
        segments = np.asarray(feature.segments) * flip  # one array of points (n, 3)
    else:
        segments = [tuple(tuple(np.asarray(p) * flip) for p in segment) for segment in feature.segments]
    return dataclasses.replace(feature, name=f"{feature.name} (x < 0)", segments=segments)


# ------------------------------------------------------------------------- shared by the cavity and the zipper


def half_of(
    design: ChanDesign | HoleList, part: str
) -> tuple[HoleList, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """The holes of a design, and those at x >= 0, for a model that the mirror plane x = 0 cuts.

    Checks that the beam is mirror symmetric about x = 0, as such a model needs, and that no hole is wider than it.

    Parameters
    ----------
    design : ChanDesign or HoleList
        The beam.
    part : str
        The part modelled, for the error message, e.g. "an octant".

    Returns
    -------
    holes : HoleList
        All the holes of the design.
    x : numpy.ndarray
        The centres of the holes at x >= 0, in µm.
    semi_x : numpy.ndarray
        Their semi-axes along x, in µm.
    semi_y : numpy.ndarray
        Their semi-axes across the beam, in µm.
    period : numpy.ndarray
        The spacing of each from the previous one, in µm.

    Raises
    ------
    ValueError
        If the beam is not mirror symmetric about x = 0, or a hole is wider than the beam.
    """
    holes = design.holes()
    if not holes.is_symmetric():
        raise ValueError(f"The beam is not mirror symmetric about x = 0, so it cannot be modelled as {part}.")
    x, sx, sy, periods = holes.positive_side()
    if np.any(2 * sy >= holes.width):
        raise ValueError("A hole is wider than the beam.")
    return holes, x, sx, sy, periods


def _drilled_slab(
    x: np.ndarray,
    sx: np.ndarray,
    sy: np.ndarray,
    beam_y: tuple[float, float],
    y_holes: float,
    x_end: float,
    t: float,
    x_start: float = 0.0,
) -> TopoDS_Shape:
    """The upper half (0 < z < t/2) of a beam from x_start to x_end, between its sides beam_y = (y_low, y_high),
    with its holes (centres x, semi-axes sx and sy) cut out along the line y = y_holes."""
    return drilled_beam(x, sx, sy, (x_start, x_end), beam_y, (0.0, t / 2), y_holes)


def drilled_beam(
    x: Sequence[float],
    semi_x: Sequence[float],
    semi_y: Sequence[float],
    beam_x: tuple[float, float],
    beam_y: tuple[float, float],
    beam_z: tuple[float, float],
    y_holes: float = 0.0,
) -> TopoDS_Shape:
    """A beam with a row of elliptical holes through it: the box beam_x × beam_y × beam_z less the holes.

    The beam of a device that `cavity` does not model whole (a nanobeam joined to a transducer, as in
    benchmarks.weaver2024 and benchmarks.chiappina2023), or a part of one; any hole list, symmetric or not.

    Parameters
    ----------
    x : sequence of float
        Hole centres along the beam, µm.
    semi_x, semi_y : sequence of float
        Their semi-axes along and across the beam, µm.
    beam_x, beam_y, beam_z : (float, float)
        The beam's extent in x, y and z, µm: (-w/2, w/2) in y for the whole width, (0, w/2) for the half beside a
        mirror plane y = 0.
    y_holes : float, default 0
        The line the holes are centred on.

    Returns
    -------
    netgen.occ.TopoDS_Shape
        The beam, its region not set.
    """
    z0, z1 = beam_z
    slab = P.box((beam_x[0], beam_y[0], z0), (beam_x[1], beam_y[1], z1))
    depth = z1 - z0
    for xc, hx, hy in zip(x, semi_x, semi_y):
        slab = slab - P.extrude(P.ellipse_face(float(xc), y_holes, float(hx), float(hy)), z0 - depth, z1 + depth)
    return slab


def _web_x(x: np.ndarray, sx: np.ndarray, x_pml: float) -> float:
    """x in the middle of the silicon between the first two holes of `x` (the centre hole and the next for a model
    cut at x = 0; the two leftmost holes of a whole beam): where the beam has its full section."""
    return float((x[0] + sx[0] + (x[1] - sx[1])) / 2) if len(x) > 1 else x_pml / 2


def defect_end(x: np.ndarray, periods: np.ndarray) -> float:
    """Where the defect ends: x of the first hole whose period is (within 0.5%) the mirror period.

    Parameters
    ----------
    x, periods : array
        The holes on one side of the cavity, from its centre outwards (µm), and their cell lengths (µm); the last
        is the mirror's.

    Returns
    -------
    float
        x of that hole, µm.
    """
    return float(x[int(np.argmax(periods >= 0.995 * periods[-1]))])


_defect_end = defect_end  # the former private name, kept for scripts that use it


def holes_end(x: np.ndarray, periods: np.ndarray) -> float:
    """How far the holes reach from the centre: the outer edge of the outermost cell, on the longer side.

    Parameters
    ----------
    x, periods : array
        Every hole along the beam, sorted (µm), and their cell lengths (µm).

    Returns
    -------
    float
        ``max(x[-1] + periods[-1] / 2, -(x[0] - periods[0] / 2))``, µm.
    """
    return float(max(x[-1] + periods[-1] / 2, -(x[0] - periods[0] / 2)))


def _defect_ends(x: np.ndarray, periods: np.ndarray, mirror_x: bool) -> tuple[float | None, float]:
    """(low, high): where the defect ends on each side. With the mirror plane x = 0 (`x` from 0 on), (None, its
    end); else every hole, from the end on the left to that on the right (`defect_end` on each side)."""
    if mirror_x:
        return None, defect_end(x, periods)
    left, right = x <= 0, x >= 0
    return -defect_end(-x[left][::-1], periods[left][::-1]), defect_end(x[right], periods[right])


# ------------------------------------------------------------------------------------------------- selectors


def cavity_selectors(
    x: Sequence[float], period: Sequence[float], thickness: float, beam_y: tuple[float, float]
) -> dict[str, Callable[[Model, Mode], float | None]]:
    """The mode selectors of `cavity` (``defect_fraction``, ``envelope_order``) for a beam that a builder of its own
    draws (`drilled_beam`): every hole, on both sides of the cavity's centre at x = 0.

    Parameters
    ----------
    x : sequence of float
        Hole centres along the beam, sorted (µm), the cavity's centre at 0.
    period : sequence of float
        The cell length of each hole (µm): the defect ends on each side at the first hole whose period is the
        mirror's (the outermost hole's on that side).
    thickness : float
        The beam's thickness (µm), centred on z = 0.
    beam_y : (float, float)
        The beam's sides in the model (µm), e.g. (-w/2, w/2), or (0, w/2) beside a mirror plane y = 0.

    Returns
    -------
    dict of str to callable
        ``{"defect_fraction": ..., "envelope_order": ...}`` for ``Structure.selectors``.
    """
    x, period = np.asarray(x, dtype=float), np.asarray(period, dtype=float)
    return _cavity_selectors(x, thickness, _defect_ends(x, period, mirror_x=False), beam_y)


CONFINED_Q = 1e3
"""The least Q of a confined optical mode (`fundamental_optical_mode`)."""
CONFINED_SHARE = (0.5, 1.0)
"""The share of a confined mode's energy in the defect (the ``defect_fraction`` selector)."""


def fundamental_optical_mode(modes: ModeSet, where: str = "the cavity") -> ModeSet:
    """The cavity's confined fundamental optical mode: of the modes with a Q of at least `CONFINED_Q`, more than half
    their energy in the defect and no sign change in their envelope (the selectors of `cavity` and
    `cavity_selectors`), the one of highest Q.

    Parameters
    ----------
    modes : ModeSet
        Optical modes of a model whose structure has the ``defect_fraction`` and ``envelope_order`` selectors.
    where : str, default "the cavity"
        The cavity, for the error.

    Returns
    -------
    ModeSet
        That one mode.

    Raises
    ------
    RuntimeError
        If no mode is confined and fundamental, with the table of the modes.
    """
    confined = modes.select(q_min=CONFINED_Q, defect_fraction=CONFINED_SHARE, envelope_order=0)
    if not len(confined):
        raise RuntimeError(f"No confined fundamental optical mode of {where} among the modes found:\n" + modes.table())
    return confined.highest_q()


def beam_features(
    x: Sequence[float],
    semi_x: Sequence[float],
    semi_y: Sequence[float],
    thickness: float,
    beam_y: tuple[float, float],
    x_pml: float,
    around: S.Surroundings,
    pml_shape: str = "cylinder",
    y_holes: float = 0.0,
    y_in_pml: float | None = None,
) -> list[Feature]:
    """The critical dimensions of `cavity` for a beam that a builder of its own draws (`drilled_beam`, in the air
    and PML of `surroundings.air_and_pml` without the plane x = 0): the slab thickness, each web, the beam beside
    each hole, each hole's outline, the PML thickness.

    Parameters
    ----------
    x, semi_x, semi_y : sequence of float
        The holes in the air (µm): centres and semi-axes, on both sides of x = 0.
    thickness : float
        The beam's thickness (µm), centred on z = 0.
    beam_y : (float, float)
        The beam's sides in the model (µm).
    x_pml : float
        Where the beam enters the PML (µm), on both sides.
    around : surroundings.Surroundings
        The air and the PML.
    pml_shape : {"cylinder", "box"}, default "cylinder"
        As for `cavity`.
    y_holes : float, default 0
        The line the holes are centred on.
    y_in_pml : float, optional
        The y of the probe line through the beam in the PML (µm). Default: the middle of the beam; give one beside
        the holes if the beam carries holes on through the PML.

    Returns
    -------
    list of Feature
        The features, of the region "si" (the PML's of "pml" and "si_pml").
    """
    arrays = (np.asarray(v, dtype=float) for v in (x, semi_x, semi_y))
    return _beam_features(*arrays, thickness, beam_y, y_holes, x_pml, around, pml_shape, y_in_pml=y_in_pml,
                          mirror_x=False)  # fmt: skip


def _cavity_selectors(
    x: np.ndarray, t: float, defect: tuple[float | None, float], beam_y: tuple[float, float]
) -> dict[str, Callable[[Model, Mode], float | None]]:
    """The mode selectors of a cavity octant or zipper quarter (ModeSet.select): defect_fraction, envelope_order.

    x: hole centres (from x = 0 on in a model cut there, every one without the plane x = 0); t: beam thickness;
    defect: (low, high), where the taper ends on each side (`_defect_ends`; low None: the mirror plane x = 0);
    beam_y: (y_low, y_high), the sides of the beam modelled ((0, w/2) for a cavity).
    """
    low, high = defect

    def defect_fraction(model, mode):
        """Share of the mode's energy (ε|E|² or ρ|u|², outside the PML) in the defect (x below its end, or between
        its two ends): near 1 for a mode confined in the defect, small for a mirror, waveguide or air mode."""
        from ..solve.eigen import modes

        return modes.box_share(model, mode, low=(low, None, None), high=(high, None, None))

    def envelope_order(model, mode):
        """Sign changes of the envelope of E_y along the beam (optics only): 0 for the fundamental mode.

        E_y is integrated over each cell between neighbouring hole centres (inside the beam). At the X band
        edge it alternates in sign from cell to cell, so (-1)^k times the integral of cell k is the envelope. The
        cells at x < 0 are the mirror images: E_y is odd about x = 0 with PEC there, even with PMC. Cells with less
        than 15% of the largest envelope value are left out (omc_ngs's envelope_order, centre on a hole)."""
        from ..solve.eigen import modes

        cells = list(zip(x[:-1], x[1:]))
        return modes.envelope_order(model, mode, cells, beam_y, t / 2, model.regions("solid", "air"))

    return {"defect_fraction": defect_fraction, "envelope_order": envelope_order}


# ------------------------------------------------------------------------------------------------- features


def _cell_features(a: float, hx: float, hy: float, w: float, t: float, y_probe: float, z_probe: float) -> list[Feature]:
    """The critical dimensions of a unit cell: slab thickness, web, beam beside the hole, the two quarter holes.
    a: period; hx, hy: semi-axes of the hole; w, t: beam width and thickness; probe lines at y_probe, z_probe."""
    features = [
        ft.thickness("slab thickness", 0.0, w / 4, t, "si"),
        ft.across(
            "web between holes",
            [((-a / 2 + hx, y_probe, z_probe), (a / 2 - hx, y_probe, z_probe))],
            group="web",
            region="si",
        ),
        ft.across(
            "beam beside the hole",
            [((-a / 2 + 1e-4 * a, hy, z_probe), (-a / 2 + 1e-4 * a, w / 2, z_probe))],
            group="width",
            region="si",
        ),
        ft.perimeter(
            "hole outline, left",
            P.ellipse_points(-a / 2, 0, hx, hy, z_probe, 0, 90, inset=PERIMETER_INSET),
            region="si",
            fraction=0.25,
        ),
        ft.perimeter(
            "hole outline, right",
            P.ellipse_points(a / 2, 0, hx, hy, z_probe, 90, 180, inset=PERIMETER_INSET),
            region="si",
            fraction=0.25,
        ),
    ]
    return features


def _beam_features(
    x: np.ndarray,
    sx: np.ndarray,
    sy: np.ndarray,
    t: float,
    beam_y: tuple[float, float],
    y_holes: float,
    x_pml: float,
    around: S.Surroundings,
    pml_shape: str,
    gap: float | None = None,
    y_in_pml: float | None = None,
    mirror_x: bool = True,
) -> list[Feature]:
    """The critical dimensions of a beam in air with a PML (a cavity octant or a zipper quarter): slab thickness,
    each web, the beam beside each hole, each hole outline, the PML thickness in x, y, z and in the beam, and for
    a zipper the gap between the beams.

    x, sx, sy: hole centres and semi-axes (from x = 0 on with `mirror_x`, else every hole); t: beam thickness;
    beam_y: (y_low, y_high), the sides of the beam modelled; y_holes: the line the holes are centred on (y_low for
    a cavity, whose beam and holes the mirror plane y = 0 cuts in half); x_pml: where the beam enters the PML;
    around: the air and PML (S.air_and_pml);
    gap: of a zipper; y_in_pml: y of the probe line through the beam in the PML (default: the middle of the beam);
    mirror_x: whether the plane x = 0 is a mirror plane of the model (else x holds every hole, of either sign).
    """
    y_low, y_high = beam_y
    halved = y_holes == y_low  # a cavity: the mirror plane y = 0 runs through the hole centres
    y_middle = (y_low + y_high) / 2
    y_web = 1e-3 * (2 * y_high) if halved else y_holes  # through the hole centres; just off a mirror plane
    z_probe = t / 4
    web_x = _web_x(x, sx, x_pml)
    features = [ft.thickness("slab thickness", web_x, y_middle, t, "si")]
    if gap is not None:
        # lines across it every half period: the mesher refines along each, so the whole gap gets fine elements
        # (one line would leave the rest of the thin gap to the air's large elements)
        lines = np.linspace(0.01, x_pml - 0.01, max(2, int(np.ceil(2 * x_pml / np.min(np.diff(x))))))
        features.append(
            ft.across(
                "gap between the beams",
                [((float(xg), 0.0, z_probe), (float(xg), y_low, z_probe)) for xg in lines],
                group="gap",
                region="air",
                mirrored=True,
            )
        )
    for i in range(len(x) - 1):
        start, end = x[i] + sx[i], x[i + 1] - sx[i + 1]
        features.append(
            ft.across(
                f"web, holes {i}-{i + 1}", [((start, y_web, z_probe), (end, y_web, z_probe))], group="web", region="si"
            )
        )
    for i, (xc, hx, hy) in enumerate(zip(x, sx, sy)):
        x_line = max(float(xc), 1e-4) if mirror_x else float(xc)
        beside = [((x_line, y_holes + hy, z_probe), (x_line, y_high, z_probe))]
        if not halved:  # the beam on the other side of the hole
            beside.append(((x_line, y_low, z_probe), (x_line, y_holes - hy, z_probe)))
        features.append(ft.across(f"beam beside hole {i}", beside, group="width", region="si"))
        # the part of the outline that is modelled: y > 0 of a halved hole, x > 0 of the centre hole
        start, end = (0.0, 180.0) if halved else (0.0, 360.0)
        if mirror_x and abs(xc) < 1e-12:
            start, end = (0.0, 90.0) if halved else (-90.0, 90.0)
        features.append(
            ft.perimeter(
                f"hole {i} outline",
                P.ellipse_points(xc, y_holes, hx, hy, z_probe, start, end, inset=PERIMETER_INSET),
                region="si",
                fraction=(end - start) / 360,
            )
        )
    features += S.pml_features(x_pml, y_high, t, around, pml_shape, y_middle if y_in_pml is None else y_in_pml)
    return features


__all__ = [
    "ChanDesign",
    "beam_features",
    "cavity_selectors",
    "defect_end",
    "drilled_beam",
    "half_of",
    "holes_end",
    "HoleList",
    "PUBLISHED",
    "cavity",
    "chan_holes",
    "in_line",
    "from_fab_json",
    "to_fab_json",
    "tethered_zipper",
    "zipper",
    "zipper_from_fab_json",
    "zipper_parts_from_fab_json",
    "published",
    "unit_cell",
]
