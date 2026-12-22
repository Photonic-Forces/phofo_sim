"""Snowflake crystals: a silicon slab with a triangular lattice of snowflake-shaped holes.

A snowflake hole is three slots of width w crossed at 60°: six arms, each reaching a distance r from the centre
(to the middle of its flat tip). The arms point at the six nearest holes, so the silicon is a set of triangular
islands joined by bridges ("webs") a - 2r wide between neighbouring arm tips. Masses on thin springs: that is why
the crystal has a wide phononic gap (Safavi-Naeini & Painter, Opt. Express 18, 14926 (2010)).

>>> crystal = snowflake.published("SafaviNaeini2014")      # (a, r, w, t) = (500, 210, 75, 220) nm
>>> crystal = crystal.replace(radius=0.200)                # the r of the paper's Fig. 1 bands
>>> cell = snowflake.unit_cell(crystal)                    # a Structure, periodic along a1 and a2
>>> bands = bloch.solve(cell.mesh("medium"), k=bloch.path("Γ", "M", "K", "Γ"), physics="mechanics")

Lattice vectors a1 = a (1, 0, 0) and a2 = a (1/2, √3/2, 0); one arm points along x.

The cell is the rhombus spanned by a1 and a2, centred on a hole, not the hexagonal Wigner-Seitz cell: NGSolve gets
the Bloch phases wrong on a hexagon's three pairs of periodic faces, and bloch.solve refuses such a cell
(VALIDATION.md, "The snowflake cell"). The rhombus's sides pass close to an arm-tip corner, so the mesher puts
small elements there; the silicon is not thin there, it continues across the periodic face.

Only z > 0 is modelled (the mirror plane sym_z through the middle of the slab), up to a metal lid ("outer") in
the air above. The in-plane mirrors of the crystal are not used: they hold only on parts of the Γ-M-K path.

Corners may be rounded: tip_fillet at the arm tips (the hole's 90° corners) and notch_fillet in the notches
between arms (the silicon's 120° corners). Chen et al. 2026 use 40 and 25 nm; Safavi-Naeini & Painter 2010 have
sharp corners.

C-hole cavities (Ren 2020, Kersul 2023, Chen 2026): a line of C-shaped hole pairs along x, between the rows of
snowflakes on either side, tapered from a defect C-hole at the centre to a mirror C-hole (CHoleCavity, CHole):

>>> design = snowflake.published("Chen2026")
>>> cell = snowflake.unit_cell(design, "mirror")           # one period of the C-hole line, for bands
>>> cavity = snowflake.cavity(design)                      # the cavity, one octant, in air with a PML

The geometry follows the group's own earlier models, so that the two can be compared mesh for mesh: the limits on
the corner radii, the stretched half of the nearest snowflakes, the free ends of the line, and the mesh growing
coarser away from the line, with its smallest element sizes there (``CAVITY_CURVATURE_FLOOR``). Their parameter
names are given in brackets where they differ.

The designs (the numbers: SnowflakeCrystal, CHoleCavity, the published ones, the outlines of the holes)
are in geom.snowflake_designs, and every name there is here too (snowflake.published, snowflake.CHole, ...). This
file draws them: the holes as faces, the unit cells, the cavity, and the mode selectors. The features that the mesh
must resolve are in geom.snowflake_features.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from ..materials import Silicon, Vacuum
from ..mesh import Coarsening
from ..model import PMLSpec, Structure
from ..model import features as ft
from . import primitives as P
from . import registry
from .snowflake_designs import (
    CENTRES,
    PUBLISHED,
    TAPERS,
    CHole,
    CHoleCavity,
    SnowflakeCrystal,
    chole_corners,
    chole_outline,
    corners,
    published,
    snowflake_outline,
    snowflake_points,
    taper_factor,
)
from .snowflake_features import _cavity_features, _cell_features, _line_cell_features
from .surroundings import in_a_box

if TYPE_CHECKING:
    from collections.abc import Callable, Iterable, Mapping, Sequence

    from netgen.occ import Face
    from numpy.typing import ArrayLike, NDArray

    from ..materials import Material
    from ..model import Model
    from ..results import Mode
    from ..typehints import Measure

# Nominal frequencies scale as 1 / size. Reference: the Safavi-Naeini crystal (a = 500 nm): its photonic pseudo-gap
# is centred near 210 THz and its phononic gap near 8 GHz.
_REFERENCE = dict(lattice=0.5, optics=205e12, mechanics=8e9)


# ------------------------------------------------------------------------------------------------- unit cell


def _nominal(lattice: float) -> dict[str, float]:
    scale = _REFERENCE["lattice"] / lattice
    return {"optics": _REFERENCE["optics"] * scale, "mechanics": _REFERENCE["mechanics"] * scale}


def rhombus(crystal: SnowflakeCrystal) -> list[NDArray[np.floating]]:
    """The four corners of the rhombic cell spanned by a1 and a2, centred on the origin.

    Parameters
    ----------
    crystal : SnowflakeCrystal
        The crystal, for its lattice vectors.

    Returns
    -------
    list of ndarray of float, shape (2,)
        The corners (x, y), in µm.
    """
    a1, a2 = (np.array(v[:2]) for v in crystal.lattice_vectors())
    return [-(a1 + a2) / 2, (a1 - a2) / 2, (a1 + a2) / 2, (a2 - a1) / 2]


@registry.builder("snowflake.unit_cell")
def unit_cell(
    design: SnowflakeCrystal | CHoleCavity | str,
    which: str | int | None = None,
    air: float = 1.0,
    material: Material | None = None,
    nominal: Mapping[str, float] | None = None,
    side: str = "pml",
    trench: float | None = None,
    pml: float = 0.5,
) -> Structure:
    """One cell of a crystal, or one period of a C-hole line: a Structure for Bloch bands.

    A crystal's snowflake sits in the middle of the rhombic cell (module docstring); z > 0 only, with the mirror
    plane sym_z: each band calculation chooses its class (optics ``"pmc"`` for the even, TE-like slab modes). For
    a C-hole line see `waveguide_cell`.

    Parameters
    ----------
    design : SnowflakeCrystal, CHoleCavity or str
        A SnowflakeCrystal, a CHoleCavity, or the name of a published one.
    which : str or int, optional
        For a CHoleCavity, the C-hole of the cell: ``"mirror"`` (the default), ``"defect"``, or the number n of a
        C-hole counted from the centre (1, 2, ...); not used for a crystal.
    air : float, default 1.0
        The air above the slab, up to a metal lid ("outer"), in µm.
    material : Material, optional
        The slab's Material. Default: ``Silicon()``.
    nominal : dict of str to float, optional
        ``{"optics": Hz, "mechanics": Hz}`` for the mesh sizes. Default: scaled from the Safavi-Naeini crystal
        (from the C-hole cavities of Ren 2020 and Chen 2026 for a C-hole line).
    side : {"pml", "free", "clamped"}, default "pml"
        For a C-hole line, how the slab ends beyond the rows (`waveguide_cell`).
    trench : float, optional
        For a C-hole line, the air beyond a free side, in µm (`waveguide_cell`).
    pml : float, default 0.5
        For a C-hole line, the thickness of the side PML, in µm (`waveguide_cell`).

    Returns
    -------
    Structure
        The cell: periodic along a1 and a2 for a crystal, along x for a C-hole line.

    Raises
    ------
    ValueError
        If `which` is given for a crystal; or if the crystal cannot be built (``SnowflakeCrystal.check``).
    """
    from netgen.occ import Glue, WorkPlane

    design = published(design) if isinstance(design, str) else design
    if isinstance(design, CHoleCavity):
        return waveguide_cell(design, "mirror" if which is None else which, air, material, nominal, side, trench, pml)
    if which is not None:
        raise ValueError(f"which is for a C-hole line; a crystal ({design.name}) has one kind of cell.")
    crystal = design
    crystal.check()
    t, material = crystal.thickness, material or Silicon()
    outline = rhombus(crystal)
    plane = WorkPlane().MoveTo(*outline[0])
    for corner in outline[1:]:
        plane.LineTo(*corner)
    cell = plane.Close().Face()
    lid = t / 2 + air
    slab = P.extrude(cell, 0.0, t / 2) - P.extrude(snowflake_face(crystal), -t / 2, t)
    silicon = slab.mat("si")
    air_box = (P.extrude(cell, 0.0, lid) - silicon).mat("air")
    shape = Glue([silicon, air_box])
    a1, a2 = crystal.lattice_vectors()
    periodic = {"a1": a1, "a2": a2}
    P.name_outside_faces(shape, mirrors=("z",), periodic=periodic, outer={"z": lid})

    return Structure(
        geometry=shape,
        materials={"si": material, "air": Vacuum()},
        mirrors=("z",),
        periodic=periodic,
        features=_cell_features(crystal, z_probe=t / 4),
        nominal=nominal or _nominal(crystal.lattice),
        views=[("z", 0.0)],
        recipe={"builder": "snowflake.unit_cell", "design": P.recipe_of(crystal), "air": air},
        name=f"snowflake.unit_cell({crystal.name})",
    )


# ------------------------------------------------------------------------------------------------ holes as faces

STRETCH_SAMPLES = 17  # points through which a stretched arc (an elliptical arc) is interpolated


def snowflake_face(
    crystal: SnowflakeCrystal, centre: Sequence[float] = (0.0, 0.0), stretch: float = 1.0, below: bool = False
) -> Face:
    """A snowflake hole as an OCC face in the plane z = 0, one half of it stretched if asked.

    Lines stay lines; arcs that reach into the stretched half become elliptical, and go in as splines through
    ``STRETCH_SAMPLES`` mapped points (well under 0.1 nm from the ellipse), as in omc_ngs.

    Parameters
    ----------
    crystal : SnowflakeCrystal
        The crystal, for the arm length and width and the corner radii.
    centre : sequence of float, default (0.0, 0.0)
        The (x, y) of the centre of the hole, in µm.
    stretch : float, default 1.0
        With a value other than 1, the part below the centre is stretched by that factor along y about the centre.
    below : bool, default False
        The part above the centre is the stretched one, for a snowflake on the -y side of the line, whose C-hole
        side faces +y.

    Returns
    -------
    netgen.occ.Face
        The hole.
    """
    outline = snowflake_outline(crystal, centre)
    if stretch == 1:
        return outline.face()
    from netgen.occ import ArcOfCircle, Face, Pnt, Segment, SplineInterpolation, Wire

    yc = centre[1]

    def stretched(y):  # in the half that is stretched
        return y > yc if below else y < yc

    def mapped(point):
        x, y = float(point[0]), float(point[1])
        return Pnt(x, yc + stretch * (y - yc) if stretched(y) else y, 0.0)

    edges = []
    for segment in outline.segments():
        if segment[0] == "line":
            edges.append(Segment(mapped(segment[1]), mapped(segment[2])))
        elif (
            (max(p[1] for p in segment[1:]) <= yc + 1e-12) if below else (min(p[1] for p in segment[1:]) >= yc - 1e-12)
        ):
            edges.append(ArcOfCircle(*(mapped(p) for p in segment[1:])))
        else:
            spacing = 1e-9 + _arc_length(*segment[1:]) / (STRETCH_SAMPLES - 1)
            points = np.vstack([P.arc_points(*segment[1:], spacing), np.asarray(segment[3], float)])
            edges.append(SplineInterpolation([mapped(q) for q in points]))
    return Face(Wire(edges))


def _arc_length(start: ArrayLike, middle: ArrayLike, end: ArrayLike) -> float:
    """Length of the circular arc through start, middle and end."""
    points = P.arc_points(start, middle, end, 1e-4)
    points = np.vstack([points, np.asarray(end, float)])
    return float(np.sum(np.linalg.norm(np.diff(points, axis=0), axis=1)))


def _hole_faces(
    design: CHoleCavity,
    x_low: float,
    x_high: float,
    choles: Iterable[tuple[float, CHole]],
    shift: float | None = None,
    below: Iterable[tuple[float, CHole]] | None = None,
) -> list[Face]:
    """The faces of the C-holes given as [(x, CHole)] and of every snowflake that reaches into
    x_low < x < x_high, the nearest row stretched. below: the C-holes on the -y side as [(x, CHole)], for a
    model of both sides of the line: then also the snowflakes there."""
    faces = [chole_outline(design, c, x).face() for x, c in choles]
    snowflakes = design.snowflakes(x_low, x_high, shift)
    for x, y, row in snowflakes:
        faces.append(snowflake_face(design.crystal, (x, y), design.stretch if row == 0 else 1.0))
    if below is not None:
        faces += [chole_outline(design, c, x, below=True).face() for x, c in below]
        for x, y, row in snowflakes:  # the rows below are the mirror images of those above
            faces.append(snowflake_face(design.crystal, (x, -y), design.stretch if row == 0 else 1.0, below=True))
    return faces


def _nominal_line(period: float) -> dict[str, float]:
    """Nominal frequencies of a C-hole line: the cavities of Ren 2020 and Chen 2026 (wCell 500 and 502 nm) near
    194-195 THz and 10.2 GHz, scaled by 1 / period."""
    scale = 0.5 / period
    return {"optics": 195e12 * scale, "mechanics": 10.2e9 * scale}


# --------------------------------------------------------------------------------------- C-hole line, cavity


def waveguide_cell(
    design: CHoleCavity | str,
    which: str | int = "mirror",
    air: float = 1.0,
    material: Material | None = None,
    nominal: Mapping[str, float] | None = None,
    side: str = "pml",
    trench: float | None = None,
    pml: float = 0.5,
) -> Structure:
    """One period of the C-hole line, repeated along x: a Structure for Bloch bands.

    Also ``unit_cell(design, which)``. The cell spans -period/2 < x < period/2 with the C-hole at x = 0, the
    snowflakes of the nearest row on the periodic faces, and the design's ``rows`` rows above it, y > 0 and z > 0
    with the mirror planes sym_y and sym_z. The light stops at a metal wall at the cell's side and at the lid. The
    snowflake lattice must have the C-hole period: Kersul 2023's does not (their 512.5 against 500 nm), and such a
    line has no unit cell; ``design.replace(period=design.crystal.lattice)`` gives the matched one.

    Parameters
    ----------
    design : CHoleCavity or str
        The design whose line it is, or the name of a published one.
    which : str or int, default "mirror"
        The C-hole of the cell: ``"mirror"`` (the taper's end, the same on both sides), ``"right"`` or ``"left"``
        (its end on that side), ``"defect"`` (the taper's parameters), or a C-hole number.
    air : float, default 1.0
        The air above the slab, up to a metal lid ("outer"), in µm.
    material : Material, optional
        The slab's Material. Default: ``Silicon()``.
    nominal : dict of str to float, optional
        ``{"optics": Hz, "mechanics": Hz}`` for the mesh sizes. Default: from the cavities of Ren 2020 and Chen
        2026, scaled by 1 / period.
    side : {"pml", "free", "clamped"}, default "pml"
        How the slab ends where the rows end (y = design.side):

        - ``"pml"``: it runs on into silicon in a PML (region si_pml, with an air PML above it), as a device's
          snowflake region joins the rest of the device layer, and as the cavity builder does. Modes that reach
          the side leak into it and get a low Q: solve with ``bloch.solve(q_min=...)``.
        - ``"free"``: it ends free, followed by an air trench.
        - ``"clamped"``: it is clamped there.

        A free or clamped side holds edge modes of its own in the outermost row, which are artefacts of the cell's
        width, not modes of the line (VALIDATION.md, "C-hole line cells: mechanical bands").
    trench : float, optional
        The air beyond a free side, up to the cell's wall ("outer"), in µm. Default: one period.
    pml : float, default 0.5
        Thickness of the side PML (µm).

    Returns
    -------
    Structure
        The cell, periodic along x.

    Raises
    ------
    ValueError
        If the design cannot be built (``CHoleCavity.check``); if the C-hole period and the snowflake lattice
        differ; or if `side` is not ``"pml"``, ``"free"`` or ``"clamped"``.
    """
    from netgen.occ import Compound, Glue, WorkPlane

    design = published(design) if isinstance(design, str) else design
    design.check()
    period, a = design.period, design.crystal.lattice
    if abs(period - a) > 1e-9:
        raise ValueError(
            f"{design.name}: the C-hole period ({period} µm) and the snowflake lattice ({a} µm) differ, so the "
            f"line has no unit cell. Use design.replace(period={a}) (or a crystal with lattice {period})."
        )
    if side not in ("pml", "free", "clamped"):
        raise ValueError(f'side must be "pml", "free" or "clamped", not {side!r}.')
    chole = design.cell_chole(which)
    t, edge, material = design.thickness, design.side, material or Silicon()
    trench = period if trench is None else trench
    wall = {"free": edge + trench, "clamped": edge, "pml": edge + pml}[side]
    holes = _hole_faces(design, -period / 2, period / 2, [(0.0, chole)], shift=period / 2)
    plate = WorkPlane().MoveTo(-period / 2, 0).Rectangle(period, edge).Face()
    silicon = P.extrude(plate - Compound(holes), 0.0, t / 2).mat("si")
    lid = t / 2 + air
    materials, features, spec = {"si": material, "air": Vacuum()}, _line_cell_features(design, chole), None
    if side == "pml":
        silicon_pml = P.box((-period / 2, edge, 0), (period / 2, wall, t / 2)).mat("si_pml")
        air_box = (P.box((-period / 2, 0, 0), (period / 2, edge, lid)) - silicon).mat("air")
        pml_box = (P.box((-period / 2, edge, 0), (period / 2, wall, lid)) - silicon_pml).mat("pml")
        shape = Glue([silicon, silicon_pml, air_box, pml_box])
        materials.update(si_pml=material, pml=Vacuum())
        spec = PMLSpec(regions=("pml", "si_pml"), thickness=pml, start=(None, edge, None))
        features += [
            ft.across("PML in the slab", [((0.0, edge, t / 4), (0.0, wall, t / 4))], group="pml", region="si_pml"),
            ft.across(
                "PML in the air",
                [((0.0, edge, (t / 2 + lid) / 2), (0.0, wall, (t / 2 + lid) / 2))],
                group="pml",
                region="pml",
            ),  # fmt: skip
        ]
    else:
        air_box = (P.box((-period / 2, 0, 0), (period / 2, wall, lid)) - silicon).mat("air")
        shape = Glue([silicon, air_box])
    P.name_outside_faces(shape, mirrors=("y", "z"), periodic={"x": period}, outer={"y": wall, "z": lid})
    label = which if isinstance(which, str) else f"C-hole {which}"
    return Structure(
        geometry=shape,
        materials=materials,
        mirrors=("y", "z"),
        periodic={"x": period},
        pml=spec,
        features=features,
        nominal=nominal or _nominal_line(period),
        views=[("z", 0.0), ("y", 0.0)],
        recipe={
            "builder": "snowflake.unit_cell",
            "design": P.recipe_of(design),
            "which": which,
            "air": air,
            "side": side,
            "trench": trench,
            "pml": pml,
        },
        name=f"snowflake.unit_cell({design.name}, {label}{'' if side == 'pml' else ', ' + side + ' side'})",
    )


# The mesh of a C-hole cavity (VALIDATION.md, "Where the Chen 2026 cavity needs its fine fillets"):
# netgen's grading, and elements of radius / CAVITY_MESH["curvature_safety"] along the rounded corners in the core
CAVITY_MESH = {"grading": 0.6, "curvature_safety": 3.0}
# Beyond the core, a floor on those (µm), the smallest element sizes of the group's earlier snowflake bands: to
# the middle of row 2 (row 0 the nearest), to the middle of row 4, and beyond
CAVITY_CURVATURE_FLOOR = ((2, 0.040), (4, 0.050), (None, 0.100))


def cavity_coarsening(design: CHoleCavity) -> Coarsening:
    """The Coarsening of snowflake.cavity's meshes.

    The default growth from the core (the C-hole strip and the nearest row), with ``CAVITY_CURVATURE_FLOOR`` in
    distances from the core's edge.

    Parameters
    ----------
    design : CHoleCavity
        The design of the cavity, for its row pitch.

    Returns
    -------
    Coarsening
        The coarsening.
    """
    pitch = design.row_pitch  # row k's middle is (k - 1/2) row pitches beyond the core's edge
    bands = tuple((None if row is None else (row - 0.5) * pitch, size) for row, size in CAVITY_CURVATURE_FLOOR)
    return Coarsening(curvature_floor=bands)


@registry.builder("snowflake.cavity")
def cavity(
    design: CHoleCavity | str,
    air: float = 1.0,
    pml: float = 0.5,
    end_gap: float | None = None,
    mirror_x: bool | None = None,
    material: Material | None = None,
    nominal: Mapping[str, float] | None = None,
    pml_strength: complex = 2j,
    mirror_y: bool | None = None,
) -> Structure:
    """The C-hole cavity in air with a PML, as a Structure.

    One octant (x, y, z > 0), one quarter (y, z > 0) when the two sides of the defect differ, and half (z > 0)
    when the two sides of the line differ too.

    The line ends free, `end_gap` short of the PML, and the slab runs on at its side (y > side) into the PML
    (region si_pml), as the unreleased silicon around a real device. The PML is a box: beyond the ends of the
    air, y = side and z = t/2 + air.

    Its meshes are graded (`cavity_coarsening`, ``CAVITY_MESH``): they keep the preset's resolution in the core,
    the C-hole strip with the nearest snowflake row along the whole line, and grow coarser in the rows beyond
    (VALIDATION.md, "Where the Chen 2026 cavity needs its fine fillets").
    ``structure.mesh(preset, coarsening=False)`` is uniform; ``coarsening={...}`` changes the grading
    (``ps.Coarsening``), and ``grading=...``, ``curvature_safety=...`` the rest.

    Parameters
    ----------
    design : CHoleCavity or str
        A CHoleCavity, or the name of a published one (``"Ren2020"``, ``"Kersul2023"``, ``"Chen2026"``).
    air : float, default 1.0
        The air above the slab, below the PML, in µm.
    pml : float, default 0.5
        PML thickness (µm).
    end_gap : float, optional
        The air between each end of the slab and the PML [wGapEnd], in µm. Default: one period.
    mirror_x : bool, optional
        Cut the model at x = 0 (sym_x). Default: when the line is symmetric (``design.is_symmetric()``), and
        refused when it is not. False models both halves, with a PML at each end.
    material : Material, optional
        The slab's Material. Default: ``Silicon()``.
    nominal : dict of str to float, optional
        ``{"optics": Hz, "mechanics": Hz}`` for the mesh sizes. Default: near 195 THz and 10.2 GHz, scaled by the
        period.
    pml_strength : complex, default 2j
        The optical PML's stretching α (the mechanical one stays PMLSpec's default: active).
    mirror_y : bool, optional
        Cut the model at y = 0 (sym_y). Default: when the C-holes below the line are the mirror images of those
        above (``design.is_symmetric_y()``), and refused when they are not. False models both sides of the line,
        with a PML and silicon PML at each side.

    Returns
    -------
    Structure
        The cavity: the slab (regions si and si_pml), the air and the PML, with its mirror planes, features, core,
        coarsening and mode selectors (defect_fraction, envelope_order).

    Raises
    ------
    ValueError
        If `design` is not a CHoleCavity; if it cannot be built (``CHoleCavity.check``); if `mirror_x` is True and
        the C-holes at -x and +x differ; or if `mirror_y` is True and the C-holes below and above the line differ.
    """
    from netgen.occ import Compound, WorkPlane

    design = published(design) if isinstance(design, str) else design
    if not isinstance(design, CHoleCavity):
        raise ValueError(f"cavity needs a CHoleCavity, not a {type(design).__name__}.")
    design.check()
    symmetric, symmetric_y = design.is_symmetric(), design.is_symmetric_y()
    mirror_x = symmetric if mirror_x is None else mirror_x
    mirror_y = symmetric_y if mirror_y is None else mirror_y
    if mirror_x and not symmetric:
        raise ValueError(
            f"{design.name} has different C-holes at -x and +x, so the model cannot be cut at x = 0 (mirror_x=True)."
        )
    if mirror_y and not symmetric_y:
        raise ValueError(
            f"{design.name} has different C-holes below and above the line, so the model cannot be cut at y = 0 "
            f"(mirror_y=True)."
        )
    t, side = design.thickness, design.side
    x_low, x_high = design.extent()
    x_low = 0.0 if mirror_x else x_low
    y_low = 0.0 if mirror_y else -side
    end_gap = design.period if end_gap is None else end_gap
    air_x = (0.0 if mirror_x else x_low - end_gap, x_high + end_gap)
    z_air = t / 2 + air
    low = (0.0 if mirror_x else air_x[0] - pml, 0.0 if mirror_y else -side - pml, 0.0)
    outer = (air_x[1] + pml, side + pml, z_air + pml)
    material = material or Silicon()
    core_y = float(design.strip / 2 + design.row_pitch)  # the C-hole strip and the nearest snowflake row

    def modelled(line):
        return [(x, c) for _, x, c in line if x + c.reach[1] > x_low]

    below = None if mirror_y else modelled(design.line(below=True))
    faces = _hole_faces(design, x_low, x_high, modelled(design.line()), below=below)
    plate = WorkPlane().MoveTo(x_low, y_low).Rectangle(x_high - x_low, side - y_low).Face() - Compound(faces)
    silicon = P.extrude(plate, 0.0, t / 2).mat("si")
    silicon_pml = [P.box((x_low, side, 0), (x_high, outer[1], t / 2)).mat("si_pml")]
    if not mirror_y:
        silicon_pml.append(P.box((x_low, low[1], 0), (x_high, -side, t / 2)).mat("si_pml"))
    shape = in_a_box(silicon, silicon_pml, ((air_x[0], y_low, 0), (air_x[1], side, z_air)), (low, outer))
    mirrors = tuple(axis for axis, cut in (("x", mirror_x), ("y", mirror_y), ("z", True)) if cut)
    # The walls on the low and the high side of each axis; a low side that is a mirror plane stays sym_.
    P.name_outside_faces(shape, mirrors=mirrors, outer=dict(zip("xyz", zip(low, outer))))

    return Structure(
        geometry=shape,
        materials={"si": material, "si_pml": material, "air": Vacuum(), "pml": Vacuum()},
        mirrors=mirrors,
        pml=PMLSpec(
            regions=("pml", "si_pml"),
            thickness=pml,
            start=(air_x[1], side, z_air),
            start_low=(None if mirror_x else air_x[0], None if mirror_y else -side, None),
            optical_strength=pml_strength,
        ),
        features=_cavity_features(design, x_low, air_x, z_air, outer, low, mirror_y),
        nominal=nominal or _nominal_line(design.period),
        core=[((None, -core_y, None), (None, core_y, None))],
        coarsening=cavity_coarsening(design),
        mesh_defaults=dict(CAVITY_MESH),
        selectors=_cavity_selectors(design),
        views=[("z", 0.0), ("y", 0.0)],
        recipe={
            "builder": "snowflake.cavity",
            "design": P.recipe_of(design),
            "air": air,
            "pml": pml,
            "end_gap": end_gap,
            "mirror_x": mirror_x,
            "mirror_y": mirror_y,
            "pml_strength": pml_strength,
        },
        name=f"snowflake.cavity({design.name})",
    )


# ------------------------------------------------------------------------------------------------- selectors


def strip_share(design: CHoleCavity) -> Measure:
    """A per-mode measure for the bands of a C-hole line cell: the share of the mode's energy in the C-hole strip.

    For ``bloch.solve(measures=...)``. The strip is the one that holds the C-holes (``|y| < strip/2``). Near 1 for
    the guided bands of the line, small for the bands of the snowflake rows, so it tells the guided band apart in
    a band diagram or a sweep.

    Parameters
    ----------
    design : CHoleCavity
        The design of the line, for the height of its strip.

    Returns
    -------
    callable
        The measure, ``function(model, field, physics) -> float``.
    """
    from ..solve.eigen.modes import share_in

    return share_in(high=(None, design.strip / 2, None))


def edge_share(design: CHoleCavity) -> Measure:
    """A per-mode measure for the bands of a C-hole line cell: the share of the energy in the outermost row.

    The outermost snowflake row is where the cell is cut off. A finite cell holds edge modes there, whether its
    side is free or clamped; they are no modes of the line, and ``Bands.free_interval(..., ignore=("edge", 0.5))``
    and ``crossings(..., ignore=...)`` leave them out.

    Parameters
    ----------
    design : CHoleCavity
        The design of the line, for where its rows end and their pitch.

    Returns
    -------
    callable
        The measure, ``function(model, field, physics) -> float``.
    """
    from ..solve.eigen.modes import share_in

    return share_in(low=(None, design.side - design.row_pitch, None), high=(None, design.side, None))


def _cavity_selectors(design: CHoleCavity) -> dict[str, Callable[[Model, Mode], float | None]]:
    """The mode selectors of a C-hole cavity (ModeSet.select): defect_fraction, envelope_order. They work on the
    octant and on the quarter that models both halves."""
    period, t, strip = design.period, design.thickness, design.strip / 2
    region = design.defect_region()
    line_x = np.array([x for _, x, _ in design.line()])

    def defect_fraction(model, mode):
        """Share of the mode's energy (ε|E|² or ρ|u|², outside the PML) in the defect region (the cells of the
        C-holes ±defect_cells and those between): near 1 for a mode confined in the defect, small for a mirror,
        waveguide, crystal or air mode."""
        from ..solve.eigen import modes

        return modes.box_share(model, mode, low=(region[0], None, None), high=(region[1], None, None))

    def envelope_order(model, mode):
        """Sign changes of the envelope of E_y along the line of C-holes (optics only): 0 for the fundamental.

        E_y is integrated over the air inside each C-hole (the air in the strip |y| < strip/2, within the slab, in
        each C-hole's cell; in a model of both sides of the line, over both C-holes of the pair). The cavity mode
        comes from the X band edge, so these alternate in sign from C-hole to C-hole under the envelope, and (-1)^i
        times the integral of the i-th C-hole along the line is the envelope. In an octant the C-holes at x < 0 are
        the mirror images: E_y odd about x = 0 with PEC there, even with PMC. C-holes with less than 15% of the
        largest envelope value are left out."""
        from ..solve.eigen import modes

        modelled = line_x[line_x > -1e-12] if "x" in model.structure.mirrors else line_x
        cells = [(x - period / 2, x + period / 2) for x in modelled]
        return modes.envelope_order(model, mode, cells, (-strip, strip), t / 2, ("air",))

    return {"defect_fraction": defect_fraction, "envelope_order": envelope_order}


__all__ = [
    "CAVITY_CURVATURE_FLOOR",
    "CAVITY_MESH",
    "CENTRES",
    "CHole",
    "CHoleCavity",
    "PUBLISHED",
    "SnowflakeCrystal",
    "TAPERS",
    "cavity",
    "cavity_coarsening",
    "chole_corners",
    "chole_outline",
    "corners",
    "published",
    "rhombus",
    "snowflake_face",
    "snowflake_outline",
    "snowflake_points",
    "edge_share",
    "strip_share",
    "taper_factor",
    "unit_cell",
    "waveguide_cell",
]
