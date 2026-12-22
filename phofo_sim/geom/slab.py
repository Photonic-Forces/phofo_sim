"""Your own planar slab: an outline and holes drawn in 2D, made into a model with its air, PML and mirror planes.

Most of the group's devices are a slab of one thickness with holes through it. Draw the whole device in the plane
(not the part that is modelled), centred on the origin, from the shapes of geom.primitives:

>>> from phofo_sim.geom import slab, primitives as P
>>> holes = [P.ellipse(x, 0, 0.12, 0.08) for x in (-1.2, -0.8, -0.4, 0.0, 0.4, 0.8, 1.2)]
>>> design = slab.SlabDesign(outline=P.rectangle(4.0, 0.5), holes=holes, thickness=0.220)
>>> design.plot()                                         # the drawing, the holes numbered
>>> beam = slab.planar(design, nominal={"optics": 194e12, "mechanics": 5e9}, continues=("x",))
>>> model = beam.mesh("smoke")

`planar` does the rest:

* **Mirror planes.** The slab is cut at z = 0 (sym_z), and at x = 0 and y = 0 where the drawing is its own mirror
  image (``design.is_symmetric``), so a symmetric design is modelled as one octant. ``mirrors=("y",)`` cuts only
  there; a plane the drawing does not have is refused.
* **Vacuum and PML.** The vacuum (region ``air``) reaches beyond the outline on each side and above the slab; a
  box PML `pml` thick follows, and a metal wall ("outer").
* **How the slab ends.** It ends free where the outline ends. On a side named in `continues` there is no air
  beyond the outline: the slab runs straight on through the PML (region si_pml), as a beam that is clamped far away
  or a patterned region that joins the rest of the device layer. The outline must end on a straight edge there.
* **Several pieces.** `outline` may be a list of shapes: the slab is all of them together. Pieces that overlap
  or share a side are joined; pieces apart are separate, as the two beams of a zipper:

  >>> beams = [P.rectangle(10, 0.5, centre=(0, y)) for y in (-0.3, 0.3)]      # 100 nm apart
  >>> design = slab.SlabDesign(outline=beams, holes=holes)

  With the gap on a mirror plane, the symmetry class of that plane picks the supermode of the pair, as for
  nanobeam.zipper.
* **Features**, from the drawing (geom.slab_features): the slab thickness, each hole's outline, the PML, and
  what is narrower than twice the slab thickness (`web_limit`): the webs between holes, the silicon between a hole
  and the edge, the air gap between two pieces, a slot inside one piece. With `core` given (where the modes live),
  only the holes that reach into it get features, and ``structure.mesh(preset, coarsening=True)`` coarsens away
  from it.
* **From a layout.** ``slab.from_gds("device.gds", window=...)`` reads the design from the GDS file that goes to
  the e-beam, so that the simulated device is the one that is written (needs gdstk).

Regions: si (the slab), si_pml (where it continues), air, pml; `region` renames the slab's. Run folders rebuild it.

This file holds the design (SlabDesign, from_gds) and the builder (planar).
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np
import shapely
from shapely import STRtree, box

from ..materials import Silicon, Vacuum
from ..model import PMLSpec, Structure
from ..units import AXES
from . import primitives as P
from . import registry
from .slab_features import _features, _reaches
from .surroundings import in_a_box

if TYPE_CHECKING:
    from collections.abc import Callable, Iterable, Mapping, Sequence
    from typing import Any

    from matplotlib.axes import Axes

    from ..materials import Material
    from ..mesh import Coarsening
    from ..model import Model
    from ..results import Mode

MIN_WEB = 0.001  # µm: holes nearer than this to each other or to the edge are refused (a sliver of silicon),
# and so are pieces of the outline this near each other without overlapping (a sliver of air)
SIDES = ("x", "y", "+x", "-x", "+y", "-y")


# --------------------------------------------------------------------------------------------------- design


@registry.design()
@dataclass(frozen=True)
class SlabDesign:
    """A slab with holes, drawn in the plane: the whole device, centred on the origin. Lengths in µm.

    Parameters
    ----------
    outline : Ellipse, Polygon, or sequence of them
        The slab's edge: a shape of geom.primitives (``P.rectangle``, ``P.polygon``, ``P.ellipse``, ``P.circle``),
        or a list of them: the slab is all of them together. Pieces that overlap or share a side are one piece of
        silicon (a beam, the block it ends on and a tether, as three rectangles); pieces apart are separate (the
        two beams of a zipper), with air between them. Kept as the shape itself for one piece, as a tuple for
        several.
    holes : sequence of Ellipse or Polygon, default ()
        The holes through it: shapes, each inside the slab, none touching another. Kept as a tuple.
    thickness : float, default 0.220
        The thickness of the slab, in µm.
    name : str, default "slab"
        The name of the design, for the plot's title, the Structure's name and error messages.
    source : str, default ""
        Where the design comes from; `from_gds` writes the file, cell, layer and window here.
    tolerance : float, default 0.0
        How closely a shape and its mirror image must agree for a mirror plane (`is_symmetric`), in µm. 0: to
        1e-9 µm, for a drawing made of exact numbers. A layout is rounded to its grid, each hole on its own:
        `from_gds` sets 1 nm.

    Raises
    ------
    ValueError
        If `outline` is an empty list.
    """

    outline: P.Ellipse | P.Polygon | Sequence[P.Ellipse | P.Polygon]
    holes: Sequence[P.Ellipse | P.Polygon] = ()
    thickness: float = 0.220
    name: str = "slab"
    source: str = ""
    tolerance: float = 0.0

    def __post_init__(self) -> None:
        object.__setattr__(self, "holes", tuple(self.holes))
        if not hasattr(self.outline, "kind"):  # several pieces; one piece is kept as the shape itself
            pieces = tuple(self.outline)
            if not pieces:
                raise ValueError("A slab needs an outline.")
            object.__setattr__(self, "outline", pieces[0] if len(pieces) == 1 else pieces)

    @property
    def pieces(self) -> tuple[P.Ellipse | P.Polygon, ...]:
        """The shapes the outline is drawn from, as a tuple: one, or several."""
        return (self.outline,) if hasattr(self.outline, "kind") else self.outline

    def region(self) -> shapely.Geometry:
        """The slab without its holes as a Shapely geometry: the pieces together.

        Returns
        -------
        shapely.Geometry
            One polygon for each part that hangs together (``shapely.get_parts``).
        """
        return shapely.union_all([piece.region() for piece in self.pieces])

    def replace(self, **changes: Any) -> SlabDesign:
        """A copy with some parameters changed, e.g. ``design.replace(thickness=0.250)``.

        Parameters
        ----------
        **changes
            The parameters to change, by name, with their new values.

        Returns
        -------
        SlabDesign
            The changed copy.
        """
        return replace(self, **changes)

    @classmethod
    def from_dict(cls, values: Mapping[str, Any]) -> SlabDesign:
        """The design from its ``asdict()`` form (a run recipe).

        Parameters
        ----------
        values : dict
            The design's fields, the shapes as dictionaries. A ``"type"`` entry is left out.

        Returns
        -------
        SlabDesign
            The design.
        """
        values = {k: v for k, v in values.items() if k != "type"}
        outline = values.pop("outline")
        outline = P.shape_from_dict(outline) if "kind" in outline else [P.shape_from_dict(o) for o in outline]
        holes = tuple(P.shape_from_dict(hole) for hole in values.pop("holes", ()))
        return cls(outline=outline, holes=holes, **values)

    def bounds(self) -> tuple[float, float, float, float]:
        """The box around the outline.

        Returns
        -------
        tuple of float
            (x_low, y_low, x_high, y_high), in µm.
        """
        boxes = np.array([piece.bounds() for piece in self.pieces], float)
        return (*boxes[:, :2].min(axis=0).tolist(), *boxes[:, 2:].max(axis=0).tolist())

    def moved(self, dx: float, dy: float) -> SlabDesign:
        """A copy shifted by (dx, dy), e.g. to put a mirror plane of the drawing on the origin.

        Parameters
        ----------
        dx : float
            The shift along x, in µm.
        dy : float
            The shift along y, in µm.

        Returns
        -------
        SlabDesign
            The shifted copy.
        """
        pieces = [piece.moved(dx, dy) for piece in self.pieces]
        return replace(self, outline=pieces, holes=tuple(h.moved(dx, dy) for h in self.holes))

    def plot(self, ax: Axes | None = None, numbers: bool = True) -> Axes:
        """Draw the design: the slab filled, the holes numbered as the features name them.

        Parameters
        ----------
        ax : matplotlib.axes.Axes, optional
            The axes to draw in. Default: a new figure.
        numbers : bool, default True
            False: without the numbers, for a drawing of hundreds of holes.

        Returns
        -------
        matplotlib.axes.Axes
            The axes.
        """
        import matplotlib.pyplot as plt

        if ax is None:
            low_x, low_y, high_x, high_y = self.bounds()
            aspect = (high_y - low_y) / (high_x - low_x)
            _, ax = plt.subplots(figsize=(9, min(9.0, max(1.5, 9 * aspect + 0.8))))
        for part in shapely.get_parts(self.region()):  # pieces that overlap are drawn as the one they make
            ax.fill(*np.array(part.exterior.coords).T, color="0.75", edgecolor="k", linewidth=0.8)
            for ring in part.interiors:  # an opening that the pieces enclose
                ax.fill(*np.array(ring.coords).T, color="w", edgecolor="k", linewidth=0.8)
        for number, hole in enumerate(self.holes):
            ax.fill(*hole.points(spacing=0.01)[:, :2].T, color="w", edgecolor="k", linewidth=0.8)
            low_x, low_y, high_x, high_y = hole.bounds()
            if numbers:
                middle = ((low_x + high_x) / 2, (low_y + high_y) / 2)
                ax.annotate(str(number), middle, ha="center", va="center", size=7)
        ax.axhline(0, color="0.5", linewidth=0.5, linestyle=":")
        ax.axvline(0, color="0.5", linewidth=0.5, linestyle=":")
        ax.set_aspect("equal")
        ax.set_xlabel("x (µm)")
        ax.set_ylabel("y (µm)")
        ax.set_title(f"{self.name}, {self.thickness * 1e3:g} nm thick")
        return ax

    def is_symmetric(self, axis: str) -> bool:
        """Whether the drawing is its own mirror image in the plane x = 0 or y = 0, so that a model may be cut there.

        Parameters
        ----------
        axis : {"x", "y"}
            ``"x"`` for the plane x = 0, ``"y"`` for the plane y = 0.

        Returns
        -------
        bool
            True if every piece and every hole has its mirror image among them, to 1e-9 µm, or to the design's
            ``tolerance`` if it has one (then outlines are compared: no point of one further from the other).
        """
        if not self.tolerance:
            return all(
                sorted(shape.mirrored(axis).key() for shape in shapes) == sorted(shape.key() for shape in shapes)
                for shapes in (self.pieces, self.holes)
            )
        flip = (-1.0, 1.0) if axis == "x" else (1.0, -1.0)
        for shapes in (self.pieces, self.holes):
            rings = [shape.region().exterior for shape in shapes]
            tree = STRtree(rings) if rings else None
            for ring in rings:
                image = shapely.transform(ring, lambda xy: xy * flip)
                near = tree.query(image, predicate="dwithin", distance=self.tolerance)
                if not any(shapely.hausdorff_distance(image, rings[j]) <= self.tolerance for j in near):
                    return False
        return True

    def check(self) -> None:
        """Raise if the slab cannot be built.

        Raises
        ------
        ValueError
            If the thickness is not positive; if a hole reaches the edge; if holes touch; or if pieces touch in a
            point or leave a sliver of air (``MIN_WEB``).
        """
        if self.thickness <= 0:
            raise ValueError(f"{self.name}: the thickness must be positive, not {self.thickness} µm.")
        slab, holes = self.region(), [hole.region() for hole in self.holes]
        parts = list(shapely.get_parts(slab))
        near = STRtree(parts).query(parts, predicate="dwithin", distance=MIN_WEB).T
        for i, j in sorted((int(i), int(j)) for i, j in near if i < j):
            (x, y), _ = shapely.shortest_line(parts[i], parts[j]).coords
            raise ValueError(
                f"{self.name}: two pieces of the outline touch in a point or come within {MIN_WEB * 1e3:g} nm of each "
                f"other, at x = {x:.4g}, y = {y:.4g} µm. Let them overlap to join them, or move them apart."
            )
        shapely.prepare(slab)
        outside, at_edge = ~shapely.contains(slab, holes), shapely.dwithin(slab.boundary, holes, MIN_WEB)
        for i in np.flatnonzero(outside | at_edge):
            problem = (
                "reaches outside the outline" if outside[i] else f"comes within {MIN_WEB * 1e3:g} nm of the slab's edge"
            )
            raise ValueError(f"{self.name}: hole {i} {problem}. {_describe(self.holes[i])}")
        near = STRtree(holes).query(holes, predicate="dwithin", distance=MIN_WEB).T if holes else []
        for i, j in sorted((int(i), int(j)) for i, j in near if i < j):
            raise ValueError(
                f"{self.name}: holes {i} and {j} overlap or come within {MIN_WEB * 1e3:g} nm of each other. "
                f"{_describe(self.holes[i])} {_describe(self.holes[j])}"
            )


def _describe(shape: P.Ellipse | P.Polygon) -> str:
    low_x, low_y, high_x, high_y = shape.bounds()
    article = "An" if shape.kind[0] in "aeiou" else "A"
    return f"({article} {shape.kind} from x = {low_x:.4g} to {high_x:.4g}, y = {low_y:.4g} to {high_y:.4g} µm.)"


# ------------------------------------------------------------------------------------------------ layouts


def from_gds(
    path: str | Path,
    thickness: float = 0.220,
    cell: str | None = None,
    layer: int = 0,
    datatype: int = 0,
    drawn: str = "silicon",
    window: Sequence[float] | None = None,
    centre: bool | Sequence[float] = True,
    tolerance: float = 0.001,
    name: str | None = None,
) -> SlabDesign:
    """The design a layout draws, as a SlabDesign: simulate what is written.

    Needs gdstk (``pip install gdstk``). Silicon that hangs together is one piece, however many polygons draw it;
    holes and pieces are numbered from left to right. The file's unit is read, so lengths come out in µm whatever
    the layout was written in.

    Parameters
    ----------
    path : str or Path
        The .gds file.
    thickness : float, default 0.220
        The thickness of the slab (µm): a layout does not hold it.
    cell : str, optional
        The cell to read, with everything it refers to. Default: the file's only top-level cell.
    layer : int, default 0
        The layer that draws the slab.
    datatype : int, default 0
        The datatype of that layer.
    drawn : {"silicon", "etched"}, default "silicon"
        ``"silicon"``: the polygons are the slab. ``"etched"``: they are what is removed, and the slab is what is
        left of `window`.
    window : (float, float, float, float), optional
        (x_low, y_low, x_high, y_high) in µm, in the layout's coordinates: only this part. Where it cuts through
        silicon the outline gets a straight edge, on which ``slab.planar(continues=...)`` lets the slab run on.
    centre : bool or (float, float), default True
        True: the middle of what was read becomes the origin, where ``slab.planar`` puts its mirror planes;
        (x, y): this point of the layout does; False: the layout's own origin.
    tolerance : float, default 0.001
        In µm. A layout is polygons on a grid. An outline whose corners and sides all lie within this of the
        ellipse through its bounding box becomes that ellipse (``P.ellipse``); any other is a polygon with the
        corners that matter at this accuracy (curves stay polygons, of sides a few nm long). The design keeps it
        as its ``tolerance``, for the mirror planes: each hole is rounded to the grid on its own, so mirror images
        differ by about 0.1 nm.
    name : str, optional
        The name of the design. Default: the file's name without its extension.

    Returns
    -------
    SlabDesign
        The design, with the file, cell, layer and window as its ``source``.

    Raises
    ------
    ImportError
        If gdstk is not installed.
    ValueError
        If the file has several top-level cells and no `cell` is given; if it has no cell of that name; if nothing
        is drawn on the layer; if `drawn` is not ``"silicon"`` or ``"etched"``; if `drawn` is ``"etched"`` and no
        `window` is given; or if there is no silicon on the layer (in the window).

    Examples
    --------
    >>> design = slab.from_gds("device.gds", window=(31.0, 0.6, 49.6, 2.0))     # µm, the layout's coordinates
    >>> design.plot()
    >>> beam = slab.planar(design, nominal={"optics": 194e12, "mechanics": 5e9}, continues="x")
    """
    try:
        import gdstk
    except ImportError as error:
        raise ImportError(
            "slab.from_gds reads layouts with gdstk, which is not installed: pip install gdstk"
        ) from error

    library = gdstk.read_gds(str(path))
    cells = {c.name: c for c in (library.top_level() if cell is None else library.cells)}
    if cell is None and len(cells) != 1:
        raise ValueError(f"{path} has the top-level cells {sorted(cells)}: say which with cell=.")
    if cell is not None and cell not in cells:
        raise ValueError(f"{path} has no cell {cell!r}; its cells are {sorted(cells)}.")
    chosen = cells[cell or next(iter(cells))]
    polygons = chosen.get_polygons(layer=layer, datatype=datatype)  # with the cells it refers to, in place
    if not polygons:
        layers = sorted({(p.layer, p.datatype) for p in chosen.get_polygons()})
        raise ValueError(f"{path}: nothing on layer {layer}/{datatype} of {chosen.name}; it draws on {layers}.")
    if drawn not in ("silicon", "etched"):
        raise ValueError(f'drawn must be "silicon" or "etched", not {drawn!r}.')
    if drawn == "etched" and window is None:
        raise ValueError('drawn="etched" needs a window: the slab is what is left of it.')
    to_um = library.unit / 1e-6
    # A layout has no holes: a holed shape is one polygon with a cut to each hole. make_valid mends those.
    region = shapely.union_all([shapely.make_valid(shapely.Polygon(p.points * to_um)) for p in polygons])
    if window is not None:
        frame = box(*window)
        region = frame.difference(region) if drawn == "etched" else region.intersection(frame)
    parts = [g for g in shapely.get_parts(region) if g.geom_type == "Polygon" and g.area > tolerance**2]
    if not parts:
        raise ValueError(
            f"{path}: no silicon on layer {layer}/{datatype}" + (f" in the window {window}." if window else ".")
        )

    def left_to_right(rings):
        return sorted(rings, key=lambda ring: (round(ring.bounds[0], 6), ring.bounds[1]))

    pieces = [_shape_of(ring, tolerance) for ring in left_to_right(part.exterior for part in parts)]
    holes = [_shape_of(ring, tolerance) for ring in left_to_right(r for part in parts for r in part.interiors)]
    where = f", window ({', '.join(f'{v:g}' for v in window)})" if window is not None else ""
    design = SlabDesign(
        pieces,
        holes,
        thickness,
        name=name or Path(path).stem,
        source=f"{Path(path).name}, cell {chosen.name}, layer {layer}/{datatype} ({drawn}){where}",
        tolerance=tolerance,
    )
    if centre is True:
        low_x, low_y, high_x, high_y = design.bounds()
        centre = ((low_x + high_x) / 2, (low_y + high_y) / 2)
    return design.moved(-centre[0], -centre[1]) if centre else design


def _shape_of(ring: shapely.LinearRing, tolerance: float) -> P.Ellipse | P.Polygon:
    """A closed outline of a layout (a Shapely ring) as a shape of geom.primitives: the ellipse through its
    bounding box if all its corners and the middles of its sides lie within `tolerance` of it, else a polygon with
    the corners that matter at that accuracy."""
    low_x, low_y, high_x, high_y = ring.bounds
    centre, semi = np.array([low_x + high_x, low_y + high_y]) / 2, np.array([high_x - low_x, high_y - low_y]) / 2
    corners = np.array(ring.coords)
    on_outline = (np.vstack([corners, (corners[:-1] + corners[1:]) / 2]) - centre) / semi
    if len(corners) > 8 and np.abs(np.hypot(*on_outline.T) - 1).max() * semi.max() < tolerance:
        return P.ellipse(*centre, *semi)
    return P.polygon(np.array(shapely.simplify(ring, tolerance).coords)[:-1])


# -------------------------------------------------------------------------------------------------- builder


@registry.builder("slab.planar")
def planar(
    design: SlabDesign,
    nominal: Mapping[str, float],
    air: float = 1.0,
    pml: float = 0.5,
    continues: str | Iterable[str] = (),
    mirrors: str | Iterable[str] | None = None,
    material: Material | None = None,
    region: str = "si",
    core: Sequence[tuple[Sequence[float | None], Sequence[float | None]]] | None = None,
    coarsening: Coarsening | None = None,
    web_limit: float | None = None,
    pml_strength: complex = 2j,
) -> Structure:
    """A slab with holes in air with a PML, as a Structure.

    One octant when the drawing is symmetric in x and y, a quarter or half otherwise (always z > 0). See the
    module docstring.

    Parameters
    ----------
    design : SlabDesign
        The whole device drawn in the plane, centred on the origin.
    nominal : dict of str to float
        ``{"optics": Hz, "mechanics": Hz}``: the frequencies you expect, for the mesh sizes.
    air : float, default 1.0
        The air beyond the outline on each side and above the slab, before the PML, in µm.
    pml : float, default 0.5
        PML thickness (µm).
    continues : str or iterable of str, default ()
        The sides on which the slab runs on through the PML instead of ending free: ``"x"`` or ``"y"`` (both
        ends), or ``"+x"``, ``"-x"``, ``"+y"``, ``"-y"`` (one end). The outline must end on a straight edge there.
    mirrors : str or iterable of str, optional
        Cut the model at x = 0 and y = 0. Default: wherever the drawing is its own mirror image. Or the planes
        to cut, e.g. ``("y",)``, or ``()`` for none. z = 0 is always cut.
    material : Material, optional
        The slab's Material. Default: ``Silicon()``.
    region : str, default "si"
        The slab's region name; where it continues into the PML the region is ``<region>_pml``.
    core : list of (low, high), optional
        Where the modes live, as boxes ``[((x, y, z) low, (x, y, z) high), ...]`` in µm, with None for no bound
        (``Structure.core``): only holes that reach into a box get features, and a mesh with coarsening grows
        coarser away from them.
    coarsening : Coarsening, optional
        The ``ps.Coarsening`` its meshes use by default (``Structure.coarsening``). Not given: uniform unless
        asked.
    web_limit : float, optional
        In µm: holes (or a hole and the edge) nearer than this get a web (or width) feature, and pieces nearer
        than this, or a slot narrower, a gap feature. Default: twice the thickness.
    pml_strength : complex, default 2j
        The optical PML's stretching α.

    Returns
    -------
    Structure
        The model: the slab (region `region`, and ``<region>_pml`` where it continues), the air and the PML, with
        its mirror planes, features and recipe.

    Raises
    ------
    ValueError
        If `design` is not a SlabDesign; if `nominal` lacks the optical or the mechanical frequency; if `air` or
        `pml` is not positive; if the design cannot be built (``SlabDesign.check``); if `continues` names an
        unknown side, or the outline does not end on a straight edge there; or if `mirrors` names an unknown
        plane or one in which the drawing is not its own mirror image.

    Warns
    -----
    SimulationWarning
        If no `mirrors` are given and the drawing is not its own mirror image in x = 0 or y = 0 but would be if
        it were centred.
    """
    from netgen.occ import Compound, WorkPlane, X, Y

    if not isinstance(design, SlabDesign):
        raise ValueError(f"planar needs a SlabDesign, not a {type(design).__name__}.")
    if not nominal or not all(nominal.get(physics) for physics in ("optics", "mechanics")):
        raise ValueError(
            'Give the frequencies you expect, e.g. nominal={"optics": 194e12, "mechanics": 5e9} (Hz): the mesher '
            "sizes the elements for their wavelengths."
        )
    if min(air, pml) <= 0:
        raise ValueError(f"air and pml must be positive, not {air} and {pml} µm.")
    design.check()
    sides, cut = _sides(continues), _cuts(design, mirrors)
    core = [(tuple(low), tuple(high)) for low, high in core] if core else []
    t, material = design.thickness, material or Silicon()
    region_pml = f"{region}_pml"
    bounds = design.bounds()

    # Where the air ends and where the PML ends, on the low and the high side of x and y. A mirror plane is the
    # low side of its axis.
    air_low, air_high, outer_low, outer_high = ([0.0, 0.0] for _ in range(4))
    for a, axis in enumerate("xy"):
        air_high[a] = bounds[2 + a] + (0.0 if (axis, 1) in sides else air)
        outer_high[a] = air_high[a] + pml
        if axis not in cut:
            air_low[a] = bounds[a] - (0.0 if (axis, -1) in sides else air)
            outer_low[a] = air_low[a] - pml
    z_air = t / 2 + air
    top = z_air + pml

    # The plate in 2D, then extruded: far faster than cutting each hole out of a solid.
    modelled = [i for i, hole in enumerate(design.holes) if _reaches(hole.bounds(), cut)]
    plate = design.pieces[0].face()
    for piece in design.pieces[1:]:
        plate = plate + piece.face()  # pieces that touch or overlap become one face
    if modelled:
        plate = plate - Compound([design.holes[i].face() for i in modelled])
    if cut:
        size = (outer_high[0] - outer_low[0], outer_high[1] - outer_low[1])
        plate = plate * WorkPlane().MoveTo(outer_low[0], outer_low[1]).Rectangle(*size).Face()
    silicon = P.extrude(plate, 0.0, t / 2)

    # Where the slab continues, its faces on the air's wall are extruded through the PML.
    blocks, wall_faces = [], {}
    for a, axis in enumerate("xy"):
        for sign, wall in ((-1, air_low[a]), (1, air_high[a])):
            if (axis, sign) not in sides or (sign < 0 and axis in cut):
                continue
            faces = [face for face in silicon.faces if P.on_plane(face, a, wall)]
            if not faces:
                raise ValueError(
                    f"{design.name}: continues={'+' if sign > 0 else '-'}{axis} needs the outline to end on a "
                    f"straight edge at {axis} = {wall:g} µm (a beam cut square), which runs on through the PML."
                )
            wall_faces[(a, sign)] = faces
            blocks += [face.Extrude(sign * pml * (X, Y)[a]) for face in faces]
    for sign_x in (-1, 1):  # a slab that continues round a corner: the corner of the PML is silicon too
        for sign_y in (-1, 1):
            if (0, sign_x) not in wall_faces or (1, sign_y) not in wall_faces:
                continue
            corner = ((air_low, air_high)[sign_x > 0][0], (air_low, air_high)[sign_y > 0][1])
            if any(abs(v.p.y - corner[1]) < 1e-9 for face in wall_faces[(0, sign_x)] for v in face.vertices):
                far = (corner[0] + sign_x * pml, corner[1] + sign_y * pml)
                low = (min(corner[0], far[0]), min(corner[1], far[1]), 0.0)
                blocks.append(P.box(low, (max(corner[0], far[0]), max(corner[1], far[1]), t / 2)))

    silicon.mat(region)
    for block in blocks:
        block.mat(region_pml)
    shape = in_a_box(silicon, blocks, ((*air_low, 0.0), (*air_high, z_air)), ((*outer_low, 0.0), (*outer_high, top)))
    outer = {"x": (outer_low[0], outer_high[0]), "y": (outer_low[1], outer_high[1]), "z": top}
    P.name_outside_faces(shape, mirrors=(*cut, "z"), outer=outer)  # a low side that is a mirror plane stays sym_

    materials = {region: material, "air": Vacuum(), "pml": Vacuum()}
    if blocks:
        materials[region_pml] = material
    walls = {key: [(face.center.x, face.center.y) for face in faces] for key, faces in wall_faces.items()}
    ends = [(a, (air_low, air_high)[sign > 0][a]) for a, sign in wall_faces]  # no edges: the slab goes on there
    features = _features(design, cut, region, core, web_limit, ends)
    features += P.box_pml_features(region_pml, walls, air_low, air_high, outer_low, outer_high, z_air, top, t, cut)
    return Structure(
        geometry=shape,
        materials=materials,
        mirrors=(*cut, "z"),
        pml=PMLSpec(
            regions=("pml", region_pml) if blocks else ("pml",),
            thickness=pml,
            start=(air_high[0], air_high[1], z_air),
            start_low=(None if "x" in cut else air_low[0], None if "y" in cut else air_low[1], None),
            optical_strength=pml_strength,
        ),
        features=features,
        nominal=dict(nominal),
        core=core,
        coarsening=coarsening,
        selectors=_selectors(core),
        views=[("z", 0.0)],
        recipe={
            "builder": "slab.planar",
            "design": P.recipe_of(design),
            "nominal": dict(nominal),
            "air": air,
            "pml": pml,
            "continues": sorted(("+" if sign > 0 else "-") + axis for axis, sign in sides),
            "mirrors": list(cut),
            "region": region,
            "core": core,
            "web_limit": web_limit,
            "pml_strength": pml_strength,
        },
        name=f"slab.planar({design.name})",
    )


def _sides(continues: str | Iterable[str] | None) -> set[tuple[str, int]]:
    """`continues` as a set of (axis, sign): {("x", -1), ("x", 1)} for "x"."""
    continues = (continues,) if isinstance(continues, str) else tuple(continues or ())
    sides = set()
    for entry in continues:
        if entry not in SIDES:
            raise ValueError(f"continues takes {', '.join(SIDES)}, not {entry!r}.")
        sides |= {(entry[-1], sign) for sign in (-1, 1) if len(entry) == 1 or (entry[0] == "+") == (sign > 0)}
    return sides


def _cuts(design: SlabDesign, mirrors: str | Iterable[str] | None) -> tuple[str, ...]:
    """The in-plane mirror planes that cut the model, of "x" and "y": those the drawing has (mirrors=None), or
    those asked for, refused if the drawing does not have them."""
    from ..messages import warn

    symmetric = {axis: design.is_symmetric(axis) for axis in "xy"}
    low_x, low_y, high_x, high_y = design.bounds()
    centre = {"x": (low_x + high_x) / 2, "y": (low_y + high_y) / 2}

    def hint(axis):
        shift = {"x": (-centre["x"], 0.0), "y": (0.0, -centre["y"])}[axis]
        if abs(centre[axis]) > 1e-9 and design.moved(*shift).is_symmetric(axis):
            return (
                f" It would be if it were centred: the outline's middle is at {axis} = {centre[axis]:g} µm, and the "
                f"mirror plane is {axis} = 0. Use design.moved({shift[0]:g}, {shift[1]:g})."
            )
        return ""

    if mirrors is None:
        for axis in "xy":
            if not symmetric[axis] and hint(axis):
                warn(f"{design.name} is not its own mirror image in {axis} = 0, so it is not cut there.{hint(axis)}")
        return tuple(axis for axis in "xy" if symmetric[axis])
    mirrors = (mirrors,) if isinstance(mirrors, str) else tuple(mirrors)
    unknown = sorted(set(mirrors) - set(AXES))
    if unknown:
        raise ValueError(f'mirrors takes "x" and "y" (z = 0 is always cut), not {unknown}.')
    for axis in "xy":
        if axis in mirrors and not symmetric[axis]:
            raise ValueError(
                f"{design.name} is not its own mirror image in {axis} = 0, so the model cannot be cut there "
                f"(mirrors={mirrors!r}).{hint(axis)}"
            )
    return tuple(axis for axis in "xy" if axis in mirrors)


def _selectors(
    core: Sequence[tuple[Sequence[float | None], Sequence[float | None]]],
) -> dict[str, Callable[[Model, Mode], float]]:
    """core_fraction (ModeSet.select), for a slab with a core: the share of a mode's energy inside it."""
    if not core:
        return {}

    def core_fraction(model, mode):
        """Share of the mode's energy (ε|E|² or ρ|u|², outside the PML) inside the core boxes: near 1 for a mode
        confined there, small for a mode of the slab around it or of the air."""
        from ngsolve import CF, IfPos, x, y, z

        from ..solve.eigen.modes import energy_share

        inside = CF(0.0)
        for low, high in core:
            box = CF(1.0)
            for coordinate, a, b in zip((x, y, z), low, high):
                if a is not None:
                    box = box * IfPos(coordinate - a, 1, 0)
                if b is not None:
                    box = box * IfPos(b - coordinate, 1, 0)
            inside = inside + box
        return energy_share(model, mode.physics, mode.vector(), inside - 0.5)

    return {"core_fraction": core_fraction}


__all__ = ["SlabDesign", "from_gds", "planar"]
