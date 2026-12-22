"""Blocks on tethers: the cell of a phononic shield, a strut-and-block beam, a chain that holds a device.

A chain runs along x: blocks `block` = (b_x, b_y) wide, one per `period`, centred on the chain's axis and joined by
tethers `tether` wide (their length is what the period leaves between two blocks); the corners of each block and
the roots of its tethers are filleted. It is a stack of `layers`, each extruded from the same outline, e.g. Si with
a metal or LiNbO3 layer on top; a layer may have sloped walls (``primitives.extrude``'s `sidewall`).

>>> from phofo_sim.geom import chain
>>> shield = chain.ChainCell(period=0.445, block=(0.225, 0.265), tether=0.070, fillets=(0.030, 0.050))
>>> cell = chain.unit_cell(shield, [("si", 0.0, 0.220), ("nb", 0.220, 0.300)], {"si": si, "nb": nb},
...                        nominal={"mechanics": 5e9}, mirrors=("y",))          # periodic along x, no vacuum
>>> row = chain.row(shield, 5, [("si", 0.0, 0.220)], {"si": si}, nominal={"mechanics": 5e9}, vacuum=0.4)

* `unit_cell`: one cell centred on its block, periodic along x (Bloch bands, a shield's gap).
* `row`: cells in a row, the tethers cut square at both ends and clamped there (``outer``); a list of different
  cells for a defect between mirror cells.
* `ChainCell.outline` and `row_outline`: the outline alone, as a ``primitives.Polygon``, for a builder of its own,
  along x or y and either way; an end may be the root of a tether on a wall (a box the chain holds), filleted as at
  a block, with a strip reaching into the wall so that their union is clean.

Vacuum: none (`vacuum` None: the mechanics alone, the outside faces ``free``), or a box `vacuum` beyond the widest
point across and beyond the layers above and below (region ``vacuum``, its walls ``outer``). Mirror planes: y = 0
(the chain's axis), z = 0 (the layers cut there) and, for a row that is its own mirror image, x = 0. Features: each
layer's thickness and the tether's width at the first layer's mid-height.

No recipe: the layers' materials are objects that a run folder does not save.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from math import radians, tan
from typing import TYPE_CHECKING, NamedTuple

import numpy as np

from . import primitives as P

if TYPE_CHECKING:
    from collections.abc import Iterable, Mapping, Sequence
    from typing import Any

    from ..materials import Material
    from ..model import Structure
    from ..model.features import Feature

DIRECTIONS = {"+x": ((1.0, 0.0), (0.0, 1.0)), "-x": ((-1.0, 0.0), (0.0, 1.0)), "+y": ((0.0, 1.0), (1.0, 0.0))}
DIRECTIONS["-y"] = ((0.0, -1.0), (1.0, 0.0))  # (along the chain, across it) in the plane


# --------------------------------------------------------------------------------------------------- design


@dataclass(frozen=True)
class ChainCell:
    """One cell of a chain along x: a block on two half tethers, centred on the block. Lengths in µm.

    Parameters
    ----------
    period : float
        The cell's length along the chain.
    block : (float, float)
        The block's size along the chain and across it, (b_x, b_y).
    tether : float
        The tether's width (across the chain). Its length is ``period - block[0]``, half of it on each side.
    fillets : (float, float), default (0.0, 0.0)
        The radii at the block's four corners (convex) and at the tethers' roots on the block (concave); 0: sharp.

    Raises
    ------
    ValueError
        If a length is not positive; if the block is not shorter than the period or the tether not narrower than
        the block; or if the fillets do not fit (a corner's and a root's on the block's side, two corners along
        it, a root on half a tether).
    """

    period: float
    block: tuple[float, float]
    tether: float
    fillets: tuple[float, float] = (0.0, 0.0)

    def __post_init__(self) -> None:
        object.__setattr__(self, "block", tuple(float(v) for v in self.block))
        object.__setattr__(self, "fillets", tuple(float(v) for v in self.fillets))
        (bx, by), (convex, concave) = self.block, self.fillets
        if min(self.period, bx, by, self.tether) <= 0 or min(convex, concave) < 0:
            raise ValueError(f"A chain cell needs positive lengths and fillets that are not negative, not {self}.")
        if not bx < self.period or not self.tether < by:
            raise ValueError(
                f"The block ({bx:g} x {by:g} µm) must be shorter than the period ({self.period:g}) and wider than "
                f"the tether ({self.tether:g})."
            )
        tolerance = 1e-12
        if convex + concave > (by - self.tether) / 2 + tolerance or 2 * convex > bx + tolerance:
            raise ValueError(f"The fillets {self.fillets} do not fit on the block {self.block} with its tethers.")
        if concave > self.tether_length / 2 + tolerance:
            raise ValueError(f"The root fillet {concave:g} µm is longer than half the tether ({self.tether_length:g}).")

    @classmethod
    def from_tether(
        cls, period: float, tether: tuple[float, float], block_width: float, fillets: tuple[float, float] = (0.0, 0.0)
    ) -> ChainCell:
        """The cell from its tether's length and width (a strut), the block filling the rest of the period.

        Parameters
        ----------
        period : float
            The cell's length, in µm.
        tether : (float, float)
            The tether's length along the chain and its width, in µm.
        block_width : float
            The block's width across the chain, in µm.
        fillets : (float, float), default (0.0, 0.0)
            As for `ChainCell`.

        Returns
        -------
        ChainCell
            The cell, its block ``period - tether[0]`` long.
        """
        return cls(period, (period - tether[0], block_width), tether[1], fillets)

    @property
    def tether_length(self) -> float:
        """The length of a whole tether, between two blocks (µm)."""
        return self.period - self.block[0]

    def replace(self, **changes: Any) -> ChainCell:
        """A copy with some parameters changed, e.g. ``cell.replace(tether=0.080)``."""
        return replace(self, **changes)

    def outline(self, cells: int = 1, **options: Any) -> P.Polygon:
        """The outline of `cells` of these cells in a row (`row_outline`).

        Parameters
        ----------
        cells : int, default 1
            How many.
        **options
            `row_outline`'s `start`, `direction`, `ends`, `reach`, `overlap`, `anchor_width`.

        Returns
        -------
        primitives.Polygon
            The outline.
        """
        return row_outline([self] * cells, **options)


def row_outline(
    cells: Sequence[ChainCell],
    start: tuple[float, float] | None = None,
    direction: str = "+x",
    ends: tuple[str, str] = ("cut", "cut"),
    reach: float = 0.0,
    overlap: float = 0.02,
    anchor_width: float | None = None,
    half: bool = False,
) -> P.Polygon:
    """The outline of cells in a row: one polygon, each cell starting and ending in the middle of a tether.

    Parameters
    ----------
    cells : sequence of ChainCell
        The cells, from the start on. Where two neighbours' tethers differ in width, the outline steps there.
    start : (float, float), optional
        The point (x, y) on the chain's axis where the first cell starts. Default: the row centred on the origin.
    direction : {"+x", "-x", "+y", "-y"}, default "+x"
        Which way the row runs from `start`.
    ends : (str, str), default ("cut", "cut")
        The start and the end of the row: ``"cut"``, the tether cut square (a periodic cell's side, a clamp); or
        ``"wall"``, the tether's root on a wall that the chain holds on to (a box): filleted as at a block, with a
        strip `anchor_width` wide reaching `overlap` into the wall, for a clean union with it.
    reach : float, default 0.0
        A cut end's tether runs on this far (µm) beyond the row: to be cut off again after sloped walls are made,
        so that the cut is square (`unit_cell`, `row`).
    overlap : float, default 0.02
        In µm, how far a wall end's strip reaches into the wall.
    anchor_width : float, optional
        The width of a wall end's strip, in µm. Default: the block's width of the cell at that end.
    half : bool, default False
        Only the half on the side y > 0 (rows along ±x) or x > 0 (rows along ±y), closed along the axis: the part a
        model with the axis as its mirror plane keeps. (`DIRECTIONS` mirrors a row, it does not turn it: this is
        the left of +x and -y, the right of -x and +y.)

    Returns
    -------
    primitives.Polygon
        The outline.

    Raises
    ------
    ValueError
        If there are no cells, or `direction` or `ends` names something unknown; or, at a wall end, if the two root
        fillets (the wall's and the block's) do not fit on its half tether, or `anchor_width` leaves no room for
        the wall's fillet beside the tether.
    """
    cells = list(cells)
    if not cells:
        raise ValueError("A row needs at least one cell.")
    if direction not in DIRECTIONS:
        raise ValueError(f"direction takes {sorted(DIRECTIONS)}, not {direction!r}.")
    if any(end not in ("cut", "wall") for end in ends) or len(ends) != 2:
        raise ValueError(f'ends takes two of "cut" and "wall", not {ends!r}.')
    for end, cell in zip(ends, (cells[0], cells[-1])):
        if end == "wall":
            _check_wall_end(cell, anchor_width)
    length = sum(cell.period for cell in cells)
    # (u along the chain from its start, v across it, radius): the side v > 0 from the start to the end.
    side = []
    if ends[0] == "wall":
        strip = (anchor_width if anchor_width is not None else cells[0].block[1]) / 2
        side += [(0.0, strip, 0.0), (0.0, cells[0].tether / 2, cells[0].fillets[1])]
    else:
        side.append((-reach, cells[0].tether / 2, 0.0))
    u = 0.0
    for i, cell in enumerate(cells):
        (bx, by), (convex, concave), s = cell.block, cell.fillets, cell.tether / 2
        low = u + (cell.period - bx) / 2
        side += [(low, s, concave), (low, by / 2, convex), (low + bx, by / 2, convex), (low + bx, s, concave)]
        u += cell.period
        if i + 1 < len(cells) and abs(cells[i + 1].tether / 2 - s) > 1e-12:
            side += [(u, s, 0.0), (u, cells[i + 1].tether / 2, 0.0)]
    if ends[1] == "wall":
        strip = (anchor_width if anchor_width is not None else cells[-1].block[1]) / 2
        side += [(u, cells[-1].tether / 2, cells[-1].fillets[1]), (u, strip, 0.0)]
        far = [(u + overlap, strip, 0.0), (u + overlap, -strip, 0.0)]
    else:
        side.append((u + reach, cells[-1].tether / 2, 0.0))
        far = []
    near = [(-overlap, -side[0][1], 0.0), (-overlap, side[0][1], 0.0)] if ends[0] == "wall" else []
    if half:  # from the axis at the start round the side to the axis at the end
        near = [(near[0][0], 0.0, 0.0), near[1]] if near else [(side[0][0], 0.0, 0.0)]
        far = [far[0], (far[1][0], 0.0, 0.0)] if far else [(side[-1][0], 0.0, 0.0)]
        points = near + side + far
    else:
        points = near + side + far + [(u, -v, r) for u, v, r in side[::-1]]
    along, across = (np.array(d) for d in DIRECTIONS[direction])
    origin = -length / 2 * along if start is None else np.asarray(start, float)
    vertices = [tuple((origin + u * along + v * across).tolist()) for u, v, _ in points]
    return P.polygon(vertices, [r for *_, r in points])


def _check_wall_end(cell: ChainCell, anchor_width: float | None) -> None:
    """Raise if a wall end of `cell` does not fit: its half tether carries two root fillets (the wall's and the
    block's; `ChainCell` checks one), and the strip into the wall must leave room for the wall's fillet beside the
    tether."""
    concave, half_tether = cell.fillets[1], cell.tether_length / 2
    tolerance = 1e-12
    if 2 * concave > half_tether + tolerance:
        raise ValueError(
            f"At a wall end the half tether ({half_tether:g} µm) carries two root fillets of {concave:g} µm, the "
            "wall's and the block's: they overlap. Make the fillets smaller or the tether longer."
        )
    width = cell.block[1] if anchor_width is None else anchor_width
    if width + tolerance < cell.tether + 2 * concave:
        raise ValueError(
            f"The wall's strip ({width:g} µm wide) leaves no room for its root fillet ({concave:g} µm) beside the "
            f"tether ({cell.tether:g} µm): anchor_width must be at least {cell.tether + 2 * concave:g} µm."
        )


# ------------------------------------------------------------------------------------------------- builders


class Layer(NamedTuple):
    """One layer of a chain: a region between two heights, its walls vertical or sloped.

    Parameters
    ----------
    region : str
        The region's name, e.g. ``"si"``; its Material is in the builder's `materials`.
    z0 : float
        Its bottom, in µm.
    z1 : float
        Its top, in µm.
    sidewall : float, optional
        Its walls' angle in degrees from horizontal (``primitives.extrude``); default vertical.
    """

    region: str
    z0: float
    z1: float
    sidewall: float | None = None


def unit_cell(
    design: ChainCell,
    layers: Iterable[Layer | tuple],
    materials: Mapping[str, Material],
    nominal: Mapping[str, float],
    vacuum: float | None = None,
    mirrors: Iterable[str] = (),
    drawn: str = "bottom",
    electrodes: Mapping[str, str] | None = None,
    vacuum_maxh: float | None = None,
    features: Iterable[str] | None = None,
    name: str | None = None,
) -> Structure:
    """One cell of a chain, centred on its block, periodic along x.

    Parameters
    ----------
    design : ChainCell
        The cell.
    layers : iterable of Layer or (region, z0, z1[, sidewall])
        The layers from the outline, e.g. ``[("si", 0, 0.22), ("nb", 0.22, 0.30)]``. A layer's sloped walls are
        drawn at its `drawn` end; the tethers' cut ends stay square (the periodic faces).
    materials : dict of str to Material
        ``{region: Material}`` for every layer; the vacuum's is added.
    nominal : dict of str to float
        The frequencies you expect (Hz), for the mesh, e.g. ``{"mechanics": 5e9}``.
    vacuum : float, optional
        Vacuum (region ``vacuum``) this far (µm) beyond the widest point across and beyond the layers above and
        below, to walls named ``outer``. None: no vacuum, the outside faces ``free`` (the mechanics alone).
    mirrors : iterable of str, default ()
        ``"y"`` (the chain's axis) and ``"z"``: model y > 0 or z > 0 only, cut there (``sym_y``, ``sym_z``).
    drawn : {"bottom", "top"}, default "bottom"
        Which end of a sloped layer the outline is (its widths are those of that face); vertical layers are the
        outline itself.
    electrodes : dict of str to str, optional
        ``{region: face name}``: every face of that region gets the name, e.g. ``{"al": "electrode_al"}`` for a
        grounded metal (physics/piezo); its periodic and mirror faces are named as the rest.
    vacuum_maxh : float, optional
        A largest element size in the vacuum (µm), the size the mesher is given (OCC's ``maxh`` of the vacuum).
        With an optical frequency in `nominal`, which sizes the vacuum too, it is a ``Structure.zones`` entry as
        well (``vacuum_maxh / MESHER_SIZE_FACTOR``): the smaller of the two wins. The mesher's overall size (the
        largest of the regions' sizes) still caps it.
    features : iterable of str, optional
        The features to declare, by name: ``"<region> thickness"`` for a layer (its thickness throughout it, group
        "thickness") and ``"tether width"`` (at the first layer's mid-height, group "width"). Default: all.
    name : str, optional
        The Structure's name. Default from the cell.

    Returns
    -------
    Structure
        The cell: the layers' regions (and ``vacuum``), periodic along x with ``periodic_x``, its mirror planes,
        features (each layer's thickness, the tether's width).

    Raises
    ------
    ValueError
        As `row`; and for a mirror plane x.
    """
    mirrors = tuple(mirrors)
    if "x" in mirrors:
        raise ValueError("A periodic cell has no mirror plane x here: its sides are periodic.")
    options = dict(vacuum=vacuum, drawn=drawn, electrodes=electrodes, vacuum_maxh=vacuum_maxh, features=features)
    return _build([design], layers, materials, nominal, True, mirrors, name=name, **options)


def row(
    design: ChainCell | Sequence[ChainCell],
    cells: int | None,
    layers: Iterable[Layer | tuple],
    materials: Mapping[str, Material],
    nominal: Mapping[str, float],
    vacuum: float | None = None,
    mirrors: Iterable[str] = (),
    drawn: str = "bottom",
    electrodes: Mapping[str, str] | None = None,
    vacuum_maxh: float | None = None,
    features: Iterable[str] | None = None,
    name: str | None = None,
) -> Structure:
    """Cells of a chain in a row along x, centred on the origin, clamped at both ends.

    The tethers end square half a tether beyond the first and the last block, on the walls ``outer`` (the
    mechanics clamped there; with vacuum, its box ends there too).

    Parameters
    ----------
    design : ChainCell or sequence of ChainCell
        One cell, repeated `cells` times; or the cells in order (a defect between mirror cells), `cells` None.
    cells : int or None
        How many of `design`; None for a sequence.
    layers, materials, nominal, vacuum, drawn, electrodes, vacuum_maxh, features, name
        As for `unit_cell`.
    mirrors : iterable of str, default ()
        ``"x"`` (refused for a row that is not its own mirror image), ``"y"`` and ``"z"``.

    Returns
    -------
    Structure
        The row: the layers' regions (and ``vacuum``), its mirror planes and features.

    Raises
    ------
    ValueError
        If `cells` and `design` do not fit together; if a layer's region has no material, or a layer is not
        thicker than 0; if `mirrors` names an unknown plane, or x for a row that is not its own mirror image; if
        `drawn` is unknown; or if a sloped wall collapses part of the outline (``primitives.extrude``).
    """
    if isinstance(design, ChainCell):
        if not isinstance(cells, int) or cells < 1:
            raise ValueError(f"Give the number of cells for one ChainCell, at least 1, not {cells!r}.")
        designs = [design] * cells
    else:
        if cells is not None:
            raise ValueError("A sequence of cells is the row itself: leave cells None.")
        designs = list(design)
    options = dict(vacuum=vacuum, drawn=drawn, electrodes=electrodes, vacuum_maxh=vacuum_maxh, features=features)
    return _build(designs, layers, materials, nominal, False, tuple(mirrors), name=name, **options)


def _build(
    designs: list[ChainCell],
    layers: Iterable[Layer | tuple],
    materials: Mapping[str, Material],
    nominal: Mapping[str, float],
    periodic: bool,
    mirrors: tuple[str, ...],
    vacuum: float | None,
    drawn: str,
    electrodes: Mapping[str, str] | None,
    vacuum_maxh: float | None,
    features: Iterable[str] | None,
    name: str | None,
) -> Structure:
    """`unit_cell` and `row`: the layers extruded from the row's outline, cut to the cell or the row and the
    mirror planes, in their vacuum."""
    from netgen.occ import Glue

    from ..materials import Vacuum
    from ..mesh.meshing import MESHER_SIZE_FACTOR
    from ..model import Structure

    layers = [Layer(*layer) for layer in layers]
    _check(designs, layers, materials, mirrors, drawn)
    moves = _moves(layers, drawn)
    solids, box = _layer_solids(designs, layers, mirrors, drawn, moves)
    materials, zones, walls = dict(materials), {}, {}
    if vacuum is not None:
        air, walls = _vacuum(box, solids, vacuum, mirrors)
        solids.append(air)
        materials.setdefault("vacuum", Vacuum())
        if vacuum_maxh is not None:
            air.maxh = vacuum_maxh  # kept where no target sizes the vacuum (the mechanics alone)
            if nominal.get("optics"):  # the mesher sets the vacuum's size for the light: the smaller one, as a zone
                zones["vacuum"] = vacuum_maxh / MESHER_SIZE_FACTOR  # a zone is a target; maxh is that times the factor
    if not periodic:
        walls["x"] = box.x_high if "x" in mirrors else (box.x_low, box.x_high)
    shape = Glue(solids) if len(solids) > 1 else solids[0]
    period = designs[0].period
    _name_faces(shape, electrodes, mirrors, {"x": period} if periodic else None, walls, vacuum is not None)
    return Structure(
        shape,
        materials,
        mirrors=mirrors,
        periodic={"x": period} if periodic else {},
        features=_features(designs, layers, moves, mirrors, drawn, features),
        zones=zones,
        nominal=dict(nominal),
        name=name or _name(designs, periodic),
    )


BOX_MARGIN = 1.0
"""µm: how far the box that cuts a layer to the cell and its mirror planes reaches beyond the layers, across the chain
and above and below (only its faces in the cell's ends and the mirror planes cut)."""
REACH_FACTOR, REACH_SHARE = 2.0, 0.01
"""A cut end's tether of a sloped layer runs on by REACH_FACTOR times the largest move of a wall plus REACH_SHARE of
the row's length, so that the square cut lies where the sloped tether has its full section."""


class _Box(NamedTuple):
    """The extent of the layers of a chain: x of the cell's ends, z of the lowest and the highest layer, and the
    widest point across (µm)."""

    x_low: float
    x_high: float
    z_low: float
    z_high: float
    widest: float


def _check(
    designs: list[ChainCell],
    layers: list[Layer],
    materials: Mapping[str, Material],
    mirrors: tuple[str, ...],
    drawn: str,
) -> None:
    """Raise for what `_build` cannot make (`row`'s Raises)."""
    if not layers:
        raise ValueError("A chain needs at least one layer.")
    for layer in layers:
        if not layer.z1 > layer.z0:
            raise ValueError(f"Layer {layer.region!r} must be thicker than 0: z from {layer.z0} to {layer.z1} µm.")
    missing = sorted({layer.region for layer in layers} - set(materials))
    if missing:
        raise ValueError(f"The layers {missing} have no material in `materials`.")
    unknown = sorted(set(mirrors) - {"x", "y", "z"})
    if unknown:
        raise ValueError(f'mirrors takes "x", "y" and "z", not {unknown}.')
    if drawn not in ("bottom", "top"):
        raise ValueError(f'drawn must be "bottom" or "top", not {drawn!r}.')
    if "z" in mirrors and any(layer.z1 <= 0 for layer in layers):
        raise ValueError("With the mirror plane z = 0 the model keeps z > 0: every layer must reach above it.")
    if "x" in mirrors:
        outline = row_outline(designs)
        if outline.mirrored("x").key() != outline.key():
            raise ValueError("The row is not its own mirror image in x = 0, so it cannot be cut there.")


def _moves(layers: list[Layer], drawn: str) -> dict[Layer, float]:
    """Each layer's outward move at its other end (µm; positive: wider than the outline)."""
    moves = {}
    for layer in layers:
        inset = 0.0 if layer.sidewall is None else (layer.z1 - layer.z0) / tan(radians(layer.sidewall))
        moves[layer] = -inset if drawn == "bottom" else inset
    return moves


def _layer_solids(
    designs: list[ChainCell], layers: list[Layer], mirrors: tuple[str, ...], drawn: str, moves: Mapping[Layer, float]
) -> tuple[list[Any], _Box]:
    """The layers' solids, cut to the cell (or the row) and the mirror planes, and their extent.

    Vertical walls: the half outline for a mirror plane y, each layer from z = 0 for a mirror plane z, as one would
    draw them; nothing to cut but at a mirror plane x. Sloped walls: the whole outline, its tethers running on by a
    reach, cut to the cell and the mirror planes afterwards, so that the cuts are square.
    """
    length = sum(cell.period for cell in designs)
    sloped = any(layer.sidewall is not None for layer in layers)
    reach = (REACH_FACTOR * max(abs(m) for m in moves.values()) + REACH_SHARE * length) if sloped else 0.0
    face = row_outline(designs, reach=reach, half="y" in mirrors and not sloped).face()
    box = _Box(
        -length / 2,
        length / 2,
        min(layer.z0 for layer in layers),
        max(layer.z1 for layer in layers),
        max(cell.block[1] for cell in designs) / 2 + max(0.0, *moves.values()),
    )
    keep_low = [box.x_low, -2 * box.widest - BOX_MARGIN, box.z_low - BOX_MARGIN]
    keep_high = [box.x_high, 2 * box.widest + BOX_MARGIN, box.z_high + BOX_MARGIN]
    for axis in mirrors:
        keep_low["xyz".index(axis)] = 0.0
    solids = []
    for layer in layers:
        z0 = max(layer.z0, 0.0) if "z" in mirrors and layer.sidewall is None else layer.z0
        solid = P.extrude(face, z0, layer.z1, sidewall=layer.sidewall, drawn=drawn)
        if sloped or "x" in mirrors:  # vertical walls are drawn cut at y = 0 and z = 0 already
            solid = solid * P.box(keep_low, keep_high)
        solids.append(solid.mat(layer.region))
    return solids, box


def _vacuum(box: _Box, solids: Sequence[Any], vacuum: float, mirrors: tuple[str, ...]) -> tuple[Any, dict[str, Any]]:
    """The vacuum `vacuum` beyond the layers across and above and below (region ``vacuum``), and its walls
    ``{axis: coordinate(s)}`` across and in z."""
    if vacuum <= 0:
        raise ValueError(f"vacuum must be positive, not {vacuum} µm.")
    side, below, above = box.widest + vacuum, box.z_low - vacuum, box.z_high + vacuum
    low = [0.0 if "x" in mirrors else box.x_low, 0.0 if "y" in mirrors else -side, 0.0 if "z" in mirrors else below]
    air = P.box(low, (box.x_high, side, above))
    for solid in solids:
        air = air - solid
    walls = {"y": side if "y" in mirrors else (-side, side), "z": above if "z" in mirrors else (below, above)}
    return air.mat("vacuum"), walls


def _name_faces(
    shape: Any,
    electrodes: Mapping[str, str] | None,
    mirrors: tuple[str, ...],
    periodic: Mapping[str, float] | None,
    walls: Mapping[str, Any],
    has_vacuum: bool,
) -> None:
    """Every face of an electrode region its name, then the outside faces (``primitives.name_outside_faces``):
    without vacuum, those left are ``free``."""
    for region, face_name in (electrodes or {}).items():
        for solid in shape.solids:
            if solid.name == region:
                for solid_face in solid.faces:
                    solid_face.name = face_name
    P.name_outside_faces(shape, mirrors=mirrors, periodic=periodic, outer=walls, free=None if has_vacuum else "free")


def _features(
    designs: list[ChainCell],
    layers: list[Layer],
    moves: Mapping[Layer, float],
    mirrors: tuple[str, ...],
    drawn: str,
    wanted: Iterable[str] | None,
) -> list[Feature]:
    """Each layer's thickness at the first block's centre, and the tether's width at the first layer's mid-height,
    in the middle of that cell's tether on the side of the next block; only those `wanted` (default all)."""
    from ..model import features as ft

    centres = _block_centres(designs)
    i = next(i for i, x in enumerate(centres) if x >= -1e-12) if "x" in mirrors else 0  # in the half x > 0
    first, x_block = designs[i], centres[i]
    features = []
    for layer in layers:
        z0 = max(layer.z0, 0.0) if "z" in mirrors else layer.z0
        cut = "z" in mirrors and layer.z0 < 0
        features.append(
            ft.across(
                f"{layer.region} thickness", [((x_block, 0.0, z0), (x_block, 0.0, layer.z1))], group="thickness",
                region=layer.region, mirrored=cut, whole_region=True,
            )
        )  # fmt: skip
    layer = layers[0]
    z0 = max(layer.z0, 0.0) if "z" in mirrors else layer.z0
    z = (z0 + layer.z1) / 2
    # The outline's move at that height: 0 at the drawn end, `moves` at the other.
    fraction = (z - layer.z0) / (layer.z1 - layer.z0)
    move = moves[layer] * (fraction if drawn == "bottom" else 1 - fraction)
    half = first.tether / 2 + move
    x_tether = x_block + (first.block[0] / 2 + first.period / 2) / 2
    low = 0.0 if "y" in mirrors else -half
    features.append(
        ft.across(
            "tether width", [((x_tether, low, z), (x_tether, half, z))], group="width", region=layer.region,
            mirrored="y" in mirrors,
        )
    )  # fmt: skip
    if wanted is None:
        return features
    wanted = list(wanted)
    unknown = sorted(set(wanted) - {feature.name for feature in features})
    if unknown:
        raise ValueError(f"No feature {unknown}; the features are {[feature.name for feature in features]}.")
    return [feature for feature in features if feature.name in wanted]


def _block_centres(designs: list[ChainCell]) -> list[float]:
    """The x of each block of a row centred on the origin."""
    centres, u = [], -sum(cell.period for cell in designs) / 2
    for cell in designs:
        centres.append(u + cell.period / 2)
        u += cell.period
    return centres


def _name(designs: list[ChainCell], periodic: bool) -> str:
    cell = designs[0]
    size = f"a = {cell.period * 1e3:.0f} nm, block {cell.block[0] * 1e3:.0f} x {cell.block[1] * 1e3:.0f} nm"
    if periodic:
        return f"chain cell ({size})"
    return f"chain of {len(designs)} cells ({size})"


__all__ = ["ChainCell", "Layer", "row", "row_outline", "unit_cell"]
