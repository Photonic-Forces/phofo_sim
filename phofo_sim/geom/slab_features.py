"""The features of a drawn slab that the mesh must resolve, found from the drawing with Shapely.

What geom.slab declares for a SlabDesign (phofo_sim.model.features).

Functions
---------
_features
    The slab thickness, the web between each two neighbouring holes (and between a hole and its mirror image), the
    silicon between each hole and the edge, each hole's outline.
_gap_features
    The air gap between two pieces of the slab, and between a piece and its mirror image.
_slot_features
    A slot: narrow air inside one piece (a long thin hole, the slit between teeth, a notch).

Notes
-----
Only the holes that reach into the model (_reaches) and into the core (_in_core) get features. A probe line that
would lie in a mirror plane is moved just off it (_off_planes). Lengths in µm.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np
import shapely
from shapely import LineString, STRtree, box
from shapely.ops import substring

from ..model import features as ft
from .primitives import PERIMETER_INSET

if TYPE_CHECKING:
    from collections.abc import Sequence

    from numpy.typing import ArrayLike, NDArray

    from .slab import SlabDesign

ON_PLANE = 1e-6  # µm: a point this close to a mirror plane lies in it
OFF_PLANE = 1e-4  # µm: a probe line that would lie in a mirror plane is moved this far into the model
FAR = 1e3  # µm: beyond any design
SLOT = 4  # air inside one piece is a slot, with a gap feature, where it is this many times longer than wide
SLOT_SAMPLE = 0.01  # µm: the spacing of the points on a slot's walls from which its width is taken
MIN_SLOT = 0.02  # µm: air narrower than this is not probed as a slot (walls that meet at a sharp angle, or touch)


def _reaches(bounds: Sequence[float], cut: Sequence[str]) -> bool:
    """Whether a box (x_low, y_low, x_high, y_high) reaches into the modelled part: x > 0, y > 0 for the cut axes."""
    return all(bounds[2 + "xy".index(axis)] > ON_PLANE for axis in cut)


def _in_core(
    bounds: Sequence[float], core: Sequence[tuple[Sequence[float | None], Sequence[float | None]]] | None
) -> bool:
    """Whether a box (x_low, y_low, x_high, y_high) reaches into one of the core boxes (any, without a core)."""
    if not core:
        return True
    for low, high in core:
        if all((low[a] is None or bounds[2 + a] > low[a]) and (high[a] is None or bounds[a] < high[a]) for a in (0, 1)):
            return True
    return False


def _off_planes(
    start: ArrayLike, end: ArrayLike, cut: Sequence[str]
) -> tuple[NDArray[np.floating], NDArray[np.floating]]:
    """A probe line (two points (x, y)) moved OFF_PLANE into the model where it would lie in a mirror plane."""
    start, end = np.array(start, float), np.array(end, float)
    for axis in cut:
        a = "xy".index(axis)
        if abs(start[a]) < ON_PLANE and abs(end[a]) < ON_PLANE:
            start[a] = end[a] = OFF_PLANE
    return start, end


def _features(
    design: SlabDesign,
    cut: Sequence[str],
    region: str,
    core: Sequence[tuple[Sequence[float | None], Sequence[float | None]]] | None,
    web_limit: float | None,
    ends: Sequence[tuple[int, float]],
) -> list[ft.Feature]:
    """The critical dimensions of the slab, from the drawing: its thickness, the web between each two neighbouring
    holes and between a hole and its mirror image, the silicon between each hole and the edge, each hole's outline,
    the air gap between two pieces, and a slot. Only for the holes that reach into the model and into the core. ends:
    [(axis index, coordinate)] of the outline's ends where the slab continues, which are no edges."""
    t, z = design.thickness, design.thickness / 4
    limit = 2 * t if web_limit is None else web_limit
    low = [0.0 if axis in cut else -FAR for axis in "xy"]
    model = box(*low, FAR, FAR)  # the part of the plane that is modelled
    outline, holes = design.region(), [hole.region() for hole in design.holes]
    silicon = outline.difference(shapely.union_all(holes)).intersection(model)
    chosen = [
        i for i, hole in enumerate(design.holes) if _reaches(hole.bounds(), cut) and _in_core(hole.bounds(), core)
    ]
    parts = {i: holes[i].intersection(model) for i in chosen}  # the part of each hole in the model

    # The thickness, probed where the silicon is widest (in the core, if it has silicon): the centre of the
    # largest circle that fits in it, away from the holes, the edge and the mirror planes.
    widest = silicon
    if core:
        boxes = [
            box(*(-FAR if v is None else v for v in lo[:2]), *(FAR if v is None else v for v in hi[:2]))
            for lo, hi in core
        ]
        in_core = silicon.intersection(shapely.union_all(boxes))
        widest = silicon if in_core.is_empty else in_core
    if widest.is_empty:
        raise ValueError(f"{design.name}: found no silicon to probe the slab thickness in; is the slab all holes?")
    px, py = shapely.maximum_inscribed_circle(widest).coords[0]
    features = [ft.thickness("slab thickness", px, py, t, region)]

    def across(name, line, group, **options):
        """A feature along `line`, if it is short enough and runs through the slab (through no third hole)."""
        if ON_PLANE < line.length < limit and silicon.covers(substring(line, 0.05, 0.95, normalized=True)):
            start, end = _off_planes(*line.coords, cut)
            features.append(ft.across(name, [((*start, z), (*end, z))], group=group, region=region, **options))

    shapes = [parts[i] for i in chosen]
    near = STRtree(shapes).query(shapes, predicate="dwithin", distance=limit).T if shapes else []
    for m, n in sorted((int(m), int(n)) for m, n in near if m < n):
        i, j = chosen[m], chosen[n]
        across(f"web, holes {i}-{j}", shapely.shortest_line(parts[i], parts[j]), "web")
    for a, axis in enumerate("xy"):  # a hole and its mirror image: the web from the mirror plane is half of it
        plane = LineString([(0, 0), (0, FAR)] if a == 0 else [(0, 0), (FAR, 0)])
        for i in chosen if axis in cut else ():
            line = shapely.shortest_line(plane, parts[i])
            if 2 * line.length < limit:
                across(f"web, hole {i} to its mirror image in {axis} = 0", line, "web", mirrored=True)
    edge = outline.boundary.intersection(model)
    for a, wall in ends:  # the outline's end where the slab continues is no edge
        end_line = LineString([(wall, -FAR), (wall, FAR)] if a == 0 else [(-FAR, wall), (FAR, wall)])
        edge = edge.difference(end_line.buffer(1e-9))
    for i in chosen if not edge.is_empty else ():
        across(f"edge beside hole {i}", shapely.shortest_line(parts[i], edge), "width")

    features += _gap_features(design, outline, model, cut, core, limit, z, ends)
    features += _slot_features(design, outline, holes, cut, core, limit, z, ends)

    inner = box(*(v + ON_PLANE if v == 0.0 else v for v in low), FAR, FAR)  # the model without its mirror planes
    for i in chosen:
        ring = LineString(design.holes[i].points(spacing=0.004, inset=PERIMETER_INSET)[:, :2])
        runs = list(shapely.get_parts(shapely.line_merge(ring.intersection(inner))))
        run = max(runs, key=lambda part: part.length, default=None)
        if run is None or len(run.coords) < 3:
            continue
        # a hole cut by a mirror plane is its own mirror image: half of it on each side
        crossed = sum(design.holes[i].bounds()["xy".index(axis)] < -ON_PLANE for axis in cut)
        fraction = 0.5**crossed if len(runs) == 1 else run.length / ring.length
        points = np.column_stack([np.array(run.coords), np.full(len(run.coords), z)])
        features.append(ft.perimeter(f"hole {i} outline", points, region=region, fraction=fraction))
    return features


def _gap_features(
    design: SlabDesign,
    outline: shapely.Geometry,
    model: shapely.Polygon,
    cut: Sequence[str],
    core: Sequence[tuple[Sequence[float | None], Sequence[float | None]]] | None,
    limit: float,
    z: float,
    ends: Sequence[tuple[int, float]],
) -> list[ft.Feature]:
    """The air gap between each two pieces of the slab that are nearer than `limit`, and between a piece and its
    mirror image: probe lines across it all along the gap, about two gap widths apart (in the core, if there is
    one). Along the whole gap, because the mesher refines along each line: one line would leave the rest of a thin
    gap to the air's large elements. outline: the slab without holes; model: the part of the plane modelled;
    ends: [(axis index, coordinate)] of the walls where the slab continues: no line lies in one, where the air
    meets the PML."""
    numbered = [(number, part.intersection(model)) for number, part in _numbered_parts(design, outline)]
    numbers = [number for number, part in numbered if not part.is_empty]
    parts = [part for _, part in numbered if not part.is_empty]

    def lines(part, other, share=1.0):
        """Lines from `part` straight across the gap to `other`, where the gap is at most 1.5 times its least
        width, about two gap widths apart along the part's edge. share: the part of the gap that lies between the
        two (0.5 for a mirror plane). Returns the least width and the lines."""
        shortest = shapely.shortest_line(part, other)
        width = shortest.length
        if not ON_PLANE < width < limit * share:
            return width, []
        step = max(2 * width / share, 0.1)
        starts = shapely.points(shapely.get_coordinates(shapely.segmentize(part.boundary, step)))
        kept = []
        for line in [shortest, *shapely.shortest_line(starts, other)]:  # the shortest, then in order along the edge
            (x, y), start = line.centroid.coords[0], shapely.Point(line.coords[0])
            if (
                ON_PLANE < line.length < 1.5 * width
                and _in_core((x, y, x, y), core)
                and not any(all(abs(point[a] - wall) < 1e-9 for point in line.coords) for a, wall in ends)
                and not outline.intersects(substring(line, 0.05, 0.95, normalized=True))
                and all(start.distance(shapely.Point(other.coords[0])) >= step / 2 for other in kept)
            ):
                kept.append(line)
        return width, kept

    def segments(found):
        return [tuple((*point, z) for point in _off_planes(*line.coords, cut)) for line in found]

    features = []
    for m in range(len(parts)):
        for n in range(m + 1, len(parts)):
            width, found = lines(parts[m], parts[n])
            if found:
                name = f"gap, pieces {numbers[m]}-{numbers[n]}"
                features.append(ft.across(name, segments(found), group="gap", region="air"))
    for a, axis in enumerate("xy"):  # a piece and its mirror image: from the mirror plane to the piece is half
        plane = LineString([(0, 0), (0, FAR)] if a == 0 else [(0, 0), (FAR, 0)])
        for number, part in zip(numbers, parts) if axis in cut else ():
            width, found = lines(part, plane, share=0.5)
            if found:
                name = f"gap, piece {number} to its mirror image in {axis} = 0"
                features.append(ft.across(name, segments(found), group="gap", region="air", mirrored=True))
    return features


def _numbered_parts(design: SlabDesign, outline: shapely.Geometry) -> list[tuple[int, shapely.Geometry]]:
    """The parts of the slab that hang together, each with the number of the first piece drawn in it:
    [(number, part), ...] in that order. outline: the slab without holes (design.region())."""
    drawn = [piece.region() for piece in design.pieces]
    parts = [
        (min(i for i, piece in enumerate(drawn) if part.intersects(piece)), part) for part in shapely.get_parts(outline)
    ]
    return sorted(parts, key=lambda numbered: numbered[0])


def _slot_features(
    design: SlabDesign,
    outline: shapely.Geometry,
    holes: Sequence[shapely.Polygon],
    cut: Sequence[str],
    core: Sequence[tuple[Sequence[float | None], Sequence[float | None]]] | None,
    limit: float,
    z: float,
    ends: Sequence[tuple[int, float]],
) -> list[ft.Feature]:
    """The slots: air inside one piece of the slab that is narrower than `limit` and at least SLOT times as long as
    it is wide. The gap of a zipper whose beams are joined at their ends (one long hole), the slit between the
    teeth of a sliced beam, a notch in the outline. An ordinary hole is no slot: it is about as long as wide.

    Each slot gets a feature in the group "gap": probe lines straight across it wherever it is at most 1.5 times
    its least width, about two widths apart (in the core, if there is one), as for the gap between two pieces. A
    slot that a mirror plane runs along is probed from the plane to its wall, as half of it. Air narrower than
    MIN_SLOT is left out: where two walls meet at a sharp angle the air has no least width.

    outline: the slab without holes; holes: the holes' regions; ends: [(axis index, coordinate)] of the walls
    where the slab continues. How the narrow air is found: growing the silicon by half the limit and shrinking it
    again closes every passage narrower than the limit; what that adds to the silicon is the narrow air.
    """
    silicon = outline.difference(shapely.union_all(holes)) if holes else outline
    closed = silicon.buffer(limit / 2, quad_segs=16).buffer(-limit / 2, quad_segs=16)
    wall = silicon.boundary
    shapely.prepare(wall)
    pieces = _numbered_parts(design, outline)
    hole_tree = STRtree(holes) if holes else None
    symmetric = max(design.tolerance, ON_PLANE)
    modelled = [a for a, axis in enumerate("xy") if axis in cut]
    features = []
    for narrow in shapely.get_parts(closed.difference(silicon)):
        # not the slivers that growing and shrinking leaves along curved walls
        if narrow.geom_type != "Polygon" or narrow.buffer(-0.002).is_empty:
            continue
        # an ordinary hole, decided quickly: a shape without dents that is not SLOT times as long as wide
        if narrow.convex_hull.area < 1.01 * narrow.area:
            box_corners = shapely.get_coordinates(shapely.oriented_envelope(narrow))
            if narrow.length / 2 < SLOT * np.linalg.norm(np.diff(box_corners[:3], axis=0), axis=1).min():
                continue
        inside = [number for number, part in pieces if part.distance(narrow) < 1e-6]
        if len(inside) != 1:
            continue  # between two pieces: _gap_features
        # points on its walls, each with the direction into the slot, and from each the line straight across
        starts, normals, spacing = [], [], []
        narrow = shapely.geometry.polygon.orient(narrow, 1.0)  # the slot on the left of each ring
        for ring in (narrow.exterior, *narrow.interiors):
            corners = shapely.get_coordinates(shapely.segmentize(ring, SLOT_SAMPLE))
            along = np.diff(corners, axis=0)
            length = np.linalg.norm(along, axis=1)
            keep = length > 1e-9
            starts.append(((corners[:-1] + corners[1:]) / 2)[keep])
            normals.append((np.column_stack([-along[:, 1], along[:, 0]])[keep] / length[keep, None]))
            spacing.append(length[keep])
        starts, normals, spacing = np.concatenate(starts), np.concatenate(normals), np.concatenate(spacing)
        on_wall = shapely.dwithin(shapely.points(starts), wall, 1e-6)  # not on the round end the closing made
        starts, normals, spacing = starts[on_wall], normals[on_wall], spacing[on_wall]
        rays = shapely.linestrings(np.stack([starts + 1e-7 * normals, starts + limit * normals], axis=1))
        across = shapely.intersection(rays, narrow)
        several = np.flatnonzero(shapely.get_num_geometries(across) > 1)
        for i in several:  # a ray that leaves the slot and enters it again: its first stretch
            across[i] = min(shapely.get_parts(across[i]), key=lambda part: part.distance(shapely.Point(starts[i])))
        index = np.flatnonzero((shapely.get_type_id(across) == 1) & (shapely.get_num_coordinates(across) == 2))
        if not len(index):
            continue
        line_ends = shapely.get_coordinates(across[index]).reshape(-1, 2, 2)
        widths = np.linalg.norm(line_ends[:, 1] - line_ends[:, 0], axis=1)
        real = shapely.dwithin(shapely.points(line_ends[:, 1]), wall, 1e-6) & (widths >= MIN_SLOT)  # wall to wall
        index, line_ends, widths = index[real], line_ends[real], widths[real]
        if not len(index):
            continue
        width = widths.min()
        narrowest = widths < 1.5 * width
        if not (width < limit and spacing[index[narrowest]].sum() / 2 >= SLOT * width):  # two walls: half
            continue

        # Lines about two widths apart, the narrowest first; whole in the model, or cut in half by a mirror plane.
        step, whole, half, middles = max(2 * width, 0.1), [], [], np.empty((0, 2))
        for start, end in line_ends[narrowest][np.argsort(widths[narrowest], kind="stable")]:
            middle = (start + end) / 2
            if (
                not _in_core((*middle, *middle), core)
                or any(abs(start[a] - at) < 1e-9 and abs(end[a] - at) < 1e-9 for a, at in ends)
                or (len(middles) and np.linalg.norm(middles - middle, axis=1).min() < step / 2)
            ):
                continue
            outside = [a for a in modelled if min(start[a], end[a]) < -ON_PLANE]
            if not outside:
                whole.append((start, end))
            elif len(outside) == 1 and abs(start[outside[0]] + end[outside[0]]) < symmetric:
                far = start if start[outside[0]] > 0 else end
                if any(far[a] < -ON_PLANE for a in modelled):
                    continue
                half.append((np.where(np.arange(2) == outside[0], 0.0, far), far))
            else:
                continue
            middles = np.vstack([middles, middle])
        in_hole = hole_tree.query(narrow.representative_point(), predicate="within") if holes else []
        name = f"slot, hole {int(in_hole[0])}" if len(in_hole) else f"slot in piece {inside[0]}"
        for found, label, mirrored in ((whole, "", False), (half, ", from its mirror plane" if whole else "", True)):
            if found:
                lines = [tuple((*p, z) for p in _off_planes(a, b, cut)) for a, b in found]
                features.append(ft.across(name + label, lines, group="gap", region="air", mirrored=mirrored))
    return features
