"""Automatic thin-feature detection: where a structure is thin, found from its CAD faces.

Two faces of the same region that are closer together than the region's elements could resolve make a thin
feature: a web between two holes, a slot, a tether, the slab against its mirror plane. Each pair becomes an
`across` feature in the group "auto", whose segment joins the closest points of the two faces through the region.
A pair with a mirror or periodic face is half of the feature (mirrored=True), as for a declared one.

EXPERIMENTAL (phofo_sim/experimental), and used by hand: ``add_features(structure, "smoke")`` appends the detected
features that are not declared already (`new_features`) to ``structure.features``. ``Structure.mesh`` then refines
and measures them as it does every feature, and the report lists them in the group "auto". A structure that is
meshed without that call is meshed with its declared features only.

How the pairs are found: a coarse netgen surface mesh samples every face; for each region, cheap tests on bounding
boxes and on the nearest samples leave the pairs of faces that could face each other through the region closer
than its limit; OCC's exact distance confirms each pair that is left; and the segment between the closest points
must stay inside the region, clear of its other faces. The cheap tests are meant to leave out only pairs that the
exact ones would reject (VALIDATION.md, "Thin-feature detection"). The steps are described beside the code.

Faces between two regions of the same material (si and si_pml, air and an air PML) are not walls: the material
goes on across them. The air is searched less far than its own element size would ask: a gap is meshed from its
solid walls, so only a narrow one can be under-resolved (`detected_features`).

Not detected: a ``Model.from_mesh`` (no CAD faces), PML regions (their layers are counted instead), faces named
"outer", and the width of a hole whose wall is one face (a cylinder) or one surface split by a mirror or periodic
face: its two sides are the same face, or faces that touch. Declare a hole's outline (``ps.features.perimeter``).
Detection is a safety net: it finds what is thin, not what the physics depends on, so declared features stay.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np

from ..mesh.meshing import region_sizes
from ..model import features as ft
from ..model.symmetry import lattice_shifts

if TYPE_CHECKING:
    from collections.abc import Collection, Iterable, Mapping, Sequence
    from typing import Any

    from netgen.occ import Face, Solid
    from numpy.typing import ArrayLike
    from scipy.spatial import cKDTree

    from ..mesh.meshing import MeshSettings
    from ..model.structure import Structure
    from ..model.symmetry import MirrorPlane


def add_features(structure: Structure, preset: str = "smoke", **overrides: Any) -> list[ft.Feature]:
    """The thin features that the declarations of a structure miss, found and appended to its features.

    Every feature added is refined in that one mesh, also where the declared features resolve it already. Refining
    only those that come out below target would take a second mesh, for a few % fewer elements (smoke: none on a
    nanobeam cell, 3% on a rounded snowflake cell, 8% on a sharp one).

    Parameters
    ----------
    structure : Structure
        The structure. The features found are appended to ``structure.features``.
    preset : {"smoke", "medium", "fine"}, default "smoke"
        The mesh preset the structure will be meshed with, as for ``Structure.mesh``: what counts as thin depends
        on the element sizes the settings give.
    **overrides
        Mesh settings that replace the preset's, as for ``Structure.mesh``.

    Returns
    -------
    list of Feature
        The features added, in the group "auto"; empty when the declarations cover everything thin.

    Examples
    --------
    >>> from phofo_sim.experimental import detect
    >>> detect.add_features(structure, "smoke")
    >>> model = structure.mesh("smoke")        # as usual: the report lists the added features as "auto"
    """
    settings = structure.mesh_settings(preset, **overrides)
    added = new_features(structure.features, detected_features(structure, settings))
    structure.features.extend(added)
    return added


GROUP = "auto"
# a pair counts if it is thinner than REACH * target * region element size (see `candidates`)
REACH = 1.0
# µm: the largest spacing of the surface samples
MAX_SAMPLE = 0.05
# the samples near the closest pair are densified to the distance / DENSE
DENSE = 30
# µm: a point this close to a solid counts as in it (OCC gives a point within a face's tolerance, up to about
# 1e-4 µm after booleans, its distance to the face, not 0)
ON_SOLID = 1e-3
# where a segment is checked to run through its region, as shares of its length
INSIDE_SAMPLES = (0.05, 0.2, 0.35, 0.65, 0.8, 0.95)
# the ends of a segment are checked this share of its length inside it (_clearance)
END_INSET = 0.05
# a segment may leave or reach a wall up to about 15° beyond tangent and still face it (_facing)
FACING = 0.25
# wall samples asked first for a point's clearance (_WallSamples.clearance)
FIRST_NEIGHBOURS = 8
# a wall whose normal near a segment's end is within 30° of the segment lies behind the end (_WallSamples.behind);
# a real corner of the geometry turns 60° or more
BEHIND = np.cos(np.radians(30))
# the middle of a segment must be this share of its length away from the region's other faces
INTERIOR = 0.1


@dataclass
class ThinPair:
    """Two faces of a region that are close together.

    Parameters
    ----------
    region : str
        The region the two faces are faces of.
    faces : (int, int)
        The numbers of the two faces (netgen's, from 1).
    names : (str or None, str or None)
        The names of the two faces; None or "default" for a face without a name of its own.
    start : ndarray of float, shape (3,)
        The closest point on the first face, in µm.
    end : ndarray of float, shape (3,)
        The closest point on the second face, in µm.
    distance : float
        The exact distance between the two faces, in µm.
    half : bool
        Whether one face is a mirror or periodic face (then the pair is half of the feature).
    """

    region: str
    faces: tuple[int, int]
    names: tuple[str | None, str | None]
    start: np.ndarray
    end: np.ndarray
    distance: float
    half: bool

    @property
    def length(self) -> float:
        """The real size of the feature: twice the distance for a half."""
        return self.distance * (2 if self.half else 1)

    def feature(self) -> ft.Feature:
        """The pair as an `across` feature in the group "auto".

        Returns
        -------
        Feature
            A feature in the pair's region whose one segment runs from `start` to `end`, mirrored for a half. Its
            name gives the region, the length in nm and the two faces (by number where a face has no name).
        """
        names = [
            name if name and name != "default" else f"face {number}" for name, number in zip(self.names, self.faces)
        ]
        return ft.across(
            f"auto: {self.region}, {self.length * 1e3:.0f} nm, {names[0]} to {names[1]}",
            [(tuple(self.start), tuple(self.end))],
            group=GROUP,
            region=self.region,
            mirrored=self.half,
        )


def detected_features(structure: Structure, settings: MeshSettings) -> list[ft.Feature]:
    """The thin features of a structure for one mesh preset.

    Cached on the structure (the geometry is not expected to change after it is built).

    Parameters
    ----------
    structure : Structure
        The structure, with its geometry.
    settings : MeshSettings
        The mesh settings the structure will be meshed with (``structure.mesh_settings(preset)``).

    Returns
    -------
    list of Feature
        The features, in the group "auto"; empty for a structure without a geometry.
    """
    if structure.geometry is None:
        return []
    target = settings.target(ft.Feature("probe", "across", GROUP, [((0, 0, 0), (1, 0, 0))]))
    sizes = region_sizes(structure, settings)
    limits = {r: REACH * target * size for r, size in sizes.items() if r not in structure.pml_regions}
    # A gap in the air is meshed from its walls, faces of a solid with the solid's element size h, and the size
    # grows by `grading` per unit distance: a gap of width w gets about w / (h + grading w / 2) elements, its target
    # without help once w > target h / (1 - grading target / 2). The air is searched no further than that (357 nm
    # instead of 1.2 µm at smoke: a third of the detection time of a C-hole cell, VALIDATION.md).
    roles = structure.roles()
    solid = [sizes[r] for r in limits if roles[r] == "solid"]
    if solid and settings.grading * target < 2:
        widest = REACH * target * min(solid) / (1 - settings.grading * target / 2)
        limits = {r: min(limit, widest) if roles[r] == "air" else limit for r, limit in limits.items()}
    pairs = thin_pairs(structure, limits)
    features, seen = [], set()
    for pair in pairs:  # one per pair of faces: its periodic images are the same feature
        key = (pair.region, frozenset(pair.faces), round(pair.length, 6))
        if pair.region in limits and pair.length < limits[pair.region] and key not in seen:
            seen.add(key)
            features.append(pair.feature())
    return features


def new_features(declared: Sequence[ft.Feature], detected: Iterable[ft.Feature]) -> list[ft.Feature]:
    """The detected features that no declared feature already measures, one per place.

    A detected feature is the same as a declared `across` feature when both are in the same region, about as long
    (within 10%), and parallel, with middles less than 1.5 lengths apart (the detector may pick another height along
    a vertical wall, say); or the same as a declared whole-region thickness of its region of the same length (within
    5%). Detected features that are the same as each other in that sense (a web found from both of its tip faces)
    are kept once.

    Parameters
    ----------
    declared : sequence of Feature
        The declared features of the structure.
    detected : iterable of Feature
        The detected features (`detected_features`).

    Returns
    -------
    list of Feature
        The detected features that are kept, in the order they were given.
    """
    kept = []
    for feature in detected:
        if any(_same(feature, other) for other in declared if other.kind == "across"):
            continue
        if any(_same(feature, other) for other in kept):
            continue
        kept.append(feature)
    return kept


def _same(feature: ft.Feature, other: ft.Feature) -> bool:
    if other.region != feature.region:
        return False
    if other.whole_region:
        return abs(other.length / feature.length - 1) < 0.05
    if abs(other.length / feature.length - 1) > 0.1:
        return False
    start, end = (np.asarray(p, float) for p in feature.segments[0])
    direction, middle = (end - start) / np.linalg.norm(end - start), (start + end) / 2
    for a, b in other.segments:
        a, b = np.asarray(a, float), np.asarray(b, float)
        along = (b - a) / np.linalg.norm(b - a)
        if abs(np.dot(along, direction)) > 0.95 and _point_to_segment(middle, a, b) < 1.5 * feature.length:
            return True
    return False


def _point_to_segment(point: np.ndarray, a: ArrayLike, b: ArrayLike) -> float:
    a, b = np.asarray(a, float), np.asarray(b, float)
    along = b - a
    s = np.clip(np.dot(point - a, along) / max(np.dot(along, along), 1e-30), 0, 1)
    return float(np.linalg.norm(point - (a + s * along)))


# ---------------------------------------------------------------------------------------------- finding pairs


def thin_pairs(structure: Structure, limit: float | dict[str, float]) -> list[ThinPair]:
    """Every pair of faces of a region (not PML) closer than its limit, with the closest points.

    Each region is searched only as far as its own limit: searching the silicon as far as the coarse air's limit
    multiplied the pairs to check. Cached on the structure, for the largest limits asked so far.

    Parameters
    ----------
    structure : Structure
        The structure, with its geometry.
    limit : float or dict of str to float
        The limit in µm, for the real size (twice the distance for a half): one value for every region, or
        ``{region: limit}`` (a region left out is not searched).

    Returns
    -------
    list of ThinPair
        The pairs, each with its closest points and exact distance.
    """
    limits = _limits(structure, limit)
    cache = getattr(structure, "_thin_pairs", None)
    if cache is not None and all(cache[0].get(r, 0.0) >= value for r, value in limits.items()):
        return [pair for pair in cache[1] if pair.length < limits.get(pair.region, 0.0)]
    pairs = _find_pairs(structure, limits)
    structure._thin_pairs = (limits, pairs)
    return pairs


def _limits(structure: Structure, limit: float | dict[str, float]) -> dict[str, float]:
    """{region: limit} from one value for every region or a dict."""
    if isinstance(limit, dict):
        return {region: float(value) for region, value in limit.items()}
    return {region: float(limit) for region in structure.materials}


def _find_pairs(structure: Structure, limits: dict[str, float]) -> list[ThinPair]:
    from netgen.meshing import MeshingParameters, MeshingStep
    from netgen.occ import OCCGeometry
    from scipy.spatial import cKDTree

    limit = max(limits.values(), default=0.0)
    if limit <= 0:
        return []
    geometry = OCCGeometry(structure.geometry)
    faces = list(geometry.faces)  # netgen's face numbering: face descriptor i is faces[i - 1]
    domains = list(geometry.solids)  # and domain i is domains[i - 1] (a surface mesh has no region names)
    spacing = min(MAX_SAMPLE, limit / 4)
    ngmesh = geometry.GenerateMesh(mp=MeshingParameters(maxh=spacing), perfstepsend=MeshingStep.MESHSURFACE)
    points = np.array(ngmesh.Coordinates())
    triangles = {}
    for element in ngmesh.Elements2D():
        triangles.setdefault(element.index, []).append([v.nr - 1 for v in element.vertices])
    triangles = {index: np.array(t) for index, t in triangles.items()}
    sampled = {index: _triangle_samples(points, t) for index, t in triangles.items()}
    samples = {index: s for index, (s, _) in sampled.items()}
    normals = {index: n for index, (_, n) in sampled.items()}
    trees = {index: cKDTree(s) for index, s in samples.items()}

    pml = structure.pml_regions
    regions = {}  # region -> face numbers around it
    transparent = set()  # faces between two regions of the same material (si and si_pml): the material goes on
    inward = {}  # (face, region) -> +1 or -1: the sign that turns the face's sample normals into the region
    boundary = {}  # region -> the faces with it on one side only: its closed boundary, for the inside test
    for number in triangles:
        descriptor = ngmesh.FaceDescriptor(number)
        sides = [domains[d - 1].name for d in (descriptor.domin, descriptor.domout) if d]
        for region in set(sides):
            if sides.count(region) == 1:
                boundary.setdefault(region, []).append(number)
        if descriptor.bcname == "outer":
            continue
        if descriptor.domin and descriptor.domout:
            sides = [domains[d - 1].name for d in (descriptor.domin, descriptor.domout)]
            if all(r in structure.materials for r in sides) and len({structure.materials[r].name for r in sides}) == 1:
                transparent.add(number)
        for domain, side in ((descriptor.domin, -1), (descriptor.domout, 1)):
            if domain:
                region = domains[domain - 1].name
                if region not in pml:
                    regions.setdefault(region, []).append(number)
                    # the normals times this point into the region; 0 for a face with the region on both sides
                    inward[number, region] = 0 if (number, region) in inward else side
    solids = {}  # region -> [(solid, bounding box low, high)]
    for solid in domains:
        solids.setdefault(solid.name, []).append((solid, *_box(solid)))
    flat = {number for number in triangles if _is_flat(faces[number - 1], points[triangles[number]])}
    for region, numbers in boundary.items():  # the fast inside test goes with the region's solids
        if region in solids:
            solids[region] = _Solids(solids[region], _Inside(numbers, triangles, points, spacing, flat))
    names = {number: faces[number - 1].name for number in triangles}

    shifts = [np.zeros(3)] + lattice_shifts(structure.lattice.values())  # this cell first, then its neighbours
    moved = _Moved(faces, shifts)
    found, windows = [], {}  # windows: the samples of each face, sorted (_nearest)
    for region, numbers in regions.items():
        limit = limits.get(region, 0.0)
        if limit <= 0:
            continue
        # Periodic faces are not walls: the region goes on beyond them, so a face pairs with the periodic images of
        # the others instead. Mirror faces pair (the feature is then half), but are not walls either.
        faces_of = [n for n in numbers if not _is_periodic(names[n]) and n not in transparent]
        walls = [n for n in faces_of if not _is_mirror(names[n])]
        near_walls = _WallSamples(walls, samples, shifts, moved, normals)
        near_walls.spacing = spacing
        numbers = np.array(faces_of, dtype=int)
        for i, a in enumerate(faces_of):
            into_a = normals[a] * inward[a, region]
            probes = _probes(samples[a], into_a, moved.box(a, np.zeros(3)))
            for shift in shifts:
                # every face from a on at once: only those whose box comes within the limit, and that a could face
                # through the region, go on (Python loops over all faces made detection quadratic in their number)
                lows, highs = moved.lows[numbers[i:] - 1] + shift, moved.highs[numbers[i:] - 1] + shift
                close = np.flatnonzero(_box_gaps(moved.box(a, 0 * shift), lows, highs) <= limit)
                close = close[_may_face(*probes, lows[close], highs[close])]
                for b in numbers[i:][close]:
                    b = int(b)
                    if a == b and not _first_half(shift):
                        continue  # a face against itself: unshifted is no pair, and -shift repeats +shift
                    facing = (normals[a] * inward[a, region], normals[b] * inward[b, region])
                    pair = _pair(
                        a, b, shift, region, moved, names, samples, trees, triangles, points, solids, walls, limit,
                        spacing, structure.mirrors, near_walls, facing, windows,
                    )  # fmt: skip
                    if pair is not None:
                        found.append(pair)
    return found


def _pair(
    a: int,
    b: int,
    shift: np.ndarray,
    region: str,
    moved: _Moved,
    names: dict[int, str | None],
    samples: dict[int, np.ndarray],
    trees: dict[int, cKDTree],
    triangles: dict[int, np.ndarray],
    points: np.ndarray,
    solids: dict[str, list[tuple[Solid, np.ndarray, np.ndarray]]],
    walls: list[int],
    limit: float,
    spacing: float,
    mirrors: Mapping[str, MirrorPlane],
    near_walls: _WallSamples,
    facing: tuple[np.ndarray, np.ndarray] | None = None,
    windows: dict[int, tuple[int, np.ndarray, np.ndarray]] | None = None,
) -> ThinPair | None:
    """The ThinPair of face a and face b moved by `shift`, or None if they are not a thin feature of the region.
    facing: the normals of a's and b's samples, turned into the region (zero where the region is on both sides)."""
    half = _is_mirror(names[a]) or _is_mirror(names[b])
    if _is_mirror(names[a]) and _is_mirror(names[b]):
        return None  # two mirror faces: a size of the whole model, not a feature
    reach = limit / (2 if half else 1)
    windows = {} if windows is None else windows
    if _box_gap(moved.box(a, 0 * shift), moved.box(b, shift)) > reach:
        return None
    if moved.touch(a, b, shift):
        return None  # a shared vertex: the faces touch (OCC's exact distance would be 0, and can be slow)
    gap, nearest = _nearest(samples, a, shift, trees[b], reach + 2 * spacing, windows)
    if not np.isfinite(gap).any():
        return None
    if facing is not None and not _facing(samples, a, b, shift, gap, nearest, facing):
        return None  # no close samples face each other across the region: walls of two holes, say
    if not _may_have_room(samples, a, b, shift, gap, nearest, spacing, near_walls, moved):
        return None  # no tie could have the room _ranked_candidates asks for: decided without the exact distance
    distance = moved.face(a, 0 * shift).Distance(moved.face(b, shift))
    if distance < 1e-6 or distance > reach:
        return None  # touching faces, or not close enough
    # Faces that are parallel along some direction have many closest pairs (vertical hole walls: one at every
    # height, two flat tips: one at every point). Try the nearly closest samples from the most interior one (by the
    # samples of the other walls, a cheap estimate) and keep the first whose exact clearance is enough.
    best = None
    for k in _ranked_candidates(samples, a, b, shift, gap, nearest, distance, spacing, near_walls, moved):
        start, end = _closest_points(
            points, triangles[a], triangles[b], samples[a][k], samples[b][nearest[k]], distance, spacing, shift
        )
        clearance = _clearance(start, end, region, solids, moved, walls, distance, (a, b), near_walls)
        if clearance is not None and clearance > INTERIOR * distance:
            if _continued_closer(start, end, a, b, shift, moved, distance):
                continue
            best = (clearance, start, end)
            break
    if best is None:
        return None
    for name in names[a], names[b]:  # a half feature leaves its mirror plane at right angles, not along it
        if _is_mirror(name):
            direction = (best[2] - best[1]) / distance
            if abs(np.dot(direction, mirrors[name[len("sym_") :]].normal)) < 0.9:
                return None
    return ThinPair(region, (a, b), (names[a], names[b]), best[1], best[2], float(distance), half)


CLOSER = 0.01  # a face's continuation across a periodic face that is this share nearer than the pair's distance
# makes the pair a cut, not a feature (_continued_closer)


def _continued_closer(
    start: np.ndarray, end: np.ndarray, a: int, b: int, shift: np.ndarray, moved: _Moved, distance: float
) -> bool:
    """Whether an end of the segment lies where its face is cut by a periodic face, and the face's continuation
    beyond the cut (moved.continuations: the same surface in the neighbouring image) comes nearer the other end
    than the pair's distance. Then the closest points lie on the cut, not on the surface, and the pair is no
    feature: the slab's top face in the next cell is nearest a C-hole's pad wall at its cut edge, while the top
    face itself runs on to the pad (they touch). A feature that crosses a periodic face has its ends inside its
    faces, or at a real corner such as a tip split by the cut, whose other half is no nearer."""
    from netgen.occ import Pnt, Vertex

    tolerance = max(ON_SOLID, 0.01 * distance)  # the ends come from the surface triangles: about 1 nm off a curve
    zero = np.zeros(3)
    for point, other, number, by, others in (
        (end, start, b, shift, moved.continuations(a)),
        (start, end, a, zero, moved.continuations(b, shift)),
    ):
        own = (number, _key(by))
        here = Vertex(Pnt(*map(float, point)))
        there = Vertex(Pnt(*map(float, other)))
        for face, key in moved.continuations(number, by):
            if (face, key) == own or (face, key) in others:  # the other end's own surface is near it anyway
                continue
            low, high = moved.box(face, np.asarray(key))
            if np.any(point < low - tolerance) or np.any(point > high + tolerance):
                continue
            continued = moved.face(face, np.asarray(key))
            if continued.Distance(here) > tolerance:
                continue  # the end is not on the cut: a feature may well have its surface nearer elsewhere
            if continued.Distance(there) < (1 - CLOSER) * distance:
                return True
    return False


def _nearest(
    samples: dict[int, np.ndarray],
    a: int,
    shift: np.ndarray,
    tree: cKDTree,
    bound: float,
    windows: dict[int, tuple[int, np.ndarray, np.ndarray]],
) -> tuple[np.ndarray, np.ndarray]:
    """tree.query(samples[a] - shift, distance_upper_bound=bound), asking the tree only for the samples within
    `bound` of the box of its points: the others have no neighbour that near (gap inf, nearest tree.n, as cKDTree
    gives). The samples of a are sorted once along their longest extent (windows: a cache), so that a pair finds
    its few candidates without a pass over all of them (the top face of a long slab has tens of thousands)."""
    if a not in windows:
        axis = int(np.argmax(np.ptp(samples[a], axis=0))) if len(samples[a]) else 0
        order = np.argsort(samples[a][:, axis], kind="stable")
        windows[a] = (axis, order, samples[a][order, axis])
    axis, order, keys = windows[a]
    gap = np.full(len(samples[a]), np.inf)
    nearest = np.full(len(samples[a]), tree.n, dtype=np.intp)
    margin = 1e-9 + bound  # a little wider than the box test below: a superset of its points
    first = np.searchsorted(keys, tree.mins[axis] - margin + shift[axis], "left")
    last = np.searchsorted(keys, tree.maxes[axis] + margin + shift[axis], "right")
    window = order[first:last]
    points = samples[a][window] - shift
    near = window[np.all((points >= tree.mins - bound) & (points <= tree.maxes + bound), axis=1)]
    if len(near):
        gap[near], nearest[near] = tree.query(samples[a][near] - shift, distance_upper_bound=bound)
    return gap, nearest


def _first_half(shift: np.ndarray) -> bool:
    """True for one of each pair (shift, -shift), False for the zero shift."""
    nonzero = shift[np.abs(shift) > 1e-12]
    return bool(len(nonzero)) and nonzero[0] > 0


PROBES = 256  # at most this many of a face's samples test which boxes it may face (_may_face)


def _probes(
    points: np.ndarray, normals: np.ndarray, box: tuple[np.ndarray, np.ndarray]
) -> tuple[np.ndarray, np.ndarray, tuple[np.ndarray, np.ndarray] | None]:
    """What _may_face tests a face with: (points, normals, box). At most PROBES of its samples and their normals
    (into the region), evenly through its samples; for a plane face one of them, and its box (all its points lie in
    one plane with one normal, and the box bounds how far they are from a corner)."""
    if len(normals) and np.allclose(normals, normals[0], atol=1e-9):
        return points[:1], normals[:1], box
    step = max(1, int(np.ceil(len(points) / PROBES)))
    return points[::step], normals[::step], None


def _corners(lows: np.ndarray, highs: np.ndarray) -> np.ndarray:
    """The eight corners of each box: (boxes, 8, 3)."""
    choose = np.array([[i >> 2 & 1, i >> 1 & 1, i & 1] for i in range(8)], dtype=bool)
    return np.where(choose[None, :, :], highs[:, None, :], lows[:, None, :])


def _may_face(
    points: np.ndarray,
    normals: np.ndarray,
    plane_box: tuple[np.ndarray, np.ndarray] | None,
    lows: np.ndarray,
    highs: np.ndarray,
) -> np.ndarray:
    """For each box (lows[k], highs[k]), whether some point q in it could be faced from the face: the segment from
    one of its sample points p leaves the face into the region, n·(q - p) > -FACING |q - p| (as _facing asks of a
    pair). The q that cannot is a convex cone, so a box is in it when its eight corners are: the corners decide
    exactly for the probes. A plane face (plane_box given) has one plane and normal, and |q - p| is at most the
    distance from q to the farthest corner of its box, so the test with that margin keeps every box that any of
    its points could face. Normals of zero (the region on both sides of the face) face everything."""
    if not len(lows):
        return np.zeros(0, dtype=bool)
    if not np.any(normals):
        return np.ones(len(lows), dtype=bool)
    corners = _corners(lows, highs)
    along = corners[None, :, :, :] - points[:, None, None, :]  # (probes, boxes, 8, 3)
    dots = np.einsum("pbcd,pd->pbc", along, normals)
    if plane_box is None:
        reach = np.linalg.norm(along, axis=3)
    else:
        own = _corners(plane_box[0][None, :], plane_box[1][None, :])[0]  # (8, 3)
        reach = np.max(np.linalg.norm(corners[:, :, None, :] - own[None, None, :, :], axis=3), axis=2)[None]
    return np.any(dots > -FACING * reach, axis=(0, 2))


def _facing(
    samples: dict[int, np.ndarray],
    a: int,
    b: int,
    shift: np.ndarray,
    gap: np.ndarray,
    nearest: np.ndarray,
    facing: tuple[np.ndarray, np.ndarray],
) -> bool:
    """Whether some close pair of samples (a's sample and its nearest on b) faces each other through the region:
    the segment from a to b leaves a into the region and reaches b from inside it, to within FACING. Two faces that
    are close but with the region on their far sides (the walls of two neighbouring holes, with silicon between
    them, for the air) are no feature of it, and are left before OCC's exact distance, which is the slow part."""
    close = np.flatnonzero(np.isfinite(gap))
    along = samples[b][nearest[close]] + shift - samples[a][close]
    length = np.linalg.norm(along, axis=1)
    out_of_a = np.einsum("ij,ij->i", along, facing[0][close])
    into_b = -np.einsum("ij,ij->i", along, facing[1][nearest[close]])
    return bool(np.any((out_of_a > -FACING * length) & (into_b > -FACING * length)))


def _may_have_room(
    samples: dict[int, np.ndarray],
    a: int,
    b: int,
    shift: np.ndarray,
    gap: np.ndarray,
    nearest: np.ndarray,
    spacing: float,
    near_walls: _WallSamples,
    moved: _Moved,
) -> bool:
    """Whether _ranked_candidates could choose a sample, decided from the samples alone, before OCC's exact distance
    (the slow part: about 1 ms a pair, and most pairs that get that far have no room). The closest samples are at
    least as far apart as the faces (the exact distance d is at most their gap), and at most 2 sample spacings
    farther. So the ties taken with the samples' gap are a superset of those taken with d, and the room they need
    is at least INTERIOR (gap - 2 spacing): if none of them has it, at its middle and both ends as
    _ranked_candidates measures it, none would have it with d either."""
    estimate = float(np.min(gap))
    tolerance = max(0.02 * estimate, 0.2 * spacing)
    ties = np.flatnonzero(np.isfinite(gap) & (gap <= estimate + tolerance))
    starts, ends = samples[a][ties], samples[b][nearest[ties]] + shift
    need = INTERIOR * max(0.0, estimate - 2 * spacing)
    keep = near_walls.has_room((starts + ends) / 2, need)
    if not np.any(keep):
        return False
    ties, starts, ends = ties[keep], starts[keep], ends[keep]
    return bool(np.any(_ends_room(near_walls, moved, a, b, shift, ties, nearest[ties], starts, ends, need) > need))


def _ends_room(
    near_walls: _WallSamples,
    moved: _Moved,
    a: int,
    b: int,
    shift: np.ndarray,
    at_a: np.ndarray,
    at_b: np.ndarray,
    starts: np.ndarray,
    ends: np.ndarray,
    need: float,
) -> np.ndarray:
    """The room at both ends of each tie (samples at_a of face a, at_b of face b): the lesser of their clearances
    from the walls that are not their own surface (near_walls.own), and, where that is not above `need`, from the
    walls that do not lie behind the end either, as _clearance counts them. Where an arm ends in a semicircle of
    two quarter arcs, the closest point of a tip lies on the edge between them, so the other quarter touches the
    end's samples: without leaving it out here, the web between two tips was dropped before the exact check
    (Chen 2026 cavity: 5 of about 180 tip-to-tip webs found)."""
    room = np.minimum(near_walls.own(a)[at_a], near_walls.own(b, shift)[at_b])
    short = np.flatnonzero(room <= need)
    if not len(short):
        return room
    direction = ends[short] - starts[short]
    direction /= np.maximum(np.linalg.norm(direction, axis=1), 1e-30)[:, None]
    start = near_walls.own(a)[at_a[short]]
    end = near_walls.own(b, shift)[at_b[short]]
    redo = np.flatnonzero(start <= need)
    if len(redo):
        start[redo] = near_walls.ahead(starts[short][redo], direction[redo], moved.continuations(a))
    redo = np.flatnonzero((end <= need) & (start > need))  # where the start has no room, the end does not matter
    if len(redo):
        end[redo] = near_walls.ahead(ends[short][redo], direction[redo], moved.continuations(b, shift))
    room[short] = np.minimum(start, end)
    return room


def _ranked_candidates(
    samples: dict[int, np.ndarray],
    a: int,
    b: int,
    shift: np.ndarray,
    gap: np.ndarray,
    nearest: np.ndarray,
    distance: float,
    spacing: float,
    near_walls: _WallSamples,
    moved: _Moved,
    tries: int = 4,
) -> list[int]:
    """Sample numbers of face a whose gap to face b is within 2% (or a fifth of a sample spacing) of the closest,
    most interior first (by `near_walls`), at most `tries`, each at least a fifth of the distance from those
    before it."""
    tolerance = max(0.02 * distance, 0.2 * spacing)
    ties = np.flatnonzero(np.isfinite(gap) & (gap <= np.min(gap) + tolerance))
    starts, ends = samples[a][ties], samples[b][nearest[ties]] + shift
    # The room is the least of three clearances; the middles' needs no skip list, so it goes first, and the ends
    # are only asked for the ties whose middle has room (the same choice, at a fraction of the cost: most pairs
    # have none).
    room = near_walls.clearance((starts + ends) / 2, set())
    keep = np.flatnonzero(room > INTERIOR * distance)
    if not len(keep):
        return []
    ties, starts, ends, room = ties[keep], starts[keep], ends[keep], room[keep]
    room = np.minimum(
        room, _ends_room(near_walls, moved, a, b, shift, ties, nearest[ties], starts, ends, INTERIOR * distance)
    )
    chosen = []
    for i in np.argsort(-room):
        if room[i] <= INTERIOR * distance:
            break  # the samples are on the walls, so this overestimates the clearance: the exact one is less
        k = int(ties[i])
        if all(np.linalg.norm(samples[a][k] - samples[a][c]) > distance / 5 for c in chosen):
            chosen.append(k)
            if len(chosen) == tries:
                break
    return chosen


class _WallSamples:
    """The surface samples of a region's walls and their periodic images, for a quick estimate of how far a point
    is from the walls."""

    def __init__(
        self,
        walls: list[int],
        samples: dict[int, np.ndarray],
        shifts: list[np.ndarray],
        moved: _Moved,
        normals: dict[int, np.ndarray] | None = None,
    ) -> None:
        from scipy.spatial import cKDTree

        blocks, labels, directions, self.number = [], [], [], {}  # number: (face, shift key) -> integer label
        for n in walls:
            for shift in shifts:
                label = self.number.setdefault((n, _key(shift)), len(self.number))
                blocks.append(samples[n] + shift)
                labels.append(np.full(len(samples[n]), label))
                directions.append(normals[n] if normals is not None else np.zeros_like(samples[n]))
        self.tree = cKDTree(np.concatenate(blocks)) if blocks else None
        self.labels = np.concatenate(labels) if blocks else np.empty(0, dtype=int)
        self.normals = np.concatenate(directions) if blocks else np.empty((0, 3))
        self.wall = {label: key for key, label in self.number.items()}
        self.samples, self.moved, self._own = samples, moved, {}

    def own(self, number: int, shift: np.ndarray | None = None) -> np.ndarray:
        """The clearance of each sample of a face (moved by `shift`) from the walls that are not its own surface
        (moved.continuations), as `clearance` gives it: made once per face and shift, where asking for the ties of
        each pair repeated the same queries."""
        key = (number, None if shift is None else _key(shift))
        if key not in self._own:
            moved = self.samples[number] + (0 if shift is None else shift)
            self._own[key] = self.clearance(moved, self.moved.continuations(number, shift))
        return self._own[key]

    def behind(
        self, point: np.ndarray, direction: np.ndarray, radius: float, skip: Collection[tuple[int, tuple[float, ...]]]
    ) -> set[tuple[int, tuple[float, ...]]]:
        """The walls ((face, shift key)) near a segment's end that lie behind it rather than in its way: each wall
        with a sample within `radius` whose sample nearest the point has a normal within BEHIND of the segment's
        direction (either sense). The other half of a tip split in two, or the flat wall a fillet runs into, is
        behind; a hole's rim, along which the segment would run, is in the way."""
        if self.tree is None:
            return set()
        near = np.array(self.tree.query_ball_point(point, radius), dtype=int)
        if not len(near):
            return set()
        near = near[np.argsort(np.linalg.norm(self.tree.data[near] - point, axis=1))]
        found, seen = set(), set()
        for index in near:  # nearest first: the first sample of each wall is its nearest
            wall = self.wall[int(self.labels[index])]
            if wall in seen or wall in skip:
                continue
            seen.add(wall)
            if abs(float(self.normals[index] @ direction)) > BEHIND:
                found.add(wall)
        return found

    def ahead(
        self, points: np.ndarray, directions: np.ndarray, skip: Collection[tuple[int, tuple[float, ...]]], k: int = 48
    ) -> np.ndarray:
        """For each point (a segment's end, with the segment's direction), its clearance from the walls not in
        `skip` that do not lie behind it: a wall is behind when its sample nearest the point has a normal within
        BEHIND of the direction (as `behind`), and then none of its samples count. Among the k nearest samples (a
        few first, as `clearance`); inf if none is left."""
        points = np.atleast_2d(points)
        result = np.full(len(points), np.inf)
        if self.tree is None or not len(points):
            return result
        skipped = np.array([self.number[s] for s in skip if s in self.number], dtype=int)
        todo = np.arange(len(points))
        for count in sorted({min(FIRST_NEIGHBOURS, k, len(self.labels)), min(k, len(self.labels))}):
            distances, indices = self.tree.query(points[todo], k=count)
            distances, indices = distances.reshape(len(todo), -1), indices.reshape(len(todo), -1)
            labels = self.labels[indices]
            same = labels[:, :, None] == labels[:, None, :]  # (point, sample, sample): the same wall
            earlier = np.tril(np.ones((count, count), dtype=bool), -1)  # m < j
            first = ~np.any(same & earlier[None], axis=2)  # nearest first: a wall's first sample is its nearest
            facing = np.abs(np.einsum("pkd,pd->pk", self.normals[indices], directions[todo])) > BEHIND
            behind = np.any(same & (first & facing)[:, None, :], axis=2)  # decided by the wall's first sample
            allowed = ~np.isin(labels, skipped) & ~behind
            column = np.argmax(allowed, axis=1)
            rows = np.arange(len(todo))
            found = allowed[rows, column]
            result[todo[found]] = distances[rows, column][found]
            todo = todo[~found]
            if not len(todo):
                break
        return result

    def has_room(self, points: np.ndarray, need: float) -> np.ndarray:
        """For each point, whether its clearance (with nothing skipped) is more than `need`: the same answer as
        clearance(points, set()) > need, from a search that stops at `need` (most points have a wall near)."""
        points = np.atleast_2d(points)
        if self.tree is None or not len(points):
            return np.ones(len(points), dtype=bool)
        return self.tree.query(points, k=1, distance_upper_bound=np.nextafter(need, np.inf))[0] > need

    def clearance(self, points: np.ndarray, skip: Collection[tuple[int, tuple[float, ...]]], k: int = 48) -> np.ndarray:
        """For each point, the distance to the nearest sample of a wall not in `skip` ((face, shift key) pairs),
        among its k nearest samples (inf if all k are skipped)."""
        points = np.atleast_2d(points)
        if self.tree is None or not len(points):
            return np.full(len(points), np.inf)
        skipped = np.array([self.number[s] for s in skip if s in self.number], dtype=int)
        if not len(skipped):  # the nearest sample is the answer (most calls: the middles of segments)
            return self.tree.query(points, k=1)[0]
        result = np.full(len(points), np.inf)
        todo = np.arange(len(points))
        # A few neighbours first: almost every point has a wall that is not skipped among them; only the rest are
        # asked again for all k (the answer is the same as asking all k at once, at a fraction of the cost).
        for count in sorted({min(FIRST_NEIGHBOURS, k, len(self.labels)), min(k, len(self.labels))}):
            distances, indices = self.tree.query(points[todo], k=count)
            if count == 1:
                distances, indices = distances[:, None], indices[:, None]
            allowed = ~np.isin(self.labels[indices], skipped)
            first = np.argmax(allowed, axis=1)
            rows = np.arange(len(todo))
            found = allowed[rows, first]
            result[todo[found]] = distances[rows, first][found]
            todo = todo[~found]
            if not len(todo):
                break
        return result


def _is_mirror(name: str | None) -> bool:
    return bool(name) and name.startswith("sym_")


def _is_periodic(name: str | None) -> bool:
    return bool(name) and name.startswith("periodic_")


def _box(face: Face | Solid) -> tuple[np.ndarray, np.ndarray]:
    low, high = face.bounding_box
    return np.array([low.x, low.y, low.z]), np.array([high.x, high.y, high.z])


def _box_gap(one: tuple[np.ndarray, np.ndarray], other: tuple[np.ndarray, np.ndarray]) -> float:
    gap = np.maximum(0.0, np.maximum(one[0] - other[1], other[0] - one[1]))
    return float(np.linalg.norm(gap))


def _box_gaps(one: tuple[np.ndarray, np.ndarray], lows: np.ndarray, highs: np.ndarray) -> np.ndarray:
    """The gap between the box `one` (low, high) and each of the boxes (lows[i], highs[i]): an array."""
    gap = np.maximum(0.0, np.maximum(one[0] - highs, lows - one[1]))
    return np.linalg.norm(gap, axis=1)


def _triangle_samples(points: np.ndarray, triangles: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """The vertices, edge middles and centres of a face's triangles, each once (a vertex is shared by about six
    triangles and an edge by two), in the order they first appear; and the unit normal at each (the mean of its
    triangles'), pointing as netgen's do: out of the face's domin, into its domout."""
    corners = points[triangles]
    middles = (corners + np.roll(corners, 1, axis=1)) / 2
    every = np.concatenate([corners.reshape(-1, 3), middles.reshape(-1, 3), corners.mean(axis=1)])
    normal = np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0])
    normal /= np.maximum(np.linalg.norm(normal, axis=1), 1e-300)[:, None]
    of_every = np.concatenate([np.repeat(normal, 3, axis=0), np.repeat(normal, 3, axis=0), normal])
    _, first, inverse = np.unique(np.round(every, 12), axis=0, return_index=True, return_inverse=True)
    summed = np.zeros((len(first), 3))
    np.add.at(summed, inverse.ravel(), of_every)
    order = np.argsort(first)  # unique rows in the order they first appear
    summed = summed[order]
    return every[first[order]], summed / np.maximum(np.linalg.norm(summed, axis=1), 1e-300)[:, None]


def _densify(points: np.ndarray, triangles: np.ndarray, near: np.ndarray, radius: float, spacing: float) -> np.ndarray:
    """Points on the triangles that come within `radius` of `near`, at most `spacing` apart."""
    corners = points[triangles]
    close = np.min(np.linalg.norm(corners - near, axis=2), axis=1) < radius
    corners = corners[close]
    if not len(corners):
        return near[None, :]
    longest = np.max(np.linalg.norm(corners - np.roll(corners, 1, axis=1), axis=2))
    n = max(1, int(np.ceil(longest / spacing)))
    grid = np.array([(i, j) for i in range(n + 1) for j in range(n + 1 - i)]) / n
    weights = np.column_stack([1 - grid.sum(axis=1), grid])  # barycentric
    return np.einsum("wk,tkd->twd", weights, corners).reshape(-1, 3)


def _closest_points(
    points: np.ndarray,
    triangles_a: np.ndarray,
    triangles_b: np.ndarray,
    near_a: np.ndarray,
    near_b: np.ndarray,
    distance: float,
    spacing: float,
    shift: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """The closest points of face a and face b moved by `shift`, near (near_a, near_b) (near_b on the unmoved face),
    refined on their triangles; the segment between them gets the exact distance, centred where the refined points
    are."""
    from scipy.spatial import cKDTree

    fine = max(distance / DENSE, spacing / 10, 1e-4)
    radius = 1.5 * spacing
    dense_a = _densify(points, triangles_a, near_a, radius, fine)
    dense_b = _densify(points, triangles_b, near_b, radius, fine) + shift
    gap, nearest = cKDTree(dense_b).query(dense_a)
    # Of the nearly closest points, the one nearest the candidate: parallel faces tie along their length, and the
    # candidates were chosen to cover it.
    ties = np.flatnonzero(gap <= gap.min() + max(0.02 * distance, fine))
    k = int(ties[np.argmin(np.linalg.norm(dense_a[ties] - near_a, axis=1))])
    start, end = dense_a[k], dense_b[nearest[k]]
    direction = (end - start) / max(np.linalg.norm(end - start), 1e-30)
    middle = (start + end) / 2
    return middle - direction * distance / 2, middle + direction * distance / 2


def _clearance(
    start: np.ndarray,
    end: np.ndarray,
    region: str,
    solids: dict[str, list[tuple[Solid, np.ndarray, np.ndarray]]],
    moved: _Moved,
    walls: list[int],
    distance: float,
    own: tuple[int, int],
    near_walls: _WallSamples | None = None,
) -> float | None:
    """How far the segment keeps from the region's walls (µm): the smallest of the clearances of its middle (from
    every wall) and of its two ends (from every wall but their own face, own = (a, b)); None when a point is not
    inside the region. Walls: every face of the region except mirror and periodic faces (the region goes on beyond
    those), with their periodic images (`moved`). So a segment that runs along a surface, or starts on an edge
    where its face meets another wall (from the rim of a hole down its wall, say), has no clearance. A point beyond
    a periodic face is moved back into the cell first.

    The ends are taken END_INSET of the length inside the segment: they come from surface samples, so on a curved
    wall they can lie a little outside the region, and whether a feature was found then depended on which sample
    was tried. A segment from an edge where its face meets another wall still has too little clearance there
    (END_INSET < INTERIOR)."""
    wrapped = {}  # fraction -> the point there, moved into the cell (OCC's inside test is slow: each once)
    for fraction in (0.5, *INSIDE_SAMPLES, END_INSET, 1 - END_INSET):  # the whole segment, not only its middle
        if fraction not in wrapped:
            wrapped[fraction] = _wrapped(start + fraction * (end - start), region, solids, moved.shifts)
            if wrapped[fraction] is None:
                return None
    clearance = float(distance)
    direction = (end - start) / max(float(np.linalg.norm(end - start)), 1e-30)
    for fraction, face in ((END_INSET, own[0]), (0.5, None), (1 - END_INSET, own[1])):
        inside = wrapped[fraction]
        skip = set() if face is None else moved.continuations(face)
        if face is not None and near_walls is not None:  # walls behind the end are not in the segment's way
            skip = skip | near_walls.behind(inside, direction, INTERIOR * distance + 2 * near_walls.spacing, skip)
        clearance = min(clearance, _distance_to_walls(inside, moved, walls, clearance, skip))
    return clearance


def _wrapped(
    point: np.ndarray,
    region: str,
    solids: dict[str, list[tuple[Solid, np.ndarray, np.ndarray]]],
    shifts: list[np.ndarray],
) -> np.ndarray | None:
    """The point moved by a lattice shift into one of the region's solids (on its surface counts), or None. The
    solids' bounding boxes are checked first, then the fast test on the surface mesh (_Inside); OCC's exact test
    (its distance to the solid, slow for a solid of many faces) only where that cannot tell."""
    from netgen.occ import Pnt, Vertex

    found = solids.get(region, [])
    inside = getattr(found, "inside", None)
    for shift in shifts:
        moved = point - shift
        boxed = [
            solid for solid, low, high in found if np.all(moved >= low - ON_SOLID) and np.all(moved <= high + ON_SOLID)
        ]
        if not boxed:
            continue
        verdict = None if inside is None else inside.contains(moved)
        if verdict is True:
            return moved
        if verdict is False:
            continue
        if any(solid.Distance(Vertex(Pnt(*map(float, moved)))) < ON_SOLID for solid in boxed):
            return moved
    return None


class _Solids(list):
    """A region's [(solid, low, high), ...], with its fast inside test."""

    def __init__(self, items: Iterable[tuple[Solid, np.ndarray, np.ndarray]], inside: _Inside) -> None:
        super().__init__(items)
        self.inside = inside


RAY = np.array([0.2718281828, 0.3141592654, 0.9097]) / np.linalg.norm([0.2718281828, 0.3141592654, 0.9097])
NEAR_WALL = 0.003  # µm: closer to the boundary triangles than this, OCC's exact test decides (the triangles of a
# curved wall are about a nanometre off it)


class _Inside:
    """Whether points lie in a region, from the triangles of its closed boundary in the sampling surface mesh: a
    ray from the point (along RAY, chosen off the axes so that it does not run along the walls of a slab) crosses
    them an odd number of times. Triangles are binned by their projection across the ray, so each point meets only
    the few that its ray can cross. It answers None (let OCC decide) within NEAR_WALL of a triangle of a curved
    face, where the triangles may be on the wrong side of the wall, and where the ray grazes an edge.

    The triangles of a flat face (`flat`: face numbers) lie in it, so near those alone the triangles decide: within
    ON_SOLID of one the point counts as in the region (as OCC's distance would say), and farther off the ray does.
    Where a flat face's triangles leave it (along a curved edge, by the sag of its chords), they come within the
    sag of the curved face's triangles, which hand the point to OCC. Most points that went to OCC lay on a mirror or
    periodic face (a segment in the plane z = 0), at 2 ms each."""

    def __init__(
        self,
        faces: Collection[int],
        triangles: dict[int, np.ndarray],
        points: np.ndarray,
        spacing: float,
        flat: Collection[int] = (),
    ) -> None:
        from scipy.spatial import cKDTree

        corners = np.concatenate([points[triangles[f]] for f in faces]).reshape(-1, 3, 3)
        self.curved = np.concatenate([np.full(len(triangles[f]), f not in flat) for f in faces])
        self.v0, self.e1, self.e2 = corners[:, 0], corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0]
        self.corners = corners
        across = np.cross(RAY, [1.0, 0.0, 0.0])
        self.frame = np.stack([across / np.linalg.norm(across), np.cross(RAY, across / np.linalg.norm(across))])
        projected = corners @ self.frame.T  # (triangles, 3, 2)
        self.cell = max(2 * spacing, 1e-3)
        low = np.floor(projected.min(axis=1) / self.cell).astype(int)
        high = np.floor(projected.max(axis=1) / self.cell).astype(int)
        self.bins = {}
        for t, (lo, hi) in enumerate(zip(low, high)):
            for i in range(lo[0], hi[0] + 1):
                for j in range(lo[1], hi[1] + 1):
                    self.bins.setdefault((i, j), []).append(t)
        self.bins = {key: np.array(value) for key, value in self.bins.items()}
        centres = corners.mean(axis=1)
        self.centres = cKDTree(centres)
        self.radius = float(np.max(np.linalg.norm(corners - centres[:, None, :], axis=2))) + NEAR_WALL

    def contains(self, point: np.ndarray) -> bool | None:
        """True or False, or None when the exact test must decide."""
        near = np.array(self.centres.query_ball_point(point, self.radius), dtype=int)
        if len(near):
            distance = _point_triangle_distance(point, self.corners[near])
            close = distance < NEAR_WALL
            if np.any(self.curved[near[close]]):
                return None
            if np.any(close) and np.min(distance) < ON_SOLID:
                return True  # on a flat wall of the region
        key = tuple(np.floor(self.frame @ point / self.cell).astype(int))
        candidates = self.bins.get(key)
        if candidates is None:
            return False  # no triangle across the ray's path: outside the region's boundary
        e1, e2, v0 = self.e1[candidates], self.e2[candidates], self.v0[candidates]
        h = np.cross(RAY, e2)
        a = np.einsum("ij,ij->i", e1, h)
        ok = np.abs(a) > 1e-14
        f = np.where(ok, 1.0 / np.where(ok, a, 1.0), 0.0)
        offset = point - v0
        u = f * np.einsum("ij,ij->i", offset, h)
        q = np.cross(offset, e1)
        v = f * (q @ RAY)
        t = f * np.einsum("ij,ij->i", e2, q)
        ahead = ok & (t > 0)
        edge = 1e-9
        if np.any(
            ahead & (np.minimum.reduce([u, v, 1 - u - v]) > -edge) & (np.minimum.reduce([u, v, 1 - u - v]) < edge)
        ):
            return None  # the ray grazes an edge or a vertex: the count could be off by one
        crossings = np.sum(ahead & (u > 0) & (v > 0) & (u + v < 1))
        return bool(crossings % 2)


def _is_flat(face: Face, corners: np.ndarray) -> bool:
    """Whether a face is flat: its triangles' normals (corners (n, 3, 3)) are parallel, and so are OCC's normals of
    its surface at a few parameters (a curved surface turns over any parameter range; one that cannot be asked
    there counts as curved)."""
    normal = np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0])
    normal /= np.maximum(np.linalg.norm(normal, axis=1), 1e-300)[:, None]
    if not len(normal) or np.any(np.abs(normal @ normal[0]) < 1 - 1e-9):
        return False
    try:
        surface = [np.fromstring(str(face.surf.Normal(u, v)).strip("()"), sep=",") for u in (0, 0.4, 1) for v in (0, 1)]
    except Exception:
        return False
    surface = np.array(surface)
    return surface.shape == (6, 3) and bool(np.all(np.abs(surface @ surface[0]) > 1 - 1e-9))


def _point_triangle_distance(point: np.ndarray, corners: np.ndarray) -> np.ndarray:
    """The distance from a point to each triangle (corners (n, 3, 3)): Ericson's closest point on a triangle."""
    a, b, c = corners[:, 0], corners[:, 1], corners[:, 2]
    ab, ac, ap = b - a, c - a, point - a
    d1, d2 = np.einsum("ij,ij->i", ab, ap), np.einsum("ij,ij->i", ac, ap)
    bp = point - b
    d3, d4 = np.einsum("ij,ij->i", ab, bp), np.einsum("ij,ij->i", ac, bp)
    cp = point - c
    d5, d6 = np.einsum("ij,ij->i", ab, cp), np.einsum("ij,ij->i", ac, cp)
    va, vb, vc = d3 * d6 - d5 * d4, d5 * d2 - d1 * d6, d1 * d4 - d3 * d2
    denominator = va + vb + vc
    with np.errstate(divide="ignore", invalid="ignore"):
        v = np.where(denominator != 0, vb / denominator, 0.0)
        w = np.where(denominator != 0, vc / denominator, 0.0)
        closest = a + ab * v[:, None] + ac * w[:, None]  # inside the face
        # the regions of the vertices and edges, in Ericson's order (later ones checked first, so earlier win)
        bc_t = np.clip((d4 - d3) / ((d4 - d3) + (d5 - d6)), 0, 1)
        closest = np.where(((va <= 0) & (d4 - d3 >= 0) & (d5 - d6 >= 0))[:, None], b + (c - b) * bc_t[:, None], closest)
        ac_t = np.clip(d2 / (d2 - d6), 0, 1)
        closest = np.where(((vb <= 0) & (d2 >= 0) & (d6 <= 0))[:, None], a + ac * ac_t[:, None], closest)
        ab_t = np.clip(d1 / (d1 - d3), 0, 1)
        closest = np.where(((vc <= 0) & (d1 >= 0) & (d3 <= 0))[:, None], a + ab * ab_t[:, None], closest)
    closest = np.where(((d6 >= 0) & (d5 <= d6))[:, None], c, closest)
    closest = np.where(((d3 >= 0) & (d4 <= d3))[:, None], b, closest)
    closest = np.where(((d1 <= 0) & (d2 <= 0))[:, None], a, closest)
    return np.linalg.norm(point - closest, axis=1)


def _distance_to_walls(
    point: np.ndarray,
    moved: _Moved,
    walls: list[int],
    upper: float,
    skip: Collection[tuple[int, tuple[float, ...]]] = (),
) -> float:
    """The distance (µm) from a point to the nearest of the walls and their periodic images, at most `upper`;
    `skip`: (face, shift key) pairs left out."""
    from netgen.occ import Pnt, Vertex

    vertex = Vertex(Pnt(*map(float, point)))
    nearest = upper
    lows, highs, labels = moved.wall_boxes(walls)
    gaps = _box_gaps((point, point), lows, highs)
    for index in np.argsort(gaps):  # nearest boxes first: the rest cannot be nearer than their box
        if gaps[index] >= nearest:
            break
        n, shift, key = labels[index]
        if (n, key) in skip:
            continue
        nearest = min(nearest, moved.face(n, shift).Distance(vertex))
    return nearest


def _key(shift: np.ndarray) -> tuple[float, ...]:
    return tuple(np.round(shift, 12))


class _Moved:
    """Faces and their bounding boxes moved by lattice shifts, made once."""

    def __init__(self, faces: list[Face], shifts: list[np.ndarray]) -> None:
        self.faces, self.shifts, self._faces, self._boxes, self._continuations = faces, shifts, {}, {}, {}
        self.keys = [_key(shift) for shift in shifts]
        boxes = [_box(face) for face in faces]
        self.lows = np.array([low for low, _ in boxes]).reshape(-1, 3)  # face number n is row n - 1
        self.highs = np.array([high for _, high in boxes]).reshape(-1, 3)
        self._vertices, self._walls = {}, {}

    def vertices(self, number: int) -> np.ndarray:
        """The face's vertices, (m, 3)."""
        if number not in self._vertices:
            points = [vertex.p for vertex in self.faces[number - 1].vertices]
            self._vertices[number] = np.array([[p.x, p.y, p.z] for p in points]).reshape(-1, 3)
        return self._vertices[number]

    def touch(self, a: int, b: int, shift: np.ndarray, tolerance: float = 1e-7) -> bool:
        """Whether face a and face b moved by `shift` share a vertex."""
        one, other = self.vertices(a), self.vertices(b) + shift
        if not len(one) or not len(other):
            return False
        return bool(np.any(np.linalg.norm(one[:, None, :] - other[None, :, :], axis=2) < tolerance))

    def wall_boxes(
        self, walls: list[int]
    ) -> tuple[np.ndarray, np.ndarray, list[tuple[int, np.ndarray, tuple[float, ...]]]]:
        """The boxes of the walls in every image: (lows, highs, [(face, shift, shift key), ...])."""
        key = tuple(walls)
        if key not in self._walls:
            labels = [(n, shift, k) for n in walls for shift, k in zip(self.shifts, self.keys)]
            rows = np.array([n - 1 for n, _, _ in labels], dtype=int)
            moves = np.array([shift for _, shift, _ in labels]).reshape(-1, 3)
            self._walls[key] = (self.lows[rows] + moves, self.highs[rows] + moves, labels)
        return self._walls[key]

    def continuations(self, number: int, by: np.ndarray | None = None) -> set[tuple[int, tuple[float, ...]]]:
        """{(face, shift key)}: the face itself, in every image, and the faces whose periodic image (not the
        face itself, unshifted) touches it: the same surface, split by a periodic face of the cell. by: for the face
        moved by this shift, the same set moved with it (shift keys added)."""
        if by is not None and np.any(by):
            keys = set(self.keys)
            shifted = {(face, _key(np.asarray(key) + by)) for face, key in self.continuations(number)}
            shifted = {(face, key) for face, key in shifted if key in keys}  # images that are in the model
            return shifted | {(number, key) for key in self.keys}
        if number not in self._continuations:
            own = self.face(number, np.zeros(3))
            box = self.box(number, np.zeros(3))
            found = {(number, _key(shift)) for shift in self.shifts}
            for shift in self.shifts:
                if not np.any(shift):
                    continue
                touching = np.flatnonzero(_box_gaps(box, self.lows + shift, self.highs + shift) <= 1e-9) + 1
                for other in touching:
                    other = int(other)
                    if other != number and own.Distance(self.face(other, shift)) < 1e-9:
                        found.add((other, _key(shift)))
            self._continuations[number] = found
        return self._continuations[number]

    def face(self, number: int, shift: np.ndarray) -> Face:
        key = (number, _key(shift))
        if key not in self._faces:
            face = self.faces[number - 1]
            self._faces[key] = face.Move(tuple(map(float, shift))) if np.any(shift) else face
        return self._faces[key]

    def box(self, number: int, shift: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        key = (number, _key(shift))
        if key not in self._boxes:
            low, high = _box(self.faces[number - 1])
            self._boxes[key] = (low + shift, high + shift)
        return self._boxes[key]
