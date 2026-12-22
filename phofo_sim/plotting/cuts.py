"""A mesh cut by a plane normal to x, y or z: the polygons where the plane crosses the volume elements, the line
segments where it crosses the faces between materials, and the planes to cut at when none are given. Shared by the
cuts of the mesh (mesh.py), of the mode fields (modes.py) and the 3D views (view3d.py)."""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from ..mesh.measurements import NETGEN_PRISM
from ..units import AXES, other_axes

if TYPE_CHECKING:
    from collections.abc import Mapping, Sequence

    from ngsolve import Mesh
    from numpy.typing import ArrayLike, NDArray

    from ..model import Structure

TETRAHEDRON_EDGES = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))
PRISM_EDGES = ((0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (0, 3), (1, 4), (2, 5))  # nodes 0-2 and 3-5: triangles


def _slice_elements(
    mesh: Mesh, coordinates: NDArray[np.floating], normal: int, value: float
) -> tuple[NDArray[np.integer], NDArray[np.floating]]:
    """Intersect the volume elements (tetrahedra and prisms) with the plane x[normal] = value. Returns (element
    numbers, polygons (n, 5, 3)); a polygon with fewer corners repeats its last one. A plane on the bottom face of
    the mesh cuts the elements on it (side_of_plane)."""
    elements = mesh.ngmesh.Elements3D().NumPy()
    nodes = np.asarray(elements["nodes"]) - 1
    prism = np.asarray(elements["type"]) == NETGEN_PRISM
    bottom_face = is_bottom_face(coordinates[:, normal], value)  # of the whole mesh, for both kinds of element
    numbers, polygons = [], []
    for chosen, count, edges in ((~prism, 4, TETRAHEDRON_EDGES), (prism, 6, PRISM_EDGES)):
        if chosen.any():
            cut, cut_polygons = _slice_cells(coordinates[nodes[chosen, :count]], edges, normal, value, bottom_face)
            numbers.append(np.flatnonzero(chosen)[cut])
            polygons.append(cut_polygons)
    return np.concatenate(numbers), np.concatenate(polygons)


def _slice_cells(
    corners: NDArray[np.floating],
    edges: Sequence[tuple[int, int]],
    normal: int,
    value: float,
    bottom_face: bool | None = None,
    corner_count: int = 5,
) -> tuple[NDArray[np.integer], NDArray[np.floating]]:
    """Intersect convex cells (n, k, 3) with the plane x[normal] = value: (cut cells, polygons (m, corner_count, 3))
    from the crossing points of the edges, ordered around their centre. bottom_face: see side_of_plane."""
    distance, above = side_of_plane(corners[:, :, normal], value, bottom_face)
    count = above.sum(axis=1)
    cut = (count > 0) & (count < corners.shape[1])
    corners, distance, above = corners[cut], distance[cut], above[cut]
    points = np.full((len(corners), len(edges), 3), np.nan)
    for k, (i, j) in enumerate(edges):
        crosses = above[:, i] != above[:, j]
        t = distance[crosses, i] / (distance[crosses, i] - distance[crosses, j])
        points[crosses, k] = corners[crosses, i] + t[:, None] * (corners[crosses, j] - corners[crosses, i])
    # Order the crossing points around their centre, the missing ones last, and repeat the last real one.
    centre = np.nanmean(points, axis=1, keepdims=True)
    a, b = other_axes(normal)
    angle = np.arctan2(points[:, :, b] - centre[:, :, b], points[:, :, a] - centre[:, :, a])
    order = np.argsort(np.where(np.isnan(angle), np.inf, angle), axis=1)
    if order.shape[1] < corner_count:
        order = np.concatenate([order, np.repeat(order[:, -1:], corner_count - order.shape[1], axis=1)], axis=1)
    polygons = np.take_along_axis(points, order[:, :corner_count, None], axis=1)
    for k in range(1, corner_count):
        missing = np.isnan(polygons[:, k, 0])
        polygons[missing, k] = polygons[missing, k - 1]
    return np.flatnonzero(cut), polygons


def _slice_triangles(corners: NDArray[np.floating], normal: int, value: float) -> NDArray[np.floating]:
    """Intersect triangles (n, 3, 3) with the plane x[normal] = value: line segments (m, 2, 3). On the bottom face
    of the triangles (a mirror plane of an octant), the edges that lie on it."""
    return _slice_cells(corners, ((0, 1), (0, 2), (1, 2)), normal, value, corner_count=2)[1]


def side_of_plane(
    coordinates: ArrayLike, value: float, bottom_face: bool | None = None
) -> tuple[NDArray[np.floating], NDArray[np.bool_]]:
    """The distance of points from a plane, and on which side of it each counts.

    A point on the plane counts as above it, so that a plane through vertices cuts the elements above. The
    exception is a plane on the bottom face of what is cut (a mirror plane of an octant, such as z = 0): every
    point is then on it or above, so the points on it count as below, and the plane cuts the elements that stand on
    it.

    Parameters
    ----------
    coordinates : array_like of float
        The coordinate of each point along the normal of the plane.
    value : float
        Where the plane is along its normal.
    bottom_face : bool, optional
        Whether the plane is the bottom face of what is cut (`is_bottom_face`). Default: decided from these points.

    Returns
    -------
    distance : ndarray of float
        The coordinates less `value`; 0 for a point within rounding of the plane (1e-9 of the size of the
        coordinates).
    above : ndarray of bool
        Whether each point counts as above the plane.
    """
    distance = _distance(coordinates, value)
    if bottom_face is None:
        bottom_face = bool((distance >= 0).all())
    return distance, (distance > 0 if bottom_face else distance >= 0)


def is_bottom_face(coordinates: ArrayLike, value: float) -> bool:
    """Whether no point lies below a plane: the plane is then the bottom face of these points.

    Parameters
    ----------
    coordinates : array_like of float
        The coordinate of each point along the normal of the plane.
    value : float
        Where the plane is along its normal.

    Returns
    -------
    bool
        True if every point is on the plane (within rounding) or above it.
    """
    return bool((_distance(coordinates, value) >= 0).all())


def _distance(coordinates: ArrayLike, value: float) -> NDArray[np.floating]:
    """coordinates - value, with those within rounding of the plane (1e-9 of their size) put on it: the vertices
    of a swept PML on a mirror plane are off it by about 1e-14 µm, which would hide that the plane is the bottom
    face of the mesh."""
    distance = np.asarray(coordinates, float) - value
    tolerance = 1e-9 * max(1.0, float(np.abs(coordinates).max(initial=0.0)))
    return np.where(np.abs(distance) <= tolerance, 0.0, distance)


def _interface_triangles(mesh: Mesh, structure: Structure) -> tuple[NDArray[np.integer], NDArray[np.integer]]:
    """Surface triangles (corner numbers, (n, 3)) between different materials, including free surfaces of the mesh,
    and between different regions of the same material (a PML). Mirror, periodic and outer faces are left out."""
    ngmesh = mesh.ngmesh
    regions = mesh.GetMaterials()
    kind = []
    for face in ngmesh.FaceDescriptors():
        name = face.bcname
        if face.domin == 0 or face.domout == 0:
            canonical = name == "outer" or name.startswith(("sym_", "periodic_"))
            kind.append(None if canonical else "material")
            continue
        first, second = regions[face.domin - 1], regions[face.domout - 1]
        materials = [structure.materials.get(first), structure.materials.get(second)]
        if first == second:
            kind.append(None)
        elif None not in materials and materials[0].name == materials[1].name:  # e.g. two Vacuum() objects
            kind.append("region")
        else:
            kind.append("material")
    surface = ngmesh.Elements2D().NumPy()
    nodes = np.asarray(surface["nodes"]) - 1
    face_kind = np.array(kind, dtype=object)[np.asarray(surface["index"]) - 1]
    # The sides of swept prisms are quadrilaterals (a fourth node column, -1 for triangles): split in two triangles.
    triangles = nodes[:, :3]
    if nodes.shape[1] > 3:
        quad = nodes[:, 3] >= 0
        triangles = np.concatenate([triangles, nodes[quad][:, [0, 2, 3]]])
        face_kind = np.concatenate([face_kind, face_kind[quad]])
    return triangles[face_kind == "material"], triangles[face_kind == "region"]


def _default_planes(
    mesh: Mesh, geometry: Mapping[str, np.ndarray], coordinates: NDArray[np.floating], structure: Structure
) -> list[tuple[str, float]]:
    solid_regions = structure.solid_regions(held=True)
    elements = mesh.ngmesh.Elements3D().NumPy()
    in_solid = np.isin(geometry["region"], solid_regions)
    nodes = np.asarray(elements["nodes"])[in_solid][:, :4] - 1
    points = coordinates[nodes.ravel()] if len(nodes) else coordinates
    z_middle = 0.5 * (points[:, 2].min() + points[:, 2].max())
    y_low = coordinates[:, 1].min() + 1e-3 * (coordinates[:, 1].max() - coordinates[:, 1].min())
    return [("z", _mirror_at(structure, "z", z_middle)), ("y", _mirror_at(structure, "y", y_low))]


def _mirror_at(structure: Structure, axis: str, otherwise: float) -> float:
    """Where the structure's mirror plane normal to `axis` crosses it, else `otherwise`."""
    k = AXES.index(axis)
    for mirror in structure.mirrors.values():
        if abs(abs(mirror.normal[k]) - 1) < 1e-9:
            return float(mirror.point[k])
    return float(otherwise)
