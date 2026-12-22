"""Films much thinner than they are wide, meshed in prisms: an outline meshed in triangles, extruded through z.

A film 50 nm thick and tens of µm wide (the silicon nitride strings and drums of Kanellopulos et al. 2025, Piller et
al. 2020) cannot be meshed in tetrahedra: their size is set by the thickness, so the film would need millions of
them. Its outline is meshed in 2D instead, at the size its in-plane fields need, and each triangle becomes a column
of prisms through the thickness. The temperature across a film this thin is uniform
to the Biot number, ~1e-7, so one or two layers suffice; the prisms carry the same H1 elements as tetrahedra.

The outline is an OCC face (or several, glued) in the plane z = 0, its edges named with the outside names of a
model (phofo_sim/model): "outer", "free", ``sym_x``, ``sym_y``; an edge without a name is "free". Each face's
name becomes the region of its prisms: ``face.name = "sin"`` (in 2D netgen takes the region from the name, not from
``face.mat``). The film's top face is "free"; its bottom is the
mirror plane ``sym_z`` when only the upper half is meshed (`mirror_z`), else "free" too. Local element sizes set on
the faces or edges (``face.maxh``) are kept. Straight edges only: a curved outline is a polygon at the mesh size.
An outline glued from several faces has several edges along one side: name each (``edges.Min(X)`` names one).
The edges inside a glued outline, between two of its faces, get no face in the film: leave them without a name (or
"free", which is what no name means). Another name there would be lost, so it raises. Two regions side by side
therefore have no named face between them, and cannot carry an interface conductance; layers on top of each other
can (`extrude_stack`).

`extrude_stack` does the same for layers on one outline (a metal film on a substrate, Cahill's interface layer of a
few nm): each layer a region, the faces between them named, so that they can carry an interface conductance. A
layer may cover only some faces of the outline (patterned: aluminium pads on an oxide on silicon): its prisms stand
on those faces' triangles only, its top and its sides at the edges of the pattern are named `top` (or `edges`).
A layer covers no more than the one under it, and the first covers the whole outline.

These mesh a whole model in prisms. A thin film on part of a 3D model of tetrahedra (an electrode on a crystal) is
`model.Film`, grown by the mesher of `Structure.mesh` (netgen's boundary layers, ``mesh.meshing.films_grown``): its
footprint is a named face of the 3D geometry, where a pattern here names faces of the 2D outline. A film so thin
and wide that only its bending matters (a stressed nitride membrane) is a 2D plate instead,
``physics.mechanics.film``, meshed from an outline named by the same rules (``film.name_mirror_edges`` names the
mirror-line edges an outline here needs, ``sym_x`` and ``sym_y``).
"""

from __future__ import annotations

from typing import TYPE_CHECKING, NamedTuple

import numpy as np

from .measurements import NETGEN_PRISM

if TYPE_CHECKING:
    from collections.abc import Iterable, Mapping, Sequence
    from typing import Any

    from netgen.occ import TopoDS_Shape
    from ngsolve import Mesh
    from numpy.typing import NDArray

UNNAMED = ("", "default")  # what netgen calls an edge or a face that was given no name


def edge_name(name: str | None) -> str:
    """The outside name of an edge of a film's outline: its own, or "free" for an edge without a name (None or ""
    in netgen.occ, "default" in a netgen mesh). The rule of every film: these prisms, ``model.Film``'s footprint
    edges, and the 2D plate's outline (``physics.mechanics.film.from_face``)."""
    return "free" if name is None or name in UNNAMED else name


def check_layers(thickness: float, layers: int, what: object = "") -> None:
    """Raise ValueError unless a film has a positive thickness (µm) and at least one layer of prisms through it
    (`extrude_film`, ``model.Film``); `what` names it in the message."""
    if not thickness > 0 or layers < 1:
        raise ValueError(
            f"A film needs a positive thickness and at least one layer, not {thickness} µm and {layers}"
            + (f" ({what})." if what else ".")
        )


def extrude_film(outline: TopoDS_Shape, thickness: float, maxh: float, layers: int = 1, mirror_z: bool = True) -> Mesh:
    """Mesh a film: its outline in triangles, each extruded into `layers` prisms through the thickness.

    Parameters
    ----------
    outline : netgen.occ.TopoDS_Shape
        The face or faces of the film in the plane z = 0, in µm, with named edges and materials (module docstring).
    thickness : float
        The full thickness of the film, in µm.
    maxh : float
        The largest triangle of the outline, in µm.
    layers : int, default 1
        The prisms through the meshed thickness (through half of it with `mirror_z`).
    mirror_z : bool, default True
        Mesh z from 0 to thickness/2, with the face z = 0 named ``sym_z``; False: from -thickness/2 to thickness/2.

    Returns
    -------
    ngsolve.Mesh
        The mesh of prisms, its boundaries named as in the module docstring.

    Raises
    ------
    ValueError
        If `thickness` or `layers` is not positive, a face of the outline has no name, or an edge inside a glued
        outline has one (module docstring).
    """
    check_layers(thickness, layers)
    bottom = 0.0 if mirror_z else -thickness / 2
    heights = np.linspace(bottom, thickness / 2, layers + 1)
    return _extrude(outline, maxh, heights, [None] * layers, {}, "sym_z" if mirror_z else "free", "free")


def extrude_stack(
    outline: TopoDS_Shape,
    layers: Sequence[
        tuple[str, float, int | Sequence[float]] | tuple[str, float, int | Sequence[float], Sequence[str]]
    ],
    maxh: float,
    between: Sequence[str] | None = None,
    bottom: str = "sym_z",
    top: str = "free",
    edges: str | None = None,
) -> Mesh:
    """Mesh a stack of layers on one outline: each layer a region, its triangles extruded into prisms through it.

    A layered sample (a metal transducer on a substrate, a film on a membrane) meshed as a film: the outline in
    triangles at the size its in-plane fields need, the layers in prisms as thin as each needs, down to an interface
    layer of a few nm. The faces between two layers are named (`between`), so that they can carry an interface
    conductance (``thermal`` ``interfaces``).

    Parameters
    ----------
    outline : netgen.occ.TopoDS_Shape
        The face or faces of the stack in the plane z = 0, in µm, with named edges (module docstring); the names of
        the faces say which a patterned layer covers. A face's ``maxh`` refines the triangles there.
    layers : sequence of (str, float, int or sequence of float[, sequence of str])
        From the bottom (z = 0) up: (region, thickness in µm, divisions[, faces]). Divisions: the number of equal
        prisms through the layer, or the relative thicknesses of its prisms from the bottom up (e.g. a geometric
        grading). Faces: the names of the outline's faces the layer covers (a pattern); without, all of them. A
        layer covers no more than the one under it; the first covers all of them.
    maxh : float
        The largest triangle of the outline, in µm.
    between : sequence of str, optional
        The names of the faces between consecutive layers (one fewer than the layers). Default
        ``"<lower>_<upper>"``. No face lies between two consecutive layers of the same region.
    bottom : str, default "sym_z"
        The name of the bottom face (z = 0).
    top : str, default "free"
        The name of the top face: of the top layer, and of a layer below where a patterned layer leaves it bare.
    edges : str, optional
        The name of the sides of a patterned layer, at the edges of its pattern. Default: `top`.

    Returns
    -------
    ngsolve.Mesh
        The mesh of prisms: regions the layers', sides named after the outline's edges.

    Raises
    ------
    ValueError
        If there are no layers, a thickness or a division is not positive, `between` has not one name fewer
        than the layers, an edge inside a glued outline has a name (module docstring), a layer covers a face of
        the outline that the layer under it does not, names a face the outline does not have, or is the first and
        leaves a face of the outline bare.
    """
    if not layers:
        raise ValueError("A stack needs at least one layer.")
    if between is not None and len(between) != len(layers) - 1:
        raise ValueError(f"A stack of {len(layers)} layers has {len(layers) - 1} faces between them; got {between}.")
    heights, regions, faces, covers = [0.0], [], {}, []
    for number, (region, thickness, divisions, *pattern) in enumerate(layers):
        parts = np.ones(divisions) if np.ndim(divisions) == 0 else np.asarray(divisions, dtype=float)
        if thickness <= 0 or len(parts) < 1 or np.any(parts <= 0):
            raise ValueError(
                f"The layer {region!r} needs a positive thickness and divisions (got {thickness}, {divisions})."
            )
        if number and region != layers[number - 1][0]:
            faces[len(regions)] = between[number - 1] if between is not None else f"{layers[number - 1][0]}_{region}"
        start = heights[-1]
        heights.extend(start + thickness * np.cumsum(parts) / parts.sum())
        regions.extend([region] * len(parts))
        covers.extend([frozenset(pattern[0]) if pattern else None] * len(parts))
    return _extrude(outline, maxh, np.array(heights), regions, faces, bottom, top, covers, edges or top)


class _Outline(NamedTuple):
    """The outline in triangles: what `_extrude` needs of its 2D mesh."""

    coordinates: list[tuple[float, float, float]]
    """The vertices."""
    triangles: list[list[int]]
    """The three vertices of each triangle, counter-clockwise seen from +z."""
    domains: list[int]
    """The face of the outline each triangle is in (netgen's number)."""
    regions: dict[int, str]
    """The name of each face."""
    sides: list[tuple[int, int, str, int]]
    """The edges on the outline, each (a, b, name, domain): from a to b in the order of its one triangle, which has
    the outside on its right."""
    users: dict[frozenset[int], list[tuple[int, int, int]]]
    """Each edge of the triangles (its two vertices) -> (a, b, domain) of the triangles that have it, a to b in the
    triangle's order: one on the outline, two inside."""


def _counterclockwise(
    triangles: Sequence[list[int]], coordinates: Sequence[tuple[float, float, float]]
) -> list[list[int]]:
    """The triangles with their vertices counter-clockwise seen from +z, turning those that are not.

    The prisms (bottom triangle, then top) and the outward side faces need that order. Netgen gives it for a face
    whose normal is +z; a triangle given the other way round would make a prism of negative volume.
    """
    turned = []
    for triangle in triangles:
        (x0, y0, _), (x1, y1, _), (x2, y2, _) = (coordinates[i] for i in triangle)
        clockwise = (x1 - x0) * (y2 - y0) - (x2 - x0) * (y1 - y0) < 0
        turned.append(triangle[::-1] if clockwise else triangle)
    return turned


def _triangulate(outline: TopoDS_Shape, maxh: float) -> _Outline:
    """The outline meshed in triangles, with the name of each face and of each edge on its outside.

    Raises
    ------
    ValueError
        If an edge inside the outline, between two of its faces, has a name other than "free".
    """
    from netgen.occ import OCCGeometry

    flat = OCCGeometry(outline, dim=2).GenerateMesh(maxh=maxh)
    coordinates = [point.p for point in flat.Points()]
    triangles = _counterclockwise([[v.nr - 1 for v in element.vertices] for element in flat.Elements2D()], coordinates)
    domains = [element.index for element in flat.Elements2D()]
    names = {}  # the name netgen has for each edge of the outline's faces, by its two vertices
    for segment in flat.Elements1D():
        a, b = (v.nr - 1 for v in segment.vertices)
        names[frozenset((a, b))] = flat.GetBCName(segment.index - 1)
    users = {}
    for triangle, domain in zip(triangles, domains):
        for a, b in zip(triangle, triangle[1:] + triangle[:1]):
            users.setdefault(frozenset((a, b)), []).append((a, b, domain))
    lost = {names.get(edge, "") for edge, used in users.items() if len(used) > 1} - {*UNNAMED, "free"}
    if lost:
        raise ValueError(
            f"The edges named {sorted(lost)} lie inside the outline, between two of its faces: a film has no face "
            "there, and the name would be lost. Leave an inner edge without a name (or 'free'); a named face between "
            "two regions side by side is not made here."
        )
    sides = []
    for edge, used in users.items():
        if len(used) == 1:
            (a, b, domain), name = used[0], names.get(edge, "")
            sides.append((a, b, edge_name(name), domain))
    regions = {d: flat.GetMaterial(d) for d in set(domains)}
    return _Outline(coordinates, triangles, domains, regions, sides, users)


def _check_covers(covers: Sequence[frozenset[str] | None], named: set[str]) -> None:
    """Raise if a layer's pattern names a face the outline lacks, the first layer leaves a face of the outline bare,
    or a layer covers a face that the layer under it does not (it would hang in the air there). None: every face."""
    unknown = sorted(set().union(*(c for c in covers if c is not None)) - named)
    if unknown:
        raise ValueError(
            f"A layer covers the faces {unknown}, which the outline does not have (it has {sorted(named)})."
        )
    if covers and covers[0] is not None and covers[0] != named:
        raise ValueError(
            f"The first layer must cover the whole outline ({sorted(named)}), not only {sorted(covers[0])}: a face it "
            "leaves bare would have no prisms, and its bottom and top faces nothing to bound. Leave those faces out "
            "of the outline."
        )
    for below, above in zip(covers, covers[1:]):
        if not (above or named) <= (below or named):
            raise ValueError(
                "A layer of the stack covers a face of the outline that the layer under it does not: it would hang "
                f"in the air there ({sorted(above or named)} on {sorted(below or named)})."
            )


class _Prisms:
    """A netgen mesh built up from an outline's triangles: its points, regions and face descriptors made when first
    used, by `_extrude`."""

    def __init__(self, flat: _Outline, heights: NDArray[np.floating], regions_by_level: Sequence[str | None]) -> None:
        from netgen.meshing import Mesh as NetgenMesh

        self.flat, self.heights, self.regions_by_level = flat, heights, regions_by_level
        self.mesh = NetgenMesh(dim=3)
        self._points: dict[tuple[int, int], Any] = {}
        self._regions: dict[str, int] = {}  # region name -> its number in the mesh, in the order met
        self._descriptors: dict[tuple[str, int, int], int] = {}

    def point(self, vertex: int, level: int) -> Any:
        """The mesh point of an outline vertex at a level, made when first used (no point is left unused)."""
        from netgen.meshing import MeshPoint, Pnt

        if (vertex, level) not in self._points:
            x, y, _ = self.flat.coordinates[vertex]
            self._points[vertex, level] = self.mesh.Add(MeshPoint(Pnt(x, y, self.heights[level])))
        return self._points[vertex, level]

    def region(self, domain: int, level: int) -> int:
        """The mesh's number of the region of the prisms on a face of the outline at a level."""
        name = self.regions_by_level[level] or self.flat.regions[domain]
        if name not in self._regions:
            self._regions[name] = len(self._regions) + 1
            self.mesh.SetMaterial(self._regions[name], name)
        return self._regions[name]

    def descriptor(self, name: str, inside: int, outside: int = 0) -> int:
        """The face descriptor of a face named `name` between two regions' numbers (0: none)."""
        from netgen.meshing import FaceDescriptor

        key = (name, inside, outside)
        if key not in self._descriptors:
            number = len(self._descriptors) + 1
            self._descriptors[key] = self.mesh.Add(
                FaceDescriptor(surfnr=number, domin=inside, domout=outside, bc=number)
            )
            self.mesh.SetBCName(number - 1, name)
        return self._descriptors[key]

    def triangle(self, name: str, inside: int, triangle: Sequence[int], level: int, outside: int = 0) -> None:
        """A triangle face at a level, its normal by the vertices' order pointing out of `inside`."""
        from netgen.meshing import Element2D

        self.mesh.Add(Element2D(self.descriptor(name, inside, outside), [self.point(i, level) for i in triangle]))

    def wall(self, name: str, domain: int, a: int, b: int, levels: range) -> None:
        """The quadrilateral side faces on the edge a -> b of a triangle through `levels`, pointing out of it (the
        outside on the right of a -> b)."""
        from netgen.meshing import Element2D

        for k in levels:
            face = self.descriptor(name, self.region(domain, k))
            corners = [self.point(a, k), self.point(b, k), self.point(b, k + 1), self.point(a, k + 1)]
            self.mesh.Add(Element2D(face, corners))


def _extrude(
    outline: TopoDS_Shape,
    maxh: float,
    heights: NDArray[np.floating],
    regions_by_level: Sequence[str | None],
    faces_at: Mapping[int, str],
    bottom: str,
    top: str,
    covers: Sequence[frozenset[str] | None] | None = None,
    edges: str = "free",
) -> Mesh:
    """The outline in triangles, extruded through `heights` (z of each level): the prisms between levels k and k + 1
    in the region regions_by_level[k] (None: the name of the outline's face), a face named faces_at[k] at level k
    between two regions, `bottom` and `top` the faces at the first and last level. covers[k]: the names of the
    outline's faces the prisms of level k stand on (None: all; the first level covers all); a column of prisms ends
    at the first level that does not cover its face, with its top there named `top` and the sides it shows to a
    shorter neighbour `edges`."""
    from netgen.meshing import Element3D
    from ngsolve import Mesh

    flat = _triangulate(outline, maxh)
    if None in regions_by_level and any(name in UNNAMED for name in flat.regions.values()):
        raise ValueError(
            "Name every face of the film's outline after its region, face.name = 'sin': in 2D netgen takes the region "
            "from the face's name, not from face.mat()."
        )
    levels = len(heights) - 1
    covers = [None] * levels if covers is None else list(covers)
    _check_covers(covers, set(flat.regions.values()))

    def height_of(domain: int) -> int:
        """The levels of prisms that stand on a face of the outline: up to the first layer that does not cover it."""
        bare = (k for k, cover in enumerate(covers) if cover is not None and flat.regions[domain] not in cover)
        return next(bare, levels)

    tall = {domain: height_of(domain) for domain in set(flat.domains)}
    prisms = _Prisms(flat, heights, regions_by_level)
    for triangle, domain in zip(flat.triangles, flat.domains):
        height = tall[domain]
        for k in range(height):
            corners = [prisms.point(i, k) for i in triangle] + [prisms.point(i, k + 1) for i in triangle]
            prisms.mesh.Add(Element3D(prisms.region(domain, k), corners))
        for k, name in faces_at.items():  # the normal points up, out of the lower region into the upper
            if k < height:
                prisms.triangle(name, prisms.region(domain, k - 1), triangle, k, prisms.region(domain, k))
        prisms.triangle(bottom, prisms.region(domain, 0), triangle[::-1], 0)
        prisms.triangle(top, prisms.region(domain, height - 1), triangle, height)
    for a, b, name, domain in flat.sides:  # in the order of their triangle: the side faces point outwards
        prisms.wall(name, domain, a, b, range(tall[domain]))
    for used in flat.users.values():  # the sides of a pattern: where a taller column stands beside a shorter one
        if len(used) == 2 and tall[used[0][2]] != tall[used[1][2]]:
            (a, b, domain), (_, _, other) = sorted(used, key=lambda u: -tall[u[2]])
            prisms.wall(edges, domain, a, b, range(tall[other], tall[domain]))  # in the taller triangle's order
    return Mesh(prisms.mesh)


def is_film(mesh: Mesh, regions: Iterable[str] | None = None) -> bool:
    """Whether a mesh is a film: every volume element of the given regions a prism, as `extrude_film` makes them.

    A swept PML has prisms too, but beside tetrahedra in the same regions; a film has no tetrahedra. Read from the
    mesh, so it holds for a mesh saved and loaded again.

    Parameters
    ----------
    mesh : ngsolve.Mesh
        The mesh.
    regions : iterable of str, optional
        The regions to look at. Default: all.

    Returns
    -------
    bool
        True if those regions hold elements, all of them prisms.
    """
    elements = mesh.ngmesh.Elements3D().NumPy()
    if regions is not None:
        names = list(mesh.GetMaterials())
        asked = set(regions)
        wanted = {number + 1 for number, name in enumerate(names) if name in asked}  # every domain of each name
        elements = elements[np.isin(elements["index"], list(wanted))]
    return len(elements) > 0 and bool(np.all(elements["type"] == NETGEN_PRISM))
