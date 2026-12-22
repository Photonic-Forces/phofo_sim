"""Building blocks for geometry builders.

2D outlines, slabs, the canonical naming of outside faces, and the probe lines of a box PML.

All lengths in µm. The functions return netgen.occ shapes, except the shapes as data: `ellipse`, `circle`,
`rectangle` and `polygon` give an Ellipse or a Polygon, a few numbers that a run folder can save and that know
their OCC face, the points along their outline and their mirror image (geom.slab builds from them).

Two traps of netgen.occ 6.2.2608 are handled here, so that builders do not meet them:

* ``WorkPlane().Ellipse(a, b)`` needs the first semi-axis to be the larger one along the work plane's x direction;
  with a < b it crashes Python (access violation). `ellipse_face` turns the work plane instead.
* After a boolean operation, the bounding box of a face with curved edges is padded by up to about 1e-5 µm, so
  "the face lies in the plane y = 0" cannot be tested on the bounding box. `on_plane` tests the vertices and the
  centre of the face instead.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass
from math import acos, radians, sin, tan
from typing import TYPE_CHECKING

import numpy as np

from ..units import AXES

if TYPE_CHECKING:
    from collections.abc import Callable, Iterable, Mapping, Sequence
    from typing import Any

    import shapely
    from netgen.occ import Face, Solid, TopoDS_Shape, gp_Pnt
    from numpy.typing import ArrayLike, NDArray

    from ..model.features import Feature
    from ..model.symmetry import MirrorPlane

PERIMETER_INSET = 0.002  # µm: the perimeter probe points lie this far from a hole's wall, in the material
PLANE_TOLERANCE = 1e-9  # µm: a face lies in a plane if its vertices and centre are this close to it


# ------------------------------------------------------------------------------------------------ 2D outlines


def ellipse_face(xc: float, yc: float, semi_x: float, semi_y: float, z: float = 0.0) -> Face:
    """Elliptical face in a plane of constant z.

    Parameters
    ----------
    xc : float
        The x of the centre, in µm.
    yc : float
        The y of the centre, in µm.
    semi_x : float
        The semi-axis along x, in µm.
    semi_y : float
        The semi-axis along y, in µm.
    z : float, default 0.0
        The plane the face lies in, in µm.

    Returns
    -------
    netgen.occ.Face
        The face. The larger semi-axis may be along x or along y (see the module docstring).

    Raises
    ------
    ValueError
        If a semi-axis is not positive.
    """
    from netgen.occ import Axes, Pnt, WorkPlane, X, Y, Z

    if semi_x <= 0 or semi_y <= 0:
        raise ValueError(f"Ellipse semi-axes must be positive, not ({semi_x}, {semi_y}).")
    if abs(semi_x - semi_y) < 1e-12:
        return WorkPlane(Axes(Pnt(xc, yc, z), n=Z, h=X)).Circle(semi_x).Face()
    if semi_x > semi_y:
        return WorkPlane(Axes(Pnt(xc, yc, z), n=Z, h=X)).Ellipse(semi_x, semi_y).Face()
    # The larger semi-axis along y: put the work plane's x direction along y (see the module docstring).
    return WorkPlane(Axes(Pnt(xc, yc, z), n=Z, h=Y)).Ellipse(semi_y, semi_x).Face()


def ellipse_points(
    xc: float,
    yc: float,
    semi_x: float,
    semi_y: float,
    z: float,
    start_degrees: float = 0.0,
    end_degrees: float = 360.0,
    points: int = 64,
    inset: float = 0.0,
) -> NDArray[np.floating]:
    """Points on an elliptical outline, from a start to an end angle.

    Parameters
    ----------
    xc : float
        The x of the centre, in µm.
    yc : float
        The y of the centre, in µm.
    semi_x : float
        The semi-axis along x, in µm.
    semi_y : float
        The semi-axis along y, in µm.
    z : float
        The z of the points, in µm.
    start_degrees : float, default 0.0
        The angle of the first point, in degrees from the x axis.
    end_degrees : float, default 360.0
        The angle of the last point, in degrees from the x axis.
    points : int, default 64
        The number of points.
    inset : float, default 0.0
        A value above 0 moves the points outwards by that distance (µm), off the hole wall into the material
        around the hole.

    Returns
    -------
    ndarray of float, shape (points, 3)
        The points (x, y, z), in µm.
    """
    angle = np.radians(np.linspace(start_degrees, end_degrees, points))
    x = (semi_x + inset) * np.cos(angle) + xc
    y = (semi_y + inset) * np.sin(angle) + yc
    return np.stack([x, y, np.full_like(x, z)], axis=1)


def round_polygon(vertices: Sequence[ArrayLike], radii: Sequence[float]) -> list[tuple[Any, ...]]:
    """A closed polygon with circular fillets, as line and arc segments.

    (From the group's earlier snowflake code.)

    Parameters
    ----------
    vertices : sequence of array_like of float, shape (2,)
        The corner points ``[(x, y), ...]``, in µm.
    radii : sequence of float
        The fillet radius at each corner (µm), 0 for a sharp corner.

    Returns
    -------
    list of tuple
        The segments in order round the polygon: ``("line", p, q)`` from p to q, and ``("arc", p, m, q)`` from p
        through m to q, each point an array (x, y).
    """
    n = len(vertices)
    corners = []
    for i, vertex in enumerate(vertices):
        vertex = np.asarray(vertex, float)
        if radii[i] == 0:
            corners.append((vertex, vertex, vertex))
            continue
        to_previous = np.asarray(vertices[i - 1], float) - vertex
        to_next = np.asarray(vertices[(i + 1) % n], float) - vertex
        to_previous /= np.linalg.norm(to_previous)
        to_next /= np.linalg.norm(to_next)
        half_angle = acos(np.clip(to_previous @ to_next, -1, 1)) / 2
        radius = radii[i]
        setback = radius / tan(half_angle)
        bisector = (to_previous + to_next) / np.linalg.norm(to_previous + to_next)
        corners.append(
            (
                vertex + to_previous * setback,
                vertex + bisector * (radius / sin(half_angle) - radius),
                vertex + to_next * setback,
            )
        )
    segments = []
    for i, (start, middle, end) in enumerate(corners):
        if radii[i] != 0:
            segments.append(("arc", start, middle, end))
        following = corners[(i + 1) % n][0]
        if np.linalg.norm(following - end) > 1e-7:
            segments.append(("line", end, following))
    return segments


def face_from_segments(segments: Iterable[tuple[Any, ...]], z: float = 0.0) -> Face:
    """OCC face from `round_polygon` segments, in a plane of constant z.

    Parameters
    ----------
    segments : iterable of tuple
        The outline, as `round_polygon` gives it: ``("line", p, q)`` and ``("arc", p, m, q)``.
    z : float, default 0.0
        The plane the face lies in, in µm.

    Returns
    -------
    netgen.occ.Face
        The face inside the outline.
    """
    from netgen.occ import ArcOfCircle, Face, Pnt, Segment, Wire

    def point(p):
        return Pnt(float(p[0]), float(p[1]), z)

    edges = []
    for segment in segments:
        if segment[0] == "line":
            edges.append(Segment(point(segment[1]), point(segment[2])))
        else:
            edges.append(ArcOfCircle(point(segment[1]), point(segment[2]), point(segment[3])))
    return Face(Wire(edges))


def segment_points(
    segments: Iterable[tuple[Any, ...]], z: float = 0.0, spacing: float = 0.004, inset: float = PERIMETER_INSET
) -> NDArray[np.floating]:
    """Points along an anticlockwise outline of `round_polygon` segments, moved off the wall.

    Parameters
    ----------
    segments : iterable of tuple
        The outline, anticlockwise, as `round_polygon` gives it.
    z : float, default 0.0
        The z of the points, in µm.
    spacing : float, default 0.004
        The points are at most this far apart, in µm.
    inset : float, default PERIMETER_INSET
        The points are moved this far (µm) off the wall to the outside of the outline (into the silicon around a
        hole).

    Returns
    -------
    ndarray of float, shape (n, 3)
        The points (x, y, z), in µm. The first point is repeated at the end, so the points close the outline.
    """
    dense = []
    for segment in segments:
        if segment[0] == "line":
            start, end = np.asarray(segment[1], float), np.asarray(segment[2], float)
            n = max(2, int(np.ceil(np.linalg.norm(end - start) / spacing)))
            dense.append(start + np.linspace(0, 1, n, endpoint=False)[:, None] * (end - start))
        else:
            dense.append(arc_points(*segment[1:], spacing))
    dense = np.concatenate(dense)
    # Outward (into the silicon) normal of an anticlockwise outline: the tangent turned clockwise. At a sharp
    # corner the central difference gives the bisector, which also points into the silicon.
    tangent = np.roll(dense, -1, axis=0) - np.roll(dense, 1, axis=0)
    normal = np.stack([tangent[:, 1], -tangent[:, 0]], axis=1)
    normal /= np.linalg.norm(normal, axis=1)[:, None]
    moved = np.vstack([dense, dense[:1]]) + inset * np.vstack([normal, normal[:1]])
    return np.column_stack([moved, np.full(len(moved), z)])


def arc_points(start: ArrayLike, middle: ArrayLike, end: ArrayLike, spacing: float) -> NDArray[np.floating]:
    """Points on the circular arc through three points, without the end point.

    Parameters
    ----------
    start : array_like of float, shape (2,)
        The first point (x, y) of the arc, in µm.
    middle : array_like of float, shape (2,)
        A point (x, y) on the arc between the two ends, in µm.
    end : array_like of float, shape (2,)
        The last point (x, y) of the arc, in µm.
    spacing : float
        The points are at most this far apart along the arc, in µm.

    Returns
    -------
    ndarray of float, shape (n, 2)
        The points (x, y) from `start` on, equally spaced, without `end`; at least two.
    """
    start, middle, end = (np.asarray(p, float) for p in (start, middle, end))
    # The centre: equally far from the three points.
    matrix = 2 * np.array([middle - start, end - start])
    centre = np.linalg.solve(matrix, [middle @ middle - start @ start, end @ end - start @ start])
    radius = np.linalg.norm(start - centre)
    angles = [np.arctan2(*(p - centre)[::-1]) for p in (start, middle, end)]
    turn = (angles[2] - angles[0]) % (2 * np.pi)
    if (angles[1] - angles[0]) % (2 * np.pi) > turn:  # the arc runs the other way round
        turn -= 2 * np.pi
    n = max(2, int(np.ceil(abs(turn) * radius / spacing)))
    phi = angles[0] + turn * np.linspace(0, 1, n, endpoint=False)
    return centre + radius * np.stack([np.cos(phi), np.sin(phi)], axis=1)


# ------------------------------------------------------------------------------------------ shapes as data

KEY_DECIMALS = 9  # two shapes are the same if their numbers agree to this many decimals (µm)
ARC_SAMPLE = 0.002  # µm: the spacing of the points that stand for an arc or an ellipse in a shape's region


@dataclass(frozen=True)
class Ellipse:
    """An ellipse centred at (x, y) with semi-axes semi_x along x and semi_y along y (µm).

    Make it with `ellipse` or `circle`.

    Parameters
    ----------
    x : float
        The x of the centre, in µm.
    y : float
        The y of the centre, in µm.
    semi_x : float
        The semi-axis along x, in µm.
    semi_y : float
        The semi-axis along y, in µm.
    kind : str, default "ellipse"
        The name of the shape in its ``asdict()`` form, by which `shape_from_dict` finds the class. Leave it as
        it is.

    Raises
    ------
    ValueError
        If a semi-axis is not positive.
    """

    x: float
    y: float
    semi_x: float
    semi_y: float
    kind: str = "ellipse"

    def __post_init__(self) -> None:
        if min(self.semi_x, self.semi_y) <= 0:
            raise ValueError(f"Ellipse semi-axes must be positive, not ({self.semi_x}, {self.semi_y}).")

    def face(self, z: float = 0.0) -> Face:
        """The shape as an OCC face in a plane of constant z.

        Parameters
        ----------
        z : float, default 0.0
            The plane the face lies in, in µm.

        Returns
        -------
        netgen.occ.Face
            The face inside the outline.
        """
        return ellipse_face(self.x, self.y, self.semi_x, self.semi_y, z)

    def points(self, z: float = 0.0, spacing: float = 0.004, inset: float = 0.0) -> NDArray[np.floating]:
        """Points along the outline, anticlockwise.

        The four ends of the axes are among them: where neighbouring holes of a row or a lattice come closest.

        Parameters
        ----------
        z : float, default 0.0
            The z of the points, in µm.
        spacing : float, default 0.004
            The points are at most this far apart, in µm.
        inset : float, default 0.0
            A value above 0 moves the points that far outwards (µm), off a hole's wall into the material around it.

        Returns
        -------
        ndarray of float, shape (n, 3)
            The points (x, y, z), in µm, the first repeated at the end.
        """
        n = 4 * max(4, int(np.ceil(self.perimeter / spacing / 4))) + 1
        return ellipse_points(self.x, self.y, self.semi_x, self.semi_y, z, points=n, inset=inset)

    @property
    def perimeter(self) -> float:
        """The length of the outline (µm), from Ramanujan's approximation."""
        a, b = self.semi_x, self.semi_y
        return float(np.pi * (3 * (a + b) - np.sqrt((3 * a + b) * (a + 3 * b))))  # Ramanujan, to 1e-4 here

    def bounds(self) -> tuple[float, float, float, float]:
        """The box around the shape.

        Returns
        -------
        tuple of float
            (x_low, y_low, x_high, y_high), in µm.
        """
        return self.x - self.semi_x, self.y - self.semi_y, self.x + self.semi_x, self.y + self.semi_y

    def region(self) -> shapely.Polygon:
        """The shape as a Shapely polygon, for distances, overlaps and clipping in the plane (geom.slab).

        Returns
        -------
        shapely.Polygon
            The polygon through points on the outline ``ARC_SAMPLE`` apart.
        """
        import shapely

        return shapely.Polygon(self.points(spacing=ARC_SAMPLE)[:-1, :2])

    def mirrored(self, axis: str) -> Ellipse:
        """Its mirror image in the plane x = 0 or y = 0.

        Parameters
        ----------
        axis : {"x", "y"}
            ``"x"`` for the plane x = 0, ``"y"`` for the plane y = 0.

        Returns
        -------
        Ellipse
            The mirror image.
        """
        sign = (-1.0, 1.0) if axis == "x" else (1.0, -1.0)
        return Ellipse(sign[0] * self.x, sign[1] * self.y, self.semi_x, self.semi_y)

    def moved(self, dx: float, dy: float) -> Ellipse:
        """A copy shifted by (dx, dy).

        Parameters
        ----------
        dx : float
            The shift along x, in µm.
        dy : float
            The shift along y, in µm.

        Returns
        -------
        Ellipse
            The shifted ellipse.
        """
        return Ellipse(self.x + dx, self.y + dy, self.semi_x, self.semi_y)

    def key(self) -> tuple[str | float, ...]:
        """The shape as rounded numbers: equal for two shapes that are the same to 1e-9 µm.

        Returns
        -------
        tuple
            ``"ellipse"``, then x, y, semi_x and semi_y rounded to ``KEY_DECIMALS`` decimals.
        """
        numbers = np.round([self.x, self.y, self.semi_x, self.semi_y], KEY_DECIMALS) + 0.0  # no -0.0
        return ("ellipse", *numbers.tolist())


@dataclass(frozen=True)
class Polygon:
    """A closed polygon with circular fillets (µm).

    Kept anticlockwise: corners given clockwise are turned round, each keeping its radius. Make it with `polygon`
    or `rectangle`.

    Parameters
    ----------
    vertices : tuple of (float, float)
        The corner points ``((x, y), ...)``, in µm, as `round_polygon` takes them.
    radii : tuple of float
        A fillet radius for each corner (µm); 0: sharp.
    kind : str, default "polygon"
        The name of the shape in its ``asdict()`` form, by which `shape_from_dict` finds the class. Leave it as
        it is.

    Raises
    ------
    ValueError
        If there are fewer than three corners, not one radius for each corner, a negative radius, or corners that
        enclose no area.
    """

    vertices: tuple[tuple[float, float], ...]
    radii: tuple[float, ...]
    kind: str = "polygon"

    def __post_init__(self) -> None:
        vertices = [(float(x), float(y)) for x, y in self.vertices]
        radii = [float(r) for r in self.radii]
        if len(vertices) < 3 or len(radii) != len(vertices):
            raise ValueError("A polygon needs at least three corners, and one fillet radius for each.")
        if min(radii) < 0:
            raise ValueError("Fillet radii cannot be negative.")
        x, y = np.array(vertices).T
        area = 0.5 * float(np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y))
        if abs(area) < 1e-12:
            raise ValueError("The polygon's corners enclose no area.")
        if area < 0:  # clockwise: turn it round, each corner keeping its radius
            vertices, radii = vertices[::-1], radii[::-1]
        object.__setattr__(self, "vertices", tuple(vertices))
        object.__setattr__(self, "radii", tuple(radii))

    def segments(self) -> list[tuple[Any, ...]]:
        """The outline as `round_polygon` segments.

        Returns
        -------
        list of tuple
            Lines ``("line", p, q)``, and arcs ``("arc", p, m, q)`` at the rounded corners.
        """
        return round_polygon(list(self.vertices), list(self.radii))

    def face(self, z: float = 0.0) -> Face:
        """The shape as an OCC face in a plane of constant z.

        Parameters
        ----------
        z : float, default 0.0
            The plane the face lies in, in µm.

        Returns
        -------
        netgen.occ.Face
            The face inside the outline.
        """
        return face_from_segments(self.segments(), z)

    def points(self, z: float = 0.0, spacing: float = 0.004, inset: float = 0.0) -> NDArray[np.floating]:
        """Points along the outline, anticlockwise.

        Parameters
        ----------
        z : float, default 0.0
            The z of the points, in µm.
        spacing : float, default 0.004
            The points are at most this far apart, in µm.
        inset : float, default 0.0
            A value above 0 moves the points that far outwards (µm), off a hole's wall into the material around it.

        Returns
        -------
        ndarray of float, shape (n, 3)
            The points (x, y, z), in µm, the first repeated at the end.
        """
        return segment_points(self.segments(), z, spacing, inset)

    def bounds(self) -> tuple[float, float, float, float]:
        """The box around the shape.

        Returns
        -------
        tuple of float
            (x_low, y_low, x_high, y_high), in µm.
        """
        points = self.points(spacing=0.002)[:, :2]
        return (*points.min(axis=0), *points.max(axis=0))

    def region(self) -> shapely.Polygon:
        """The shape as a Shapely polygon, for distances, overlaps and clipping in the plane (geom.slab).

        Returns
        -------
        shapely.Polygon
            The polygon with the straight sides as they are and the arcs as points ``ARC_SAMPLE`` apart.
        """
        import shapely

        corners = [
            np.array([segment[1]], float) if segment[0] == "line" else arc_points(*segment[1:], ARC_SAMPLE)
            for segment in self.segments()
        ]
        return shapely.Polygon(np.concatenate(corners))

    def mirrored(self, axis: str) -> Polygon:
        """Its mirror image in the plane x = 0 or y = 0.

        Parameters
        ----------
        axis : {"x", "y"}
            ``"x"`` for the plane x = 0, ``"y"`` for the plane y = 0.

        Returns
        -------
        Polygon
            The mirror image.
        """
        sign = (-1.0, 1.0) if axis == "x" else (1.0, -1.0)
        return Polygon(tuple((sign[0] * x, sign[1] * y) for x, y in self.vertices), self.radii)

    def moved(self, dx: float, dy: float) -> Polygon:
        """A copy shifted by (dx, dy).

        Parameters
        ----------
        dx : float
            The shift along x, in µm.
        dy : float
            The shift along y, in µm.

        Returns
        -------
        Polygon
            The shifted polygon.
        """
        return Polygon(tuple((x + dx, y + dy) for x, y in self.vertices), self.radii)

    def key(self) -> tuple[str | float, ...]:
        """The shape as rounded numbers, starting from its lowest corner.

        Equal for two shapes that are the same to 1e-9 µm, whichever corner they were written from.

        Returns
        -------
        tuple
            ``"polygon"``, then x, y and the fillet radius of each corner, rounded to ``KEY_DECIMALS`` decimals.
        """
        rows = np.round(np.column_stack([np.array(self.vertices), self.radii]), KEY_DECIMALS) + 0.0  # no -0.0
        rows = [tuple(row) for row in rows.tolist()]
        first = rows.index(min(rows))
        return ("polygon", *(number for row in rows[first:] + rows[:first] for number in row))


def ellipse(xc: float, yc: float, semi_x: float, semi_y: float) -> Ellipse:
    """An ellipse, as a shape that is data.

    Parameters
    ----------
    xc : float
        The x of the centre, in µm.
    yc : float
        The y of the centre, in µm.
    semi_x : float
        The semi-axis along x, in µm.
    semi_y : float
        The semi-axis along y, in µm.

    Returns
    -------
    Ellipse
        The ellipse.
    """
    return Ellipse(float(xc), float(yc), float(semi_x), float(semi_y))


def circle(xc: float, yc: float, radius: float) -> Ellipse:
    """A circle, as a shape that is data.

    Parameters
    ----------
    xc : float
        The x of the centre, in µm.
    yc : float
        The y of the centre, in µm.
    radius : float
        The radius, in µm.

    Returns
    -------
    Ellipse
        The circle, as an ellipse with equal semi-axes.
    """
    return ellipse(xc, yc, radius, radius)


def polygon(vertices: Iterable[Iterable[float]], radii: float | Iterable[float] = 0.0) -> Polygon:
    """A closed polygon with circular fillets, as a shape that is data.

    Parameters
    ----------
    vertices : iterable of (float, float)
        The corner points ``[(x, y), ...]``, in µm.
    radii : float or iterable of float, default 0.0
        The fillet radius (µm): one for every corner, or a list with one for each (0: sharp).

    Returns
    -------
    Polygon
        The polygon through the corner points.
    """
    vertices = [tuple(v) for v in vertices]
    radii = [float(radii)] * len(vertices) if np.isscalar(radii) else list(radii)
    return Polygon(tuple(vertices), tuple(radii))


def rectangle(length: float, width: float, centre: tuple[float, float] = (0.0, 0.0), fillet: float = 0.0) -> Polygon:
    """A rectangle with rounded corners, as a shape that is data.

    Parameters
    ----------
    length : float
        The size along x, in µm.
    width : float
        The size along y, in µm.
    centre : (float, float), default (0.0, 0.0)
        The (x, y) of the middle of the rectangle, in µm.
    fillet : float, default 0.0
        The radius with which the corners are rounded, in µm.

    Returns
    -------
    Polygon
        The rectangle.

    Raises
    ------
    ValueError
        If `length` or `width` is not positive.
    """
    if min(length, width) <= 0:
        raise ValueError(f"A rectangle needs a positive length and width, not {length} x {width}.")
    (xc, yc), a, b = centre, length / 2, width / 2
    return polygon([(xc - a, yc - b), (xc + a, yc - b), (xc + a, yc + b), (xc - a, yc + b)], fillet)


SHAPES = {"ellipse": Ellipse, "polygon": Polygon}


def shape_from_dict(values: Mapping[str, Any]) -> Ellipse | Polygon:
    """A shape from its ``asdict()`` form (a run recipe).

    Parameters
    ----------
    values : dict
        ``{"kind": "ellipse", ...}`` or ``{"kind": "polygon", ...}``, with the fields of that shape.

    Returns
    -------
    Ellipse or Polygon
        The shape.

    Raises
    ------
    ValueError
        If ``"kind"`` is missing or names no shape.
    """
    values = dict(values)
    kind = values.pop("kind", None)
    if kind not in SHAPES:
        raise ValueError(f"Unknown shape kind {kind!r}; the shapes are {sorted(SHAPES)}.")
    return SHAPES[kind](**values)


# ------------------------------------------------------------------------------------------------- solids


def extrude(
    face: TopoDS_Shape, z_bottom: float, z_top: float, sidewall: float | None = None, drawn: str = "bottom"
) -> TopoDS_Shape:
    """A solid from a face in the plane z = 0, from one z to another; its walls vertical or sloped.

    With a `sidewall` angle the walls are sloped as an etch leaves them: the face is drawn at one end (`drawn`) and
    its outline moved in at the other end by ``(z_top - z_bottom) / tan(sidewall)``, every wire of it along its
    normal (the outer edge in, the holes out, at 75° from horizontal a 300 nm film by 80 nm). A straight side
    becomes a sloped plane and sharp corners stay sharp (where two such planes meet); a fillet of radius r becomes a
    cone, r - inset at the other end round a block's corner and r + inset in a re-entrant corner. The solid is the
    loft (``ThruSections``) between the two outlines, a hole's loft cut out of it.

    Parameters
    ----------
    face : netgen.occ.TopoDS_Shape
        A face in the plane z = 0 (a ``netgen.occ.Face``, or what a boolean operation on faces gives: several
        faces give several solids, as a Compound).
    z_bottom : float
        The z at which the solid starts, in µm.
    z_top : float
        The z at which the solid ends, in µm.
    sidewall : float, optional
        The walls' angle in degrees from horizontal (the film's plane), between 0 and 180: below 90 the solid
        narrows upwards (a ridge etched from above), above 90 it widens. Default: vertical walls, the plain
        extrusion.
    drawn : {"bottom", "top"}, default "bottom"
        With a `sidewall`: the end whose outline `face` is, at `z_bottom` or at `z_top` (a paper that gives the
        widths of the top face). The other end's outline is moved from it.

    Returns
    -------
    netgen.occ.TopoDS_Shape
        The solid (a Compound for several faces with a `sidewall`).

    Raises
    ------
    ValueError
        With a `sidewall`: if it is not between 0 and 180 degrees; if `drawn` is neither ``"bottom"`` nor
        ``"top"``; if `z_top` is not above `z_bottom`; or if moving the outline collapses part of the face: a part
        narrower than twice the inset, a convex fillet (or a curve) of smaller radius than the inset, holes that
        merge or close.
    """
    from netgen.occ import Z

    if sidewall is None or sidewall == 90:
        return face.Extrude((z_top - z_bottom) * Z).Move((0, 0, z_bottom))
    return _tapered(face, z_bottom, z_top, float(sidewall), drawn)


def _tapered(face: TopoDS_Shape, z_bottom: float, z_top: float, sidewall: float, drawn: str) -> TopoDS_Shape:
    """`extrude` with sloped walls: per face, the loft of each wire and its moved copy, the holes' lofts cut out."""
    from netgen.occ import Compound, ThruSections, Wire

    if not 0 < sidewall < 180:
        raise ValueError(f"sidewall is an angle from horizontal between 0 and 180 degrees, not {sidewall}.")
    if drawn not in ("bottom", "top"):
        raise ValueError(f'drawn must be "bottom" or "top", not {drawn!r}.')
    if not z_top > z_bottom:
        raise ValueError(f"A sloped extrusion needs z_top above z_bottom, not {z_bottom} to {z_top} µm.")
    inset = (z_top - z_bottom) / tan(radians(sidewall))
    # The other end's outline, moved outwards (out of the material) by `shift`: in from the bottom, out from the top.
    shift = -inset if drawn == "bottom" else inset
    z_drawn, z_other = (z_bottom, z_top) if drawn == "bottom" else (z_top, z_bottom)
    solids = []
    for piece in face.faces:
        rings = [_Ring(wire) for wire in piece.wires]
        rings.sort(key=lambda ring: -ring.polygon.area)  # the outer wire first
        _check_offset(rings, shift, sidewall)
        lofts = []
        for i, ring in enumerate(rings):
            ring.orient(anticlockwise=i == 0)  # the material on its left
            ends = {z_drawn: Wire(ring.moved(0.0)), z_other: Wire(ring.moved(shift))}
            lofts.append(ThruSections([ends[z].Move((0, 0, z)) for z in (z_bottom, z_top)], True))
        solid = lofts[0]
        for hole in lofts[1:]:
            solid = solid - hole
        solids.append(solid)
    return solids[0] if len(solids) == 1 else Compound(solids)


def _collapse_message(shift: float, sidewall: float, what: str) -> str:
    return (
        f"A sidewall of {sidewall:g}° moves the outline {abs(shift) * 1e3:.4g} nm {'in' if shift < 0 else 'out'} "
        f"at the other end, and {what}. Make the walls steeper, the film thinner, or the narrow parts and fillets "
        f"larger than the inset (a convex fillet must be 0 or larger than it)."
    )


SIDEWALL_SAMPLES = 16  # points per edge (+1) by which an edge is classed (line, arc, curve) and checked
CURVE_PIECES = 16  # a curve that is no line or arc (an ellipse) is drawn as this many pieces of spline,
CURVE_POINTS = 4  # each through this many points and the next piece's first
# Tolerances of the sidewall's geometry, in µm or relative to the sizes compared (the outline is drawn in µm, with
# features from 10 nm up; OCC keeps points to 1e-7 µm):
STRAIGHT = 1e-9  # relative to the edge's extent: how far from its chord a line's points may be
PARALLEL = 1e-9  # the cross product of two unit tangents below which they meet smoothly (no corner)
COLLINEAR = 1e-18  # µm²: the determinant of three sample points below which they lie on a line (no circle through them)
COLLINEAR_CHECK = 1e-14  # µm²: the same for the collapse check's three consecutive points, more closely spaced
RADIUS_ROUND_OFF = 1e-6  # relative: a line or an arc of radius |shift| (to this) closes to a point
CURVE_RADIUS_MARGIN = 0.01  # relative: a curve within 1 % of |shift| is refused (its radius is from sample points)


class _Ring:
    """A closed wire of a face as edges end to end, sampled: what `_tapered` moves along its normal.

    ``edges`` are the wire's edges in order round the ring; ``reversed[i]`` says that edge i runs against the
    ring's direction, and ``kinds[i]`` is its kind ("line", "arc" or "curve"). `orient` turns the ring so that the
    material lies on its left; `moved` gives the edges of the copy moved outwards (to the right) by a distance.
    """

    def __init__(self, wire: TopoDS_Shape) -> None:
        import shapely

        left = [(edge, _edge_samples(edge, SIDEWALL_SAMPLES)) for edge in wire.edges]  # each with its samples
        first, samples = left.pop(0)
        self.edges, self.reversed, self._samples = [first], [False], [samples]
        while left:  # each next edge the one that starts (or ends) where the last one ended
            points = self._samples[-1][0]
            end = points[0] if self.reversed[-1] else points[-1]
            edge, samples = left.pop(min(range(len(left)), key=lambda i: _gap(left[i][1][0], end)))
            points = samples[0]
            self.edges.append(edge)
            self._samples.append(samples)
            self.reversed.append(bool(np.linalg.norm(points[-1] - end) < np.linalg.norm(points[0] - end)))
        self.kinds = [_edge_kind(samples[0]) for samples in self._samples]
        self.polygon = shapely.Polygon(np.concatenate([p for p, _ in self.samples()])).buffer(0)

    def samples(self) -> list[tuple[NDArray[np.floating], NDArray[np.floating]]]:
        """(points, unit tangents) of each edge, both (n, 2), in the ring's direction, `SIDEWALL_SAMPLES` + 1."""
        return [self._directed(i, samples) for i, samples in enumerate(self._samples)]

    def dense_samples(self, index: int) -> tuple[NDArray[np.floating], NDArray[np.floating]]:
        """(points, unit tangents) of one edge, ``CURVE_PIECES * CURVE_POINTS + 1``, in the ring's direction."""
        return self._directed(index, _edge_samples(self.edges[index], CURVE_PIECES * CURVE_POINTS))

    def _directed(
        self, index: int, samples: tuple[NDArray[np.floating], NDArray[np.floating]]
    ) -> tuple[NDArray[np.floating], NDArray[np.floating]]:
        points, tangents = samples
        return (points[::-1], -tangents[::-1]) if self.reversed[index] else (points, tangents)

    def orient(self, anticlockwise: bool) -> None:
        """Turn the ring round if needed: anticlockwise for the outer wire, clockwise for a hole, so that the
        material lies on its left."""
        points = np.concatenate([p for p, _ in self.samples()])
        x, y = points.T
        if (np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y) > 0) != anticlockwise:
            self.edges, self.reversed = self.edges[::-1], [not r for r in self.reversed[::-1]]
            self._samples, self.kinds = self._samples[::-1], self.kinds[::-1]

    def moved(self, shift: float) -> list[TopoDS_Shape]:
        """The ring's edges redrawn, moved `shift` µm to its right (out of the material, once `orient`ed); 0: in
        place.

        Both ends of a loft are drawn by this, so that their edges match one to one and each point of one end is
        joined to the point it moved from along the normal: a line stays a line and an arc an arc (concentric; a
        whole circle as two halves); another curve (an ellipse) becomes `CURVE_PIECES` pieces of spline through its
        points moved along their normals (one spline would be joined to its copy by arc length, not along the
        normal: 0.4 % off in volume for an ellipse moved in by 80 % of its smallest radius of curvature, 2e-5 with
        16 pieces). Where two edges meet at an angle, the corner is where their moved tangent lines cross (exact
        between lines: two sloped planes meet there); where they meet smoothly, the moved ends coincide.
        """
        from netgen.occ import ArcOfCircle, Segment, SplineInterpolation

        sampled = self.samples()
        if len(sampled) == 1 and self.kinds[0] == "arc":
            return self._moved_circle(shift)
        corners = _moved_corners(sampled, shift)  # corners[i]: the moved start of edge i
        edges = []
        for i, ((points, tangents), kind) in enumerate(zip(sampled, self.kinds)):
            start, end = corners[i], corners[(i + 1) % len(sampled)]
            if kind == "line":
                edges.append(Segment(_pnt(start), _pnt(end)))
            elif kind == "arc":
                middle = len(points) // 2
                through = points[middle] + shift * _right(tangents[middle])
                edges.append(ArcOfCircle(_pnt(start), _pnt(through), _pnt(end)))
            else:  # pieces of spline: a loft joins the pieces' ends, so the points stay joined to where they moved from
                dense, dense_tangents = self.dense_samples(i)
                moved = [start, *(p + shift * _right(t) for p, t in zip(dense[1:-1], dense_tangents[1:-1])), end]
                for k in range(CURVE_PIECES):
                    piece = moved[k * CURVE_POINTS : (k + 1) * CURVE_POINTS + 1]
                    edges.append(SplineInterpolation([_pnt(p) for p in piece]))
        return edges

    def _moved_circle(self, shift: float) -> list[TopoDS_Shape]:
        """A whole circle (one edge, an arc) moved: two half arcs."""
        from netgen.occ import ArcOfCircle

        points, tangents = self.samples()[0]
        quarter = len(points) // 4
        ring = [points[k * quarter] + shift * _right(tangents[k * quarter]) for k in range(4)]
        return [
            ArcOfCircle(_pnt(ring[0]), _pnt(ring[1]), _pnt(ring[2])),
            ArcOfCircle(_pnt(ring[2]), _pnt(ring[3]), _pnt(ring[0])),
        ]


def _gap(points: NDArray[np.floating], end: NDArray[np.floating]) -> float:
    """How far the nearer end of an edge (its sample points) is from a point."""
    return float(min(np.linalg.norm(points[[0, -1]] - end, axis=1)))


def _right(tangent: NDArray[np.floating]) -> NDArray[np.floating]:
    """The unit normal to the right of a unit tangent."""
    return np.array([tangent[1], -tangent[0]])


def _pnt(point: NDArray[np.floating]) -> Any:
    """A point (x, y) as an OCC point in the plane z = 0."""
    from netgen.occ import Pnt

    return Pnt(float(point[0]), float(point[1]), 0.0)


def _moved_corners(
    sampled: list[tuple[NDArray[np.floating], NDArray[np.floating]]], shift: float
) -> list[NDArray[np.floating]]:
    """The moved start of each edge of a ring: where the moved tangent lines of it and the edge before cross, or the
    middle of their moved ends where they meet smoothly."""
    corners = []
    for i in range(len(sampled)):
        p_end, t_end = sampled[i - 1][0][-1], sampled[i - 1][1][-1]
        p_start, t_start = sampled[i][0][0], sampled[i][1][0]
        a, b = p_end + shift * _right(t_end), p_start + shift * _right(t_start)
        cross = t_end[0] * t_start[1] - t_end[1] * t_start[0]
        if abs(cross) < PARALLEL:
            corners.append((a + b) / 2)
        else:  # a + s t_end = b + u t_start
            s, _ = np.linalg.solve(np.column_stack([t_end, -t_start]), b - a)
            corners.append(a + s * t_end)
    return corners


def _edge_samples(edge: TopoDS_Shape, samples: int) -> tuple[NDArray[np.floating], NDArray[np.floating]]:
    """`samples` + 1 points (x, y) along an edge, its ends included, and the unit tangents there."""
    low, high = edge.parameter_interval
    parameters = np.linspace(low, high, samples + 1)
    points = np.array([[p.x, p.y] for p in (edge.Value(s) for s in parameters)])
    tangents = np.array([[v.x, v.y] for v in (edge.Tangent(s) for s in parameters)])
    return points, tangents / np.linalg.norm(tangents, axis=1)[:, None]


def _circle_through(
    p: NDArray[np.floating], m: NDArray[np.floating], q: NDArray[np.floating], collinear: float
) -> NDArray[np.floating] | None:
    """The centre of the circle through three points, or None where they lie on a line (`collinear`, µm²)."""
    matrix = 2 * np.array([m - p, q - p])
    if abs(np.linalg.det(matrix)) < collinear:
        return None
    return np.linalg.solve(matrix, [m @ m - p @ p, q @ q - p @ p])


def _edge_kind(points: NDArray[np.floating]) -> str:
    """ "line", "arc" or "curve", from points along an edge."""
    tolerance = STRAIGHT * max(1.0, float(np.ptp(points, axis=0).max()))
    p, q = points[0], points[-1]
    chord = q - p
    if np.linalg.norm(chord) > tolerance:
        off_line = np.abs(chord[0] * (points[:, 1] - p[1]) - chord[1] * (points[:, 0] - p[0])) / np.linalg.norm(chord)
        if off_line.max() < tolerance:
            return "line"
    third = len(points) // 3
    centre = _circle_through(points[0], points[third], points[2 * third], COLLINEAR)
    if centre is None:
        return "curve"
    return "arc" if np.ptp(np.linalg.norm(points - centre, axis=1)) < tolerance else "curve"


def _check_offset(rings: list[_Ring], shift: float, sidewall: float) -> None:
    """Refuse a move of the outline that changes the face's topology or closes a curve to a point.

    The face (the outer ring less the holes, sampled), buffered by `shift` with mitred corners, must keep one piece
    and its holes; and no edge may curve round the side it moves towards more tightly than |shift|: a convex curve
    (its centre of curvature in the material) moving in, a concave one moving out. The radius of curvature is that
    of the circle through three consecutive sample points: exact on an arc; on another curve (an ellipse) sampled
    as densely as `moved` draws it, and refused within `CURVE_RADIUS_MARGIN` of |shift|, as three points a
    sample apart overestimate the radius at the apex (by 5 % for an ellipse sampled 16 to an edge).
    """
    import shapely

    region = rings[0].polygon
    for ring in rings[1:]:
        region = region.difference(ring.polygon)
    moved = region.buffer(shift, join_style="mitre", mitre_limit=100.0)
    parts = [part for part in shapely.get_parts(moved) if part.area > 0]
    if len(parts) != 1 or len(parts[0].interiors) != len(rings) - 1:
        raise ValueError(_collapse_message(shift, sidewall, "that splits or closes the face"))
    shapely.prepare(region)
    for ring in rings:
        for index, kind in enumerate(ring.kinds):
            if kind == "line":
                continue
            curve = kind == "curve"
            points = ring.dense_samples(index)[0] if curve else ring.samples()[index][0]
            limit = abs(shift) * (1 + (CURVE_RADIUS_MARGIN if curve else RADIUS_ROUND_OFF))
            for p, m, q in zip(points[:-2], points[1:-1], points[2:]):
                centre = _circle_through(p, m, q, COLLINEAR_CHECK)
                if centre is None:
                    continue  # straight
                radius = float(np.linalg.norm(p - centre))
                if radius <= limit and region.contains(shapely.Point(centre)) == (shift < 0):
                    where = (
                        f"a curve of radius {radius * 1e3:.3g} nm near ({m[0]:.4g}, {m[1]:.4g}) µm closes to a point"
                    )
                    raise ValueError(_collapse_message(shift, sidewall, where))


def box(low: Iterable[float], high: Iterable[float]) -> Solid:
    """Box between two opposite corners.

    Parameters
    ----------
    low : iterable of float, shape (3,)
        One corner (x, y, z), in µm.
    high : iterable of float, shape (3,)
        The opposite corner (x, y, z), in µm.

    Returns
    -------
    netgen.occ.Solid
        The box.
    """
    from netgen.occ import Box, Pnt

    return Box(Pnt(*map(float, low)), Pnt(*map(float, high)))


def wedge(m: int, reach: float, z_low: float, z_high: float) -> tuple[Solid, MirrorPlane]:
    """A wedge of 180°/m about the z axis, from the plane y = 0: what cuts an axisymmetric structure of order m.

    A whispering-gallery standing wave cos(mφ) is even or odd about both planes of the wedge, so the wedge holds
    exactly the modes of azimuthal order m (and its multiples) of one class: the 3D equivalent of an axisymmetric
    model of order m. m = 2 is a quarter: a square, whose second plane is x = 0 (the triangle would be infinite).

    Parameters
    ----------
    m : int
        The azimuthal order, at least 2.
    reach : float
        How far the wedge reaches along x, in µm: beyond the structure it is to cut.
    z_low : float
        Its bottom, in µm.
    z_high : float
        Its top, in µm.

    Returns
    -------
    solid : netgen.occ.Solid
        The wedge, to intersect the structure's solids with.
    second_plane : MirrorPlane
        The mirror plane at 180°/m (the first is y = 0).

    Raises
    ------
    ValueError
        If `m` is less than 2.
    """
    from netgen.occ import WorkPlane

    from ..model import plane

    if m < 2:
        raise ValueError(f"m must be at least 2 (a quarter), not {m}.")
    angle = np.pi / m
    if m == 2:
        face = WorkPlane().MoveTo(0, 0).Rectangle(reach, reach).Face()
        second_plane = plane((1.0, 0.0, 0.0))
    else:
        face = WorkPlane().MoveTo(0, 0).LineTo(reach, 0).LineTo(reach, reach * np.tan(angle)).Close().Face()
        second_plane = plane((-np.sin(angle), np.cos(angle), 0.0))
    return face.Extrude(z_high - z_low).Move((0, 0, z_low)), second_plane


# ------------------------------------------------------------------------------------------- face naming


def _xyz(point: gp_Pnt) -> NDArray[np.floating]:
    return np.array([point.x, point.y, point.z])


def on_plane(face: Face, axis: int, value: float, tolerance: float = PLANE_TOLERANCE) -> bool:
    """Whether a face lies in a plane normal to x, y or z.

    Tested on the vertices and the centre of the face, not on its bounding box (see the module docstring).

    Parameters
    ----------
    face : netgen.occ.Face
        The face.
    axis : {0, 1, 2}
        The axis the plane is normal to: 0, 1, 2 for x, y, z.
    value : float
        The coordinate of the plane along that axis, in µm.
    tolerance : float, default PLANE_TOLERANCE
        How close to the plane the vertices and the centre must be, in µm.

    Returns
    -------
    bool
        True if the face lies in the plane.
    """
    points = [face.center] + [vertex.p for vertex in face.vertices]
    return all(abs(_xyz(p)[axis] - value) < tolerance for p in points)


def on_mirror(face: Face, mirror: MirrorPlane, tolerance: float = PLANE_TOLERANCE) -> bool:
    """Whether a face lies in a mirror plane, tested on its vertices and centre.

    Parameters
    ----------
    face : netgen.occ.Face
        The face.
    mirror : MirrorPlane
        The plane (a ``phofo_sim.model.symmetry.MirrorPlane``).
    tolerance : float, default PLANE_TOLERANCE
        How close to the plane the vertices and the centre must be, in µm.

    Returns
    -------
    bool
        True if the face lies in the plane.
    """
    points = [_xyz(face.center)] + [_xyz(vertex.p) for vertex in face.vertices]
    return mirror.contains(points, tolerance)


PERIODIC_TOLERANCE = 1e-6  # µm: a face is the copy of another if its centre and vertices are this close


def is_translated_copy(face: Face, other: Face, translation: ArrayLike, tolerance: float = PERIODIC_TOLERANCE) -> bool:
    """Whether one face is another shifted by a translation: same centre and vertices, moved.

    Parameters
    ----------
    face : netgen.occ.Face
        The face.
    other : netgen.occ.Face
        The face that may be its copy.
    translation : array_like of float, shape (3,)
        The shift from `face` to `other`, in µm.
    tolerance : float, default PERIODIC_TOLERANCE
        How close the shifted centre and vertices must be to those of `other`, in µm.

    Returns
    -------
    bool
        True if `other` is `face` shifted by `translation`.
    """
    if len(face.vertices) != len(other.vertices):
        return False
    if np.linalg.norm(_xyz(face.center) + translation - _xyz(other.center)) > tolerance:
        return False
    targets = [_xyz(v.p) for v in other.vertices]
    return all(min(np.linalg.norm(_xyz(v.p) + translation - t) for t in targets) < tolerance for v in face.vertices)


def name_outside_faces(
    shape: TopoDS_Shape,
    mirrors: Sequence[str] | Mapping[str, str | MirrorPlane | Sequence[float]] = (),
    periodic: Mapping[str, float | ArrayLike] | None = None,
    outer: Mapping[str, float | tuple[float, float]] | None = None,
    free: str | None = None,
) -> TopoDS_Shape:
    """Give the outside faces of a model their canonical names (phofo_sim/model), in place.

    Parameters
    ----------
    shape : netgen.occ.TopoDS_Shape
        The geometry of the model.
    mirrors : sequence of str, or dict of str to MirrorPlane, default ()
        Mirror planes, in any form a Structure takes: ``("y", "z")``, or ``{name: ps.plane(...)}``. Faces in a
        plane become ``sym_<name>``.
    periodic : dict of str to float or array_like, optional
        The lattice, in any form a Structure takes: ``{"x": period}`` or ``{name: lattice vector}``, in µm. A face
        whose copy, shifted by a lattice vector, is also a face of the shape becomes ``periodic_<name>``, and
        the two are identified as a periodic pair (so that netgen meshes them alike). This works for any cell
        shape: a box, a rhombus or a hexagon. But ``bloch.solve`` refuses a hexagon, which has more face pairs
        than lattice vectors (solve/eigen/bloch.py, ``check_identifications``).
    outer : dict of str to float or (float, float), optional
        ``{axis: coordinate}`` of the outer walls (the far side in each direction), in µm, whose faces become
        ``"outer"``; or ``{axis: (low, high)}`` for a wall on both sides. A face in a mirror plane keeps its
        ``sym_<name>``.
    free : str, optional
        A name for every outside face left after these (e.g. ``"free"``), but for the faces already named
        ``electrode<anything>`` or ``load<anything>`` (physics/piezo), which keep their names. Not given: they are
        left as they are.

    Returns
    -------
    netgen.occ.TopoDS_Shape
        The shape itself, its faces named.

    Raises
    ------
    ValueError
        If no face of the shape has a copy shifted by one of the lattice vectors.
    """
    from ..model.model import FREE_PREFIXES
    from ..model.symmetry import lattice_vectors, mirror_planes

    planes = mirror_planes(mirrors)
    lattice = lattice_vectors(periodic)
    outer = outer or {}
    faces = list(shape.faces)
    named = set()
    for index, face in enumerate(faces):
        for name, mirror in planes.items():
            if on_mirror(face, mirror):
                face.name = f"sym_{name}"
                named.add(index)
                break
    # Each face's centre once: only faces centred where the shifted face would be are compared in full (comparing
    # every pair took 41 s for a C-hole cell's ~750 faces).
    centres = np.array([_xyz(face.center) for face in faces]) if lattice else None
    for name, vector in lattice.items():
        pairs = []
        for i, face in enumerate(faces):
            if i in named:
                continue
            near = np.flatnonzero(np.linalg.norm(centres - (centres[i] + vector), axis=1) < PERIODIC_TOLERANCE)
            for j in near:
                other = faces[j]
                if j != i and j not in named and is_translated_copy(face, other, vector):
                    pairs.append((face, other))
                    named.update((i, j))
                    break
        if not pairs:
            raise ValueError(
                f"No face of the shape has a copy shifted by the lattice vector {name!r} "
                f"({', '.join(f'{c:g}' for c in vector)} µm). The two sides of a periodic cell must "
                f"be cut the same way, and the vector must be the shift between them."
            )
        identify_periodic(pairs, name, vector)
    for index, face in enumerate(faces):
        if index in named:
            continue
        for axis, walls in outer.items():
            if any(on_plane(face, AXES.index(axis), wall) for wall in np.atleast_1d(walls)):
                face.name = "outer"
                break
        else:
            if free is not None and not (face.name or "").startswith(FREE_PREFIXES):
                face.name = free
    return shape


def identify_periodic(pairs: Iterable[tuple[Face, Face]], name: str, translation: Iterable[float]) -> None:
    """Name each (face, copy) pair ``periodic_<name>`` and identify them as periodic.

    Parameters
    ----------
    pairs : iterable of (netgen.occ.Face, netgen.occ.Face)
        The pairs (face, copy), with copy = face + translation.
    name : str
        The name of the lattice vector.
    translation : iterable of float, shape (3,)
        The shift from each face to its copy, in µm.
    """
    from netgen.occ import IdentificationType, Translation, Vec

    for face, copy in pairs:
        face.name = copy.name = f"periodic_{name}"
        face.Identify(copy, f"periodic_{name}", IdentificationType.PERIODIC, Translation(Vec(*map(float, translation))))


KEPT_FACE_NAMES = ("sym_", "periodic_", "outer")
"""The face names (prefixes) that `name_electrodes` leaves alone: the mirror planes' ``sym_<a>``, the periodic faces'
``periodic_<a>`` and the clamped or grounded outer walls, ``outer``."""


def name_electrodes(
    shape: TopoDS_Shape, electrodes: str | Mapping[str, str] | Callable[[Solid], str | None]
) -> TopoDS_Shape:
    """Name the faces of conductors after their electrode, in place, but those in a mirror plane, periodic or outer.

    Every face of a conductor is its electrode (physics/piezo): its outside, and the faces it shares with the
    dielectric under it and the vacuum around it. The faces `name_outside_faces` names ``sym_<a>``,
    ``periodic_<a>`` or ``outer`` keep their names (`KEPT_FACE_NAMES`), so the two may run in either order: a
    conductor cut by a mirror plane keeps the mirror condition there, and one that runs into a clamped wall stays
    clamped.

    Parameters
    ----------
    shape : netgen.occ.TopoDS_Shape
        The glued geometry; or, with a str for `electrodes`, one conductor before it is glued, such as a gate that
        is cut out of the vacuum as a hole.
    electrodes : str, dict of str to str, or callable
        A str: every face of `shape` gets it. A dict ``{region: face name}``: the faces of the solids of each
        region, and of its parts ``<region>_pml`` and ``<region>_far`` (`geom.surroundings.light_in_the_centre`).
        A callable: the face name of a solid, or None for a solid that is no conductor (to tell conductors of one
        region apart by where they lie).

    Returns
    -------
    netgen.occ.TopoDS_Shape
        The shape itself, its faces named.

    Examples
    --------
    >>> P.name_electrodes(shape, {"al": "electrode_top"})
    >>> P.name_electrodes(shape, lambda solid: f"electrode_{'b' if solid.center.y > 0 else 'a'}"
    ...                   if solid.name == "al" else None)
    """
    if isinstance(electrodes, str):
        conductors = [(shape, electrodes)]
    else:
        if callable(electrodes):
            electrode_of = electrodes
        else:
            table = dict(electrodes)

            def electrode_of(solid: Solid) -> str | None:
                return table.get(solid.name.removesuffix("_far").removesuffix("_pml"))

        conductors = [(solid, electrode_of(solid)) for solid in shape.solids]
    for conductor, name in conductors:
        if name is None:
            continue
        for face in conductor.faces:
            if not (face.name or "").startswith(KEPT_FACE_NAMES):
                face.name = name
    return shape


def name_on_planes(
    shape: TopoDS_Shape,
    planes: Iterable[tuple[int, float]],
    name: str = "outer",
    regions: Iterable[str] | Callable[[str], bool] | None = None,
) -> TopoDS_Shape:
    """Name the faces that lie in planes normal to x, y or z, in place: the ends where a device is clamped, say.

    Parameters
    ----------
    shape : netgen.occ.TopoDS_Shape
        The glued geometry.
    planes : iterable of (int, float)
        (axis, coordinate) of each plane: axis 0, 1, 2 for x, y, z; the coordinate in µm (`on_plane`).
    name : str, default "outer"
        The faces' new name.
    regions : iterable of str, or callable, optional
        Only the faces of the solids of these regions, or of those whose region name the callable accepts. Default:
        the faces of every solid.

    Returns
    -------
    netgen.occ.TopoDS_Shape
        The shape itself.
    """
    planes = list(planes)
    if regions is None:
        wanted = None
    elif callable(regions):
        wanted = regions
    else:
        kept = set(regions)
        wanted = kept.__contains__
    for solid in shape.solids:
        if wanted is not None and not wanted(solid.name):
            continue
        for face in solid.faces:
            if any(on_plane(face, axis, value) for axis, value in planes):
                face.name = name
    return shape


# -------------------------------------------------------------------------------------------------- features


def box_pml_features(
    region_pml: str,
    walls: Mapping[tuple[int, int], Sequence[tuple[float, float]]],
    air_low: Sequence[float],
    air_high: Sequence[float],
    outer_low: Sequence[float],
    outer_high: Sequence[float],
    z_air: float,
    top: float,
    t: float,
    cut: Sequence[str],
    middle: Sequence[float] | None = None,
    names: Mapping[str, str] | None = None,
) -> list[Feature]:
    """The PML thickness of a box PML round a slab, as features.

    Probe lines through the air's PML on every side that has one and above, and through the slab's PML where it
    continues.

    Parameters
    ----------
    region_pml : str
        The region of the slab's PML, where the slab continues.
    walls : dict of (int, int) to list of (float, float)
        ``{(axis index, sign): [(x, y) of each face the slab continues through]}``, in µm. The first of each gets a
        line.
    air_low : sequence of float
        (x, y) where the air ends and the PML starts on the low side, in µm.
    air_high : sequence of float
        (x, y) where the air ends and the PML starts on the high side, in µm.
    outer_low : sequence of float
        (x, y) of the PML's outer walls on the low side, in µm.
    outer_high : sequence of float
        (x, y) of the PML's outer walls on the high side, in µm.
    z_air : float
        Where the air ends above the slab, in µm.
    top : float
        Where the PML ends above the slab, in µm.
    t : float
        The slab thickness, in µm.
    cut : sequence of str
        The axes (``"x"``, ``"y"``) with a mirror plane, which have no PML on their low side.
    middle : sequence of float, optional
        (x, y) that the lines through the air's PML pass, in µm. Default: the middle of the air.
    names : dict of str to str, optional
        ``{name: the name to give instead}``, for a builder that calls a line otherwise.

    Returns
    -------
    list of Feature
        The features, in the group ``"pml"``.
    """
    from ..model import features as ft

    middle = [(air_low[a] + air_high[a]) / 2 for a in (0, 1)] if middle is None else list(middle)
    names = names or {}
    above = (t / 2 + z_air) / 2  # in the air over the slab
    features = []
    for a, axis in enumerate("xy"):
        ends = [(f"+{axis}", 1, air_high[a], outer_high[a])]
        if axis not in cut:
            ends.append((f"-{axis}", -1, air_low[a], outer_low[a]))
        for label, sign, start, end in ends:
            points = [list(middle) + [above], list(middle) + [above]]
            points[0][a], points[1][a] = start, end
            name = f"PML along {axis}" if axis in cut else f"PML along {axis}, {label}"
            features.append(ft.across(names.get(name, name), [tuple(map(tuple, points))], group="pml", region="pml"))
            for x, y in walls.get((a, sign), [])[:1]:
                points = [[x, y, t / 4], [x, y, t / 4]]
                points[0][a], points[1][a] = start, end
                name = "PML in the slab, " + (axis if axis in cut else label)
                features.append(
                    ft.across(names.get(name, name), [tuple(map(tuple, points))], group="pml", region=region_pml)
                )
    features.append(
        ft.across("PML along z", [((*middle, z_air), (*middle, top))], group="pml", region="pml"),
    )
    return features


# --------------------------------------------------------------------------------------------------- recipes


def recipe_of(design: Any) -> dict[str, Any]:
    """A design as the dictionary a run folder saves.

    Parameters
    ----------
    design : dataclass instance
        The design.

    Returns
    -------
    dict
        Its type name under ``"type"``, and its fields.
    """
    return {"type": type(design).__name__, **asdict(design)}
