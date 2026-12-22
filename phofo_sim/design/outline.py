"""The outline of a black-and-white pixel design as smooth closed splines, for a body-fitted model of it.

A pixel design is judged in 3D on its own outline, not on pixels (phofo_sim.design, note 5): this module turns the
projected density rho_bar on a PixelGrid into periodic cubic splines, checks how far they are from the pixels, and
draws them as an OCC face cut to a window, ready to extrude into a slab. It also moves the outline by a geometric
offset, the real etch tolerance (note 2). numpy, scipy, shapely and contourpy; netgen only for `Outline.face`.

The steps of `trace`:

1. The field is mirrored at the grid's mirror sides (``mirrors``, default x = 0 and y = 0), so that contours cross
   the mirror planes smoothly and at right angles. Beyond a side where the silicon continues (``continues``, default
   the clamped wall x = lx) the edge column is repeated for a few pixels before the field drops to void, so that
   every edge that meets that side runs straight on through it (the model cuts it there) and every contour closes
   outside the grid. Beyond any other side the field is void: a free edge.
2. A Gaussian blur of sigma ``smooth`` (default half a pixel) removes the staircase that a black-and-white field still
   has on oblique edges. More blur rounds corners and moves curved edges by about sigma^2 times the curvature.
3. The 0.5 contours (marching squares on the pixel centres, contourpy) are closed polylines. Their nesting tells
   silicon outlines (even depth) from holes (odd depth). Silicon that reaches no continued side (a floating island,
   a free body in a model) and curves smaller than ``min_area`` are dropped and listed in ``Outline.dropped``.
4. Each polyline is resampled evenly in arc length and fitted by a periodic cubic smoothing spline (scipy splprep)
   to an RMS deviation of about ``tol`` (default a twentieth of a pixel). Splines run with the silicon on their left
   (outlines counter-clockwise, holes clockwise), so a positive curvature is a convex silicon corner.

The defaults were set on a shape with a 43 nm neck, rasterized at 5 and 2.5 nm: the neck came back as 44.3 and 43.7
nm. A pixel of blur widened it by 4 nm at 5 nm pixels; a quarter-pixel spline tolerance did the same and wavered by
±1.5 nm along a straight edge, where splprep places few knots.

Read the checks (`check`, in ``Outline.diagnostics``) before trusting a model built on an outline: the splines'
distance from the unblurred 0.5 contour, the silicon area against the pixels', the L1 difference between the
splines rasterized again and rho_bar, the grey pixels, and the smallest radii of solid and void corners.

Lengths in µm; the diagnostics in nm and nm².

Examples
--------
>>> field = outline.PixelField.from_snapshot("design.npz")
>>> ol = outline.trace(field)                          # mirrors at x = 0 and y = 0, the wall x = lx
>>> print(outline.summary(ol))                         # the checks to read before trusting the splines
>>> face = ol.face((0.0, field.grid.lx), (0.0, None))  # the silicon of the quadrant, for netgen.occ
>>> etched = outline.etch(field, 0.005)                # every etched edge 5 nm into the silicon
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from math import ceil
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np
import shapely
from scipy.interpolate import splev, splprep
from scipy.ndimage import distance_transform_edt, gaussian_filter, map_coordinates
from scipy.spatial import cKDTree

from .density import SIDES, PixelGrid

if TYPE_CHECKING:
    from collections.abc import Callable

    from matplotlib.axes import Axes
    from netgen.occ import TopoDS_Shape
    from numpy.typing import ArrayLike, NDArray

MIRROR_SIDES = ("left", "bottom")
"""The sides a field can be mirrored at: the planes x = 0 and y = 0 of the grid."""


# ------------------------------------------------------------------------------------------- the pixel field


@dataclass
class PixelField:
    """A projected density on a PixelGrid, and how its sides continue.

    Parameters
    ----------
    grid : PixelGrid
        The pixel grid.
    rbar : array_like of float, shape (ny, nx) or (n,)
        The projected density, an image with row 0 at y = 0, or a pixel array as the grid numbers them.
    mirrors : tuple of {"left", "bottom"}, default ("left", "bottom")
        The sides that are mirror planes of the design ("left": x = 0, "bottom": y = 0).
    continues : tuple of {"left", "right", "bottom", "top"}, default ("right",)
        The sides through which the silicon runs on (a clamped wall that is the face of a slab); the others are
        free edges, void beyond.
    meta : dict, optional
        What the field is, for the record (a snapshot, its 2D frequency, an etch).

    Raises
    ------
    ValueError
        If a side cannot be a mirror, or a continued side is unknown or a mirror.
    """

    grid: PixelGrid
    rbar: np.ndarray
    mirrors: tuple = MIRROR_SIDES
    continues: tuple = ("right",)
    meta: dict = field(default_factory=dict)

    def __post_init__(self):
        self.rbar = np.asarray(self.rbar, float).reshape(self.grid.ny, self.grid.nx)
        self.mirrors, self.continues = tuple(self.mirrors), tuple(self.continues)
        for side in self.mirrors:
            if side not in MIRROR_SIDES:
                raise ValueError(f"A field can be mirrored at {MIRROR_SIDES}, not at {side!r}.")
        for side in self.continues:
            if side not in SIDES or side in self.mirrors:
                raise ValueError(f"continues takes sides of {SIDES} that are not mirror planes, not {side!r}.")

    @classmethod
    def from_snapshot(cls, path: str | Path, which: str = "nominal", **sides: tuple[str, ...]) -> PixelField:
        """The field of a pixel design saved with numpy.savez.

        Parameters
        ----------
        path : str or pathlib.Path
            The .npz file, with ``rbar_<which>``, ``nx``, ``ny`` and the pixel centres. The grid follows from the
            centres.
        which : {"nominal", "eroded", "dilated"}, default "nominal"
            Which design of the snapshot.
        **sides
            ``mirrors`` and ``continues``, if not the defaults.

        Returns
        -------
        PixelField
            The field, with the snapshot, `which` and the snapshot's beta and f in ``meta``.

        Raises
        ------
        ValueError
            If the centres are not those of a PixelGrid, or the snapshot has no such design.
        """
        data = np.load(path)
        nx, ny = int(data["nx"]), int(data["ny"])
        centres = np.asarray(data["centres"], float).reshape(ny, nx, 2)
        hx, hy = 2 * centres[0, 0, 0], 2 * centres[0, 0, 1]
        grid = PixelGrid(nx * hx, ny * hy, hx)
        if (grid.nx, grid.ny) != (nx, ny) or not np.allclose(grid.centres, centres.reshape(-1, 2), atol=1e-9):
            raise ValueError(f"{path}: the pixel centres are not those of a PixelGrid of {nx} x {ny} pixels.")
        key = f"rbar_{which}"
        if key not in data:
            raise ValueError(f"{path} has no {key}; it holds {sorted(k for k in data if k.startswith('rbar_'))}.")
        meta = dict(snapshot=str(path), which=which)
        meta.update({k: float(data[k]) for k in ("beta", "f") if k in data and data[k].ndim == 0})
        return cls(grid, data[key], meta=meta, **sides)

    def replace(self, rbar: ArrayLike | None = None, **meta: object) -> PixelField:
        """A copy with another density and more meta.

        Parameters
        ----------
        rbar : array_like of float, optional
            The new density. Default: this one.
        **meta
            Entries added to ``meta``.

        Returns
        -------
        PixelField
            The copy.
        """
        return PixelField(self.grid, self.rbar if rbar is None else rbar, self.mirrors, self.continues,
                          dict(self.meta, **meta))  # fmt: skip


def extended(
    pf: PixelField, pad: int = 4
) -> tuple[NDArray[np.floating], NDArray[np.floating], NDArray[np.floating], tuple[int, int]]:
    """The field mirrored at its mirror sides and padded beyond each outer side.

    Parameters
    ----------
    pf : PixelField
        The field.
    pad : int, default 4
        Pixels of padding: pad - 1 copies of the edge and then void beyond a continued side, void beyond a free
        one.

    Returns
    -------
    F : ndarray of float, shape (rows, columns)
        The padded field.
    xs : ndarray of float, shape (columns,)
        The x of its pixel centres, in µm.
    ys : ndarray of float, shape (rows,)
        The y of its pixel centres, in µm.
    origin : (int, int)
        (j0, i0): where pixel (0, 0) of the grid sits in it.
    """
    g = pf.grid
    F = pf.rbar
    if "bottom" in pf.mirrors:
        F = np.vstack([F[::-1], F])
    if "left" in pf.mirrors:
        F = np.hstack([F[:, ::-1], F])

    def beyond(edge, side, axis):
        """pad columns (axis 1) or rows (axis 0) beyond an edge, outwards: pad - 1 copies of it and void if the
        side is continued, else void."""
        block = np.repeat(edge, pad, axis=axis)
        if side not in pf.continues:
            return np.zeros_like(block)
        index = [slice(None), slice(None)]
        index[axis] = slice(pad - 1, pad)
        block[tuple(index)] = 0.0
        return block

    # a mirrored side's image is the far side of the same kind
    left_kind = "right" if "left" in pf.mirrors else "left"
    bottom_kind = "top" if "bottom" in pf.mirrors else "bottom"
    F = np.hstack([beyond(F[:, :1], left_kind, 1)[:, ::-1], F, beyond(F[:, -1:], "right", 1)])
    F = np.vstack([beyond(F[:1], bottom_kind, 0)[::-1], F, beyond(F[-1:], "top", 0)])
    j0 = pad + (g.ny if "bottom" in pf.mirrors else 0)
    i0 = pad + (g.nx if "left" in pf.mirrors else 0)
    xs = (np.arange(F.shape[1]) - i0 + 0.5) * g.hx
    ys = (np.arange(F.shape[0]) - j0 + 0.5) * g.hy
    return F, xs, ys, (j0, i0)


def raster(grid: PixelGrid, inside: Callable[[NDArray[np.floating]], ArrayLike], sub: int = 4) -> NDArray[np.floating]:
    """The area fraction of a region in each pixel.

    Parameters
    ----------
    grid : PixelGrid
        The pixel grid.
    inside : callable
        ``inside(points) -> bool array``, for points of shape (m, 2) in µm.
    sub : int, default 4
        Samples per pixel along each axis: sub x sub in all.

    Returns
    -------
    ndarray of float, shape (ny, nx)
        The fraction of the samples of each pixel that are inside.
    """
    offsets = (np.arange(sub) + 0.5) / sub
    xs = np.sort((np.arange(grid.nx)[None, :] + offsets[:, None]).ravel()) * grid.hx
    ys = np.sort((np.arange(grid.ny)[None, :] + offsets[:, None]).ravel()) * grid.hy
    X, Y = np.meshgrid(xs, ys)
    inside_points = np.asarray(inside(np.c_[X.ravel(), Y.ravel()]), bool)
    return inside_points.reshape(grid.ny, sub, grid.nx, sub).mean(axis=(1, 3))


def etch(pf: PixelField, d: float, up: int = 8) -> PixelField:
    """The design with every etched edge moved by a distance.

    d > 0 is an over-etch (the silicon shrinks by d normal to its edges), d < 0 an under-etch. A geometric offset of
    the 0.5 contour, unlike the eroded and dilated designs of the robust formulation, which threshold the filtered
    field and move both edges of a feature about the filter radius wide much further (note 2). The field is mirrored
    and continued as in `trace`, so a continued side does not move (the slab face stays where it is). The signed
    distance s to the 0.5 contour is taken on a grid `up` times finer (rho_bar bilinear) and returned on the pixels
    as the ramp rho_bar = 0.5 + (s - d) / h, clipped to 0..1, whose 0.5 contour `trace` follows to well below a
    pixel.

    Parameters
    ----------
    pf : PixelField
        The design.
    d : float
        The etch, in µm.
    up : int, default 8
        How much finer the grid of the distance is.

    Returns
    -------
    PixelField
        The etched design, with ``etch_nm`` in its meta.
    """
    g = pf.grid
    pad = int(ceil(abs(d) / min(g.hx, g.hy))) + 4
    F, _, _, (j0, i0) = extended(pf, pad)
    ny, nx = F.shape
    fine_y = (np.arange(ny * up) + 0.5) / up - 0.5  # in coarse pixel units
    fine_x = (np.arange(nx * up) + 0.5) / up - 0.5
    fine = map_coordinates(F, np.meshgrid(fine_y, fine_x, indexing="ij"), order=1, mode="nearest") > 0.5
    sampling = (g.hy / up, g.hx / up)
    s = distance_transform_edt(fine, sampling=sampling) - distance_transform_edt(~fine, sampling=sampling)
    cy = (np.arange(j0, j0 + g.ny) + 0.5) * up - 0.5
    cx = (np.arange(i0, i0 + g.nx) + 0.5) * up - 0.5
    s_coarse = map_coordinates(s, np.meshgrid(cy, cx, indexing="ij"), order=1)
    h = 0.5 * (g.hx + g.hy)
    return pf.replace(np.clip(0.5 + (s_coarse - d) / h, 0.0, 1.0), etch_nm=d * 1e3)


# ---------------------------------------------------------------------------------------------- the outline


def contours(
    F: NDArray[np.floating], xs: NDArray[np.floating], ys: NDArray[np.floating], level: float = 0.5
) -> list[NDArray[np.floating]]:
    """The closed level lines of a field (marching squares, contourpy).

    Parameters
    ----------
    F : ndarray of float, shape (rows, columns)
        The field, e.g. from `extended`.
    xs : ndarray of float, shape (columns,)
        The x of its pixel centres.
    ys : ndarray of float, shape (rows,)
        The y of its pixel centres.
    level : float, default 0.5
        The level.

    Returns
    -------
    list of ndarray of float, shape (m, 2)
        The lines, without the repeated end point.

    Raises
    ------
    RuntimeError
        If a line is open: the field does not end in void.
    """
    import contourpy

    lines = contourpy.contour_generator(xs, ys, F, line_type="Separate").lines(level)
    out = []
    for line in lines:
        if not np.allclose(line[0], line[-1]):
            raise RuntimeError("An open contour: the padded field does not end in void.")
        out.append(np.asarray(line[:-1], float))
    return out


def signed_area(points: NDArray[np.floating]) -> float:
    """The signed area of a closed polyline: positive counter-clockwise.

    Parameters
    ----------
    points : ndarray of float, shape (m, 2)
        The polyline, without the repeated end point.

    Returns
    -------
    float
        The area, in the square of the units of the points.
    """
    x, y = points[:, 0], points[:, 1]
    return 0.5 * float(np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y))


def _nesting(polylines):
    """The depth of each closed polyline: how many of the others contain it."""
    rings = [shapely.Polygon(p) for p in polylines]
    firsts = [shapely.Point(p[0]) for p in polylines]
    return [sum(rings[j].contains(firsts[i]) for j in range(len(rings)) if j != i) for i in range(len(rings))]


def _resample(points, spacing):
    closed = np.vstack([points, points[:1]])
    s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(closed, axis=0), axis=1))]
    n = max(int(ceil(s[-1] / spacing)), 16)
    t = np.linspace(0, s[-1], n, endpoint=False)
    return np.c_[np.interp(t, s, closed[:, 0]), np.interp(t, s, closed[:, 1])], s[-1]


@dataclass
class Curve:
    """One closed periodic spline, with the silicon on its left.

    Parameters
    ----------
    tck : tuple
        The spline, as scipy's splprep gives it.
    solid : bool
        True for an outline of silicon, False for a hole.
    length : float
        The length of the contour, in µm.
    contour : ndarray of float, shape (m, 2)
        The contour it was fitted to.
    """

    tck: tuple
    solid: bool
    length: float
    contour: np.ndarray

    def points(self, spacing: float) -> NDArray[np.floating]:
        """Points along the spline about `spacing` apart, without the repeated end point.

        Parameters
        ----------
        spacing : float
            The spacing, in µm; at least 16 points are given.

        Returns
        -------
        ndarray of float, shape (m, 2)
            The points, in µm.
        """
        n = max(int(ceil(self.length / spacing)), 16)
        return np.column_stack(splev(np.linspace(0, 1, n, endpoint=False), self.tck))

    def curvature(self, n: int = 4000) -> tuple[NDArray[np.floating], NDArray[np.floating]]:
        """Points on the spline and its signed curvature there.

        Parameters
        ----------
        n : int, default 4000
            The number of parameter values, evenly spaced.

        Returns
        -------
        points : ndarray of float, shape (n, 2)
            The points, in µm.
        curvature : ndarray of float, shape (n,)
            The curvature in 1/µm: > 0 at a convex silicon corner, < 0 at a void one.
        """
        u = np.linspace(0, 1, n, endpoint=False)
        x, y = splev(u, self.tck)
        dx, dy = splev(u, self.tck, der=1)
        ddx, ddy = splev(u, self.tck, der=2)
        return np.c_[x, y], (dx * ddy - dy * ddx) / np.maximum(np.hypot(dx, dy), 1e-30) ** 3


@dataclass
class Outline:
    """The silicon of a pixel design as closed splines over the mirrored field, made by `trace`.

    The splines reach beyond the continued sides, where a model cuts them.

    Parameters
    ----------
    curves : list of Curve
        The outlines and holes.
    field : PixelField
        The field they were traced from.
    settings : dict
        The settings of `trace`: ``smooth_um``, ``tol_um``, ``min_area_um2``, ``pad``.
    dropped : list of dict
        The curves dropped as small or floating, with their reason, area (nm²) and centre (nm).
    diagnostics : dict, optional
        The checks of `check`.
    """

    curves: list
    field: PixelField
    settings: dict
    dropped: list
    diagnostics: dict = field(default_factory=dict)

    def region(self, spacing: float = 0.0005) -> shapely.Geometry:
        """The silicon as a Shapely geometry: the outlines less the holes.

        Parameters
        ----------
        spacing : float, default 0.0005
            The spacing of the polylines through the splines, in µm.

        Returns
        -------
        shapely.Geometry
            The silicon.
        """
        solids = [shapely.Polygon(c.points(spacing)) for c in self.curves if c.solid]
        holes = [shapely.Polygon(c.points(spacing)) for c in self.curves if not c.solid]
        region = shapely.union_all(solids)
        return region.difference(shapely.union_all(holes)) if holes else region

    def inside(self, points: ArrayLike, spacing: float = 0.0005) -> NDArray[np.bool_]:
        """Whether points are silicon.

        Parameters
        ----------
        points : array_like of float, shape (m, 2)
            The points, in µm.
        spacing : float, default 0.0005
            The spacing of the polylines through the splines, in µm.

        Returns
        -------
        ndarray of bool, shape (m,)
            True where silicon.
        """
        region = self.region(spacing)
        shapely.prepare(region)
        return shapely.contains_xy(region, np.asarray(points)[:, 0], np.asarray(points)[:, 1])

    def wall_points(self, spacing: float = 0.00025) -> NDArray[np.floating]:
        """Points on the etched walls inside the grid and its mirror images.

        Parameters
        ----------
        spacing : float, default 0.00025
            About how far apart, in µm.

        Returns
        -------
        ndarray of float, shape (m, 2)
            The points, in µm.
        """
        g = self.field.grid
        P = np.vstack([c.points(spacing) for c in self.curves])
        x_low = -g.lx if "left" in self.field.mirrors else 0.0
        y_low = -g.ly if "bottom" in self.field.mirrors else 0.0
        keep = (P[:, 0] >= x_low) & (P[:, 0] <= g.lx) & (P[:, 1] >= y_low) & (P[:, 1] <= g.ly)
        return P[keep]

    def crossings(
        self, x: float | None = None, y: float | None = None, spacing: float = 0.0002
    ) -> NDArray[np.floating]:
        """Where the splines cross a line x = value or y = value.

        Parameters
        ----------
        x : float, optional
            The line x = `x`, in µm.
        y : float, optional
            The line y = `y`, in µm, when `x` is not given.
        spacing : float, default 0.0002
            The spacing of the polylines through the splines, in µm.

        Returns
        -------
        ndarray of float
            The y of the crossings with x = `x`, or the x of those with y = `y`, sorted, in µm.
        """
        axis, value = (0, x) if x is not None else (1, y)
        found = []
        for c in self.curves:
            P = c.points(spacing)
            Q = np.vstack([P, P[:1]])
            a, b = Q[:-1], Q[1:]
            cross = np.flatnonzero(np.sign(a[:, axis] - value) != np.sign(b[:, axis] - value))
            t = (value - a[cross, axis]) / (b[cross, axis] - a[cross, axis])
            found += list(a[cross, 1 - axis] + t * (b[cross, 1 - axis] - a[cross, 1 - axis]))
        return np.sort(found)

    def face(
        self,
        x_range: tuple[float | None, float | None],
        y_range: tuple[float | None, float | None],
        spacing: float = 0.002,
        tolerance: float = 0.01,
    ) -> TopoDS_Shape:
        """The silicon within a window as a planar netgen.occ face at z = 0.

        The splines go in as periodic interpolating splines through points `spacing` apart. OCC booleans of a spline
        face sometimes return nothing, and which order of the cuts fails depends on the design. So the orders are
        tried in turn, and the first whose area is within `tolerance` of the Shapely area of the same window is
        kept. When no order works, the splines are made again through points 1.25, 0.75 and 1.5 times `spacing`
        apart (a slightly different interpolation) and the orders tried again.

        Parameters
        ----------
        x_range : (float or None, float or None)
            (low, high) of x, in µm; None for no bound.
        y_range : (float or None, float or None)
            (low, high) of y, likewise.
        spacing : float, default 0.002
            The spacing of the points the splines go through, in µm.
        tolerance : float, default 0.01
            The relative difference of area to the Shapely window that a result may have.

        Returns
        -------
        netgen.occ.TopoDS_Shape
            The silicon of the window.

        Raises
        ------
        ValueError
            If no order of the cuts gives the right area at any of the spacings.
        """
        failures = []
        for factor in (1.0, 1.25, 0.75, 1.5):
            try:
                return self._face(x_range, y_range, spacing * factor, tolerance)
            except ValueError as error:
                failures.append(f"spacing {spacing * factor * 1e3:g} nm: {error}")
        raise ValueError("; ".join(failures))

    def _face(self, x_range, y_range, spacing, tolerance):
        from netgen.occ import Face, Pnt, SplineInterpolation, Wire, WorkPlane

        def spline_face(points):
            if signed_area(points) < 0:
                points = points[::-1]
            edge = SplineInterpolation([Pnt(float(px), float(py), 0.0) for px, py in points], periodic=True)
            return Face(Wire([edge]))

        whole = None
        for c in self.curves:
            if c.solid:
                f = spline_face(c.points(spacing))
                whole = f if whole is None else whole + f
        for c in self.curves:
            if not c.solid:
                whole = whole - spline_face(c.points(spacing))
        far = 10.0 * max(self.field.grid.lx, self.field.grid.ly)
        (x0, x1), (y0, y1) = ((-far if lo is None else lo, far if hi is None else hi) for lo, hi in (x_range, y_range))

        def rectangle(a0, a1, b0, b1):
            return WorkPlane().MoveTo(a0, b0).Rectangle(a1 - a0, b1 - b0).Face()

        want = shapely.box(x0, y0, x1, y1).intersection(self.region(spacing / 4)).area
        along_x, along_y = rectangle(x0, x1, -far, far), rectangle(-far, far, y0, y1)
        orders = (
            lambda: (whole * along_x) * along_y,
            lambda: (whole * along_y) * along_x,
            lambda: whole * rectangle(x0, x1, y0, y1),
        )
        areas = []
        for cut in orders:
            shape = cut()
            area = sum(f.mass for f in shape.faces)
            if abs(area - want) <= tolerance * want:
                return shape
            areas.append(f"{area * 1e6:.0f}")
        raise ValueError(
            f"The outline cut to x {x_range}, y {y_range} has {' / '.join(areas)} nm2 of silicon in OCC (each order "
            f"of the cuts) instead of {want * 1e6:.0f} nm2: the OCC booleans failed."
        )

    def to_json(self, spacing: float = 0.001) -> dict:
        """The outline as a dict for JSON: the grid, its sides, settings, meta, dropped curves, checks and curves.

        Parameters
        ----------
        spacing : float, default 0.001
            The spacing of the points of each curve, in µm.

        Returns
        -------
        dict
            The record; each curve as its kind, length (µm) and points (µm, to 7 decimals).
        """
        g = self.field.grid
        return dict(
            grid=dict(lx=g.lx, ly=g.ly, nx=g.nx, ny=g.ny),
            mirrors=list(self.field.mirrors),
            continues=list(self.field.continues),
            settings=self.settings,
            meta=self.field.meta,
            dropped=self.dropped,
            diagnostics=self.diagnostics,
            curves=[
                dict(solid=c.solid, length_um=c.length, points=np.round(c.points(spacing), 7).tolist())
                for c in self.curves
            ],
        )

    def save(self, path: str | Path, spacing: float = 0.001) -> None:
        """Write `to_json` to a file.

        Parameters
        ----------
        path : str or pathlib.Path
            The .json file.
        spacing : float, default 0.001
            The spacing of the points of each curve, in µm.
        """
        Path(path).write_text(json.dumps(self.to_json(spacing), indent=1), encoding="utf8")


def _anchored(points, pf):
    """Whether a closed polyline reaches beyond a continued side of the grid, or beyond its mirror image (x = -lx
    for the right side mirrored at the left, y = -ly for the top mirrored at the bottom)."""
    g = pf.grid
    x, y = points[:, 0], points[:, 1]
    beyond = {
        "right": x.max() > g.lx + g.hx or ("left" in pf.mirrors and x.min() < -g.lx - g.hx),
        "top": y.max() > g.ly + g.hy or ("bottom" in pf.mirrors and y.min() < -g.ly - g.hy),
        "left": x.min() < -g.hx,
        "bottom": y.min() < -g.hy,
    }
    return any(beyond[side] for side in pf.continues)


def trace(
    pf: PixelField, smooth: float | None = None, tol: float | None = None, min_area: float | None = None, pad: int = 4
) -> Outline:
    """The outline of a pixel field; the module docstring has the steps.

    Parameters
    ----------
    pf : PixelField
        The field.
    smooth : float, optional
        The sigma of the Gaussian blur, in µm. Default: half a pixel.
    tol : float, optional
        The RMS deviation of the spline from the contour of the blurred field, in µm. Default: a twentieth of a
        pixel.
    min_area : float, optional
        Curves of a smaller area are dropped, in µm². Default: 4 pixels.
    pad : int, default 4
        Pixels of padding beyond the outer sides, as for `extended`.

    Returns
    -------
    Outline
        The outline, with its checks in ``diagnostics``.

    Raises
    ------
    ValueError
        If no silicon reaches a continued side.
    """
    g = pf.grid
    h = min(g.hx, g.hy)
    smooth = h / 2 if smooth is None else smooth
    tol = h / 20 if tol is None else tol
    min_area = 4 * g.hx * g.hy if min_area is None else min_area
    F, xs, ys, _ = extended(pf, pad)
    blurred = gaussian_filter(F, (smooth / g.hy, smooth / g.hx), mode="nearest") if smooth > 0 else F
    polylines = contours(blurred, xs, ys)
    keep, dropped = [], []
    for points, depth in zip(polylines, _nesting(polylines)):
        area, solid = abs(signed_area(points)), depth % 2 == 0
        centre = [float(v) * 1e3 for v in points.mean(axis=0)]
        if area < min_area:
            dropped.append(dict(reason="small", solid=solid, area_nm2=area * 1e6, centre_nm=centre))
        elif solid and not _anchored(points, pf):
            dropped.append(dict(reason="floating", solid=True, area_nm2=area * 1e6, centre_nm=centre))
        else:
            keep.append((points, solid))
    curves = []
    for points, solid in keep:
        if (signed_area(points) > 0) != solid:  # silicon on the left
            points = points[::-1]
        resampled, length = _resample(points, h / 2)
        tck, _ = splprep([resampled[:, 0], resampled[:, 1]], s=len(resampled) * tol**2, per=1, k=3)
        curves.append(Curve(tck, solid, length, points))
    if not any(c.solid for c in curves):
        raise ValueError("The design has no silicon that reaches a continued side: nothing to model.")
    settings = dict(smooth_um=smooth, tol_um=tol, min_area_um2=min_area, pad=pad)
    out = Outline(curves, pf, settings, dropped)
    out.diagnostics = check(out)
    return out


# ------------------------------------------------------------------------------------------------- checks


def check(ol: Outline, margin: float | None = None) -> dict:
    """How far the outline is from the pixels, within the grid (not its mirror images).

    Parameters
    ----------
    ol : Outline
        The outline.
    margin : float, optional
        Corners within this of a continued side, where the outline is cut, are left out, in µm. Default: two
        pixels.

    Returns
    -------
    dict
        The distance of the splines from the unblurred 0.5 contour (``dev_max_nm``, ``dev_rms_nm``: what the blur
        and the fit moved, about a fifth of a pixel at most), the silicon area of the splines and of the pixels
        (``area_spline_nm2``, ``area_pixels_nm2``), their L1 difference (``l1_nm2``), the grey pixels, the numbers
        of curves, holes and dropped curves, and the smallest radius of a solid and of a void corner with where it
        is (``r_min_solid_nm``, ``r_min_solid_at_nm``, and the same for void). Lengths in nm, areas in nm².
    """
    pf = ol.field
    g = pf.grid
    F, xs, ys, _ = extended(pf, ol.settings["pad"])
    # from the splines to the raw contour, so that the curves dropped (and the contours they came from) do not count
    tree = cKDTree(np.vstack([_resample(P, 0.0001)[0] for P in contours(F, xs, ys)]))  # its segments, not vertices
    spline = np.vstack([c.points(0.0002) for c in ol.curves])
    in_grid = (spline[:, 0] >= 0) & (spline[:, 0] <= g.lx) & (spline[:, 1] >= 0) & (spline[:, 1] <= g.ly)
    deviation = tree.query(spline[in_grid])[0] if in_grid.any() else np.zeros(1)
    fraction = raster(g, ol.inside)
    margin = 2 * max(g.hx, g.hy) if margin is None else margin
    # within the grid, and not within margin of a continued side
    x_low, y_low = (margin if s in pf.continues else 0.0 for s in ("left", "bottom"))
    x_high, y_high = (length - (margin if s in pf.continues else 0.0) for s, length in (("right", g.lx), ("top", g.ly)))
    smallest = {}
    for c in ol.curves:
        P, k = c.curvature()
        mask = (P[:, 0] >= x_low) & (P[:, 0] <= x_high) & (P[:, 1] >= y_low) & (P[:, 1] <= y_high)
        for name, sign in (("solid", k > 0), ("void", k < 0)):
            sel = mask & sign
            if sel.any():
                j = np.argmax(np.abs(k[sel]))
                r = 1 / abs(k[sel][j])
                if r < smallest.get(name, (np.inf,))[0]:
                    smallest[name] = (r, P[sel][j])
    pixel = g.hx * g.hy * 1e6
    out = dict(
        dev_max_nm=float(deviation.max() * 1e3),
        dev_rms_nm=float(np.sqrt(np.mean(deviation**2)) * 1e3),
        area_pixels_nm2=float(pf.rbar.sum() * pixel),
        area_spline_nm2=float(fraction.sum() * pixel),
        l1_nm2=float(np.abs(fraction - pf.rbar).sum() * pixel),
        grey_pixels=int(((pf.rbar > 0.05) & (pf.rbar < 0.95)).sum()),
        n_curves=len(ol.curves),
        n_holes=sum(not c.solid for c in ol.curves),
        dropped=len(ol.dropped),
    )
    for name in ("solid", "void"):
        r, at = smallest.get(name, (None, None))
        out[f"r_min_{name}_nm"] = None if r is None else float(r * 1e3)
        out[f"r_min_{name}_at_nm"] = None if at is None else (at * 1e3).round(1).tolist()
    return out


def summary(ol: Outline) -> str:
    """The checks of an outline in a few lines.

    Parameters
    ----------
    ol : Outline
        The outline, with its ``diagnostics``.

    Returns
    -------
    str
        A line of checks, then a line per dropped curve.
    """
    d = ol.diagnostics

    def nm(v):
        return "n/a" if v is None else f"{v:.1f}"

    text = (
        f"{d['n_curves']} curves ({d['n_holes']} holes), {d['dropped']} dropped; spline vs 0.5 contour of rho_bar: "
        f"max {d['dev_max_nm']:.2f} nm, rms {d['dev_rms_nm']:.2f} nm; silicon {d['area_spline_nm2']:.0f} nm2 vs "
        f"pixels {d['area_pixels_nm2']:.0f} nm2, L1 {d['l1_nm2']:.0f} nm2, {d['grey_pixels']} grey pixels; smallest "
        f"radius solid {nm(d['r_min_solid_nm'])} nm at {d['r_min_solid_at_nm']}, void {nm(d['r_min_void_nm'])} nm "
        f"at {d['r_min_void_at_nm']}"
    )
    for dr in ol.dropped:
        where = np.round(dr["centre_nm"], 1).tolist()
        kind = "silicon" if dr["solid"] else "hole"
        text += f"\n  dropped: {dr['reason']} {kind} of {dr['area_nm2']:.0f} nm2 at {where} nm"
    return text


def plot(ol: Outline, path: str | Path | None = None, ax: Axes | None = None) -> Axes:
    """A plot of rho_bar on the grid, its raw 0.5 contour (blue) and the splines (red), in nm.

    The smallest corner radii are circled (solid cyan, void orange), and the continued sides dashed.

    Parameters
    ----------
    ol : Outline
        The outline.
    path : str or pathlib.Path, optional
        Save the figure there (only when the function made it).
    ax : matplotlib.axes.Axes, optional
        Draw into these axes. Default: a new figure.

    Returns
    -------
    matplotlib.axes.Axes
        The axes.
    """
    import matplotlib.pyplot as plt

    pf = ol.field
    g = pf.grid
    own = ax is None
    if own:
        fig, ax = plt.subplots(figsize=(6, 6 * g.ly / g.lx + 0.4))
    ax.imshow(pf.rbar, origin="lower", cmap="Greys", vmin=0, vmax=1, extent=(0, g.lx * 1e3, 0, g.ly * 1e3))
    F, xs, ys, _ = extended(pf, ol.settings["pad"])
    for P in contours(F, xs, ys):
        ax.plot(*(np.vstack([P, P[:1]]) * 1e3).T, color="tab:blue", lw=0.6)
    for c in ol.curves:
        P = c.points(0.0005)
        ax.plot(*(np.vstack([P, P[:1]]) * 1e3).T, color="tab:red", lw=1.2)
    d = ol.diagnostics
    for key, colour in (("r_min_solid_at_nm", "tab:cyan"), ("r_min_void_at_nm", "tab:orange")):
        if d.get(key):
            ax.plot(*d[key], "o", mfc="none", color=colour, ms=8)
    for side in pf.continues:
        if side in ("right", "left"):
            ax.axvline(g.lx * 1e3 if side == "right" else 0, color="k", lw=0.8, ls="--")
        else:
            ax.axhline(g.ly * 1e3 if side == "top" else 0, color="k", lw=0.8, ls="--")
    ax.set_xlim(0, g.lx * 1e3 + 5)
    ax.set_ylim(0, g.ly * 1e3)
    ax.set_aspect("equal")
    ax.set_xlabel("x (nm)")
    ax.set_ylabel("y (nm)")
    ax.set_title(f"blue: 0.5 contour, red: spline (sigma {ol.settings['smooth_um'] * 1e3:.1f} nm)", fontsize=9)
    if own:
        fig.tight_layout()
        if path:
            fig.savefig(path, dpi=200)
            plt.close(fig)
    return ax
