"""Density-based design on a pixel grid: filter, projection, material interpolations and minimum feature size.

The filter, the threshold projection, the material interpolations, and the filter radius and thresholds that give
a minimum feature size. The chain from the design variables to the material, per pixel::

    rho (design, 0..1)  --cone filter H-->  rho~ = H rho + c  --projection at eta, sharpness beta-->  rho_bar
    stiffness s(rho_bar), mass m(rho_bar)

The filter smooths over a disc of `radius`, so that no feature smaller than about the radius can form; the
projection turns the smooth field back into nearly black and white as beta grows (beta continuation, 1 -> 64).
Three thresholds give the robust formulation (Wang, Lazarov, Sigmund, SMO 43, 767 (2011)): an eroded (eta > 0.5),
a nominal (0.5) and a dilated (eta < 0.5) design from the same rho. Requiring every one of them to work gives a
minimum width to solid and to void (`minimum_widths`, Qian and Sigmund, CMAME 253, 237 (2013)), or a tolerance to
an edge shift (`etch_thresholds`). Lengths in µm, as everywhere in phofo_sim.

Practical notes on these choices are in the docstring of phofo_sim/design/__init__.py.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np
import scipy.sparse as sp
from scipy.integrate import trapezoid
from scipy.spatial import cKDTree

if TYPE_CHECKING:
    from collections.abc import Callable, Sequence

    from numpy.typing import ArrayLike, NDArray

SIDES = ("left", "right", "bottom", "top")
"""The sides of a rectangular pixel grid: x = 0, x = lx, y = 0, y = ly (NGSolve's names on a structured mesh)."""


# ----------------------------------------------------------------------------------------- the pixel grid


@dataclass(frozen=True)
class PixelGrid:
    """The design rectangle 0 < x < lx, 0 < y < ly in pixels of about h.

    The grid has nx = round(lx / h) columns and ny = round(ly / h) rows, so a pixel is hx = lx / nx by
    hy = ly / ny (0.228 µm at h = 5 nm: 46 pixels of 4.96 nm). Pixels are numbered row by
    row, x fastest: pixel (i, j) (column i, row j) has index j nx + i, and `as_image` reshapes a pixel array to
    (ny, nx) with row 0 at y = 0.

    Parameters
    ----------
    lx : float
        The width of the rectangle, in µm.
    ly : float
        Its height, in µm.
    h : float
        The pixel size aimed at, in µm.
    """

    lx: float
    ly: float
    h: float

    @property
    def nx(self) -> int:
        """The number of columns, round(lx / h) and at least 1."""
        return max(1, int(round(self.lx / self.h)))

    @property
    def ny(self) -> int:
        """The number of rows, round(ly / h) and at least 1."""
        return max(1, int(round(self.ly / self.h)))

    @property
    def hx(self) -> float:
        """The width of a pixel, lx / nx, in µm."""
        return self.lx / self.nx

    @property
    def hy(self) -> float:
        """The height of a pixel, ly / ny, in µm."""
        return self.ly / self.ny

    @property
    def n(self) -> int:
        """The number of pixels."""
        return self.nx * self.ny

    @property
    def centres(self) -> NDArray[np.floating]:
        """The pixel centres, shape (n, 2), x fastest, in µm."""
        x = (np.arange(self.nx) + 0.5) * self.hx
        y = (np.arange(self.ny) + 0.5) * self.hy
        X, Y = np.meshgrid(x, y)
        return np.c_[X.ravel(), Y.ravel()]

    def as_image(self, values: ArrayLike) -> np.ndarray:
        """A pixel array as an image, row 0 at y = 0 (for imshow with ``origin="lower"``).

        Parameters
        ----------
        values : array_like, shape (n,)
            One value per pixel.

        Returns
        -------
        ndarray, shape (ny, nx)
            The values, a row of the image per row of pixels.
        """
        return np.asarray(values).reshape(self.ny, self.nx)

    def side_length(self, side: str) -> float:
        """The coordinate of a side: 0 for left and bottom, lx for right, ly for top.

        Parameters
        ----------
        side : {"left", "right", "bottom", "top"}
            The side.

        Returns
        -------
        float
            Its x (left, right) or y (bottom, top), in µm.
        """
        return {"left": 0.0, "bottom": 0.0, "right": self.lx, "top": self.ly}[side]


def _check_sides(sides, what):
    for side in sides:
        if side not in SIDES:
            raise ValueError(f"Unknown side {side!r} in {what}: use {', '.join(SIDES)}.")


def mirror_images(grid: PixelGrid, mirrors: Sequence[str]) -> list[Callable[[ArrayLike], np.ndarray]]:
    """The maps of a point to its images under the mirror planes among the sides, the identity first.

    Parameters
    ----------
    grid : PixelGrid
        The pixel grid.
    mirrors : sequence of {"left", "right", "bottom", "top"}
        The sides that are mirror planes: one per axis at most, since two parallel mirrors would make the design
        periodic.

    Returns
    -------
    list of callable
        Each maps points, shape (N, 2) in µm, to their images: 1, 2 or 4 maps.

    Raises
    ------
    ValueError
        If a side is unknown, or two mirrors are along the same axis.
    """
    _check_sides(mirrors, "mirrors")
    by_axis = {0: [s for s in mirrors if s in ("left", "right")], 1: [s for s in mirrors if s in ("bottom", "top")]}
    for axis, sides in by_axis.items():
        if len(sides) > 1:
            raise ValueError(f"Two mirror planes along {'xy'[axis]} ({', '.join(sides)}): give at most one per axis.")
    reflections = []
    for axis, sides in by_axis.items():
        if sides:
            at = grid.side_length(sides[0])
            reflections.append((axis, at))

    def reflect(points, axis, at):
        out = np.array(points, float)
        out[:, axis] = 2 * at - out[:, axis]
        return out

    maps = [lambda p: np.asarray(p, float)]
    for axis, at in reflections:
        maps = maps + [lambda p, f=f, axis=axis, at=at: reflect(f(p), axis, at) for f in maps]
    return maps


# ----------------------------------------------------------------------------------------- filter


@dataclass
class ConeFilter:
    """A cone (linear hat) filter of radius R, rho~ = H rho + c, the rows of H plus c summing to 1.

    Made by `cone_filter`; calling it filters a pixel array.

    Parameters
    ----------
    H : scipy.sparse.csr_matrix, shape (n, n)
        The weights of the pixels.
    c : ndarray of float, shape (n,)
        The constant part from solid pixels beyond the sides in ``solid_beyond`` (0 elsewhere).
    radius : float
        R, in µm.
    """

    H: sp.csr_matrix
    c: np.ndarray
    radius: float

    def __call__(self, rho: NDArray[np.floating]) -> NDArray[np.floating]:
        return self.H @ rho + self.c

    def transpose(self, gradient: NDArray[np.floating]) -> NDArray[np.floating]:
        """The chain rule back through the filter.

        Parameters
        ----------
        gradient : ndarray of float, shape (n,)
            The gradient of a function with respect to rho~.

        Returns
        -------
        ndarray of float, shape (n,)
            Its gradient with respect to rho.
        """
        return self.H.T @ gradient


def cone_filter(
    grid: PixelGrid, radius: float, mirrors: Sequence[str] = (), solid_beyond: Sequence[str] = ()
) -> ConeFilter:
    """The cone filter of radius R on the pixel grid.

    Parameters
    ----------
    grid : PixelGrid
        The pixel grid.
    radius : float
        R, in µm.
    mirrors : sequence of {"left", "right", "bottom", "top"}, default ()
        The sides that are mirror planes of the full design (e.g. ``("left", "bottom")`` for a quadrant): a pixel
        near one also sees its own mirror image, so the filtered field is the one of the full, mirrored design.
    solid_beyond : sequence of {"left", "right", "bottom", "top"}, default ()
        The sides beyond which the material continues as solid (e.g. the slab beyond a clamped wall), so that the
        filter does not thin the design toward that side.

    Returns
    -------
    ConeFilter
        The filter.
    """
    _check_sides(solid_beyond, "solid_beyond")
    centres = grid.centres
    n = len(centres)
    tree = cKDTree(centres)
    images = mirror_images(grid, mirrors)
    rows, cols, vals = [], [], []
    for image in images:
        imaged = image(centres)
        for i, neighbours in enumerate(tree.query_ball_point(imaged, radius)):
            if not neighbours:
                continue
            d = np.linalg.norm(centres[neighbours] - imaged[i], axis=1)
            rows += neighbours
            cols += [i] * len(neighbours)
            vals += list(radius - d)
    W = sp.csr_matrix((vals, (rows, cols)), shape=(n, n))
    c = np.zeros(n)
    layers = int(np.ceil(radius / grid.h))
    for side in solid_beyond:
        ghosts = _ghost_pixels(grid, side, layers)
        ghosts = np.vstack([image(ghosts) for image in images])
        for i, near in enumerate(cKDTree(ghosts).query_ball_point(centres, radius)):
            if near:
                c[i] += np.sum(radius - np.linalg.norm(ghosts[near] - centres[i], axis=1))
    norm = np.asarray(W.sum(axis=1)).ravel() + c
    return ConeFilter(sp.diags(1 / norm) @ W, c / norm, radius)


def _ghost_pixels(grid, side, layers):
    """Pixel centres in `layers` rows or columns beyond a side, along its whole length."""
    if side in ("left", "right"):
        beyond = (np.arange(layers) + 0.5) * grid.hx
        xs = -beyond if side == "left" else grid.lx + beyond
        ys = (np.arange(grid.ny) + 0.5) * grid.hy
    else:
        beyond = (np.arange(layers) + 0.5) * grid.hy
        ys = -beyond if side == "bottom" else grid.ly + beyond
        xs = (np.arange(grid.nx) + 0.5) * grid.hx
    X, Y = np.meshgrid(xs, ys)
    return np.c_[X.ravel(), Y.ravel()]


# ----------------------------------------------------------------------------------------- projection


def project(
    filtered: NDArray[np.floating], beta: float, eta: float
) -> tuple[NDArray[np.floating], NDArray[np.floating]]:
    r"""The smoothed Heaviside threshold of the filtered density at eta, of sharpness beta (Wang et al. 2011).

    .. math::

        \bar\rho = \frac{\tanh(\beta\eta) + \tanh(\beta(\tilde\rho - \eta))}{\tanh(\beta\eta) + \tanh(\beta(1 - \eta))}

    beta -> infinity gives the step at eta; rho~ = 0 and 1 stay 0 and 1.

    Parameters
    ----------
    filtered : ndarray of float
        The filtered density rho~.
    beta : float
        The sharpness.
    eta : float
        The threshold.

    Returns
    -------
    rbar : ndarray of float
        The projected density rho_bar.
    drbar : ndarray of float
        Its derivative d rho_bar / d rho~.
    """
    tb = np.tanh(beta * eta)
    den = tb + np.tanh(beta * (1 - eta))
    th = np.tanh(beta * (filtered - eta))
    return (tb + th) / den, beta * (1 - th**2) / den


class DesignField:
    """From the design variables to the projected density, with regions fixed as solid or void in every design.

    The fixed regions are set before the filter, so the field around them sees them, and again after the
    projection, so they are exactly 1 and 0 with no derivative. Their pixels are not design variables: ``free`` is
    the mask of those that are.

    Parameters
    ----------
    filter : ConeFilter
        The filter, from `cone_filter`.
    solid : array_like of bool, shape (n,), optional
        The pixels that are solid in every design. Default: none.
    void : array_like of bool, shape (n,), optional
        The pixels that are void in every design. Default: none.

    Raises
    ------
    ValueError
        If a pixel is in both regions.

    Examples
    --------
    >>> field = DesignField(cone_filter(grid, R, mirrors=("left", "bottom")), solid=fixed_disc, void=edge_band)
    >>> rbar, drbar = field.projected(rho, beta, 0.5)
    >>> gradient_rho = field.back(gradient_rbar, drbar)
    """

    def __init__(self, filter: ConeFilter, solid: ArrayLike | None = None, void: ArrayLike | None = None) -> None:
        n = filter.H.shape[0]
        self.filter = filter
        self.solid = np.zeros(n, bool) if solid is None else np.asarray(solid, bool)
        self.void = np.zeros(n, bool) if void is None else np.asarray(void, bool)
        if np.any(self.solid & self.void):
            raise ValueError("A pixel is in both the solid and the void region.")
        self.free = ~(self.solid | self.void)

    def pinned(self, rho: ArrayLike) -> NDArray[np.floating]:
        """The design variables with the solid region 1 and the void region 0.

        Parameters
        ----------
        rho : array_like of float, shape (n,)
            The design variables.

        Returns
        -------
        ndarray of float, shape (n,)
            The pinned design variables.
        """
        return np.where(self.solid, 1.0, np.where(self.void, 0.0, rho))

    def filtered(self, rho: ArrayLike) -> NDArray[np.floating]:
        """The filtered density rho~ of the pinned design variables.

        Parameters
        ----------
        rho : array_like of float, shape (n,)
            The design variables.

        Returns
        -------
        ndarray of float, shape (n,)
            The filtered density rho~.
        """
        return self.filter(self.pinned(rho))

    def projected(self, rho: ArrayLike, beta: float, eta: float) -> tuple[NDArray[np.floating], NDArray[np.floating]]:
        """The projected density per pixel, with the fixed regions exactly 1 and 0.

        Parameters
        ----------
        rho : array_like of float, shape (n,)
            The design variables.
        beta : float
            The sharpness of the projection.
        eta : float
            The threshold: 0.5 for the nominal design, above for the eroded one, below for the dilated one.

        Returns
        -------
        rbar : ndarray of float, shape (n,)
            The projected density rho_bar.
        drbar : ndarray of float, shape (n,)
            The derivative d rho_bar / d rho~, 0 in the fixed regions.
        """
        rbar, drbar = project(self.filtered(rho), beta, eta)
        rbar[self.solid], drbar[self.solid] = 1.0, 0.0
        rbar[self.void], drbar[self.void] = 0.0, 0.0
        return rbar, drbar

    def back(self, gradient_rbar: NDArray[np.floating], drbar: NDArray[np.floating]) -> NDArray[np.floating]:
        """The gradient with respect to rho (every pixel) of a quantity whose gradient in rho_bar is given.

        Parameters
        ----------
        gradient_rbar : ndarray of float, shape (n,)
            The gradient with respect to rho_bar.
        drbar : ndarray of float, shape (n,)
            The derivative d rho_bar / d rho~, from `projected`.

        Returns
        -------
        ndarray of float, shape (n,)
            The gradient with respect to rho.
        """
        return self.filter.transpose(gradient_rbar * drbar)


# ----------------------------------------------------------------------------------------- geometric offset


class Offset:
    """A geometric offset of a projected design by a fixed distance, whatever the width of the feature.

    Every edge moves outwards by `distance` (> 0: dilation, an under-etch) or inwards by -`distance` (< 0:
    erosion, an over-etch). The alternative to the eroded and dilated thresholds of the robust formulation, which
    move an edge by the etch only where the filtered field is steep, and let a design whose filtered field sits just
    above the eroded threshold pass (`phofo_sim.design`, note 9).

    Dilation is a smooth maximum of rho_bar over the circle of radius ``|distance|`` about each pixel centre and the
    centre itself (a morphological dilation by a disc; for a field monotone across an edge the maximum over the disc
    lies on its rim), sampled at `n_angles` points by bilinear interpolation between pixel centres, so an edge moves
    by a fraction of a pixel too. The smooth maximum is m + ln(mean exp(s (v - m))) / s with the sharpness s: it
    never exceeds the largest sample, equals it where all samples agree (0 stays 0 and 1 stays 1), and is at most
    ln(n_angles + 1) / s below it: at the default s = 200 a straight edge moves 4% less than the distance (4.85 nm
    for 5 nm on 5 nm pixels; tests/test_design.py), and a pixel next to a differing one reads up to 0.003 low.
    Erosion is 1 - the dilation of 1 - rho_bar. Outside the grid, a mirror side reflects, a side in `solid_beyond`
    is 1, any other is 0 (as cone_filter sees them).

    Calling it with a projected design ``rbar`` gives ``(offset design, back)``: ``back`` maps a gradient with
    respect to the offset design to one with respect to ``rbar``.

    Parameters
    ----------
    grid : PixelGrid
        The pixel grid.
    distance : float
        How far each edge moves, in µm: outwards when positive, inwards when negative.
    mirrors : sequence of {"left", "right", "bottom", "top"}, default ()
        The sides that are mirror planes, as for `cone_filter`.
    solid_beyond : sequence of {"left", "right", "bottom", "top"}, default ()
        The sides beyond which there is solid, as for `cone_filter`.
    n_angles : int, default 16
        The number of samples on the circle about each pixel centre.
    sharpness : float, default 200.0
        The sharpness s of the smooth maximum.

    Examples
    --------
    >>> dilate = Offset(grid, 0.005, mirrors=("left", "bottom"), solid_beyond=("right",))
    >>> rbar_d, back = dilate(rbar)
    >>> gradient_rbar = back(gradient_rbar_d)
    """

    def __init__(
        self,
        grid: PixelGrid,
        distance: float,
        mirrors: Sequence[str] = (),
        solid_beyond: Sequence[str] = (),
        n_angles: int = 16,
        sharpness: float = 200.0,
    ) -> None:
        _check_sides(mirrors, "mirrors")
        _check_sides(solid_beyond, "solid_beyond")
        self.grid, self.distance, self.sharpness = grid, float(distance), float(sharpness)
        centres = grid.centres
        r = abs(self.distance)
        mats, consts = [sp.identity(grid.n, format="csr")], [np.zeros(grid.n)]
        for a in 2 * np.pi * np.arange(n_angles) / n_angles:
            S, c = _bilinear(grid, centres + r * np.array([np.cos(a), np.sin(a)]), mirrors, solid_beyond)
            mats.append(S)
            consts.append(c)
        self.samples = len(mats)
        self.S = sp.vstack(mats, format="csr")
        self.c = np.concatenate(consts)

    def __call__(
        self, rbar: NDArray[np.floating]
    ) -> tuple[NDArray[np.floating], Callable[[NDArray[np.floating]], NDArray[np.floating]]]:
        """The offset design, and the map of a gradient with respect to it back to one with respect to `rbar`."""
        n, s = self.grid.n, self.sharpness
        v = (self.S @ rbar + self.c).reshape(self.samples, n)
        erode = self.distance < 0
        if erode:
            v = 1.0 - v
        m = v.max(axis=0)
        e = np.exp(s * (v - m))
        out = m + np.log(e.mean(axis=0)) / s
        w = e / e.sum(axis=0)  # d out / d v; the two sign changes of the erosion cancel
        if erode:
            out = 1.0 - out
        S = self.S

        def back(gradient):
            return S.T @ (w * gradient).ravel()

        return out, back


def _bilinear(grid, points, mirrors, solid_beyond):
    """(S, c): the bilinear interpolation of a pixel field at the points, value = S @ field + c, with the sides
    outside the grid as Offset describes (a point beyond two sides at once, at a corner, reads 0 unless both are
    mirrors)."""
    nx, ny = grid.nx, grid.ny
    fx, fy = points[:, 0] / grid.hx - 0.5, points[:, 1] / grid.hy - 0.5
    i0, j0 = np.floor(fx).astype(int), np.floor(fy).astype(int)
    tx, ty = fx - i0, fy - j0

    def resolve(i, size, low, high):
        """(index or -1, constant): an index on the grid, or the constant of the side beyond it."""
        idx, const = i.copy(), np.zeros(len(i))
        for side, outside, mirror in ((low, i < 0, -i - 1), (high, i >= size, 2 * size - i - 1)):
            if side in mirrors:
                idx[outside] = mirror[outside]
            else:
                idx[outside] = -1
                const[outside] = 1.0 if side in solid_beyond else 0.0
        return idx, const

    rows, cols, vals = [], [], []
    c = np.zeros(len(points))
    for di, dj, wt in ((0, 0, (1 - tx) * (1 - ty)), (1, 0, tx * (1 - ty)), (0, 1, (1 - tx) * ty), (1, 1, tx * ty)):
        ii, cx = resolve(i0 + di, nx, "left", "right")
        jj, cy = resolve(j0 + dj, ny, "bottom", "top")
        on = (ii >= 0) & (jj >= 0)
        rows.append(np.flatnonzero(on))
        cols.append(jj[on] * nx + ii[on])
        vals.append(wt[on])
        off_x, off_y = (ii < 0) & (jj >= 0), (jj < 0) & (ii >= 0)
        c[off_x] += wt[off_x] * cx[off_x]
        c[off_y] += wt[off_y] * cy[off_y]
    S = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(len(points), grid.n))
    return S, c


def greyness(rbar: NDArray[np.floating]) -> float:
    """The mean of 4 rho_bar (1 - rho_bar): 0 for a black-and-white design, 1 for uniform grey 0.5.

    Parameters
    ----------
    rbar : ndarray of float, shape (n,)
        The projected design.

    Returns
    -------
    float
        The greyness, from 0 to 1.
    """
    return float(np.mean(4 * rbar * (1 - rbar)))


# ----------------------------------------------------------------------------------------- interpolations


@dataclass(frozen=True)
class SIMP:
    """The stiffness factor e_min + (1 - e_min) rho_bar^p; e_min keeps void from making the stiffness singular.

    p = 3 is the usual choice. Keep in mind what it does at a grey edge: rho_bar = 0.5 has half the mass but an
    eighth of the stiffness, so a design with a grey rim has a lower frequency than its black-and-white outline
    (`phofo_sim.design`, note 4). Calling it with rho_bar gives ``(value, derivative)`` per pixel.

    Parameters
    ----------
    penal : float, default 3.0
        The exponent p.
    e_min : float, default 1e-6
        The stiffness factor of void.
    """

    penal: float = 3.0
    e_min: float = 1e-6

    def __call__(self, rbar: NDArray[np.floating]) -> tuple[NDArray[np.floating], NDArray[np.floating]]:
        """(value, derivative) per pixel."""
        p, e = self.penal, self.e_min
        return e + (1 - e) * rbar**p, (1 - e) * p * rbar ** (p - 1)


@dataclass(frozen=True)
class PedersenMass:
    """The mass factor rho_bar^q above `threshold` and c rho_bar^power below, continuous there.

    After Pedersen, SMO 20, 2 (2000), for q = 1 and power 6: without the steep tail, void pixels (stiffness
    rho_bar³, mass rho_bar) have a high mass-to-stiffness ratio and make spurious low modes localized in the void.

    q < 1 makes grey material heavy. With q = 1 an objective such as the motion per phonon at a fixed frequency
    rewards light material, so grey wins over solid until the projection is sharp (`phofo_sim.design`, note 6).
    Calling it with rho_bar gives ``(value, derivative)`` per pixel.

    Parameters
    ----------
    exponent : float, default 1.0
        The exponent q above the threshold.
    threshold : float, default 0.1
        The rho_bar below which the steep tail applies.
    power : float, default 6.0
        The exponent of the tail.
    """

    exponent: float = 1.0
    threshold: float = 0.1
    power: float = 6.0

    def __call__(self, rbar: NDArray[np.floating]) -> tuple[NDArray[np.floating], NDArray[np.floating]]:
        """(value, derivative) per pixel."""
        q, t, k = self.exponent, self.threshold, self.power
        c = t**q / t**k
        above = rbar > t
        return np.where(above, rbar**q, c * rbar**k), np.where(above, q * rbar ** (q - 1), k * c * rbar ** (k - 1))


# ----------------------------------------------------------------------------------------- minimum feature size


def _cone_profile(radius, n):
    """The 2D cone filter integrated across a straight edge: positions s across the edge and the weight there."""
    s = np.linspace(-radius, radius, n)
    k = trapezoid(np.maximum(radius - np.hypot(s[:, None], s[None, :]), 0), s, axis=1)
    return s, k / k.sum()


def minimum_widths(
    radius: float, eta_eroded: float, eta_dilated: float, eta_nominal: float = 0.5, n: int = 4001
) -> tuple[float, float]:
    """The minimum widths of a solid and of a void stripe in the nominal design of the robust formulation.

    For the 2D cone filter of this radius and a sharp projection: the nominal width of the narrowest stripe that
    survives in the eroded (solid) or dilated (void) design (Qian and Sigmund 2013).

    These widths hold for stripes. The robust formulation alone does not enforce them on a nominal design: a
    feature thinner than the minimum survives in the nominal design when it vanishes in the eroded or dilated one
    at no cost (`phofo_sim.design`, note 1). `GeometricLengthScale` enforces them.

    Parameters
    ----------
    radius : float
        The filter radius R, in µm.
    eta_eroded : float
        The threshold of the eroded design.
    eta_dilated : float
        The threshold of the dilated design.
    eta_nominal : float, default 0.5
        The threshold of the nominal design.
    n : int, default 4001
        Samples across the filter's diameter.

    Returns
    -------
    solid : float
        The minimum width of solid, in µm.
    void : float
        The minimum width of void, in µm.
    """
    s, k = _cone_profile(radius, n)
    step = s[1] - s[0]
    xs = np.arange(-3 * radius, 3 * radius, step)

    def filtered(width):
        return np.convolve((np.abs(xs) < width / 2).astype(float), k, mode="same")

    def nominal(eta_cut, eta_keep, solid):
        lo, hi = 0.0, 2 * radius
        for _ in range(60):  # the stripe whose centre just reaches eta_cut
            w = 0.5 * (lo + hi)
            f = filtered(w)
            peak = f.max() if solid else 1 - f.max()
            lo, hi = (w, hi) if (peak < eta_cut if solid else peak > eta_cut) else (lo, w)
        f = filtered(hi)
        return np.sum(f > eta_keep) * step if solid else np.sum(1 - f < eta_keep) * step

    return nominal(eta_eroded, eta_nominal, True), nominal(eta_dilated, eta_nominal, False)


def etch_thresholds(radius: float, etch: float, n: int = 4001) -> tuple[float, float]:
    """The thresholds whose eroded and dilated designs move a straight edge of the nominal design by the etch.

    For the 2D cone filter of this radius and a sharp projection; the edge moves by -`etch` and +`etch`.

    Only for a straight edge. Across a feature about the filter radius wide (a narrow neck) the filtered field
    never reaches 1, and these thresholds move both edges much further (`phofo_sim.design`, note 2).

    Parameters
    ----------
    radius : float
        The filter radius R, in µm.
    etch : float
        The edge shift, in µm.
    n : int, default 4001
        Samples across the filter's diameter.

    Returns
    -------
    eta_eroded : float
        The threshold of the eroded design.
    eta_dilated : float
        The threshold of the dilated design, 1 - `eta_eroded`.
    """
    s, k = _cone_profile(radius, n)
    e = float(np.interp(etch, s, np.cumsum(k)))
    return e, 1 - e


def filter_radius(width: float, deta: float, n: int = 801) -> float:
    """The filter radius whose robust formulation with eta = 0.5 -+ deta gives this minimum solid width.

    Parameters
    ----------
    width : float
        The minimum width of solid, in µm.
    deta : float
        How far the eroded and dilated thresholds lie from 0.5.
    n : int, default 801
        Samples across the filter's diameter.

    Returns
    -------
    float
        The radius R, in µm.
    """
    lo, hi = 0.2 * width, 5 * width
    for _ in range(30):
        R = 0.5 * (lo + hi)
        lo, hi = (R, hi) if minimum_widths(R, 0.5 + deta, 0.5 - deta, n=n)[0] < width else (lo, R)
    return 0.5 * (lo + hi)


def robust_thresholds(min_solid: float, min_void: float, deta: float = 0.2, n: int = 801) -> tuple[float, float, float]:
    """The filter radius and the two thresholds whose robust formulation gives these minimum widths.

    After Trillet, Duysinx and Fernandez, arXiv 2101.08605. The wider of the two widths sets R with its threshold
    at 0.5 -+ deta; the other threshold moves toward 0.5 until its width matches. 25 nm solid and 50 nm void give
    R = 59 nm, eta_solid 0.547, eta_void 0.300.

    Parameters
    ----------
    min_solid : float
        The minimum width of solid, in µm.
    min_void : float
        The minimum width of void, in µm.
    deta : float, default 0.2
        How far from 0.5 the threshold of the wider width lies.
    n : int, default 801
        Samples across the filter's diameter.

    Returns
    -------
    R : float
        The filter radius, in µm.
    eta_solid : float
        The eroded threshold.
    eta_void : float
        The dilated threshold.
    """
    R = filter_radius(max(min_solid, min_void), deta, n)
    small = min(min_solid, min_void)
    lo, hi = 0.5, 0.5 + deta
    for _ in range(40):  # the solid width at eta equals the void width at 1 - eta
        e = 0.5 * (lo + hi)
        lo, hi = (e, hi) if minimum_widths(R, e, 1 - e, n=n)[0] < small else (lo, e)
    e = 0.5 * (lo + hi)
    return (R, e, 0.5 - deta) if min_void >= min_solid else (R, 0.5 + deta, 1 - e)


def thresholds_for_radius(radius: float, min_solid: float, min_void: float, n: int = 801) -> tuple[float, float]:
    """The eroded and dilated thresholds that give these minimum widths with a filter radius chosen by hand.

    Parameters
    ----------
    radius : float
        The filter radius R, in µm.
    min_solid : float
        The minimum width of solid, in µm.
    min_void : float
        The minimum width of void, in µm.
    n : int, default 801
        Samples across the filter's diameter.

    Returns
    -------
    eta_solid : float
        The eroded threshold.
    eta_void : float
        The dilated threshold.
    """

    def threshold(width):
        lo, hi = 0.5, 1.0
        for _ in range(40):
            e = 0.5 * (lo + hi)
            lo, hi = (e, hi) if minimum_widths(radius, e, 1 - e, n=n)[0] < width else (lo, e)
        return 0.5 * (lo + hi)

    return threshold(min_solid), 1 - threshold(min_void)
