r"""Constraints and checks that a fabricable design needs, on a pixel grid.

The measures with a gradient take the projected design of a `DesignField` (phofo_sim/design/density.py) and give
their derivatives with respect to rho_bar or rho; the checks take a black-and-white image and have none. Lengths
in µm, areas in nm².

.. For readers of the code; the site lists these itself.

    Connectivity
        Every piece of solid hangs from the anchors (virtual temperature).
    GeometricLengthScale
        Every solid and every void at least its minimum width in the nominal design (Zhou et al.).
    fabrication_check
        The process rules checked on a black-and-white design: thin solid, narrow gaps, sharp void corners, as
        masks and areas.
    centre_line
        The connected centre line of a void image (distance-ordered thinning), for the gap rule.
    floating_pieces
        Pieces of solid that do not reach an anchor side.
"""

from __future__ import annotations

import heapq
from typing import TYPE_CHECKING

import numpy as np
import scipy.sparse as sp
from scipy import ndimage
from scipy.sparse import csgraph

from .density import _check_sides

if TYPE_CHECKING:
    from collections.abc import Sequence

    from numpy.typing import ArrayLike, NDArray

    from .density import DesignField, PixelGrid
    from .elastic2d import PixelModel


class Connectivity:
    r"""The connectivity of the solid to the anchor sides, by the virtual temperature method.

    The method of Coola, Aage and Sigmund (arXiv 2501.09402): every pixel of solid is a heat source, solid conducts
    and void barely does (k = k_min + rho_bar³), and the anchor sides are held at T = 0; the other sides are
    insulated. A piece of solid that does not reach an anchor through solid heats up by about 1/k_min. The measure
    is the p-norm mean of the pixel temperatures relative to the all-solid design,

    .. math::

        g = \frac{\|T\|_p}{\|T_\mathrm{solid}\|_p},

    1 for all solid, a few for a design whose pieces are all connected, hundreds with a floating piece. Holes
    enclosed by solid are allowed (the slab is etched through).

    It does not see a small island: a 20-pixel disc held only by the void stiffness raises g by too little to
    matter (`phofo_sim.design`, note 2). Check black-and-white designs with `floating_pieces` as well.

    Parameters
    ----------
    model : PixelModel
        The pixel model whose mesh carries the temperature.
    anchors : sequence of {"left", "right", "bottom", "top"}
        The sides held at T = 0, e.g. ``("right",)`` for a resonator clamped at x = lx.
    k_min : float, default 1e-4
        The conductivity of void, relative to solid.
    p : float, default 8
        The exponent of the p-norm mean.
    """

    def __init__(self, model: PixelModel, anchors: Sequence[str], k_min: float = 1e-4, p: float = 8) -> None:
        from ngsolve import CF, H1, L2, BilinearForm, Grad, GridFunction, Integrate, LinearForm, dx

        _check_sides(anchors, "anchors")
        self.model, self.k_min, self.p = model, k_min, p
        mesh = model.mesh
        self.fes = H1(mesh, order=1, dirichlet="|".join(anchors))
        u, v = self.fes.TnT()
        L0 = L2(mesh, order=0)
        self._k, self._q, self._c = GridFunction(L0), GridFunction(L0), GridFunction(L0)
        self._a = BilinearForm(self._k * Grad(u) * Grad(v) * dx)
        self._f = LinearForm(self._q * v * dx)
        self._r = LinearForm(self._c * v * dx)
        self.T, self._lam = GridFunction(self.fes), GridFunction(self.fes)
        self._area = np.array(Integrate(CF(1), mesh, element_wise=True))
        self.reference = 1.0
        self.reference = self.value(np.ones(model.n))[0]

    def value(self, rbar: NDArray[np.floating]) -> tuple[float, NDArray[np.floating], NDArray[np.floating]]:
        """The measure g of a projected design, its gradient, and the temperature of each pixel.

        Parameters
        ----------
        rbar : ndarray of float, shape (n,)
            The projected design rho_bar, one value per pixel.

        Returns
        -------
        g : float
            The measure ``||T||_p / ||T_solid||_p``: 1 for all solid, hundreds with a floating piece.
        dg : ndarray of float, shape (n,)
            The derivative dg / d rho_bar, per pixel.
        temperature : ndarray of float, shape (n,)
            The mean temperature of each pixel.
        """
        from ngsolve import Grad, Integrate, TaskManager

        k, p = self.k_min, self.p
        mesh = self.model.mesh
        self._k.vec.FV().NumPy()[:] = k + (1 - k) * rbar**3
        self._q.vec.FV().NumPy()[:] = rbar
        with TaskManager():
            self._a.Assemble()
            self._f.Assemble()
            inverse = self._a.mat.Inverse(self.fes.FreeDofs(), inverse="sparsecholesky")
            self.T.vec.data = inverse * self._f.vec
        Te = np.maximum(np.array(Integrate(self.T, mesh, element_wise=True)) / self._area, 1e-30)
        norm = np.mean(Te**p) ** (1 / p)
        dg_dTe = norm ** (1 - p) * Te ** (p - 1) / len(Te) / self.reference
        self._c.vec.FV().NumPy()[:] = dg_dTe / self._area  # d/dT of sum_e dg_dTe * (int_e T) / area_e
        with TaskManager():
            self._r.Assemble()
            self._lam.vec.data = inverse * self._r.vec  # the conduction matrix is symmetric
        dk = 3 * (1 - k) * rbar**2
        lam_e = np.array(Integrate(self._lam, mesh, element_wise=True))
        dg = lam_e - dk * np.array(Integrate(Grad(self._lam) * Grad(self.T), mesh, element_wise=True))
        return norm / self.reference, dg, Te


class GeometricLengthScale:
    r"""Geometric length-scale constraints of Zhou, Lazarov, Wang and Sigmund (CMAME 293, 266 (2015)).

    The robust formulation alone lets a feature thinner than the minimum survive in the nominal design as long as
    it vanishes in the eroded (solid) or dilated (void) design at no cost, such as a small hole inside a
    wide piece (`phofo_sim.design`, note 1). These measures look at the filtered field
    rho~ where it is flat (``|grad rho~|`` small), on the skeleton of each solid or void feature, and require rho~
    there to be beyond the eroded or dilated threshold, which a feature of at least the minimum width has:

    .. math::

        g_s = \operatorname{mean}\left(\bar\rho\, E \min(\tilde\rho - \eta_\mathrm{solid}, 0)^2\right), \quad
        g_v = \operatorname{mean}\left((1 - \bar\rho)\, E \min(\eta_\mathrm{void} - \tilde\rho, 0)^2\right),

        E = \exp\left(-c\, |\nabla\tilde\rho|^2\right), \quad c = (R / h)^4,

    with the gradient in pixel units. Both should be below a small epsilon (1e-6, say). They act
    where the filtered field is flat, in gaps with near-parallel walls, not at the tip of a wedge. A slot whose
    filtered value is only just past the threshold can pass: run `fabrication_check` as well.

    Parameters
    ----------
    field : DesignField
        The design field: its filter and fixed regions.
    grid : PixelGrid
        The pixel grid.
    eta_solid : float
        The eroded threshold, of `phofo_sim.design.robust_thresholds`.
    eta_void : float
        The dilated threshold, likewise.
    c : float, optional
        The weight of the gradient in E. Default: (R / h)⁴, R the filter radius and h the pixel size.
    """

    def __init__(
        self, field: DesignField, grid: PixelGrid, eta_solid: float, eta_void: float, c: float | None = None
    ) -> None:
        self.field, self.grid = field, grid
        self.eta_solid, self.eta_void = eta_solid, eta_void
        self.c = c if c is not None else (field.filter.radius / grid.h) ** 4
        self.Gx, self.Gy = _differences(grid.nx, grid.ny)

    def value(self, rho: NDArray[np.floating], beta: float) -> dict[str, tuple[float, NDArray[np.floating]]]:
        """The two measures of the nominal design (eta 0.5) of a design, and their gradients.

        Parameters
        ----------
        rho : ndarray of float, shape (n,)
            The design variables, one per pixel.
        beta : float
            The sharpness of the projection.

        Returns
        -------
        dict of str to (float, ndarray of float)
            ``{"solid": (g_s, dg_s/d rho), "void": (g_v, dg_v/d rho)}``.
        """
        t = self.field.filtered(rho)
        rbar, drbar = self.field.projected(rho, beta, 0.5)
        gx, gy = self.Gx @ t, self.Gy @ t
        E = np.exp(-self.c * (gx**2 + gy**2))
        n = len(t)
        out = {}
        for phase in ("solid", "void"):
            if phase == "solid":
                indicator, d_indicator = rbar * E, E
                d = np.minimum(t - self.eta_solid, 0)
                psi, dpsi = d**2, 2 * d
            else:
                indicator, d_indicator = (1 - rbar) * E, -E
                d = np.minimum(self.eta_void - t, 0)
                psi, dpsi = d**2, -2 * d
            w = indicator * psi
            dt = (
                d_indicator * drbar * psi
                + indicator * dpsi
                + self.Gx.T @ (-2 * self.c * gx * w)
                + self.Gy.T @ (-2 * self.c * gy * w)
            ) / n
            out[phase] = (float(w.mean()), self.field.filter.transpose(dt))
        return out


def _differences(nx, ny):
    """Central differences in pixel units on the (ny, nx) grid, x fastest. At each side the missing neighbour is
    the pixel itself: the mirror image at a mirror plane, and half a one-sided difference elsewhere."""
    idx = np.arange(nx * ny).reshape(ny, nx)
    mats = []
    for axis, nn in ((1, nx), (0, ny)):
        lo = np.take(idx, np.r_[0, np.arange(nn - 1)], axis=axis)
        hi = np.take(idx, np.r_[np.arange(1, nn), nn - 1], axis=axis)
        rows = np.r_[idx.ravel(), idx.ravel()]
        cols = np.r_[hi.ravel(), lo.ravel()]
        vals = np.r_[np.full(idx.size, 0.5), np.full(idx.size, -0.5)]
        mats.append(sp.csr_matrix((vals, (rows, cols)), shape=(idx.size,) * 2))
    return mats


# ----------------------------------------------------------------------------------------- checks


def full_image(
    grid: PixelGrid,
    solid: ArrayLike,
    mirrors: Sequence[str] = (),
    solid_beyond: Sequence[str] = (),
    pad: int = 0,
) -> tuple[NDArray[np.bool_], tuple[int, int]]:
    """A black-and-white design as the image of the whole, mirrored design, padded on each side.

    Parameters
    ----------
    grid : PixelGrid
        The pixel grid.
    solid : array_like of bool, shape (n,)
        The design, True for solid, one value per pixel.
    mirrors : sequence of {"left", "right", "bottom", "top"}, default ()
        The sides that are mirror planes: the image holds the design and its mirror image there.
    solid_beyond : sequence of {"left", "right", "bottom", "top"}, default ()
        The sides beyond which the padding is solid; beyond the others the edge is continued.
    pad : int, default 0
        Pixels of padding on each side.

    Returns
    -------
    image : ndarray of bool, shape (rows, columns)
        The whole design.
    origin : (int, int)
        (row0, col0): where the grid's own pixels start in the image.
    """
    _check_sides(mirrors, "mirrors")
    _check_sides(solid_beyond, "solid_beyond")
    img = grid.as_image(np.asarray(solid, bool))
    ny, nx = img.shape
    pad_kind = {side: side in solid_beyond for side in ("left", "right", "bottom", "top")}
    row0 = col0 = 0
    if "left" in mirrors:
        img, col0 = np.hstack([np.fliplr(img), img]), nx
        pad_kind["left"] = pad_kind["right"]
    elif "right" in mirrors:
        img = np.hstack([img, np.fliplr(img)])
        pad_kind["right"] = pad_kind["left"]
    if "bottom" in mirrors:
        img, row0 = np.vstack([np.flipud(img), img]), ny
        pad_kind["bottom"] = pad_kind["top"]
    elif "top" in mirrors:
        img = np.vstack([img, np.flipud(img)])
        pad_kind["top"] = pad_kind["bottom"]
    if pad:
        widths = {"bottom": ((pad, 0), (0, 0)), "top": ((0, pad), (0, 0)),
                  "left": ((0, 0), (pad, 0)), "right": ((0, 0), (0, pad))}  # fmt: skip
        for side in ("bottom", "top"):
            img = np.pad(img, widths[side], **(dict(constant_values=True) if pad_kind[side] else dict(mode="edge")))
        for side in ("left", "right"):
            img = np.pad(img, widths[side], **(dict(constant_values=True) if pad_kind[side] else dict(mode="edge")))
    return img, (row0 + pad, col0 + pad)


def _disc(diameter, h):
    r = diameter / h / 2
    k = int(np.ceil(r))
    yy, xx = np.mgrid[-k : k + 1, -k : k + 1]
    return xx**2 + yy**2 <= r**2


_RING = ((-1, -1), (-1, 0), (-1, 1), (0, 1), (1, 1), (1, 0), (1, -1), (0, -1))  # (row, col), bit j of a code


def _simple_points():
    """For each of the 256 neighbourhoods of a pixel (bit j set where the neighbour _RING[j] is foreground):
    whether the pixel is simple, so that removing it changes no connectivity, with the foreground 8-connected and
    the background 4-connected: its foreground neighbours form one 8-connected piece and its background neighbours
    one 4-connected piece that touches it."""
    simple = np.zeros(256, bool)
    for code in range(256):
        ring = np.zeros((3, 3), bool)
        for j, (dr, dc) in enumerate(_RING):
            ring[1 + dr, 1 + dc] = code >> j & 1
        n_fg = ndimage.label(ring, structure=np.ones((3, 3)))[1]
        background = ~ring
        background[1, 1] = False
        labels = ndimage.label(background)[0]  # the 4-connected cross
        n_bg = len({labels[0, 1], labels[1, 0], labels[1, 2], labels[2, 1]} - {0})
        simple[code] = n_fg == 1 and n_bg == 1
    return simple


_SIMPLE = _simple_points().tolist()


def centre_line(void: NDArray[np.bool_], d: NDArray[np.floating], keep: NDArray[np.bool_]) -> NDArray[np.bool_]:
    """The connected centre line of the void, by distance-ordered homotopic thinning (Pudney, CVIU 72, 404 (1998)).

    Void pixels are removed in order of increasing d (the distance to the solid) while their removal changes no
    connectivity, except the pixels in `keep`. With the local maxima of d in `keep`, what is left is the medial
    line: the maxima joined through the highest saddles of d, one or two pixels wide, with no branches into the
    corners of the void. Each piece of void keeps at least one pixel, and a loop around each island of solid.

    Parameters
    ----------
    void : ndarray of bool, shape (rows, columns)
        The image, True for void.
    d : ndarray of float, shape (rows, columns)
        The distance of each void pixel to the nearest solid pixel, in pixels.
    keep : ndarray of bool, shape (rows, columns)
        Pixels that are never removed.

    Returns
    -------
    ndarray of bool, shape (rows, columns)
        The centre line.
    """
    ny, nx = void.shape
    n = nx + 2
    current = bytearray(np.pad(void, 1).astype(np.uint8).tobytes())
    removable = np.pad(void & ~keep, 1).ravel()
    distance = np.pad(d, 1).ravel().tolist()
    offsets = [dr * n + dc for dr, dc in _RING]
    heap = [(distance[i], i) for i in np.flatnonzero(removable).tolist()]
    heapq.heapify(heap)
    queued = bytearray(removable.astype(np.uint8).tobytes())
    removable = removable.tolist()
    simple = _SIMPLE
    while heap:
        _, i = heapq.heappop(heap)
        queued[i] = 0
        code = 0
        for j, o in enumerate(offsets):
            code |= current[i + o] << j
        if simple[code]:
            current[i] = 0
            for o in offsets:  # a neighbour that was not simple may be now
                q = i + o
                if current[q] and removable[q] and not queued[q]:
                    queued[q] = 1
                    heapq.heappush(heap, (distance[q], q))
    return np.frombuffer(bytes(current), np.uint8).reshape(ny + 2, nx + 2)[1:-1, 1:-1].astype(bool)


def _max_along(line, values, steps):
    """The largest of values over the pixels of `line` within `steps` steps along it (8-connected), on the line;
    -inf elsewhere."""
    out = np.where(line, values, -np.inf)
    for _ in range(steps):
        out = np.where(line, ndimage.maximum_filter(out, size=3), -np.inf)
    return out


_EIGHT = np.ones((3, 3), bool)


def _stretches(line):
    """The 8-connected stretches of line: (label, window around it grown by a pixel) for each."""
    labels = ndimage.label(line, structure=_EIGHT)[0]
    for index, window in enumerate(ndimage.find_objects(labels), start=1):
        window = tuple(slice(max(s.start - 1, 0), s.stop + 1) for s in window)
        yield labels[window] == index, window


def _ways_out(own, ways):
    """The separate ways out of a stretch `own` of line: the pixels `ways` next to it, and their number of groups
    (those within two pixels of each other one group)."""
    ways = ways & ndimage.binary_dilation(own, structure=_EIGHT)
    return ways, ndimage.label(ndimage.binary_dilation(ways, structure=_EIGHT))[1] if ways.any() else 0


def _along(own, ways):
    """The lengths along a dead-end stretch `own` of line from its way out (8-connected steps of 1 and √2 pixels),
    on its pixels in the order of np.flatnonzero, and the graph of its steps (symmetric, sparse)."""
    idx = np.full(own.shape, -1)
    idx[own] = np.arange(own.sum())
    padded = np.pad(idx, 1, constant_values=-1)
    ny, nx = own.shape
    rows, cols, lengths = [], [], []
    for dr, dc in ((0, 1), (1, -1), (1, 0), (1, 1)):
        other = padded[1 + dr : 1 + dr + ny, 1 + dc : 1 + dc + nx]
        pair = own & (other >= 0)
        rows.append(idx[pair])
        cols.append(other[pair])
        lengths.append(np.full(pair.sum(), np.hypot(dr, dc)))
    n = int(own.sum())
    graph = sp.csr_matrix((np.concatenate(lengths), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n))
    graph = (graph + graph.T).tocsr()
    start = idx[own & ndimage.binary_dilation(ways, structure=_EIGHT)]
    return csgraph.dijkstra(graph, indices=start, min_only=True), graph


def _depth(own, ways, d):
    """How far a dead-end stretch `own` of line reaches from its way out: the largest length along it from the
    way out plus d there, the distance on to the wall."""
    return float(np.max(_along(own, ways)[0] + d[own]))


def _necks(own, ways, d, margin):
    """The necks of a dead-end stretch `own` of line: its pixels with void wider by more than `margin` (in d,
    pixels) somewhere behind them, farther from the way out (a keyhole: a narrow neck into a pocket that is wider
    but still narrower than min_void, so that the neck joins no wider line on its far side)."""
    along, graph = _along(own, ways)
    dd = d[own]
    behind = np.full(len(dd), -np.inf)  # the largest d farther from the way out, through steps that move away
    ptr, nbr = graph.indptr, graph.indices
    for i in np.argsort(-along, kind="stable"):
        nb = nbr[ptr[i] : ptr[i + 1]]
        nb = nb[along[nb] > along[i] + 1e-9]
        if len(nb):
            behind[i] = max(dd[nb].max(), behind[nb].max())
    out = np.zeros_like(own)
    out[own] = behind - dd > margin
    return out


def _gap_line(narrow, flat, medial, d, margin):
    """The centre line of the gaps. Each 8-connected stretch of the narrow line joins the wider line at some
    places (its ways out). With none (a hole, or a narrow void of its own) or two or more (a slot through, a neck
    between wider void, even between curved walls) all of it is gap. With one it is a dead end. Its necks are gap
    (`_necks`: pixels with the void behind them wider by more than `margin`, a keyhole, which is a neck between
    wider void like the above except that the void behind is narrower than min_void too). Its `flat` pixels are
    gap if it is at least as deep as they are wide (2 r - 1, r their median d), from the wall that closes it to
    where the void is min_void wide (`_depth`). So a pocket in a concave corner shallower than it is wide is not
    a gap, and a branch into a dent in a wall stays part of the stretch it leaves. Where the walls end in sharp
    corners, the void stays narrower than min_void for sqrt(R² - r²) past them (R = min_void / 2), so a trench a
    little shallower than it is wide counts as well."""
    out = np.zeros_like(narrow)
    wider = medial & ~narrow
    for own, window in _stretches(narrow):
        ways, n_ways = _ways_out(own, wider[window])
        if n_ways != 1:
            out[window] |= own
            continue
        out[window] |= _necks(own, ways, d[window], margin)
        keep = own & flat[window]
        if not keep.any():
            continue
        if _depth(own, ways, d[window]) >= 2 * np.median(d[window][keep]) - 1:
            out[window] |= keep
    return out


def fabrication_check(
    grid: PixelGrid,
    rbar: ArrayLike,
    min_solid: float,
    min_void: float,
    min_void_radius: float = 0.010,
    mirrors: Sequence[str] = (),
    solid_beyond: Sequence[str] = (),
    parallel: float = 0.26,
) -> dict[str, NDArray[np.bool_] | float]:
    """The process rules checked on the nominal design (rbar > 0.5), on the whole mirrored design.

    Three rules are checked:

    - thin: solid that an opening with a disc of diameter `min_solid` removes (narrower than `min_solid`, or a
      convex corner sharper than `min_solid` / 2);
    - gap: holes and gaps narrower than `min_void`, and the void within `min_void` / 2 of them, found on the
      connected centre line of the void (`centre_line`, the ridge of the distance d to the solid) where the width
      2 d - 1 pixels is below `min_void`. A narrow stretch of the line that joins wider void at two places or more
      is a gap whatever its walls (a slot through, or a neck between curved solid), and so is one that joins none
      (a hole). One that joins wider void at one end only is a dead end. Its necks are a gap: where the void behind
      (farther from the way out) is wider by more than 0.1 `min_void` (at least a pixel), a keyhole, whose pocket
      behind is narrower than `min_void` too. Elsewhere it is a gap where d grows by less than `parallel` k along
      the line within k = `min_void` / 2 of the point (walls within about 15 degrees of parallel for that long),
      and only if the dead end is at least as deep as it is wide (``_gap_line``). So the tip of a wedge, such as
      the notch at a neck, is not a gap, nor is a pocket in a concave corner clearly shallower than it is
      wide (on 5 nm pixels a pocket 45 nm wide under an overhang counts from 30 nm deep, a 40 nm trench from 30
      nm);
    - corner: void corners with a radius below `min_void_radius`, which a closing with a disc of that radius
      fills.

    Parameters
    ----------
    grid : PixelGrid
        The pixel grid.
    rbar : array_like of float, shape (n,)
        The projected design, one value per pixel; solid where above 0.5.
    min_solid : float
        The narrowest solid, in µm.
    min_void : float
        The narrowest hole or gap, in µm.
    min_void_radius : float, default 0.010
        The smallest radius of a void corner, in µm.
    mirrors : sequence of {"left", "right", "bottom", "top"}, default ()
        The sides that are mirror planes of the whole design.
    solid_beyond : sequence of {"left", "right", "bottom", "top"}, default ()
        The sides beyond which there is solid (a clamped wall).
    parallel : float, default 0.26
        How much d may grow along the line, per pixel of k, for the walls of a dead end to count as parallel.

    Returns
    -------
    dict
        The masks on the grid's pixels, as boolean arrays of shape (n,): ``thin``, ``gap``, ``corner``, and
        ``line``, the narrow centre line the gap mask grows from; their areas in nm² on the whole mirrored design
        (``thin_nm2``, ``gap_nm2``, ``corner_nm2``), and the narrowest gap in nm (``narrowest_gap_nm``, nan if
        none).

    Notes
    -----
    Typical values for electron-beam lithography in silicon: gaps and holes at least 50 nm, void corners at a
    radius of about 10 nm, solid at least 25 nm. Until 24 November 2026 the centre line
    was the 3x3 local maxima of d. On pixel walls those fall apart into lone pixels, each trivially flat, so a
    40-45 nm pocket only 10 nm deep under an overhang read as a gap. And the narrowest point of a neck between
    two pieces, a saddle of d, is no local maximum, so necks of 5-30 nm went unseen.
    """
    h = grid.h
    pad = int(np.ceil(max(min_solid, min_void) / h)) + 1
    full, (r0, c0) = full_image(grid, np.asarray(rbar) > 0.5, mirrors, solid_beyond, pad)
    void = ~full
    thin = full & ~ndimage.binary_opening(full, structure=_disc(min_solid, h))
    corner = void & ndimage.binary_closing(full, structure=_disc(2 * min_void_radius, h))
    d = ndimage.distance_transform_edt(void)  # pixels from a void pixel to the nearest solid pixel
    width = (2 * d - 1) * h  # µm: the solid edge lies half a pixel before the nearest solid pixel centre
    k = max(1, int(round(min_void / (2 * h))))
    maxima = void & (d >= ndimage.maximum_filter(d, size=3))
    wide = d > 2 * k + 1  # far wider than a gap: left whole, it only tells the line nearby that the void widens
    medial = centre_line(void, d, maxima | wide)
    narrow = medial & (width < min_void)
    widens = _max_along(medial, d, k) - d
    line = _gap_line(narrow, widens < parallel * k, medial, d, max(1.0, 0.1 * min_void / h))
    gap = void & ndimage.binary_dilation(line, structure=_disc(min_void, h))

    def own(a):
        return a[r0 : r0 + grid.ny, c0 : c0 + grid.nx]

    copies = 2 ** sum(1 for _ in mirrors)
    area = (h * 1e3) ** 2
    own_line = own(line)
    return dict(
        thin=own(thin).ravel(),
        gap=own(gap).ravel(),
        corner=own(corner).ravel(),
        line=own_line.ravel(),
        thin_nm2=copies * own(thin).sum() * area,
        gap_nm2=copies * own(gap).sum() * area,
        corner_nm2=copies * own(corner).sum() * area,
        narrowest_gap_nm=float(own(width)[own_line].min() * 1e3) if own_line.any() else float("nan"),
    )


def floating_pieces(grid: PixelGrid, solid: ArrayLike, anchors: Sequence[str]) -> int:
    """The number of pieces of solid on the grid that touch none of the anchor sides.

    Parameters
    ----------
    grid : PixelGrid
        The pixel grid.
    solid : array_like of bool, shape (n,)
        The design, True for solid, one value per pixel.
    anchors : sequence of {"left", "right", "bottom", "top"}
        The sides a piece must reach.

    Returns
    -------
    int
        The number of pieces (4-connected) that reach none of them.
    """
    _check_sides(anchors, "anchors")
    labels, count = ndimage.label(grid.as_image(np.asarray(solid, bool)))
    edge = {"left": labels[:, 0], "right": labels[:, -1], "bottom": labels[0, :], "top": labels[-1, :]}
    anchored = set(np.concatenate([edge[s] for s in anchors]).tolist()) - {0}
    return count - len(anchored)
