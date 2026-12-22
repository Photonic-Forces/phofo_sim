"""phofo_sim.design.outline: a pixel design back to splines, on a shape whose outline is known exactly.

The shape, in a quadrant of 0.228 x 0.200 µm (mirrored at x = 0 and y = 0, the wall x = lx continued): a disc of
radius 70 nm on the origin with a tether 50 nm wide to the wall, their concave corners rounded at 10 nm, a hole of
radius 16 nm in the disc, and a floating island. Rasterized as exact area fractions on 5 nm pixels. Under a second
in all.
"""

import numpy as np
import pytest
import shapely

from phofo_sim.design import PixelGrid
from phofo_sim.design import outline as O

LX, LY, H = 0.228, 0.200, 0.005
R_DISC, HALF_TETHER = 0.070, 0.025


def exact_shape(island=True):
    """The silicon of the quadrant and a little beyond the wall (the tether runs on), as Shapely."""
    disc = shapely.Point(0, 0).buffer(R_DISC, 256)
    tether = shapely.box(-0.01, -HALF_TETHER, LX + 0.05, HALF_TETHER)
    body = shapely.union(disc, tether).buffer(0.010, 256).buffer(-0.010, 256)  # the concave corners at 10 nm
    body = body.difference(shapely.Point(0.030, 0.030).buffer(0.016, 256))
    if island:
        body = body.union(shapely.Point(0.150, 0.120).buffer(0.015, 256))
    return body


def rasterized(shape, grid):
    """Exact area fractions of the shape per pixel."""
    x0 = np.arange(grid.nx) * grid.hx
    y0 = np.arange(grid.ny) * grid.hy
    X, Y = np.meshgrid(x0, y0)
    boxes = shapely.box(X.ravel(), Y.ravel(), X.ravel() + grid.hx, Y.ravel() + grid.hy)
    return shapely.area(shapely.intersection(boxes, shape)) / (grid.hx * grid.hy)


@pytest.fixture(scope="module")
def field():
    grid = PixelGrid(LX, LY, H)
    return O.PixelField(grid, rasterized(exact_shape(), grid))


@pytest.fixture(scope="module")
def traced(field):
    return O.trace(field)


def test_the_splines_follow_the_exact_outline_with_the_silicon_on_their_left(traced):
    """Within a fifth of a pixel of the exact outline, each spline with the silicon on its left; the hole and the
    island in each of the four images of the quadrant: the holes kept, the floating islands dropped."""
    exact = exact_shape(island=False)
    walls = traced.wall_points(0.0005)
    walls = walls[(walls[:, 0] >= 0) & (walls[:, 1] >= 0) & (walls[:, 0] < LX - 2 * H)]  # the quadrant, not the cut
    distance = shapely.distance(exact.boundary, shapely.points(walls))
    assert distance.max() < 1.0e-3  # µm: within a fifth of a pixel
    crossing = traced.crossings(x=0.0)
    assert 2 * crossing[crossing > 0].min() == pytest.approx(2 * R_DISC, abs=1.0e-3)
    d = traced.diagnostics
    # less the dropped island; the 16 nm hole comes back 0.35 nm small in radius on 5 nm pixels (0.15 nm on 2.5 nm)
    island = np.pi * 15.0**2  # nm2, in the quadrant
    assert d["area_spline_nm2"] == pytest.approx(d["area_pixels_nm2"] - island, rel=0.01)
    # the 10 nm concave corners: the curvature of a spline through 5 nm pixels is good to a few nm only (6.8 nm)
    assert 5.0 < d["r_min_void_nm"] < 12.0

    for c in traced.curves:
        assert (O.signed_area(c.points(0.001)) > 0) == c.solid

    # the hole and the island in each of the four images of the quadrant
    assert traced.diagnostics["n_holes"] == 4
    assert [d["reason"] for d in traced.dropped] == ["floating"] * 4
    assert sum(c.solid for c in traced.curves) == 1


def test_a_geometric_etch_moves_every_edge_by_its_depth(field):
    for etch in (0.005, -0.005):
        ol = O.trace(O.etch(field, etch))
        on_axis = ol.crossings(x=0.0)
        assert on_axis[on_axis > 0].min() == pytest.approx(R_DISC - etch, abs=1.0e-3), etch
        tether = ol.crossings(x=0.15)
        assert tether[tether > 0].min() == pytest.approx(HALF_TETHER - etch, abs=1.0e-3)
        assert ol.field.meta["etch_nm"] == pytest.approx(etch * 1e3)


def test_a_snapshot_is_read_back_on_its_grid(field, tmp_path):
    path = tmp_path / "best_nominal.npz"
    grid = field.grid
    np.savez(path, rbar_nominal=field.rbar.ravel(), nx=grid.nx, ny=grid.ny, centres=grid.centres, beta=64.0)
    back = O.PixelField.from_snapshot(path)
    assert (back.grid.nx, back.grid.ny) == (grid.nx, grid.ny)
    assert back.grid.lx == pytest.approx(LX) and back.grid.ly == pytest.approx(LY)
    assert np.array_equal(back.rbar, field.rbar)
    assert back.meta["beta"] == 64.0
    with pytest.raises(ValueError, match="rbar_eroded"):
        O.PixelField.from_snapshot(path, "eroded")


def test_the_cut_outline_is_one_face_with_the_silicon_of_the_window(traced):
    pytest.importorskip("netgen.occ")
    quadrant = traced.face((0.0, LX), (0.0, None))
    half = traced.face((-LX, LX), (0.0, None))
    want = shapely.box(0, 0, LX, 1).intersection(traced.region()).area
    assert len(quadrant.faces) == 1 and len(half.faces) == 1
    assert sum(f.mass for f in quadrant.faces) == pytest.approx(want, rel=0.005)
    assert sum(f.mass for f in half.faces) == pytest.approx(2 * want, rel=0.005)


def test_silicon_on_the_wall_apart_from_the_rest_is_kept_in_every_image():
    """A strip on the clamped wall, not joined to the disc, is anchored there and in its mirror image at x = -lx
    (the image is not a floating piece)."""
    grid = PixelGrid(LX, LY, H)
    strip = shapely.box(LX - 0.015, 0.110, LX + 0.05, 0.150)
    ol = O.trace(O.PixelField(grid, rasterized(shapely.union(exact_shape(island=False), strip), grid)))
    assert ol.dropped == []
    assert sum(c.solid for c in ol.curves) == 5  # the disc with its tether, and the strip in each quadrant
    assert len(ol.wall_points()[ol.wall_points()[:, 0] < -LX + 0.02]) > 0
