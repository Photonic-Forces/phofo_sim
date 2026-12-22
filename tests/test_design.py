"""phofo_sim.design: the filter and thresholds, the optimizer, the 2D pixel model and its derivatives, and the
fabrication constraints and checks. Small grids, a few seconds in all.
"""

import numpy as np
import pytest

from phofo_sim import design as D
from phofo_sim.materials import Isotropic, Silicon

QUADRANT = {"left": "symmetric", "bottom": "symmetric", "right": "clamped", "top": "free"}


def omc_silicon():
    return Silicon(stiffness=(166e9, 64e9, 80e9), density=2330.0)


# ----------------------------------------------------------------------------------------- density


def test_robust_thresholds_give_the_widths_asked_for():
    """25 nm solid and 50 nm holes: R 59.0 nm, thresholds 0.547 / 0.300, etch 5 nm at 0.580 / 0.420 (from n = 801
    samples; here n = 201, 4 times faster, which moves R by 0.5 nm and the thresholds by 0.006). The widths they
    give are the ones asked for."""
    R, eta_s, eta_v = D.robust_thresholds(0.025, 0.050, 0.2, n=201)
    assert R == pytest.approx(0.0590, abs=1e-3)
    assert (eta_s, eta_v) == pytest.approx((0.547, 0.300), abs=1e-2)
    solid, void = D.minimum_widths(R, eta_s, eta_v, n=201)
    assert solid == pytest.approx(0.025, abs=1e-3) and void == pytest.approx(0.050, abs=1e-3)
    assert D.etch_thresholds(R, 0.005) == pytest.approx((0.580, 0.420), abs=5e-4)
    assert D.thresholds_for_radius(R, 0.025, 0.050, n=201) == pytest.approx((eta_s, eta_v), abs=5e-3)


def test_pixel_grid_numbering_and_size_and_a_design_field_fixes_its_regions():
    g = D.PixelGrid(0.228, 0.200, 0.005)
    assert (g.nx, g.ny, g.n) == (46, 40, 1840)
    assert g.hx == pytest.approx(0.228 / 46)
    c = g.centres
    assert c[1, 0] > c[0, 0] and c[1, 1] == c[0, 1]  # x fastest
    assert g.as_image(np.arange(g.n))[1, 0] == g.nx

    g = D.PixelGrid(0.05, 0.05, 0.005)
    solid = np.zeros(g.n, bool)
    solid[0] = True
    void = np.zeros(g.n, bool)
    void[-1] = True
    field = D.DesignField(D.cone_filter(g, 0.012), solid, void)
    rbar, drbar = field.projected(np.full(g.n, 0.5), 4.0, 0.5)
    assert (rbar[0], rbar[-1], drbar[0], drbar[-1]) == (1.0, 0.0, 0.0, 0.0)
    assert field.free.sum() == g.n - 2
    with pytest.raises(ValueError, match="both"):
        D.DesignField(field.filter, solid, solid)


def test_cone_filter_is_a_weighted_mean_and_counts_the_solid_beyond_a_wall_once():
    """Rows of H plus c sum to 1. The weight of the solid beyond the clamped wall is the same in every row away
    from the free edge: ghost rows taken from np.unique of computed centres would count round-off copies too, and give
    the wall column 0.73-0.79 instead of 0.46. With a mirror at x = 0,
    the filtered field of a design is that of the mirrored design, cut back."""
    g = D.PixelGrid(0.228, 0.200, 0.005)
    f = D.cone_filter(g, 0.059, mirrors=("left", "bottom"), solid_beyond=("right",))
    assert np.allclose(np.asarray(f.H.sum(axis=1)).ravel() + f.c, 1)
    wall = g.as_image(f.c)[: g.ny - 12, -1]  # 12 rows: the filter radius below the free edge
    assert np.ptp(wall) < 1e-12
    assert wall[0] == pytest.approx(0.46, abs=0.01)
    assert np.allclose(f(np.ones(g.n)), 1)  # all solid stays all solid
    assert np.all(g.as_image(f(np.zeros(g.n)))[:, :-13] == 0)  # far from the wall, void stays void

    g = D.PixelGrid(0.1, 0.05, 0.005)
    full = D.PixelGrid(0.2, 0.05, 0.005)
    rng = np.random.default_rng(0)
    rho = rng.random(g.n)
    image = g.as_image(rho)
    mirrored = np.hstack([np.fliplr(image), image]).ravel()
    half = g.as_image(D.cone_filter(g, 0.012, mirrors=("left",))(rho))
    whole = full.as_image(D.cone_filter(full, 0.012)(mirrored))[:, g.nx :]
    assert np.allclose(half, whole)
    with pytest.raises(ValueError, match="at most one per axis"):
        D.cone_filter(g, 0.012, mirrors=("left", "right"))


def test_projection_and_interpolations_with_their_derivatives():
    r = np.linspace(0.01, 0.99, 37)
    for function in (
        lambda t: D.project(t, 8.0, 0.4),
        D.SIMP(),
        D.PedersenMass(),
        D.PedersenMass(exponent=0.5),
    ):
        value, derivative = function(r)
        step = 1e-6
        fd = (function(r + step)[0] - function(r - step)[0]) / (2 * step)
        mask = np.abs(r - 0.1) > 2e-3  # Pedersen's kink at 0.1
        assert np.allclose(derivative[mask], fd[mask], rtol=1e-5, atol=1e-8)
    assert D.project(np.array([0.0, 1.0]), 64.0, 0.3)[0] == pytest.approx([0, 1])
    assert D.PedersenMass()(np.array([0.1 - 1e-12, 0.1 + 1e-12]))[0] == pytest.approx([0.1, 0.1])


def test_offset_moves_an_edge_by_its_distance_and_has_the_right_gradient():
    # a straight edge at x = 47.5 nm (pixel boundaries every 5 nm, the edge pixel half solid; mirrors along it):
    # +-3.5 nm moves it by a fraction of a pixel
    g = D.PixelGrid(0.1, 0.05, 0.005)
    x = g.centres[:, 0]
    rbar = np.clip((0.0475 - x) / g.hx + 0.5, 0, 1)
    area = rbar.sum() * g.hx
    for d in (0.0035, -0.0035):
        out, _ = D.Offset(g, d, mirrors=("left", "bottom", "top"))(rbar)
        assert (out.sum() * g.hx - area) / g.ny == pytest.approx(d, rel=0.06)  # the smooth maximum: 4% short
        assert out.min() >= 0 and out.max() <= 1
    mirrored = ("left", "bottom", "top")  # where every sample agrees: 1 stays 1, 0 stays 0
    assert D.Offset(g, 0.005, mirrors=mirrored, solid_beyond=("right",))(np.ones(g.n))[0] == pytest.approx(1.0)
    assert D.Offset(g, -0.005, mirrors=mirrored)(np.zeros(g.n))[0] == pytest.approx(0.0, abs=1e-12)
    rng = np.random.default_rng(0)
    grey = np.clip(0.5 + 0.3 * np.sin(x * 60) + 0.1 * rng.standard_normal(g.n), 0, 1)
    a = rng.standard_normal(g.n)
    for d in (0.005, -0.005):
        offset = D.Offset(g, d, mirrors=("left", "bottom"), solid_beyond=("right",), sharpness=60.0)
        grad = offset(grey)[1](a)
        for i in rng.choice(g.n, 10, replace=False):
            e = np.zeros(g.n)
            e[i] = 1e-6
            fd = (a @ offset(grey + e)[0] - a @ offset(grey - e)[0]) / 2e-6
            assert fd == pytest.approx(grad[i], abs=1e-6 * np.abs(grad).max())


# ----------------------------------------------------------------------------------------- optimizer


def test_adaptive_move_limit():
    """Svanberg's toy problem (2007 notes, section 7): min |x|² inside two balls, 0 <= x <= 5, from (4, 3, 2);
    the optimum is (2.0175, 1.7800, 1.2375) with both constraints active, reached with and without an adaptive move
    limit. A variable whose steps turn back gets a smaller move limit, down to move_min; one that keeps its
    direction gets the full limit back; reset() restores it."""
    opt = D.MMA(2, 1, 0.0, 1.0, move=0.1, move_min=0.01)
    x, inactive, none = np.array([0.5, 0.2]), np.array([-1.0]), np.zeros((1, 2))
    for k in range(20):  # the first variable pushed back and forth, the second always up
        x = opt.step(x, np.array([(-1.0) ** k, -1.0]), inactive, none)
    assert opt.moves[0] == pytest.approx(0.01) and opt.moves[1] == pytest.approx(0.1)
    opt.reset()
    assert np.all(opt.moves == 0.1)
    with pytest.raises(ValueError, match="move_min"):
        D.MMA(2, 1, 0.0, 1.0, move=0.1, move_min=0.2)

    opt = D.MMA(3, 2, 0.0, 5.0, move=1.0, move_min=0.05)
    x = np.array([4.0, 3.0, 2.0])
    c1, c2 = np.array([5.0, 2.0, 1.0]), np.array([3.0, 4.0, 3.0])
    for _ in range(60):
        fval = np.array([(x - c1) @ (x - c1) - 9, (x - c2) @ (x - c2) - 9])
        new = opt.step(x, 2 * x, fval, np.array([2 * (x - c1), 2 * (x - c2)]))
        if np.abs(new - x).max() < 1e-7:
            break
        x = new
    assert x == pytest.approx([2.0175, 1.7800, 1.2375], abs=2e-4)

    opt = D.MMA(3, 2, 0.0, 5.0, move=1.0)
    x = np.array([4.0, 3.0, 2.0])
    c1, c2 = np.array([5.0, 2.0, 1.0]), np.array([3.0, 4.0, 3.0])
    for _ in range(30):
        fval = np.array([(x - c1) @ (x - c1) - 9, (x - c2) @ (x - c2) - 9])
        new = opt.step(x, 2 * x, fval, np.array([2 * (x - c1), 2 * (x - c2)]))
        if np.abs(new - x).max() < 1e-7:
            break
        x = new
    assert x == pytest.approx([2.0175, 1.7800, 1.2375], abs=2e-4)


def test_gcmma_reaches_svanbergs_optimum_and_descends_where_mma_oscillates():
    """Svanberg's toy problem, its values at each new point kept. Rosenbrock's valley from (-1.2, 1): with a large
    move limit MMA goes uphill in about half its steps and stalls (f 0.44); every conservative GCMMA step goes
    downhill, and after 50 steps it is below 0.01."""
    c1, c2 = np.array([5.0, 2.0, 1.0]), np.array([3.0, 4.0, 3.0])

    def values(x):
        return x @ x, np.array([(x - c1) @ (x - c1) - 9, (x - c2) @ (x - c2) - 9])

    opt = D.GCMMA(3, 2, 0.0, 5.0, move=1.0)
    x = np.array([4.0, 3.0, 2.0])
    for _ in range(50):
        f0, g = values(x)
        new = opt.step(x, f0, 2 * x, g, np.array([2 * (x - c1), 2 * (x - c2)]), values)
        f0_new, g_new = values(new)
        assert opt.f0 == pytest.approx(f0_new) and opt.fval == pytest.approx(g_new)  # the values at the new point
        if np.abs(new - x).max() < 1e-7:
            break
        x = new
    assert x == pytest.approx([2.0175, 1.7800, 1.2375], abs=2e-4)

    def f(x):
        return (1 - x[0]) ** 2 + 100 * (x[1] - x[0] ** 2) ** 2

    def df(x):
        return np.array([-2 * (1 - x[0]) - 400 * x[0] * (x[1] - x[0] ** 2), 200 * (x[1] - x[0] ** 2)])

    inactive, no_gradient = np.array([-1.0]), np.zeros((1, 2))
    mma, gcmma = D.MMA(2, 1, -2.0, 2.0, move=0.5), D.GCMMA(2, 1, -2.0, 2.0, move=0.5)
    xm = xg = np.array([-1.2, 1.0])
    uphill = {"MMA": 0, "GCMMA": 0}
    for _ in range(50):
        new = mma.step(xm, df(xm), inactive, no_gradient)
        uphill["MMA"] += f(new) > f(xm)
        xm = new
        new = gcmma.step(xg, f(xg), df(xg), inactive, no_gradient, lambda t: (f(t), inactive))
        assert gcmma.conservative
        uphill["GCMMA"] += f(new) > f(xg) + gcmma.tolerance
        xg = new
    assert uphill["GCMMA"] == 0 and uphill["MMA"] >= 20
    assert f(xg) < 0.01 and f(xm) > 0.4


# ----------------------------------------------------------------------------------------- pixel model


def test_the_pixel_model_its_plane_stiffness_and_a_cantilever_against_beam_theory():
    """A solid strip clamped at x = 0, free elsewhere, in plane stress of an isotropic material: its first
    bending frequency is that of an Euler-Bernoulli cantilever to within the shear and Poisson correction of a
    strip 10 times longer than high (0.7% low at 25 nm pixels). The plane stiffness of cubic silicon, in plane stress
    and strain and turned; a pixel model needs every side."""
    E, nu, density = 160e9, 0.25, 2330.0
    L, H = 1.0, 0.1
    model = D.PixelModel(
        D.PixelGrid(L, H, 0.025),
        Isotropic("test", n=1.0, E=E, nu=nu, rho=density),
        {"left": "clamped", "right": "free", "bottom": "free", "top": "free"},
    )
    model.set_design(np.ones(model.n))
    beam = 1.8751**2 / (2 * np.pi * L**2) * np.sqrt(E * H**2 / 12 / density) * 1e6  # Hz, lengths in µm
    modes = model.modes(0.8 * beam, 2)
    assert modes.frequencies[0] == pytest.approx(beam, rel=0.03)
    assert modes.residuals.max() < 1e-8

    si = omc_silicon()
    Q, trace = D.plane_stiffness(si, "stress")
    assert Q[0, 0] == pytest.approx(166e9 - 64e9**2 / 166e9) and Q[0, 1] == pytest.approx(64e9 - 64e9**2 / 166e9)
    assert Q[2, 2] == pytest.approx(80e9) and Q[0, 2] == pytest.approx(0, abs=1)
    assert trace == pytest.approx([1 - 64 / 166, 1 - 64 / 166, 0])
    Q, trace = D.plane_stiffness(si, "strain")
    assert Q[0, 0] == pytest.approx(166e9) and trace == pytest.approx([1, 1, 0])
    # [110] along x: the in-plane stiffness rotates, plane stress stays symmetric and isotropic in its trace
    Q45, trace45 = D.plane_stiffness(Silicon(orientation=45), "stress")
    assert np.allclose(Q45, Q45.T) and trace45[0] == pytest.approx(trace45[1])
    with pytest.raises(ValueError, match="stress"):
        D.plane_stiffness(si, "shell")

    with pytest.raises(ValueError, match="Missing: top"):
        D.PixelModel(D.PixelGrid(0.05, 0.05, 0.01), omc_silicon(), {"left": "free", "right": "free", "bottom": "free"})


@pytest.fixture(scope="module")
def quadrant():
    """A 12 x 10 pixel quadrant (5 nm, order 2) with a grey, noisy design and its mode near 30 GHz."""
    grid = D.PixelGrid(0.06, 0.05, 0.005)
    model = D.PixelModel(grid, omc_silicon(), QUADRANT)
    rng = np.random.default_rng(4)
    rbar = np.clip(0.6 + 0.3 * rng.random(grid.n), 0, 1)
    return grid, model, rbar


def _mode(model, rbar, prev=None):
    model.set_design(rbar)
    modes = model.modes(40e9, 4)
    i = 0 if prev is None else int(np.argmax(modes.overlaps(model, prev)))
    return modes.eigenvalues[i], modes.vectors[:, i]


def test_eigenvalue_sensitivity_and_mode_adjoint_against_finite_differences(quadrant):
    """For the mode adjoint F = (c q)² / (q M q) with a fixed vector c: homogeneous of degree 0 in q, so the border
    multiplier is 0 and dF = -F dM_e term - adjoint term."""
    grid, model, rbar = quadrant
    lam, q = _mode(model, rbar)
    dlam = model.eigenvalue_sensitivity(lam, q)
    f, df = model.frequency_sensitivity(lam, q)
    for e in (0, 37, grid.n - 1):
        step = 1e-5
        up, down = rbar.copy(), rbar.copy()
        up[e] += step
        down[e] -= step
        fd = (_mode(model, up, q)[0] - _mode(model, down, q)[0]) / (2 * step)
        assert dlam[e] == pytest.approx(fd, rel=1e-5)
        assert df[e] == pytest.approx(f * fd / (2 * lam), rel=1e-5)

    grid, model, rbar = quadrant
    rng = np.random.default_rng(5)
    c = rng.standard_normal(model.free.sum())

    def F(rb, prev=None):
        lam, q = _mode(model, rb, prev)
        return (c @ q) ** 2 / (q @ (model.M @ q)), lam, q

    value, lam, q = F(rbar)
    dF_dq = 2 * (c @ q) * c - 2 * value * (model.M @ q)
    adjoint = model.adjoint(lam, q)
    y = adjoint.solve(dF_dq)
    assert adjoint.multiplier < 1e-8 * np.abs(dF_dq).max()
    _, m_qq = model.pixel_energies(q, q)
    dF = -value * model.dm * m_qq - adjoint.term(y)
    adjoint.close()
    for e in (3, 50, 101):
        step = 1e-5
        up, down = rbar.copy(), rbar.copy()
        up[e] += step
        down[e] -= step
        fd = (F(up, q)[0] - F(down, q)[0]) / (2 * step)
        assert dF[e] == pytest.approx(fd, rel=1e-4, abs=1e-6 * np.abs(dF).max())


# ----------------------------------------------------------------------------------------- constraints


def test_connectivity_and_geometric_length_scale_with_their_gradients(quadrant):
    """Connectivity finds a floating piece; both constraints' gradients against finite differences."""
    grid, model, rbar = quadrant
    con = D.Connectivity(model, anchors=("right",))
    assert con.value(np.ones(grid.n))[0] == pytest.approx(1.0)
    attached = np.zeros(grid.n)
    attached[grid.as_image(np.arange(grid.n))[2:5, 3:].ravel()] = 1  # a bar to the wall
    island = attached.copy()
    island[grid.as_image(np.arange(grid.n))[7:9, 2:5].ravel()] = 1  # a square that touches nothing
    assert con.value(island)[0] > 10 * con.value(attached)[0]
    assert D.floating_pieces(grid, island > 0.5, ("right",)) == 1
    assert D.floating_pieces(grid, attached > 0.5, ("right",)) == 0
    g0, dg, _ = con.value(rbar)
    for e in (5, 60, 110):
        step = 1e-6
        up, down = rbar.copy(), rbar.copy()
        up[e] += step
        down[e] -= step
        fd = (con.value(up)[0] - con.value(down)[0]) / (2 * step)
        assert dg[e] == pytest.approx(fd, rel=1e-5)

    grid = D.PixelGrid(0.1, 0.08, 0.005)
    field = D.DesignField(D.cone_filter(grid, 0.015, mirrors=("left", "bottom")))
    geo = D.GeometricLengthScale(field, grid, 0.6, 0.4)
    rng = np.random.default_rng(3)
    rho = np.clip(0.5 + 0.4 * np.sin(grid.centres[:, 0] * 60) + 0.1 * rng.random(grid.n), 0, 1)
    v0 = geo.value(rho, 16.0)
    for phase in ("solid", "void"):
        assert v0[phase][0] > 0
        for e in (10, 150, 300):
            step = 1e-6
            up, down = rho.copy(), rho.copy()
            up[e] += step
            down[e] -= step
            fd = (geo.value(up, 16.0)[phase][0] - geo.value(down, 16.0)[phase][0]) / (2 * step)
            assert v0[phase][1][e] == pytest.approx(fd, rel=1e-4, abs=1e-6 * np.abs(v0[phase][1]).max())


def test_fabrication_check_on_test_patterns():
    """Shapes with a known answer: a 20 nm hole is a gap, a 60 nm one is not; a 15 nm bar is thin,
    a 40 nm one is not; the tip of a 60 degree wedge is not a gap, a 40 nm slot with parallel walls is, and so is
    an open trench and a slot with ragged walls; a shallow pocket in a concave corner is not; a neck into a
    narrow pocket is."""
    grid = D.PixelGrid(0.228, 0.4, 0.005)
    x, y = grid.centres.T
    kw = dict(mirrors=("left", "bottom"), solid_beyond=("right",))
    r = np.zeros(grid.n)
    r[(x > 0.02) & (x < 0.20) & (y > 0.02) & (y < 0.12)] = 1
    hole20 = (np.abs(x - 0.06) < 0.010) & (np.abs(y - 0.07) < 0.010)
    hole60 = (np.abs(x - 0.15) < 0.030) & (np.abs(y - 0.07) < 0.030)
    bar15 = (np.abs(y - 0.2075) < 0.006) & (x > 0.03)
    bar40 = (np.abs(y - 0.31) < 0.020) & (x > 0.03)
    r[hole20 | hole60] = 0
    r[bar15 | bar40] = 1
    fc = D.fabrication_check(grid, r, 0.025, 0.050, 0.010, **kw)
    far = x > 0.05  # away from the mirror plane, where the mirrored bars leave a gap of their own
    assert fc["gap"][hole20].mean() > 0.9 and fc["gap"][hole60].mean() < 0.05
    assert fc["thin"][bar15 & far].mean() > 0.9 and fc["thin"][bar40 & far].mean() < 0.1

    w = np.ones(grid.n)
    w[(y - 0.05 > np.abs(x - 0.10) * np.tan(np.radians(60))) & (y < 0.15)] = 0
    w[(np.abs(x - 0.19) < 0.020) & (y > 0.05) & (y < 0.30)] = 0
    fw = D.fabrication_check(grid, w, 0.025, 0.050, 0.010, **kw)
    slot = (np.abs(x - 0.19) < 0.020) & (y > 0.10) & (y < 0.25)
    tip = (np.abs(x - 0.10) < 0.02) & (y > 0.05) & (y < 0.09)
    assert fw["gap"][slot].mean() > 0.9 and fw["gap"][tip].mean() < 0.2
    assert fw["narrowest_gap_nm"] < 50

    # an open trench 40 nm wide and 100 nm deep is a gap
    t = (y < 0.25) & ~((np.abs(x - 0.12) < 0.02) & (y > 0.15))
    ft = D.fabrication_check(grid, t.astype(float), 0.025, 0.050, 0.010, **kw)
    assert ft["gap"][(np.abs(x - 0.12) < 0.02) & (y > 0.17) & (y < 0.24)].mean() > 0.9

    # a pocket 40 nm wide and 10 nm deep in the corner under a short overhang is not a gap (the centre line of
    # the 3x3 maxima of the distance read it as one), nor 15 nm deep under a 45 nm overhang
    for top, over in ((0.14, 0.01), (0.145, 0.015)):
        c = (y < 0.10) | ((x < 0.10) & (y < 0.30)) | ((x < 0.10 + over) & (y > top) & (y < 0.20))
        assert D.fabrication_check(grid, c.astype(float), 0.025, 0.050, 0.010, **kw)["gap_nm2"] == 0

    # a slot 40 nm wide whose walls jog by a pixel, and its width with them, is a gap all along
    ix, iy = np.round(x / grid.h - 0.5).astype(int), np.round(y / grid.h - 0.5).astype(int)
    rng = np.random.default_rng(1)
    lo = 24 + np.cumsum(rng.integers(-1, 2, size=grid.ny)).clip(-1, 1)
    hi = lo + 8 + rng.integers(-1, 2, size=grid.ny)
    slot = (iy >= 10) & (iy < 60) & (ix >= lo[iy]) & (ix < hi[iy])
    fs = D.fabrication_check(grid, (~slot).astype(float), 0.025, 0.050, 0.010, **kw)
    assert fs["gap"][slot & (iy >= 15) & (iy < 55)].mean() > 0.95 and fs["narrowest_gap_nm"] < 50

    # a 20 nm neck between two discs of radius 30 nm joins wider void on both sides: a gap, curved walls or not
    n = ((x - 0.11) ** 2 + (y - 0.10) ** 2 < 0.03**2) | ((x - 0.11) ** 2 + (y - 0.18) ** 2 < 0.03**2) | (x > 0.2)
    fn = D.fabrication_check(grid, n.astype(float), 0.025, 0.050, 0.010, **kw)
    assert fn["gap"][(np.abs(x - 0.11) < 0.005) & (np.abs(y - 0.14) < 0.01)].all()

    # a keyhole: a pocket 30 nm wide between a wall and a disc of radius 20 nm, closed above, open only through a
    # 10 nm neck under the disc. The pocket behind is narrower than 50 nm too, so the neck joins wider void on one
    # side only; its walls diverge fast (not parallel), and the old rule left part of it out and read 15 nm
    cx, cy = 0.11, 0.13
    k = (y < 0.10) | ((x < 0.06) & (y < 0.30)) | ((x - cx) ** 2 + (y - cy) ** 2 < 0.02**2)
    k |= (x < cx) & (y > cy) & (y < cy + 0.03)
    fk = D.fabrication_check(grid, k.astype(float), 0.025, 0.050, 0.010, **kw)
    assert fk["gap"][(np.abs(x - cx) < 0.008) & (y > 0.10) & (y < 0.11)].all() and fk["narrowest_gap_nm"] < 10
