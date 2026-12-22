"""phofo_sim/geom/snowflake: the snowflake outline and the checks on a crystal, without meshing. The meshed cell
is checked in tests/geometry, its bands in tests/test_benchmarks.py."""

import numpy as np
import pytest

from phofo_sim.geom import primitives, snowflake

CRYSTAL = snowflake.published("SafaviNaeini2014")


def rotate(points, degrees):
    c, s = np.cos(np.radians(degrees)), np.sin(np.radians(degrees))
    return points @ np.array([[c, s], [-s, c]])


def test_the_outline_has_six_arms_of_length_r_and_width_w():
    """Six-fold, each arm r long and w wide; rounded corners make arcs, and a tip fillet that leaves a tiny flat
    makes a semicircle."""
    points, radii = snowflake.corners(CRYSTAL)
    assert points.shape == (18, 2) and radii == [0.0] * 18
    tips = points[1::3], points[2::3]  # the two tip corners of each arm
    middle = (tips[0] + tips[1]) / 2
    assert np.allclose(np.linalg.norm(middle, axis=1), CRYSTAL.radius)
    assert np.allclose(np.linalg.norm(tips[1] - tips[0], axis=1), CRYSTAL.width)
    assert np.allclose(np.degrees(np.arctan2(middle[:, 1], middle[:, 0])) % 360, np.arange(0, 360, 60))
    # Six-fold: turning by 60° maps the outline onto itself, three corners on.
    assert np.allclose(rotate(points, 60), np.roll(points, -3, axis=0))

    rounded = snowflake.snowflake_outline(CRYSTAL.replace(tip_fillet=0.02, notch_fillet=0.015)).segments()
    assert sum(kind == "arc" for kind, *_ in rounded) == 18
    assert all(kind == "line" for kind, *_ in snowflake.snowflake_outline(CRYSTAL).segments())

    chen_like = CRYSTAL.replace(width=0.0804, tip_fillet=0.04, notch_fillet=0.025)
    assert chen_like.tip_radius == 0.0402
    segments = snowflake.snowflake_outline(chen_like).segments()
    assert sum(kind == "line" for kind, *_ in segments) == 12  # the arm sides only: no flat across the tips
    assert CRYSTAL.replace(tip_fillet=0.03).tip_radius == 0.03


def test_the_perimeter_probe_points_lie_in_the_silicon_just_off_the_wall():
    from matplotlib.path import Path

    for crystal in (CRYSTAL, CRYSTAL.replace(tip_fillet=0.02, notch_fillet=0.015)):
        wall = snowflake.snowflake_outline(crystal).points(spacing=0.0005)[:, :2]  # the outline itself
        probe = snowflake.snowflake_outline(crystal).points(z=0.05, inset=primitives.PERIMETER_INSET)
        assert np.allclose(probe[:, 2], 0.05)
        assert not Path(wall).contains_points(probe[:, :2]).any()  # none in the hole
        nearest = np.min(np.linalg.norm(probe[:, None, :2] - wall[None, :, :], axis=2), axis=1)
        # The inset, or a little less at a sharp corner (where the points move off along the bisector).
        assert np.all((nearest > 0.4 * primitives.PERIMETER_INSET) & (nearest < 1.1 * primitives.PERIMETER_INSET))


# ------------------------------------------------------------------------------------------- C-hole cavities

CHEN = snowflake.published("Chen2026")


def test_taper_factors_as_the_papers():
    # Kersul 2023 SI Eq. S2: the first cell is 0.0367 of the way to the mirror; the mirror reached at n = nd
    assert np.isclose(snowflake.taper_factor(1, 7, "gaussian"), 0.0367, atol=5e-5)
    assert snowflake.taper_factor(7, 7) == snowflake.taper_factor(9, 7) == 1.0
    # Ren 2020: quadratic in the distance from the centre, 0 for the centre pair
    ren = [snowflake.taper_factor(n, 7, "quadratic") for n in range(1, 9)]
    assert np.allclose(ren, [n * (n - 1) / 42 for n in range(1, 8)] + [1.0])
    with pytest.raises(ValueError, match="taper"):
        snowflake.taper_factor(1, 7, "linear")


def test_the_chole_is_a_c_open_towards_the_line_with_its_fillets_clamped():
    """Its corners and area; fillets clamped to 0.49 of the smallest arm, tiny flats rounded off to semicircles."""
    chole = snowflake.CHole(0.188, 0.112, 0.104, 0.203)
    corners, radii = snowflake.chole_corners(chole, 1.0, 0.1715)
    assert radii == [0.0] * 8
    assert np.isclose(corners[:, 1].min(), 0.1715 / 2) and np.isclose(corners[:, 1].max(), 0.1715 / 2 + 0.203)
    width = sum(chole.reach)  # wPad + wArmL + wArmR
    assert np.isclose(np.ptp(corners[:, 0]), width) and np.isclose(corners[:, 0].mean(), 1.0)
    x, y = corners[:, 0], corners[:, 1]
    area = 0.5 * np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y)  # anticlockwise: positive
    assert np.isclose(area, width * chole.arm_length - chole.pad_width * chole.pad_length)

    kersul = snowflake.published("Kersul2023")
    convex, concave = kersul.radii(kersul.defect)  # 41.75 nm asked, 0.49 wArm = 40.9 nm allowed
    assert np.isclose(convex, 0.49 * 0.0835) and concave == 0.025
    _, radii = snowflake.chole_corners(kersul.defect, 0.0, kersul.gap, convex, concave)
    assert radii[0] == radii[1] == 0.0835 / 2  # a 1.7 nm flat across the arm end: rounded off
    assert radii[6] == convex  # the back keeps the clamped radius
    _, radii = snowflake.chole_corners(CHEN.right, 0.0, CHEN.gap, *CHEN.radii(CHEN.right))
    assert radii[0] == 0.0325  # a 39 nm flat stays


def test_published_cavities_are_centred_between_two_choles():
    for name in ("Ren2020", "Kersul2023", "Chen2026"):
        design = snowflake.published(name)
        design.check()
        assert design.is_symmetric()
        assert design.numbers() == [n for n in range(-15, 16) if n != 0]
        assert np.isclose(design.position(1), design.period / 2) and np.isclose(
            design.position(-15), -14.5 * design.period
        )
        assert np.allclose(design.extent(), (-15 * design.period, 15 * design.period))
        # the nearest row has a snowflake on the centre
        assert any(abs(x) < 1e-12 and row == 0 for x, _, row in design.snowflakes(-0.1, 0.1))
        # the taper ends on the mirror C-hole at n = 7 and stays there
        assert design.chole(7) == design.chole(-15) == design.right
        # the centre pair: the defect values only for Ren's quadratic taper (the Gaussian is 0.0367 off at n = 1)
        assert (design.chole(1) == design.defect) == (design.taper == "quadratic")


def test_chen_stretches_the_c_hole_side_of_the_nearest_snowflakes():
    centre = (0.0, 0.6)
    plain = snowflake.snowflake_points(CHEN.crystal, centre, inset=0.0, spacing=0.001)
    stretched = snowflake.snowflake_points(CHEN.crystal, centre, 1.2, inset=0.0, spacing=0.001)
    reach = centre[1] - plain[:, 1].min()
    assert np.isclose(centre[1] - stretched[:, 1].min(), 1.2 * reach, rtol=1e-3)
    assert np.isclose(stretched[:, 1].max(), plain[:, 1].max())  # the far half as it was
    face = snowflake.snowflake_face(CHEN.crystal, centre, 1.2)
    assert len(face.faces) == 1 and face.mass > 0  # one face, oriented (the stretched part is not a reversed face)


def test_different_sides_of_the_defect():
    """A device with different sides: centred on a C-hole, with another C-hole and more cells at +x. Overrides replace tapered C-holes."""
    other = snowflake.CHole(0.178, 0.110, 0.093, 0.197)
    device = CHEN.replace(centre="on", left_cells=3, right_cells=10, right=other, left=CHEN.right)
    device.check()
    assert not device.is_symmetric()
    assert device.numbers() == list(range(-10, 18))
    assert device.position(0) == 0.0 and np.isclose(device.position(-3), -3 * device.period)
    assert device.chole(17) == other and device.chole(-10) == CHEN.right
    # C-hole 0 tapers towards the left side
    assert device.chole(0) == CHEN.defect.towards(CHEN.right, snowflake.taper_factor(0, 7))
    # the lattice: a nearest-row snowflake midway between C-holes 0 and 1
    assert any(np.isclose(x, device.period / 2) and row == 0 for x, _, row in device.snowflakes(0, 1))
    assert device.cell_chole("right") == other and device.cell_chole("left") == CHEN.right
    with pytest.raises(ValueError, match="left"):
        device.cell_chole("mirror")
    with pytest.raises(ValueError, match="cannot be cut at x = 0"):
        snowflake.cavity(device, mirror_x=True)

    exact = CHEN.replace(centre="on", overrides=((0, CHEN.defect),))
    assert exact.chole(0) == CHEN.defect and exact.is_symmetric()
    lopsided = exact.replace(overrides=((2, CHEN.right),))
    assert lopsided.chole(2) == CHEN.right and not lopsided.is_symmetric()
    with pytest.raises(ValueError, match="does not have"):
        CHEN.replace(overrides=((0, CHEN.defect),)).check()  # centred between: there is no C-hole 0


def test_impossible_crystals_cavities_and_cells_are_refused():
    for changes, words in (
        (dict(radius=0.25), "reach the neighbouring holes"),
        (dict(radius=0.06), "stick out of the centre"),
        (dict(tip_fillet=0.04), "does not fit an arm"),
        (dict(width=-0.01), "must be positive"),
    ):
        with pytest.raises(ValueError, match=words):
            CRYSTAL.replace(**changes).check()
    for changes, words in (
        (dict(strip=0.55), "Make the strip taller"),
        (dict(period=0.38), "overlap"),
        (dict(defect=snowflake.CHole(0.168, 0.2, 0.082, 0.1916)), "reaches the back"),
        (dict(centre="off"), "centre must be"),
    ):
        with pytest.raises(ValueError, match=words):
            CHEN.replace(**changes).check()
    with pytest.raises(ValueError, match="no unit cell"):
        snowflake.unit_cell("Kersul2023")
    with pytest.raises(ValueError, match="crystal"):
        snowflake.unit_cell(CHEN.crystal, "mirror")


def test_the_design_survives_a_recipe():
    from dataclasses import asdict

    device = CHEN.replace(centre="on", left=CHEN.defect, left_cells=2, overrides=((0, CHEN.defect),))
    for design in (CHEN, device):
        assert snowflake.CHoleCavity.from_dict({"type": "CHoleCavity", **asdict(design)}) == design
    old = {k: v for k, v in asdict(CHEN).items() if k != "below"}  # a recipe from before `below`
    old["defect"] = {k: v for k, v in old["defect"].items() if "right" not in k}  # and four-number C-holes
    assert snowflake.CHoleCavity.from_dict(old) == CHEN


def test_a_measured_chole_has_its_own_arms():
    """createCHoleArms.m: each arm its own width and length, the back at their mean length, so the mean arm end
    lies on the strip edge. Below the line, the mirror image in y = 0, still anticlockwise."""
    even = snowflake.CHole(0.188, 0.112, 0.104, 0.203)
    assert even == snowflake.CHole(0.188, 0.112, 0.104, 0.203, 0.104, 0.203) and even.mirrored() == even
    chole = snowflake.CHole(0.180, 0.110, 0.084, 0.200, 0.082, 0.196)
    assert chole.mirrored() == snowflake.CHole(0.180, 0.110, 0.082, 0.196, 0.084, 0.200)
    assert np.isclose(chole.back, 0.198) and np.allclose(chole.reach, (0.174, 0.172))
    y0 = 0.175 / 2
    corners, _ = snowflake.chole_corners(chole, 0.0, 0.175)
    assert np.isclose(corners[:, 1].max(), y0 + 0.198)
    assert np.isclose(corners[0, 1], y0 - 0.002) and np.isclose(corners[5, 1], y0 + 0.002)  # the arm ends
    assert np.isclose(corners[:, 0].min(), -0.174) and np.isclose(corners[:, 0].max(), 0.172)
    below, _ = snowflake.chole_corners(chole, 0.0, 0.175, below=True)

    def area(p):
        return 0.5 * np.sum(p[:, 0] * np.roll(p[:, 1], -1) - np.roll(p[:, 0], -1) * p[:, 1])

    assert area(corners) > 0 and np.isclose(area(below), area(corners))
    assert sorted(map(tuple, np.round(below * [1, -1], 9))) == sorted(map(tuple, np.round(corners, 9)))
    # mirror-symmetric in x when each C-hole is the mirror image of the one at -x
    device = CHEN.replace(centre="on", overrides=((0, even), (1, chole), (-1, chole.mirrored())))
    assert device.is_symmetric() and not device.replace(overrides=((1, chole), (-1, chole))).is_symmetric()
    assert device.is_symmetric_y() and not device.replace(below=((1, even),)).is_symmetric_y()
