"""geom.primitives.extrude with a sidewall angle: the loft against analytic volumes, the plain extrusion unchanged,
and the refusals where moving the outline collapses the face. No meshing."""

from math import radians, tan

import numpy as np
import pytest

from phofo_sim.geom import primitives as P


def frustum_volume(length, width, height, inset):
    """A rectangle `length` x `width` whose sides move in by `inset` over `height`: ∫ (l - 2s)(w - 2s) dz."""
    return height * (length * width - (length + width) * inset + 4 * inset**2 / 3)


def test_vertical_walls_are_the_plain_extrusion_and_a_tapered_rectangle_the_analytic_frustum():
    """At 90° (or None) the loft is the plain extrusion; at 75° and 105°, from the bottom or from the top, a
    rectangle's loft has the volume and the extent of the analytic frustum."""
    from netgen.occ import Z

    face = P.rectangle(1.0, 0.6, fillet=0.1).face() - P.circle(0.2, 0.0, 0.1).face()
    plain = face.Extrude(0.3 * Z).Move((0, 0, 0.1))
    for solid in (P.extrude(face, 0.1, 0.4), P.extrude(face, 0.1, 0.4, sidewall=None), P.extrude(face, 0.1, 0.4, 90)):
        assert solid.mass == plain.mass
        assert np.allclose([tuple(p) for p in solid.bounding_box], [tuple(p) for p in plain.bounding_box], atol=1e-12)
        assert len(solid.faces) == len(plain.faces)

    length, width, z0, z1 = 1.2, 0.58, 0.22, 0.54
    for sidewall in (75.0, 105.0):
        for drawn in ("bottom", "top"):
            inset = (z1 - z0) / tan(radians(sidewall))
            solid = P.extrude(P.rectangle(length, width).face(), z0, z1, sidewall=sidewall, drawn=drawn)
            if drawn == "bottom":
                expected = frustum_volume(length, width, z1 - z0, inset)
                top_half = (length / 2 - inset, width / 2 - inset)
                bottom_half = (length / 2, width / 2)
            else:  # the face is the top; the bottom is moved out by the inset
                expected = frustum_volume(length + 2 * inset, width + 2 * inset, z1 - z0, inset)
                top_half = (length / 2, width / 2)
                bottom_half = (length / 2 + inset, width / 2 + inset)
            assert solid.mass == pytest.approx(expected, rel=1e-12), (sidewall, drawn)
            low, high = (np.array([p.x, p.y, p.z]) for p in solid.bounding_box)
            wide = np.maximum(top_half, bottom_half)
            assert np.allclose(high[:2], wide, atol=1e-6) and np.allclose(low[:2], -wide, atol=1e-6)
            assert low[2] == pytest.approx(z0, abs=1e-6) and high[2] == pytest.approx(z1, abs=1e-6)


def test_weaver_frustum_is_a_tapered_rectangle():
    """weaver2024.frustum, the hand-written loft of the LiNbO3 block, is the same solid."""
    from phofo_sim.benchmarks import weaver2024 as weaver

    z0, z1 = weaver.SI_THICKNESS, weaver.SI_THICKNESS + weaver.LN_THICKNESS
    inset = weaver.LN_THICKNESS / tan(radians(weaver.SIDEWALL))
    theirs = weaver.frustum(0.0, weaver.BLOCK[0], weaver.BLOCK[1] / 2, z0, z1, inset)
    face = P.rectangle(*weaver.BLOCK, centre=(weaver.BLOCK[0] / 2, 0.0)).face()
    ours = P.extrude(face, z0, z1, sidewall=weaver.SIDEWALL)
    assert ours.mass == pytest.approx(theirs.mass, rel=1e-12)
    assert (theirs - ours).mass < 1e-12 and (ours - theirs).mass < 1e-12


def offset_area_simpson(region, height, shift):
    """The volume between a region and its copy moved out by `shift` (µm; negative: in): the area of a moved
    outline is quadratic in the distance (Steiner), so Simpson's rule is exact."""

    def area(distance):
        return (
            region.buffer(distance, join_style="mitre", mitre_limit=100.0, quad_segs=256).area
            if distance
            else region.area
        )

    return height / 6 * (area(0.0) + 4 * area(shift / 2) + area(shift))


def test_fillets_and_holes_follow_the_moved_outline():
    """A filleted chain cell and a plate with a circular and an elliptical hole: the loft's volume is that of the
    outline moved along its normal (fillets as cones, the holes widening or narrowing), to 1e-5 (the sampled
    outlines' own error)."""
    import shapely

    sidewall, height = 85.0, 0.3
    s, h, b, w = 0.035, 0.2225, 0.1125, 0.1325
    upper = [(-h, s), (-b, s), (-b, w), (b, w), (b, s), (h, s)]
    radii = [0, 0.04, 0.04, 0.04, 0.04, 0]  # larger than the inset, which fillets must be
    cell = P.polygon([*upper, *[(x, -y) for x, y in upper[::-1]]], [*radii, *radii[::-1]])
    holes = [P.circle(0.2, 0.0, 0.1), P.ellipse(-0.25, 0.0, 0.1, 0.15)]
    plate = P.rectangle(1.0, 0.6)

    def region(outline, cut=()):
        shape = shapely.Polygon(outline.points(spacing=0.0005)[:-1, :2])
        for hole in cut:
            shape = shape.difference(shapely.Polygon(hole.points(spacing=0.0005)[:-1, :2]))
        return shape

    face = plate.face() - holes[0].face() - holes[1].face()
    for drawn in ("bottom", "top"):
        shift = height / tan(radians(sidewall)) * (-1 if drawn == "bottom" else 1)
        for drawing, shape in ((cell.face(), region(cell)), (face, region(plate, holes))):
            solid = P.extrude(drawing, 0.0, height, sidewall=sidewall, drawn=drawn)
            assert solid.mass == pytest.approx(offset_area_simpson(shape, height, shift), rel=1e-5), drawn


def test_an_outline_that_collapses_and_bad_arguments_are_refused():
    """Narrower than twice the inset, or a convex fillet smaller than it: refused (moved out: fine). The ellipse
    0.1 x 0.15 µm has a radius of curvature b²/a = 66.7 nm at its far ends: narrowed by 68 nm it would close there to
    a cusp (OCC then makes a self-intersecting spline); its radius was once taken from three points 1/16 of the edge
    apart (70 nm), and the hole passed. netgen.occ's own offset crashes Python on a tether that closes; the check
    refuses it first. Holes may not merge or close."""
    rounded = P.polygon([(0, 0), (1, 0), (1, 0.4), (0, 0.4)], 0.02)
    assert P.extrude(rounded.face(), 0.0, 0.2, sidewall=95.0).mass > 0  # moved out: fine
    for outline, height, sidewall, what in (
        (P.rectangle(1.0, 0.03), 0.1, 70.0, "splits or closes"),  # narrower than twice the inset
        (rounded, 0.2, 75.0, "closes to a point"),  # convex fillet
    ):
        with pytest.raises(ValueError, match=what):
            P.extrude(outline.face(), 0.0, height, sidewall=sidewall)

    shift, sidewall = 0.068, 100.0
    plate = P.rectangle(1.0, 0.6).face() - P.ellipse(0.0, 0.0, 0.1, 0.15).face()
    with pytest.raises(ValueError, match="closes to a point"):
        P.extrude(plate, 0.0, shift * abs(tan(radians(sidewall))), sidewall=sidewall)

    dumbbell = P.polygon(
        [(-0.5, -0.2), (-0.2, -0.2), (-0.2, -0.01), (0.2, -0.01), (0.2, -0.2), (0.5, -0.2)]
        + [(0.5, 0.2), (0.2, 0.2), (0.2, 0.01), (-0.2, 0.01), (-0.2, 0.2), (-0.5, 0.2)]
    )
    with pytest.raises(ValueError, match="splits or closes"):
        P.extrude(dumbbell.face(), 0.0, 0.1, sidewall=75.0)
    plate = P.rectangle(1.0, 0.6).face() - P.circle(0.2, 0, 0.1).face() - P.circle(-0.2, 0, 0.1).face()
    with pytest.raises(ValueError, match="splits or closes"):
        P.extrude(plate, 0.0, 0.3, sidewall=60.0)  # the holes widen by 173 nm and meet
    with pytest.raises(ValueError, match="closes"):
        P.extrude(plate, 0.0, 0.3, sidewall=120.0)  # the holes narrow by 173 nm and close

    face = P.rectangle(1.0, 0.6).face()
    for sidewall in (0.0, 180.0, -10.0):
        with pytest.raises(ValueError, match="between 0 and 180"):
            P.extrude(face, 0.0, 0.2, sidewall=sidewall)
    with pytest.raises(ValueError, match="drawn"):
        P.extrude(face, 0.0, 0.2, sidewall=80.0, drawn="middle")
    with pytest.raises(ValueError, match="z_top above z_bottom"):
        P.extrude(face, 0.2, 0.0, sidewall=80.0)
