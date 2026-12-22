"""phofo_sim/geom/slab and the shapes of geom/primitives it is drawn with: the drawing, its checks, its features and
its recipe, without meshing. The meshed slab is checked in tests/geometry."""

import json
from dataclasses import asdict

import numpy as np
import pytest
import shapely

from phofo_sim.geom import primitives as P
from phofo_sim.geom import slab
from phofo_sim.geom.slab_features import OFF_PLANE, _features
from phofo_sim.io import runs

NOMINAL = {"optics": 194e12, "mechanics": 5e9}
HOLE_X = (-0.8, -0.4, 0.0, 0.4, 0.8)


def beam(semi_x=(0.10,) * 5):
    """A beam 2.4 x 0.5 µm with five elliptical holes on its axis, 0.4 µm apart."""
    holes = [P.ellipse(x, 0, sx, 0.12) for x, sx in zip(HOLE_X, semi_x)]
    return slab.SlabDesign(P.rectangle(2.4, 0.5), holes, name="beam")


def two_beams(gap=0.1):
    """Two of those beams side by side, `gap` apart: the upper one is piece 0, with holes 0 to 4."""
    centres = (gap / 2 + 0.25, -(gap / 2 + 0.25))
    holes = [P.ellipse(x, y, 0.10, 0.12) for y in centres for x in HOLE_X]
    return slab.SlabDesign([P.rectangle(2.4, 0.5, centre=(0, y)) for y in centres], holes, name="two beams")


def test_a_shape_is_the_same_however_it_was_written_and_knows_its_outline():
    """The same key whichever way and from whichever corner it was written, mirrored, and through a run recipe;
    a rounded rectangle's bounds, its perimeter probe points in the material around a hole."""
    square = P.polygon([(0, 0), (1, 0), (1, 1), (0, 1)], [0.1, 0.0, 0.2, 0.0])
    clockwise = P.polygon([(1, 1), (1, 0), (0, 0), (0, 1)], [0.2, 0.0, 0.1, 0.0])  # the other way, from another corner
    assert square.key() == clockwise.key()
    assert P.rectangle(2, 1).mirrored("x").key() == P.rectangle(2, 1).key()
    assert P.rectangle(2, 1, centre=(0.5, 0)).mirrored("x").key() == P.rectangle(2, 1, centre=(-0.5, 0)).key()
    assert P.ellipse(0.3, 0.1, 0.2, 0.1).mirrored("y") == P.ellipse(0.3, -0.1, 0.2, 0.1)
    for shape in (square, P.circle(0.1, 0.2, 0.3)):  # through a run recipe and back
        assert P.shape_from_dict(json.loads(json.dumps(asdict(shape)))) == shape

    shape = P.rectangle(0.4, 0.2, centre=(1.0, 0.5), fillet=0.05)
    assert np.allclose(shape.bounds(), (0.8, 0.4, 1.2, 0.6))
    outward = shape.points(inset=0.002)[:, :2]
    # perimeter probe points lie in the material around a hole
    assert not shapely.contains_xy(shape.region(), outward).any()
    assert np.isclose(P.circle(0, 0, 0.1).perimeter, 2 * np.pi * 0.1)


def test_the_drawing_knows_its_mirror_planes():
    assert beam().is_symmetric("x") and beam().is_symmetric("y")
    lopsided = beam(semi_x=(0.10, 0.10, 0.10, 0.10, 0.12))
    assert not lopsided.is_symmetric("x") and lopsided.is_symmetric("y")
    assert slab._cuts(beam(), None) == ("x", "y") and slab._cuts(lopsided, None) == ("y",)
    assert slab._cuts(beam(), ("y", "z")) == ("y",) and slab._cuts(beam(), ()) == ()
    with pytest.raises(ValueError, match="not its own mirror image in x = 0"):
        slab._cuts(lopsided, ("x",))
    with pytest.warns(Warning, match=r"design.moved\(-0.3, 0\)"):  # symmetric, but not about the origin
        assert slab._cuts(beam().moved(0.3, 0), None) == ("y",)


def test_drawings_and_pieces_that_cannot_be_built_are_refused():
    """Holes that overlap, reach outside the outline or come within 1 nm of the slab's edge; pieces that come
    within 1 nm of each other or touch in a point, a hole between pieces, no outline at all."""
    for hole, message in (
        (P.ellipse(0.25, 0, 0.10, 0.12), "holes 3 and 5 overlap"),
        (P.circle(1.15, 0, 0.1), "hole 5 reaches outside the outline"),
        (P.circle(0.2, 0.1495, 0.1), "hole 5 comes within 1 nm of the slab's edge"),
    ):
        with pytest.raises(ValueError, match=message):
            beam().replace(holes=(*beam().holes, hole)).check()
    for outline, holes, message in (
        ([P.rectangle(2, 0.5), P.rectangle(2, 0.5, centre=(0, 0.5005))], [], "come within 1 nm of each other, at"),
        ([P.rectangle(1, 1), P.rectangle(1, 1, centre=(1, 1))], [], "touch in a point"),
        ([P.rectangle(2, 0.5, centre=(0, y)) for y in (0.3, -0.3)], [P.circle(0, 0, 0.1)], "hole 0 reaches outside"),
        ([], [], "needs an outline"),
    ):
        with pytest.raises(ValueError, match=message):
            slab.SlabDesign(outline, holes).check()


def test_the_features_of_an_octant_come_from_the_drawing():
    """Holes 2, 3 and 4 are in the octant: the webs between them, the strip beside each, and their outlines (a
    quarter of hole 2, half of the others). Lines that would lie in a mirror plane are moved just off it. A hole and
    its mirror image have a web between them."""
    features = _features(beam(), ("x", "y"), "si", [], None, ends=[(0, 1.2), (0, -1.2)])
    by_name = {f.name: f for f in features}
    assert [f.name for f in features] == [
        "slab thickness",
        "web, holes 2-3",
        "web, holes 3-4",
        "edge beside hole 2",
        "edge beside hole 3",
        "edge beside hole 4",
        "hole 2 outline",
        "hole 3 outline",
        "hole 4 outline",
    ]
    assert np.isclose(by_name["web, holes 2-3"].length, 0.2, atol=1e-5)
    assert np.isclose(by_name["edge beside hole 3"].length, 0.13, atol=1e-5)
    (start, end), z = by_name["web, holes 2-3"].segments[0], 0.220 / 4
    assert np.allclose(start, (0.1, OFF_PLANE, z), atol=1e-6) and np.allclose(end, (0.3, OFF_PLANE, z))
    assert by_name["edge beside hole 2"].segments[0][0][0] == OFF_PLANE  # beside the centre hole: off x = 0
    assert [by_name[f"hole {i} outline"].scale for i in (2, 3, 4)] == [4, 2, 2]
    x, y, _ = by_name["slab thickness"].segments[0][0]
    in_a_hole = any(shapely.contains_xy(hole.region(), x, y) for hole in beam().holes)
    assert not in_a_hole and 0 < x < 1.2 and 0 < y < 0.25
    # only the holes that reach into the core; wide silicon is no web
    in_core = _features(beam(), ("x", "y"), "si", [((None, None, None), (0.25, None, None))], None, ends=[])
    assert [f.name for f in in_core if f.kind == "perimeter"] == ["hole 2 outline"]
    assert not [f for f in _features(beam(), ("x", "y"), "si", [], 0.15, ends=[]) if f.group == "web"]

    design = slab.SlabDesign(P.circle(0, 0, 0.8), [P.circle(0.2, 0, 0.1), P.circle(-0.2, 0, 0.1)])
    features = _features(design, ("x", "y"), "si", [], None, ends=[])
    (web,) = [f for f in features if f.group == "web"]
    assert web.name == "web, hole 0 to its mirror image in x = 0" and web.scale == 2
    assert np.isclose(web.length, 0.2, atol=1e-6)
    # without the mirror planes it is the web between the two holes, whole
    (web,) = [f for f in _features(design, (), "si", [], None, ends=[]) if f.group == "web"]
    assert web.name == "web, holes 0-1" and web.scale == 1 and np.isclose(web.length, 0.2, atol=1e-6)


def test_planar_builds_the_octant_and_its_recipe_rebuilds_it():
    """The octant of a beam that runs on into the PML along x, and its recipe; what planar cannot build is refused,
    and a disk without holes has a free edge and both halves in x."""
    structure = slab.planar(beam(), NOMINAL, continues="x", air=0.5, pml=0.3)
    assert list(structure.mirrors) == ["x", "y", "z"]
    assert sorted(structure.materials) == ["air", "pml", "si", "si_pml"]
    assert {solid.name for solid in structure.geometry.solids} == set(structure.materials)
    # the slab ends on the PML in x (no air beyond it there), and 0.5 µm of air lies beside and above it
    assert np.allclose(structure.pml.start, (1.2, 0.25 + 0.5, 0.11 + 0.5)) and structure.pml.start_low == (None,) * 3
    assert {f.group for f in structure.features} == {"thickness", "web", "width", "perimeter", "pml"}
    assert "PML in the slab, x" in [f.name for f in structure.features]

    recipe = runs.decode(json.loads(json.dumps(runs.encode(structure.recipe))))  # as a run folder keeps it
    assert runs._builders()[recipe.pop("builder")] is slab.planar
    design = slab.SlabDesign.from_dict(recipe.pop("design"))
    assert design == beam()
    again = slab.planar(design, **recipe)
    assert again.recipe == structure.recipe
    assert [(f.name, f.length) for f in again.features] == [(f.name, f.length) for f in structure.features]

    with pytest.raises(ValueError, match="nominal="):
        slab.planar(beam(), {"optics": 194e12})
    with pytest.raises(ValueError, match="continues takes"):
        slab.planar(beam(), NOMINAL, continues="z")
    disk = slab.SlabDesign(P.circle(0, 0, 0.5))
    with pytest.raises(ValueError, match="straight edge at x = 0.5"):
        slab.planar(disk, NOMINAL, continues="+x")
    free = slab.planar(disk, NOMINAL, air=0.4, pml=0.3, mirrors=("y",))  # no holes, a free edge, both halves in x
    assert list(free.mirrors) == ["y", "z"] and free.pml.regions == ("pml",)
    assert np.allclose(free.pml.start_low[0], -0.9) and free.pml.start_low[1:] == (None, None)


def test_an_outline_of_several_pieces_is_all_of_them_together():
    """Pieces that overlap or share a side are one piece of silicon; pieces apart stay apart."""
    import shapely

    joined = slab.SlabDesign([P.rectangle(4.0, 0.5), P.rectangle(0.6, 1.4, centre=(2.3, 0)), P.circle(-2.0, 0, 0.6)])
    (part,) = shapely.get_parts(joined.region())  # a beam, a block that shares its end, a disk over the other end
    overlap = 2 * (0.125 * np.sqrt(0.6**2 - 0.25**2) + 0.6**2 / 2 * np.arcsin(0.25 / 0.6))  # of disk and beam
    assert np.isclose(part.area, 4.0 * 0.5 + 0.6 * 1.4 + np.pi * 0.6**2 - overlap, atol=1e-4)
    assert np.allclose(joined.bounds(), (-2.6, -0.7, 2.6, 0.7))
    assert joined.is_symmetric("y") and not joined.is_symmetric("x")
    joined.check()

    zipper = two_beams()
    assert len(shapely.get_parts(zipper.region())) == 2 and len(zipper.pieces) == 2
    assert zipper.is_symmetric("x") and zipper.is_symmetric("y")  # each beam is the other's mirror image in y
    assert not zipper.replace(holes=zipper.holes[:-1]).is_symmetric("y")
    assert np.allclose(zipper.moved(0.5, 0).bounds(), (-0.7, -0.55, 1.7, 0.55))
    recipe = runs.decode(json.loads(json.dumps(runs.encode(P.recipe_of(zipper)))))
    assert slab.SlabDesign.from_dict(recipe) == zipper
    assert slab.SlabDesign([P.rectangle(2.4, 0.5)]) == slab.SlabDesign(P.rectangle(2.4, 0.5))  # one piece: the shape


def test_the_gap_between_two_pieces_and_a_slot_inside_one_are_gap_features():
    """Probe lines across the gap all along it, in the air; from the mirror plane when the gap lies on one. A slot:
    narrow air at least four times as long as wide, a long thin hole or a notch in the outline; not an ordinary hole,
    however small."""
    ends = [(0, 1.2), (0, -1.2)]
    (gap,) = [f for f in _features(two_beams(), (), "si", [], None, ends) if f.group == "gap"]
    assert gap.name == "gap, pieces 0-1" and gap.region == "air" and gap.scale == 1
    assert np.isclose(gap.length, 0.1)
    x = np.sort([start[0] for start, _ in gap.segments])
    assert len(x) >= 10 and np.all(np.diff(x) > 0.099) and np.all(np.diff(x) < 0.41)  # about two gap widths apart
    assert np.all(np.abs(x) < 1.2 - 1e-6)  # none in the wall where the beams run on into the PML
    lines = np.array(gap.segments)  # (line, end, xyz): straight across, from one beam to the other
    assert np.allclose(lines[:, 0, 1], 0.05) and np.allclose(lines[:, 1, 1], -0.05)
    assert np.allclose(lines[:, 0, 0], lines[:, 1, 0]) and np.allclose(lines[:, :, 2], 0.220 / 4)

    (half,) = [f for f in _features(two_beams(), ("x", "y"), "si", [], None, ends) if f.group == "gap"]
    assert half.name == "gap, piece 0 to its mirror image in y = 0" and half.scale == 2
    assert np.isclose(half.length, 0.1)
    lines = np.array(half.segments)
    assert np.all((lines[:, 0, 0] >= 0) & (lines[:, 0, 0] < 1.2))
    assert np.allclose(lines[:, 0, 1], 0.05) and np.allclose(lines[:, 1, 1], 0.0)
    assert min(start[0] for start, _ in half.segments) == OFF_PLANE  # the line at x = 0: just off that plane

    core = [((-0.5, None, None), (0.5, None, None))]
    (inside,) = [f for f in _features(two_beams(), (), "si", core, None, ends) if f.group == "gap"]
    assert 2 <= len(inside.segments) < len(gap.segments) and all(abs(start[0]) < 0.5 for start, _ in inside.segments)
    assert not [f for f in _features(two_beams(), (), "si", [], 0.05, ends) if f.group == "gap"]  # web_limit
    assert not [f for f in _features(two_beams(gap=0.6), (), "si", [], None, ends) if f.group == "gap"]  # wide

    plate = P.rectangle(4.0, 1.0)
    slotted = slab.SlabDesign(plate, [P.rectangle(2.0, 0.1)])
    (slot,) = gaps(slotted)
    assert slot.name == "slot, hole 0" and slot.region == "air" and slot.scale == 1 and np.isclose(slot.length, 0.1)
    lines = np.array(slot.segments)  # straight across, wall to wall, all along the slot
    assert (
        len(lines) >= 15 and np.allclose(np.abs(lines[:, :, 1]), 0.05) and np.allclose(lines[:, 0, 0], lines[:, 1, 0])
    )
    assert lines[:, 0, 0].min() < -0.9 and lines[:, 0, 0].max() > 0.9
    (half,) = gaps(slotted, cut=("x", "y"))  # the mirror plane y = 0 runs along it: from the plane to its wall
    assert half.name == "slot, hole 0" and half.scale == 2 and np.isclose(half.length, 0.1)
    lines = np.array(half.segments)
    assert np.all(lines[:, :, 0] > 0) and np.allclose(lines[:, 0, 1], 0.0) and np.allclose(lines[:, 1, 1], 0.05)
    (upright,) = gaps(slab.SlabDesign(plate, [P.rectangle(0.08, 0.7)]), cut=("x", "y"))  # along x = 0
    assert upright.scale == 2 and np.isclose(upright.length, 0.08)
    in_core = gaps(slotted, core=[((-0.4, None, None), (0.4, None, None))])[0]
    assert 2 <= len(in_core.segments) < len(slot.segments) and all(abs(a[0]) < 0.4 for a, _ in in_core.segments)

    assert [f.name for f in gaps(slab.SlabDesign(plate, [P.rectangle(0.5, 0.1)]))] == ["slot, hole 0"]  # 5 to 1
    for hole in (
        P.rectangle(0.3, 0.1),
        P.rectangle(0.18, 0.36, fillet=0.05),
        P.ellipse(0, 0, 0.1, 0.12),
        P.circle(0, 0, 0.03),
    ):
        assert not gaps(slab.SlabDesign(plate, [hole])), hole  # 3 to 1, a ladder hole, an ellipse, a small circle
    assert not gaps(slotted, web_limit=0.08)  # wider than what counts as narrow
    assert not gaps(slab.SlabDesign(plate, [P.rectangle(2.0, 0.01)]))  # 10 nm: below MIN_SLOT, not probed

    beams = [P.rectangle(3.0, 0.5, centre=(0, y)) for y in (0.3, -0.3)]
    (notch,) = gaps(slab.SlabDesign([*beams, P.rectangle(0.4, 1.1, centre=(1.7, 0))]), cut=("y",))
    assert notch.name == "slot in piece 0" and notch.scale == 2 and np.isclose(notch.length, 0.1)  # joined at one end
    (between,) = gaps(slab.SlabDesign(beams), cut=("x", "y"))  # apart: the gap between two pieces, as before
    assert between.name == "gap, piece 0 to its mirror image in y = 0"


def test_planar_builds_two_beams_as_a_quarter_of_each():
    structure = slab.planar(two_beams(), NOMINAL, continues="x", air=0.5, pml=0.3)
    assert list(structure.mirrors) == ["x", "y", "z"]
    assert sorted(structure.materials) == ["air", "pml", "si", "si_pml"]
    assert {f.group for f in structure.features} == {"thickness", "web", "width", "gap", "perimeter", "pml"}
    # the beam modelled lies at 0.05 < y < 0.55: its air ends 0.5 µm beyond
    assert np.allclose(structure.pml.start, (1.2, 0.55 + 0.5, 0.11 + 0.5))
    recipe = runs.decode(json.loads(json.dumps(runs.encode(structure.recipe))))
    del recipe["builder"]
    again = slab.planar(slab.SlabDesign.from_dict(recipe.pop("design")), **recipe)
    assert [(f.name, f.length) for f in again.features] == [(f.name, f.length) for f in structure.features]
    # without the mirror planes: both beams, each running on into the PML at both ends
    whole = slab.planar(two_beams(), NOMINAL, continues="x", air=0.5, pml=0.3, mirrors=())
    assert len([solid for solid in whole.geometry.solids if solid.name == "si"]) == 2
    assert len([solid for solid in whole.geometry.solids if solid.name == "si_pml"]) == 4


def gaps(design, cut=(), core=(), web_limit=None, ends=()):
    return [f for f in _features(design, cut, "si", list(core), web_limit, list(ends)) if f.group == "gap"]


# ------------------------------------------------------------------------------------------------ layouts

GAP, WIDTH, LENGTH = 0.15, 0.5, 2.4
AT = (40.3, 1.3)  # where the layout has the middle of the device (µm)


def write_layout(path, unit=1e-6):
    """A layout as the group's: two beams 150 nm apart with five elliptical holes each, on layer 0 as silicon (each
    beam one polygon, cut to its holes) and on layer 2 as what is etched; a pad on layer 1. On a 0.1 nm grid."""
    gdstk = pytest.importorskip("gdstk")
    scale = 1e-6 / unit  # user units per µm
    library = gdstk.Library(unit=unit, precision=1e-10)
    cell = library.new_cell("DEVICE")
    centres = (AT[1] + GAP / 2 + WIDTH / 2, AT[1] - GAP / 2 - WIDTH / 2)
    holes = [
        gdstk.ellipse(((AT[0] + x) * scale, y * scale), (0.10 * scale, 0.12 * scale), tolerance=2e-5 * scale, layer=2)
        for y in centres
        for x in HOLE_X
    ]
    for y in centres:
        low, high = (
            ((AT[0] - LENGTH / 2) * scale, (y - WIDTH / 2) * scale),
            ((AT[0] + LENGTH / 2) * scale, (y + WIDTH / 2) * scale),
        )
        cell.add(*gdstk.boolean(gdstk.rectangle(low, high), holes, "not", precision=1e-4 * scale, layer=0))
    slot = gdstk.rectangle(
        ((AT[0] - LENGTH / 2) * scale, (AT[1] - GAP / 2) * scale),
        ((AT[0] + LENGTH / 2) * scale, (AT[1] + GAP / 2) * scale),
        layer=2,
    )
    cell.add(slot, *holes)
    cell.add(
        gdstk.rectangle(((AT[0] - 5) * scale, (AT[1] + 3) * scale), ((AT[0] + 5) * scale, (AT[1] + 6) * scale), layer=1)
    )
    library.write_gds(str(path))
    return path


def test_a_layout_is_read_as_the_design_it_draws(tmp_path):
    """Layouts written in µm, in nm and in m (the design files' are in m)."""
    for unit in (1e-6, 1e-9, 1.0):
        design = slab.from_gds(write_layout(tmp_path / f"device {unit}.gds", unit), thickness=0.25)
        assert [piece.kind for piece in design.pieces] == ["polygon", "polygon"]  # the cuts to the holes are mended
        assert all(len(piece.vertices) == 4 for piece in design.pieces)
        assert len(design.holes) == 10 and all(hole.kind == "ellipse" for hole in design.holes)
        assert design.thickness == 0.25 and design.tolerance == 0.001 and "layer 0/0 (silicon)" in design.source
        assert np.allclose(design.bounds(), (-1.2, -0.575, 1.2, 0.575), atol=2e-4)  # the middle is the origin, in µm
        drawn = two_beams(gap=GAP)
        found = sorted((round(h.x, 2), round(h.y, 3)) for h in design.holes)
        assert found == sorted((round(h.x, 2), round(h.y, 3)) for h in drawn.holes)
        assert all(abs(h.semi_x - 0.10) < 2e-4 and abs(h.semi_y - 0.12) < 2e-4 for h in design.holes)
        # each hole is rounded to the grid on its own: mirror images agree to the tolerance, not to 1e-9 µm
        assert design.is_symmetric("x") and design.is_symmetric("y")
        assert not design.replace(holes=design.holes[:-1]).is_symmetric("x")
        shifted = design.replace(holes=(*design.holes[:-1], design.holes[-1].moved(0.002, 0)))
        assert not shifted.is_symmetric("x")  # 2 nm is not rounding
        design.check()
        gaps = [f for f in _features(design, ("x", "y"), "si", [], None, []) if f.group == "gap"]
        assert len(gaps) == 1 and np.isclose(gaps[0].length, GAP, atol=2e-4)
        recipe = runs.decode(json.loads(json.dumps(runs.encode(P.recipe_of(design)))))
        assert slab.SlabDesign.from_dict(recipe) == design  # a run folder keeps what was read, tolerance included


def test_a_window_and_an_etched_layer_give_the_same_design_and_a_layout_says_what_it_lacks(tmp_path):
    """Three holes of each beam in a window, read from the silicon or from what is etched; a layout without the
    layer, the cell or the silicon asked for is named."""
    layout = write_layout(tmp_path / "device.gds")
    # three holes of each beam, up to the beams' outer sides: layer 2 draws only the slot and the holes
    window = (AT[0] - 0.6, AT[1] - 0.575, AT[0] + 0.6, AT[1] + 0.575)
    silicon = slab.from_gds(layout, window=window, centre=AT)
    etched = slab.from_gds(layout, layer=2, drawn="etched", window=window, centre=AT)
    for design in (silicon, etched):
        assert len(design.pieces) == 2 and len(design.holes) == 6
        assert np.allclose(design.bounds(), (-0.6, -0.575, 0.6, 0.575), atol=2e-4)
        assert design.is_symmetric("x") and design.is_symmetric("y")
    difference = silicon.region().symmetric_difference(etched.region())
    assert difference.area < 1e-6
    # the window cuts the beams square, so they can run on through the PML there
    structure = slab.planar(silicon, NOMINAL, continues="x", air=0.5, pml=0.3)
    assert list(structure.mirrors) == ["x", "y", "z"] and "si_pml" in structure.materials
    kept = slab.from_gds(layout, centre=False)  # the layout's own coordinates
    assert np.allclose(kept.bounds(), (AT[0] - 1.2, AT[1] - 0.575, AT[0] + 1.2, AT[1] + 0.575), atol=2e-4)
    with pytest.raises(
        ValueError, match=r"nothing on layer 7/0 of DEVICE; it draws on \[\(0, 0\), \(1, 0\), \(2, 0\)\]"
    ):
        slab.from_gds(layout, layer=7)
    with pytest.raises(ValueError, match="no cell 'TOP'; its cells are \\['DEVICE'\\]"):
        slab.from_gds(layout, cell="TOP")
    with pytest.raises(ValueError, match="needs a window"):
        slab.from_gds(layout, layer=2, drawn="etched")
    with pytest.raises(ValueError, match="no silicon on layer 0/0 in the window"):
        slab.from_gds(layout, window=(0, 0, 1, 1))


def test_only_an_outline_on_its_ellipse_becomes_an_ellipse():
    import shapely

    def ring(points):
        return shapely.LinearRing(np.round(points, 4))  # on a 0.1 nm grid

    angle = np.linspace(0, 2 * np.pi, 80, endpoint=False)
    ellipse = ring(np.column_stack([1.0 + 0.10 * np.cos(angle), 2.0 + 0.12 * np.sin(angle)]))
    shape = slab._shape_of(ellipse, 0.0005)
    assert shape.kind == "ellipse" and np.allclose(
        (shape.x, shape.y, shape.semi_x, shape.semi_y), (1, 2, 0.10, 0.12), atol=1e-4
    )
    twelve = ring(np.column_stack([0.10 * np.cos(angle[::7][:12]), 0.10 * np.sin(angle[::7][:12])]))
    assert slab._shape_of(twelve, 0.0005).kind == "polygon"  # its sides are 3 nm off the circle
    turned = np.column_stack([0.10 * np.cos(angle), 0.05 * np.sin(angle)]) @ np.array([[0.8, 0.6], [-0.6, 0.8]])
    polygon = slab._shape_of(ring(turned), 0.0005)  # an ellipse at an angle: a polygon, with fewer corners
    assert polygon.kind == "polygon" and 10 < len(polygon.vertices) < 80
    strip = ring([(0, 0), (1, 0), (2, 0), (2, 1), (1, 1.00002), (0, 1)])  # corners on a straight side go
    assert len(slab._shape_of(strip, 0.0005).vertices) == 4
