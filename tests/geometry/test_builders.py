"""The geometry builders, meshed: every declared feature must be found in the mesh, and the mesh must keep the
model's rules. Not part of the default run (they mesh each builder, seconds each); run them after changing a
builder, or to look for a geometry bug:

    python -m pytest tests/geometry
"""

import numpy as np
import pytest

import phofo_sim as ps
from phofo_sim.geom import angled_nanobeam, disk, nanobeam, slab, snowflake
from phofo_sim.geom import primitives as P

SHORT_CHEN = snowflake.published("Chen2026").replace(defect_cells=2, right_cells=1, rows=2)


def _measured(design):
    """The design as a measured device (snowflake.sem_cavity(..., holes="measured")): centred on a C-hole, every
    C-hole a few nm off, each arm on its own, and those below the line not the mirror images of those above."""
    design = design.replace(centre="on")

    def off(chole, k):
        return snowflake.CHole(
            chole.pad_width + 0.002 * k,
            chole.pad_length - 0.001 * k,
            chole.arm_width + 0.001 * k,
            chole.arm_length - 0.002 * k,
            chole.arm_width - 0.002 * k,
            chole.arm_length + 0.003 * k,
        )

    numbers = design.numbers()
    return design.replace(
        overrides=tuple((n, off(design.chole(n), n % 3 - 1)) for n in numbers),
        below=tuple((n, off(design.chole(n), 1 - n % 3)) for n in numbers),
    )


def _drawn_beam(semi_x=(0.10, 0.10, 0.10, 0.10, 0.10), **options):
    """A beam drawn for geom.slab: five elliptical holes in a strip that runs on through the PML at its ends."""
    holes = [P.ellipse(x, 0, sx, 0.12) for x, sx in zip((-0.8, -0.4, 0.0, 0.4, 0.8), semi_x)]
    design = slab.SlabDesign(P.rectangle(2.4, 0.5), holes, name="drawn beam")
    return slab.planar(design, {"optics": 194e12, "mechanics": 5e9}, air=0.5, pml=0.3, **options)


def _drawn_zipper():
    """Two beams drawn for geom.slab, 100 nm apart, three holes each: a quarter of each is modelled."""
    centres = (0.30, -0.30)
    holes = [P.ellipse(x, y, 0.10, 0.12) for y in centres for x in (-0.4, 0.0, 0.4)]
    design = slab.SlabDesign([P.rectangle(1.6, 0.5, centre=(0, y)) for y in centres], holes, name="drawn zipper")
    return slab.planar(design, {"optics": 194e12, "mechanics": 5e9}, air=0.5, pml=0.3, continues="x")


def _drawn_tee():
    """A beam, the block it ends on and a tether beyond, drawn as three rectangles that share sides: one piece."""
    pieces = [P.rectangle(2.0, 0.5), P.rectangle(0.4, 1.0, centre=(1.2, 0)), P.rectangle(1.0, 0.2, centre=(1.9, 0))]
    design = slab.SlabDesign(pieces, [P.ellipse(x, 0, 0.10, 0.12) for x in (-0.6, -0.2, 0.2, 0.6)], name="drawn tee")
    return slab.planar(design, {"optics": 194e12, "mechanics": 5e9}, air=0.5, pml=0.3, continues="+x")


BUILDERS = {
    "cell": lambda: nanobeam.unit_cell(nanobeam.published("Chan2012"), "mirror"),
    "cavity": lambda: nanobeam.cavity(nanobeam.published("Chan2012")),
    "cavity, box PML": lambda: nanobeam.cavity(nanobeam.published("Chan2012"), pml_shape="box", pml_mesh="tetrahedra"),
    "zipper": lambda: nanobeam.zipper(nanobeam.published("Chan2012"), gap=0.1),
    "zipper, tethered": lambda: nanobeam.tethered_zipper(nanobeam.published("Chan2012"), gap=0.1),
    "zipper, offset mini-tethers": lambda: nanobeam.tethered_zipper(
        nanobeam.published("Chan2012"), gap=0.1, miniteth_length=1.308, miniteth_disp=1.0
    ),
    "snowflake cell": lambda: snowflake.unit_cell("SafaviNaeini2014"),
    "snowflake cell, rounded": lambda: snowflake.unit_cell(
        snowflake.published("SafaviNaeini2014").replace(tip_fillet=0.02, notch_fillet=0.015)
    ),
    "disk": lambda: disk.microdisk(disk.Disk(1.0, 0.22)),
    # a triangular beam: no mirror plane z = 0; the light's air ends 2 mirror cells after the taper
    "angled cavity": lambda: angled_nanobeam.cavity(angled_nanobeam.burek2016(), light_mirrors=2, air=0.4),
    "slab": lambda: _drawn_beam(continues="x"),  # one octant
    # holes of different sizes, so no mirror plane in x; free at -x, into the PML at +x; y = 0 not cut either
    "slab, no mirrors": lambda: _drawn_beam((0.08, 0.09, 0.10, 0.11, 0.12), continues="+x", mirrors=()),
    "slab, two pieces": _drawn_zipper,
    "slab, joined pieces": _drawn_tee,
    "C-hole cell": lambda: snowflake.unit_cell("Chen2026", "mirror"),
    # Shortened (2 defect + 1 mirror cells, 2 rows), so that the smoke meshes stay small; the published lengths
    # build the same way (tests/test_snowflake.py checks their layout)
    "C-hole cavity": lambda: snowflake.cavity(SHORT_CHEN),
    "C-hole cavity, different sides": lambda: snowflake.cavity(
        SHORT_CHEN.replace(centre="on", right=snowflake.CHole(0.178, 0.110, 0.093, 0.197), left_cells=2)
    ),
    # no mirror plane in x or y: both halves of the line and both sides of it
    "C-hole cavity, measured C-holes": lambda: snowflake.cavity(_measured(SHORT_CHEN.replace(right_cells=0))),
}
CELLS = ("cell", "snowflake cell", "snowflake cell, rounded", "C-hole cell")


@pytest.mark.parametrize("name", sorted(BUILDERS))
def test_mesh_report_finds_every_declared_feature(name):
    """Every declared feature of the cell and the cavity is found in the mesh, and each builder passes
    ps.check_structure (names, regions, mirror faces, periodic pairs, features found)."""
    model = ps.check_structure(BUILDERS[name]())
    report = model.report
    assert report.features, "the builder must declare features"
    assert not report.not_found, [m.feature.name for m in report.not_found]
    assert all(m.elements > 0 for m in report.features)
    groups = {m.feature.group for m in report.features}
    if name == "disk":
        assert {"thickness", "perimeter", "pml"} <= groups
        return
    assert {"thickness", "web", "width", "perimeter"} <= groups
    if name not in CELLS:
        assert "pml" in groups
        webs = [m for m in report.features if m.feature.group == "web"]
        if name in ("cavity", "cavity, box PML", "zipper"):
            assert len(webs) == 11  # one between each pair of neighbouring holes, centre to the last
    if name.startswith("zipper") or name == "slab, two pieces":
        assert "gap" in groups
    if name == "angled cavity":  # the beam beyond the light's air is plain material for the mechanics
        assert model.pml("mechanics") is None and "si_far" in model.moving_regions()
        assert "sym_z" not in model.mesh.GetBoundaries()
    if "tether" in name:  # the beam's supports: clamped only at the anchor, free elsewhere
        assert model.mechanical_conditions({"x": "symmetric", "y": "symmetric", "z": "symmetric"})["free"] == ["free"]
        assert model.pml("mechanics") is None and "si_far" in model.moving_regions()


# The rounded cell's webs are cut by the periodic faces, on curved tips: they were missed while the inside test
# had 1e-5 µm of tolerance (detect.ON_SOLID).
@pytest.mark.parametrize("name", ["cell", "cavity", "snowflake cell", "snowflake cell, rounded", "C-hole cell"])
def test_detection_finds_the_webs_and_thickness_without_declarations(name):
    """With their declared features removed, detection still finds the webs and the slab
    thickness of the nanobeam and snowflake builders, with the right lengths."""
    from phofo_sim.experimental import detect
    from phofo_sim.mesh import preset

    structure = BUILDERS[name]()
    declared = {f.group: f for f in structure.features}
    webs = [f.length for f in structure.features if f.group == "web"]
    thickness = declared["thickness"].length
    structure.features = []
    found = detect.detected_features(structure, preset("smoke"))
    lengths = [f.length for f in found if f.region == "si"]
    assert any(abs(length / thickness - 1) < 0.01 for length in lengths), lengths
    for web in set(round(w, 6) for w in webs):
        assert any(abs(length / web - 1) < 0.02 for length in lengths), (web, lengths)
    if name == "C-hole cell":  # every row's tip-to-tip webs, not only the declared ones beside the strip
        design = snowflake.published("Chen2026")
        tip_to_tip = design.crystal.lattice - 2 * design.crystal.radius
        places = {
            round((f.segments[0][0][1] + f.segments[0][1][1]) / 2, 2)
            for f in found
            if f.region == "si" and abs(f.length / tip_to_tip - 1) < 0.02
        }
        # a web across each row and a slanted one between rows. Rounded tips are two quarter arcs, so a web ends
        # on the edge between them: the checks on the samples once dropped all but one (VALIDATION.md)
        assert len(places) >= 2 * design.rows - 1, sorted(places)


def test_detected_features_lie_in_their_region():
    """Every detected feature is found in the mesh, in its region. A C-hole cell with wide pads had an air
    feature from a pad wall to the slab's top face in the next cell, nearest at the periodic face that cuts it:
    the top face runs on to the pad wall there, so it was no feature, and its line ran through silicon."""
    from phofo_sim.experimental import detect

    chen = snowflake.published("Chen2026")
    wide = snowflake.CHole(0.230, 0.140, chen.right.arm_width, chen.right.arm_length)
    design = chen.replace(rows=4, defect=wide)
    cell = snowflake.unit_cell(design, "defect")
    assert detect.add_features(cell, "smoke")
    model = cell.mesh("smoke", quiet=True)
    assert not model.report.not_found, [m.feature.name for m in model.report.not_found]


def test_a_coarsened_mesh_refines_curved_edges_itself_as_netgen_would_in_the_core():
    """netgen's own curvature refinement holds everywhere, so a coarsened mesh turns it off and refines the arcs
    of the rounded snowflake corners itself (curvature_points): about as netgen does in the core, coarser away."""
    from phofo_sim.mesh import meshing

    cell = snowflake.unit_cell(snowflake.published("Chen2026").crystal)  # 40 nm tip and 25 nm notch fillets
    points = meshing.curvature_points(cell, meshing.preset("smoke", coarsening=True))
    assert len(points) and np.allclose(sorted(set(np.round(points[:, 3], 4)))[:1], 0.025 / 2)
    netgen = meshing.generate(cell, meshing.preset("smoke")).ne
    cell.core = [((None, None, None), (None, None, None))]  # all core: f = 1
    near = meshing.generate(cell, meshing.preset("smoke", coarsening=True)).ne
    cell.core = [((None, None, None), (None, -10.0, None))]  # all far: f = 3
    far = meshing.generate(cell, meshing.preset("smoke", coarsening=True)).ne
    assert 0.75 * netgen < near < 1.25 * netgen
    assert far < 0.3 * near


def test_a_snowflake_cavity_is_graded_by_default_and_uniform_when_asked():
    """Graded from the core, radius / 3 on the fillets in it, a floor on them beyond, grading 0.6 (VALIDATION.md,
    "Where the Chen 2026 cavity needs its fine fillets"); each can be changed."""
    from phofo_sim import Coarsening

    # shortened: the published length takes 18 s to build, and the settings read here do not depend on it
    design = snowflake.published("Chen2026").replace(defect_cells=2, right_cells=1, rows=2)
    cavity = snowflake.cavity(design)
    pitch = design.row_pitch
    floor = ((1.5 * pitch, 0.040), (3.5 * pitch, 0.050), (None, 0.100))  # to the middles of rows 2 and 4, beyond
    assert cavity.core and cavity.coarsening == Coarsening(curvature_floor=floor)
    settings = cavity.mesh_settings("smoke")
    assert settings.coarsening == cavity.coarsening
    assert (settings.grading, settings.curvature_safety) == (0.6, 3.0)
    assert cavity.mesh_settings("smoke", grading=0.3, curvature_safety=2.0).grading == 0.3
    assert cavity.mesh_settings("smoke", coarsening=False).coarsening is None
    assert cavity.mesh_settings("smoke", coarsening={"max_factor": 2}).coarsening.max_factor == 2
    assert "no finer than 40 nm" in cavity.mesh("smoke", quiet=True).report.table()
    cell = snowflake.unit_cell(snowflake.published("Chen2026").crystal)
    assert cell.mesh_settings("smoke").coarsening is None  # unit cells stay uniform


def test_a_c_hole_cell_runs_into_a_pml_by_default():
    """The slab runs on past the rows into silicon in a PML (a device's snowflake region joins the device layer):
    the edge modes of a free or clamped side leak away there (VALIDATION.md, "C-hole line cells")."""
    short = snowflake.published("Chen2026").replace(
        rows=2
    )  # two rows of snowflakes build in a third of the time of the published four
    cell = snowflake.unit_cell(short, "mirror")
    assert set(cell.materials) == {"si", "si_pml", "air", "pml"}
    assert cell.pml.regions == ("pml", "si_pml") and np.isclose(cell.pml.start[1], short.side)
    assert cell.recipe["side"] == "pml"
    for side in ("free", "clamped"):
        other = snowflake.unit_cell(short, "mirror", side=side)
        assert other.pml is None and set(other.materials) == {"si", "air"}
    with pytest.raises(ValueError, match="side must be"):
        snowflake.unit_cell(short, "mirror", side="open")
