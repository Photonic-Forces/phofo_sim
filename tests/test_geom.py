"""phofo_sim/geom: the nanobeam designs and the fabrication design files (JSON) both ways.
The builders, meshed, are checked in tests/geometry (not part of the default run).
"""

import json
from pathlib import Path

import numpy as np
import pytest

from phofo_sim import SimulationWarning
from phofo_sim.geom import corrugated_nanobeam, nanobeam, sliced_nanobeam
from phofo_sim.geom import primitives as P

FAB_JSON = Path(__file__).resolve().parents[1] / "examples" / "data" / "YF_gapsweep_sepsweep_plus1tethdisp.json"
"""The design file of the published zippers of Jansen, Kersul & Verhagen, ACS Photonics (2026): a sweep of 16 devices."""


# ------------------------------------------------------------------------------------------- design files


def test_from_fab_json_reads_the_hole_list_in_micrometres():
    if not FAB_JSON.exists():
        pytest.skip(f"no design file at {FAB_JSON}")
    data = json.loads(FAB_JSON.read_text())
    with pytest.warns(SimulationWarning, match="zipper cavity"):  # this file is a zipper: one of its two beams
        beam = nanobeam.from_fab_json(FAB_JSON)
    assert np.allclose(beam.x, np.sort(data["design_params"]["beam"]["holes"]["pos_list"]) * 1e6)
    assert beam.width == pytest.approx(0.530)
    # The JSON's holes are the Chan taper of its own nb_dict: both routes give the same beam.
    design = nanobeam.ChanDesign.from_nb_dict(data["design_params"]["beam"], unit="m")
    rebuilt = design.holes()
    for ours, theirs in ((rebuilt.x, beam.x), (rebuilt.semi_x, beam.semi_x), (rebuilt.semi_y, beam.semi_y)):
        assert np.allclose(ours, theirs, atol=1e-9)


def test_to_fab_json_round_trips_a_chan_design_and_a_hole_list(tmp_path):
    """A Chan design and any hole list written to a design file read back the same, a zipper's gap too; the
    example file is a gap sweep: zipper/gap per device, 200 nm in its design_params."""
    chan = nanobeam.published("Chan2012").replace(hole_halfwidth=0.090, total_holes=14)
    path = nanobeam.to_fab_json(chan, tmp_path / "chan.json", simulated={"f_o_THz": 193.5})
    back = nanobeam.from_fab_json(path)
    for ours, theirs in zip(_hole_arrays(chan.holes()), _hole_arrays(back)):
        assert np.allclose(ours, theirs, rtol=0, atol=1e-12)
    assert back.width == pytest.approx(chan.width) and back.thickness == chan.thickness
    beam = json.loads(path.read_text())["design_params"]["beam"]
    assert beam["beam_type"] == "single"
    again = nanobeam.ChanDesign.from_nb_dict(beam, unit="m", name=chan.name, source=chan.source)
    assert again.holes().x == pytest.approx(chan.holes().x, abs=1e-12)
    _, gap = nanobeam.zipper_from_fab_json(nanobeam.to_fab_json(chan, tmp_path / "zipper.json", gap=0.12))
    assert gap == pytest.approx(0.12)

    holes = chan.holes()  # any hole list: here the Chan holes, a bit wider in the centre
    wider = np.where(np.abs(holes.x) < 1.0, 1.05, 1.0) * np.asarray(holes.semi_x)
    custom = nanobeam.HoleList(holes.x, tuple(wider), holes.semi_y, holes.period, width=holes.width, name="custom")
    back = nanobeam.from_fab_json(nanobeam.to_fab_json(custom, tmp_path / "custom.json"))
    for ours, theirs in zip(_hole_arrays(custom), _hole_arrays(back)):
        assert np.allclose(ours, theirs, rtol=0, atol=1e-12)

    beam, gap = nanobeam.zipper_from_fab_json(FAB_JSON)
    assert gap == pytest.approx(0.200) and len(beam) == 45 and beam.width == pytest.approx(0.530)
    assert [nanobeam.zipper_from_fab_json(FAB_JSON, structure=i)[1] for i in range(4)] == [0.05, 0.1, 0.15, 0.2]
    # YF4 (device 3): its mini-tethers, three mirror periods long, sit at the beams' outer edges
    assert nanobeam.zipper_parts_from_fab_json(FAB_JSON, structure=3) == {
        "gap": 0.2,
        "notch_length": 0.5,
        "tether_length": 10.0,
        "tether_width": 0.5,
        "miniteth_length": 1.308,
        "miniteth_width": 0.2,
        "miniteth_disp": 1.0,
    }
    with pytest.raises(ValueError, match="single beam"):
        nanobeam.zipper_from_fab_json(nanobeam.to_fab_json(nanobeam.published("Chan2012"), tmp_path / "single.json"))


def _hole_arrays(holes):
    return [np.asarray(v) for v in (holes.x, holes.semi_x, holes.semi_y, holes.period)]


def test_sliced_nanobeam_mirrors_follow_the_design_and_scaling_keeps_the_thickness():
    """La Gala 2022's beam: the same at -x and +x, so three mirror planes; teeth cut from one strand leave only
    z = 0, a hole fewer on one side y = 0 and z = 0; scaling changes the in-plane lengths only."""
    from phofo_sim.benchmarks import lagala2022

    whole = lagala2022.design()
    assert whole.mirrors() == ("x", "y", "z") and whole.void().shape == (2 * 4 * 58, 2)
    scaled = whole.scaled(1.12)
    assert scaled.gap == pytest.approx(0.0728) and scaled.thickness == whole.thickness
    assert whole.replace(teeth_cut=10).mirrors() == ("z",)
    lists = ("position", "hole_halfwidth", "hole_edgehalfwidth")
    one_sided = whole.replace(**{k: getattr(whole, k)[1:] for k in lists})
    assert one_sided.mirrors() == ("y", "z")

    design = sliced_nanobeam.SlicedDesign.mirrored(
        position=(0.2, 0.6),
        hole_halfwidth=(0.10, 0.12),
        hole_edgehalfwidth=(0.08, 0.10),
        half_length=1.0,
        width=0.65,
        gap=0.05,
        hole_width=0.41,
    )
    assert design.position == pytest.approx((-0.6, -0.2, 0.2, 0.6))
    assert design.hole_halfwidth == pytest.approx((0.12, 0.10, 0.10, 0.12))
    assert design.is_symmetric()
    assert design.ends() == pytest.approx((-1.0, 1.0))


def test_corrugated_nanobeam_ortiz2024_has_the_cells_of_heat_transfer_m():
    """Ortiz 2024's crystal against BENCHMARK_DATA.md (from Heat_Transfer.m): 16 holes per side, the last at
    6962.5 nm, clamped at ±17.3375/2 µm, the defect cell (a, r, hx, hy) = (325, 84.5, 130, 215) nm."""
    design = corrugated_nanobeam.published("Ortiz2024")
    assert len(design.position) == 16 and design.position[0] == pytest.approx(0.1625)
    assert design.position[-1] == pytest.approx(6.9625) and design.length == pytest.approx(17.3375)
    assert design.cell("defect") == pytest.approx((0.325, 0.0845, 0.130, 0.215))
    assert design.cell("mirror") == pytest.approx((0.5, 0.150, 0.200, 0.465))
    assert design.defect_end() == pytest.approx(design.position[7])
    drawing = design.slab_design(pml=0.5)
    assert len(drawing.holes) == 32 and len(drawing.pieces) == 33
    assert drawing.bounds() == pytest.approx((-8.16875, -0.75, 8.16875, 0.75))
    assert drawing.is_symmetric("x") and drawing.is_symmetric("y")
    saved = {k: list(v) if isinstance(v, tuple) else v for k, v in vars(design).items()}  # as a run recipe has it
    assert corrugated_nanobeam.CorrugatedDesign(**saved) == design

    on_a_hole = corrugated_nanobeam.CorrugatedDesign.from_cells(
        spacing=(0.4, 0.4, 0.5), radius=0.1, hx=0.15, hy=0.2, width=0.5, centre="hole"
    )
    assert on_a_hole.position == pytest.approx((0.0, 0.4, 0.9)) and len(on_a_hole.slab_design().holes) == 5
    with pytest.raises(ValueError, match="before its last hole"):
        on_a_hole.replace(length=2.4).slab_design(pml=0.5)


def test_angled_nanobeam_burek2016_has_the_cells_of_their_fig_s3():
    """Burek 2016's diamond cavity: 7 taper and 6 mirror cells per side, a(i) / a_mirror read off their Fig. S3a
    to 0.01, the height (w/2) / tan 35°; the recipe's fields make the same design."""
    from phofo_sim.geom import angled_nanobeam

    design = angled_nanobeam.burek2016()
    a, hx, hy = design.cells()
    assert len(a) == 14 and design.positions()[0] == 0.0
    read_off = (0.80, 0.80, 0.815, 0.835, 0.865, 0.90, 0.945, 1.0)
    assert a[:8] / 0.580 == pytest.approx(read_off, abs=0.01)
    assert (a[0], hx[0], hy[0]) == pytest.approx((0.464, 0.327, 0.289))
    assert (a[-1], hx[-1], hy[-1]) == pytest.approx((0.580, 0.250, 0.590))
    assert np.diff(design.positions()) == pytest.approx((a[:-1] + a[1:]) / 2)
    assert design.height == pytest.approx(0.6634, abs=1e-4)
    assert design.clamp() == pytest.approx(design.positions()[-1] + 0.29)
    assert angled_nanobeam.AngledDesign(**vars(design)) == design
    with pytest.raises(ValueError, match="longer along x"):
        design.__class__(**{**vars(design), "mirror": (0.2, 0.25, 0.59)})


def test_faces_are_named_on_the_outside_planes_and_on_the_electrodes():
    """name_outside_faces names the faces left over with `free`, but a face already named electrode... or load...
    keeps its name; without `free` the other faces stay unnamed. A conductor cut by a mirror plane keeps sym_ there,
    its periodic and clamped faces too, in either order. name_on_planes names only the regions asked for."""
    from netgen.occ import Box, Glue, Pnt

    box = P.box((0, 0, 0), (2, 1, 1))
    P.name_outside_faces(box, mirrors=("x", "y", "z"), outer={"x": 2}, free="free")
    assert sorted(face.name for face in box.faces) == ["free", "free", "outer", "sym_x", "sym_y", "sym_z"]
    plain = P.box((0, 0, 0), (2, 1, 1))
    P.name_outside_faces(plain, mirrors=("x",))  # without `free` the other faces stay unnamed
    assert [face.name for face in plain.faces].count(None) == 5

    box = Box(Pnt(0, 0, 0), Pnt(1, 1, 1))
    for face in box.faces:
        if P.on_plane(face, 2, 1.0):
            face.name = "electrode_top"
        elif P.on_plane(face, 0, 1.0):
            face.name = "load_end"
    P.name_outside_faces(box, mirrors=("z",), outer={"x": 0.0}, free="free")
    assert sorted(face.name for face in box.faces) == ["electrode_top", "free", "free", "load_end", "outer", "sym_z"]

    def shape():
        slab = P.box((0, 0, 0), (1, 1, 0.2)).mat("ln")
        metal = P.box((0, 0, 0.2), (1, 0.5, 0.3)).mat("al")
        far = P.box((0, 0.5, 0.2), (1, 1, 0.3)).mat("al_far")
        return Glue([slab, metal, far])

    def names(glued, region):
        return sorted(face.name or "" for solid in glued.solids if solid.name == region for face in solid.faces)

    after = P.name_outside_faces(shape(), mirrors=("y",), periodic={"x": 1.0}, outer={"y": 1.0}, free="free")
    P.name_electrodes(after, {"al": "electrode_top"})
    before = P.name_electrodes(shape(), {"al": "electrode_top"})
    P.name_outside_faces(before, mirrors=("y",), periodic={"x": 1.0}, outer={"y": 1.0}, free="free")
    for glued in (after, before):
        assert names(glued, "al") == ["electrode_top"] * 3 + ["periodic_x"] * 2 + ["sym_y"]
        assert names(glued, "al_far") == ["electrode_top"] * 3 + ["outer"] + ["periodic_x"] * 2  # the _far part too
    by_place = P.name_electrodes(shape(), lambda s: "electrode_far" if s.center.y > 0.5 else None)
    assert names(by_place, "al_far").count("electrode_far") == 6
    assert names(by_place, "al").count("electrode_far") == 1  # only the face the two share
    gate = P.name_electrodes(P.box((0, 0, 0), (1, 1, 1)), "electrode_gate")  # one piece before it is glued
    assert {face.name for face in gate.faces} == {"electrode_gate"}

    glued = Glue([P.box((0, 0, 0), (1, 1, 1)).mat("si_far"), P.box((0, 1, 0), (1, 2, 1)).mat("vacuum")])
    P.name_on_planes(glued, [(0, 0.0)], "outer", regions=lambda region: region.endswith("_far"))
    P.name_on_planes(glued, [(1, 2.0)], "wall", regions=("vacuum",))
    named = {(solid.name, face.name) for solid in glued.solids for face in solid.faces}
    assert ("si_far", "outer") in named and ("vacuum", "outer") not in named and ("vacuum", "wall") in named


def test_cavity_models_a_one_sided_beam_whole():
    """A beam that is not symmetric about x = 0 is a quarter with a PML at both ends, and refused as an octant by
    in_line and cavity; a symmetric one modelled whole has twice the octant's silicon (the Chan 2012 beam, both
    solved: 193.5147 and 193.5193 THz at smoke, VALIDATION.md; here the three-hole beam of conftest)."""
    from conftest import three_holes

    holes = three_holes()
    octant = nanobeam.cavity(holes, pml_mesh="tetrahedra")
    whole = nanobeam.cavity(holes, pml_mesh="tetrahedra", mirror_x=False)

    def silicon(structure):
        return sum(solid.mass for solid in structure.geometry.solids if solid.name == "si")

    assert silicon(whole) == pytest.approx(2 * silicon(octant), rel=1e-9)
    assert set(whole.mirrors) == {"y", "z"} and whole.pml.start_low[0] == -whole.pml.start[0]
    keep = np.asarray(holes.x) > -0.5  # the mirror on the left cut short: one-sided
    lopsided = nanobeam.HoleList(
        *(tuple(np.asarray(values)[keep]) for values in (holes.x, holes.semi_x, holes.semi_y, holes.period)),
        width=holes.width,
        thickness=holes.thickness,
        name="one-sided",
    )
    beam = nanobeam.cavity(lopsided)
    assert set(beam.mirrors) == {"y", "z"} and {"defect_fraction", "envelope_order"} <= set(beam.selectors)
    with pytest.raises(ValueError, match="not mirror symmetric"):
        nanobeam.cavity(lopsided, mirror_x=True)
    with pytest.raises(ValueError, match="not mirror symmetric"):
        nanobeam.in_line(lopsided, mirror=True)
    with pytest.raises(ValueError, match="zipper"):
        nanobeam.zipper(lopsided, gap=0.1)


def test_light_in_the_centre_keeps_each_material_and_the_far_vacuum():
    """The regions and faces of a device whose light stays in its centre, the materials of those regions and its
    far regions."""
    from phofo_sim.geom import surroundings as S
    from phofo_sim.materials import Silicon, Vacuum

    beam = P.box((-3.0, -0.25, -0.11), (3.0, 0.25, 0.11))
    block = P.box((2.0, -0.25, 0.11), (3.0, 0.25, 0.4))  # beyond the light only
    around = S.air_and_pml("cylinder", 1.0, 0.25, 0.22, 0.5, 0.3, mirrors=())
    far = P.box((-3.0, -2.0, -2.0), (3.0, 2.0, 2.0))
    shape = S.light_in_the_centre(
        {"si": beam, "ln": block}, around, (), (-3.0, 3.0), walls={"x": (-3.0, 3.0), "y": (-2.0, 2.0), "z": (-2.0, 2.0)},
        far_vacuum=far,
    )  # fmt: skip
    regions = {solid.name for solid in shape.solids}
    assert regions == {"si", "si_pml", "si_far", "ln_far", "air", "pml", "vacuum_far"}  # no ln in the light
    names = {face.name for face in shape.faces}
    assert {"outer", "beam_exit", "vacuum_far"} <= names
    spec = S.pml_spec("cylinder", 1.0, around, 0.3, 2j, regions=("pml", "si_pml"), mirrors=())
    assert spec.start_low == (-1.0, None, None)

    silicon, niobate = Silicon(), Silicon(orientation=45.0)
    found = S.device_materials(shape, {"si": silicon, "ln": niobate})
    assert found["si"] is found["si_pml"] is found["si_far"] is silicon and found["ln_far"] is niobate
    assert all(isinstance(found[r], Vacuum) for r in S.LIGHT_REGIONS)
    assert S.far_regions(shape) == ("ln_far", "si_far", "vacuum_far")
    with pytest.raises(KeyError, match="'ln'"):
        S.device_materials(shape, {"si": silicon})


def test_fundamental_optical_mode_takes_the_confined_one_of_highest_q_or_raises():
    class Found:
        def __init__(self, modes):
            self.modes = modes

        def select(self, q_min, defect_fraction, envelope_order):
            kept = [m for m in self.modes if m["Q"] >= q_min and defect_fraction[0] <= m["share"] <= defect_fraction[1]
                    and m["envelope"] == envelope_order]  # fmt: skip
            return Found(kept)

        def __len__(self):
            return len(self.modes)

        def highest_q(self):
            return max(self.modes, key=lambda m: m["Q"])

        def table(self):
            return "the modes"

    modes = Found([
        {"Q": 5e6, "share": 0.9, "envelope": 1}, {"Q": 2e4, "share": 0.8, "envelope": 0},
        {"Q": 3e3, "share": 0.95, "envelope": 0}, {"Q": 9e6, "share": 0.2, "envelope": 0},
    ])  # fmt: skip
    assert nanobeam.fundamental_optical_mode(modes)["Q"] == 2e4
    with pytest.raises(RuntimeError, match="of the OMC among the modes found:\nthe modes"):
        nanobeam.fundamental_optical_mode(Found(modes.modes[:1]), "the OMC")


def test_chan_taper_is_one_at_the_centre_zero_at_the_mirror_and_gives_chan_holes_periods():
    from phofo_sim.geom.nanobeam_designs import chan_holes, chan_taper, published

    design = published("Chan2012")
    assert np.allclose(chan_taper([0.0, 1.0], design.eta), [1.0, 0.0])
    assert np.isclose(chan_taper(0.5, 1.0), 0.5)  # a plain smoothstep is half way at its middle
    s = np.arange(design.tapering_holes + 1) / design.tapering_holes
    periods = design.period - (design.period - design.cavity_period) * chan_taper(s, design.eta)
    assert np.allclose(chan_holes(design)["period_list"][: len(s)], periods)
