"""phofo_sim/mesh: the mesh report, the check at solve time, and show_mesh.

On the strip of small_models.py: a 220 nm silicon slab strip in air, cut by the mirror planes x, y, z = 0, small
enough to mesh in a second.
"""

import pytest
from small_models import strip

from phofo_sim import SimulationWarning


@pytest.fixture(scope="module")
def model():
    return strip().mesh("smoke", quiet=True)


def test_the_report_meets_the_targets_and_warns_at_a_higher_frequency(model):
    """The report measures elements across each feature, and the check at solve time warns past the nominal
    frequency."""
    by_name = {m.feature.name: m for m in model.report.features}
    assert set(by_name) == {"thickness", "width"}
    for m in by_name.values():
        assert m.found and m.elements >= m.target, m
    assert model.report.folded == 0
    assert set(model.report.points_per_wavelength) == {"optics", "mechanics"}
    assert 0.2 < model.report.quality_min <= 1

    assert model.report.check_frequency("optics", 194e12)  # fine at the nominal frequency
    with pytest.warns(SimulationWarning, match="fewer points per wavelength"):
        model.report.check_frequency("optics", 600e12)
    with pytest.raises(ValueError, match="fewer points per wavelength"):
        model.report.check_frequency("optics", 600e12, strict=True)


def test_a_higher_target_refines_a_missed_one_is_flagged_and_meshing_again_gives_the_same_mesh(model):
    """netgen reuses a triangulation of the shape that the first mesh leaves behind; meshing triangulates first,
    so the first mesh is the same as the later ones, whatever was meshed in between (VALIDATION.md). Measured
    against a target it was not made for, the report calls a mesh LOW and says what to do."""
    from phofo_sim.mesh import build_report, preset

    def thickness_of(model):
        return next(m for m in model.report.features if m.feature.name == "thickness")

    structure = strip()
    first = structure.mesh("smoke", quiet=True).mesh
    medium = structure.mesh("medium", quiet=True).mesh
    fine = structure.mesh("smoke", quiet=True, across={"thickness": 4})
    assert thickness_of(fine).elements > 1.5 * thickness_of(model).elements
    again = structure.mesh("smoke", quiet=True).mesh
    assert (first.ne, first.nv) == (again.ne, again.nv) == (model.mesh.ne, model.mesh.nv) and medium.ne != first.ne
    strict = build_report(model.mesh, model.structure, preset("smoke", across={"thickness": 20}))
    assert [m.feature.name for m in strict.below_target] == ["thickness"]
    assert 'across={"thickness": 21}' in strict.table()


def test_a_preset_with_overrides_is_a_copy_of_the_preset_and_a_structure_has_its_own_defaults():
    """preset merges the dictionaries of the overrides into copies, so changing the settings of one model leaves
    the preset as it is; coarsening is a Coarsening however it is given. A structure meshes with its mesh defaults
    unless told otherwise."""
    from phofo_sim.mesh import PRESETS, Coarsening, preset

    settings = preset("medium", across={"web": 4}, perimeter=32)
    assert settings.across == {"default": 3, "web": 4} and settings.perimeter == 32
    plain = preset("medium")
    assert plain == PRESETS["medium"] and plain.across is not PRESETS["medium"].across
    assert plain.points_per_wavelength is not PRESETS["medium"].points_per_wavelength
    plain.across["web"] = 4
    assert PRESETS["medium"].across == {"default": 3}
    assert preset("smoke", coarsening=Coarsening(length=0.5)).coarsening.length == 0.5
    with pytest.raises(ValueError, match="coarsening"):
        preset("smoke", coarsening="yes")

    s = long_slab()
    s.mesh_defaults = {"grading": 0.6, "curvature_safety": 3.0}
    assert (s.mesh_settings("smoke").grading, s.mesh_settings("smoke").curvature_safety) == (0.6, 3.0)
    assert s.mesh_settings("smoke", grading=0.3).grading == 0.3
    assert s.mesh_defaults == {"grading": 0.6, "curvature_safety": 3.0}  # the overrides leave it as it is
    assert long_slab().mesh_settings("smoke").grading == 0.3  # the preset's


def test_show_mesh_and_show_geometry_draw_each_cut(model):
    """The strip declares no views, so the cuts are the default ones: its mirror planes z = 0 and y = 0. show_mesh
    draws them with the mesh status and one feature of each kind (a cavity has hundreds of detected features, most
    of them one web or hole width repeated in every row: the same group and region, lengths within 5%);
    show_geometry with a legend of materials instead of a colour bar of element sizes, in which quartz, oil or
    water under a heated particle are materials of their own, though not solids: only air and vacuum draw as air."""
    import matplotlib

    from phofo_sim import features as ft
    from phofo_sim.materials import Air, Material, Quartz, Silicon, Vacuum
    from phofo_sim.plotting import feature_kinds
    from phofo_sim.plotting.mesh import is_air

    matplotlib.use("Agg")

    figure = model.show_mesh()
    cuts = [ax.get_title() for ax in figure.axes if ax.get_title().startswith("cut at")]
    assert len(cuts) == 2 and cuts[0].startswith("cut at z = 0 nm") and cuts[1].startswith("cut at y = 0 nm")
    assert model.report.status_line() in figure.get_suptitle()
    assert {"solid", "material boundary", "feature"} <= {text.get_text() for text in figure.legends[0].get_texts()}
    one = model.show_mesh(planes=[("x", 0.5)], wireframe=False, scale_bar=False)
    assert [ax.get_title() for ax in one.axes if ax.get_title()] == ["cut at x = 500 nm"]
    none = model.show_mesh(planes=[("x", 0.5)], features=None)
    assert not any(text.get_text().startswith("feature") for text in none.legends[0].get_texts())

    def web(length, region="si", x=0.0):
        return ft.across(f"web {length}", [((x, 0, 0), (x + length, 0, 0))], group="auto", region=region)

    kinds = feature_kinds([web(0.100), web(0.110), web(0.102, x=1.0), web(0.100, region="air")])
    assert sorted([round(f.length, 3) for f in kind] for kind in kinds) == [[0.1], [0.1, 0.102], [0.11]]

    figure = model.show_geometry()
    cuts = [ax.get_title() for ax in figure.axes if ax.get_title().startswith("cut at")]
    assert cuts == ["cut at z = 0 nm", "cut at y = 0 nm"] and len(figure.axes) == 2  # no colour bar
    labels = {text.get_text() for text in figure.legends[0].get_texts()}
    silicon = model.structure.materials["si"].name
    assert {silicon, "vacuum", "material boundary"} <= labels  # the surroundings named as they are
    assert is_air(Air()) and is_air(Vacuum())
    assert not any(is_air(m) for m in (Silicon(), Quartz(), Material("oil", 1.515**2)))


# ------------------------------------------------------------------------------------------------- coarsening


def long_slab(core=True):
    """A 220 nm slab, 4 µm long along x, in air, cut by x, y, z = 0, with its core at x < 0.5 and a 100 nm wide
    rib (a declared width) near the core and far from it."""
    from netgen.occ import Glue

    import phofo_sim as ps
    from phofo_sim import features
    from phofo_sim.geom import primitives as P
    from phofo_sim.materials import Silicon, Vacuum

    length, half_width, half_thickness, air = 4.0, 0.3, 0.11, 0.5
    silicon = P.box((0, 0, 0), (length, half_width, half_thickness)).mat("si")
    air_box = (P.box((0, 0, 0), (length, half_width + air, half_thickness + air)) - silicon).mat("air")
    shape = Glue([silicon, air_box])
    P.name_outside_faces(
        shape, mirrors=("x", "y", "z"), outer={"x": length, "y": half_width + air, "z": half_thickness + air}
    )
    ribs = [
        features.across(f"rib at x = {x}", [((x, 0.1, 0.05), (x + 0.1, 0.1, 0.05))], group="web", region="si")
        for x in (0.2, 3.5)
    ]
    thickness = features.across(
        "thickness", [((0.2, 0.1, 0), (0.2, 0.1, half_thickness))], group="thickness", region="si", mirrored=True,
        whole_region=True,
    )  # fmt: skip
    return ps.Structure(
        shape,
        {"si": Silicon(), "air": Vacuum()},
        mirrors=("x", "y", "z"),
        features=[thickness, *ribs],
        nominal={"optics": 194e12, "mechanics": 5e9},
        core=[((None, None, None), (0.5, None, None))] if core else [],
        name="long slab",
    )


def test_coarsening_grows_the_size_and_lowers_the_targets_with_the_distance_and_the_floor_holds():
    from phofo_sim.mesh import Coarsening, local_target, preset

    c = Coarsening(length=1.0, max_factor=3.0)
    assert list(c.factor([0.0, 0.5, 2.0, 10.0])) == [1.0, 1.5, 3.0, 3.0]
    assert c.reach() == 2.0
    assert c.target(4, "across", 2.0) == 2.0
    assert c.target(4, "across", 3.0) == pytest.approx(4 / 3)
    assert c.target(2, "across", 3.0) == 1.0  # no fewer than the floor
    assert c.target(0.5, "across", 3.0) == 0.5  # and never more than the target
    assert c.target(24, "perimeter", 3.0) == 8.0

    slab = long_slab()
    assert list(slab.core_distance([(0.2, 0, 0), (1.5, 0.1, 0.1), (5.5, 0, 0)])) == [0.0, 1.0, 5.0]
    assert list(long_slab(core=False).core_distance([(5.5, 0, 0)])) == [0.0]

    settings = preset("medium", coarsening=True, across={"web": 4})
    assert settings.coarsening == Coarsening()
    assert preset("medium", coarsening={"max_factor": 2}).coarsening.max_factor == 2
    assert MeshSettings_round_trip(settings).coarsening == settings.coarsening
    near, far = slab.features[1:]
    assert local_target(slab, settings, near) == 4
    assert local_target(slab, settings, far) == pytest.approx(4 / 3)
    assert local_target(slab, settings, slab.features[0]) == settings.target(slab.features[0])  # whole region
    assert local_target(long_slab(core=False), settings, far) == 4  # no core: not coarsened

    # the curvature floor holds beyond the core, band by band
    c = Coarsening(curvature_floor=[[0.5, 0.04], [1.5, 0.05], [None, 0.1]])  # as a saved run gives it back
    assert c.curvature_floor == ((0.5, 0.04), (1.5, 0.05), (None, 0.1))
    assert list(c.floor([0.0, 0.2, 0.5, 1.0, 1.5, 9.0])) == [0.0, 0.04, 0.04, 0.05, 0.05, 0.1]
    assert list(Coarsening(curvature_floor=((1.0, 0.04),)).floor([0.5, 2.0])) == [0.04, 0.0]  # no band: no floor
    assert list(Coarsening().floor([0.0, 5.0])) == [0.0, 0.0]
    assert MeshSettings_round_trip(preset("smoke", coarsening=c)).coarsening == c
    for bands in (((None, 0.04), (1.0, 0.05)), ((1.0, 0.04), (0.5, 0.05))):
        with pytest.raises(ValueError, match="growing distance"):
            Coarsening(curvature_floor=bands)


def test_curvature_points_get_no_finer_than_the_floor_and_cover_the_wall_of_every_fillet():
    """A snowflake cell's fillets of 25 and 40 nm, at radius / 3 in the core and with a floor beyond: the edges in
    the core keep radius / 3, those beyond get at least the floor. A coarsened mesh refines the wall between each
    curved edge and its copy at another z. Two fillets that are mirror images in the line x = y (opposite corners of
    a rounded square centred on the origin) were once taken for one arc, and one of them got no points on its
    wall."""
    import numpy as np

    from phofo_sim.geom import primitives as P
    from phofo_sim.geom import slab, snowflake
    from phofo_sim.mesh import Coarsening, meshing

    cell = snowflake.unit_cell(snowflake.published("Chen2026").crystal)
    cell.core = [((None, None, None), (None, 0.0, None))]  # the core below y = 0: the cell's y > 0 half lies beyond
    plain = meshing.preset("smoke", curvature_safety=3.0, coarsening=True)
    floored = meshing.preset("smoke", curvature_safety=3.0, coarsening=Coarsening(curvature_floor=((None, 0.06),)))
    a, b = meshing.curvature_points(cell, plain), meshing.curvature_points(cell, floored)
    assert np.array_equal(a[:, :3], b[:, :3])
    inside, beyond = a[:, 1] <= 0, a[:, 1] > 1e-6
    assert inside.any() and beyond.any() and a[beyond, 3].min() < 0.06
    assert np.array_equal(a[inside, 3], b[inside, 3])
    assert np.allclose(b[beyond, 3], np.maximum(a[beyond, 3], 0.06))

    side, fillet, thickness = 0.4, 0.05, 0.22
    hole = P.rectangle(side, side, fillet=fillet)
    design = slab.SlabDesign(P.rectangle(2.0, 2.0), [hole], thickness=thickness)
    structure = slab.planar(design, {"optics": 194e12, "mechanics": 5e9}, air=0.5, pml=0.3, mirrors=())
    points = meshing.curvature_points(structure, meshing.preset("smoke", coarsening=True))
    on_wall = points[(points[:, 2] > 1e-6) & (points[:, 2] < thickness / 2 - 1e-6)]
    counts = []
    for sign_x in (-1, 1):
        for sign_y in (-1, 1):
            corner = (side / 2 - fillet) * np.array([sign_x, sign_y])
            counts.append(int((np.linalg.norm(on_wall[:, :2] - corner, axis=1) < 1.5 * fillet).sum()))
    assert min(counts) > 0 and len(set(counts)) == 1, counts


def MeshSettings_round_trip(settings):
    from dataclasses import asdict

    from phofo_sim.mesh import MeshSettings

    return MeshSettings(**asdict(settings))  # as a saved run loads it


def test_a_coarsened_mesh_is_coarse_away_from_the_core_and_measured_against_its_local_targets():
    import numpy as np

    from phofo_sim.mesh import element_geometry

    slab = long_slab()
    uniform = slab.mesh("smoke", quiet=True, across={"web": 3})
    graded = slab.mesh("smoke", quiet=True, across={"web": 3}, coarsening=True)
    assert graded.mesh.ne < 0.7 * uniform.mesh.ne

    def sizes(model):
        g = element_geometry(model.mesh)
        si = g["region"] == "si"
        x = g["centre"][si, 0]
        return np.median(g["size"][si][x < 0.5]), np.median(g["size"][si][x > 3.0])

    (near_u, far_u), (near_g, far_g) = sizes(uniform), sizes(graded)
    assert near_g < 1.3 * near_u  # the core keeps its resolution
    assert far_g > 1.5 * far_u  # far from it the elements are larger
    targets = {m.feature.name: m.target for m in graded.report.features}
    assert targets["rib at x = 0.2"] == 3 and targets["rib at x = 3.5"] == 1
    # A target of 1 sits at the edge of the mesher's size calibration (FEATURE_SIZE_FACTOR): about 0.9 here
    assert all(m.ratio > 0.8 for m in graded.report.features), graded.report.table()
    assert graded.report.coarsened and "coarsened away from the core" in graded.report.table()


def box_with_a_hole():
    """A coarse box with a round hole (58 elements), meshed straight: curved to order 3, 4 of its elements fold."""
    from netgen.occ import Box, Cylinder, OCCGeometry, Pnt, Z
    from ngsolve import Mesh

    shape = Box(Pnt(0, 0, 0), Pnt(1, 1, 0.2)) - Cylinder(Pnt(0.5, 0.5, 0), Z, r=0.2, h=0.2)
    return Mesh(OCCGeometry(shape).GenerateMesh(maxh=0.5, curvaturesafety=0.5, grading=0.6))


def test_elements_that_fold_when_curved_are_straightened(monkeypatch):
    """Not only a coarsened mesh folds: the uniform Chen 2026 cavity kept 4 folded elements at smoke and grading 0.6,
    where g0 is compared to 0.1%. curve leaves the folded elements straight, and the same ones again on a mesh
    curved fully (that nothing else moves: the snowflake cell of the slow test below). If the last round of
    straightening still finds a folded element, curve warns and returns the mesh as that round left it: curved,
    with the elements found so far straightened. It once took the deformation off and returned a straight-sided
    mesh, while reporting the straightened elements."""
    from ngsolve import BND, CF, Integrate

    from phofo_sim.mesh import folded_elements, meshing

    def surface(mesh):
        return Integrate(CF(1), mesh, BND)

    mesh = box_with_a_hole()
    settings = meshing.preset("smoke", order=3)
    assert settings.coarsening is None
    meshing.curve(mesh, None, settings)
    straightened, as_straightened = mesh.straightened, surface(mesh)
    assert straightened > 0 and folded_elements(mesh) == 0
    mesh.UnsetDeformation()
    mesh.Curve(3)  # fully curved, folds and all
    assert folded_elements(mesh) > 0
    meshing.curve(mesh, None, settings)  # as a saved run curves its mesh when it loads: the same elements
    assert mesh.straightened == straightened and folded_elements(mesh) == 0

    mesh.UnsetDeformation()
    mesh.Curve(1)
    straight_sided = surface(mesh)
    assert abs(as_straightened - straight_sided) > 1e-5 * straight_sided  # the curving shows in the surface area
    folded = meshing._folded

    def one_never_unfolds(mesh, elements=None):  # every round reports element 0 as folded, whatever is done
        result = folded(mesh, elements)
        if elements is not None:
            result[0] = True
        return result

    monkeypatch.setattr(meshing, "_folded", one_never_unfolds)
    with pytest.warns(SimulationWarning, match="still fold"):
        meshing.curve(mesh, None, settings)
    assert mesh.folded == 1 and straightened <= mesh.straightened <= straightened + 1
    assert abs(surface(mesh) - straight_sided) > 0.5 * abs(as_straightened - straight_sided)  # still curved


@pytest.mark.slow
def test_a_coarsened_snowflake_cell_is_straightened_where_it_folds():
    """Coarse elements on 25-40 nm fillets fold when curved (156 of 1,777 at order 3 on this cell); curve leaves
    those straight and nothing else moves (7 s)."""
    from ngsolve import CF, Integrate

    from phofo_sim.geom import snowflake
    from phofo_sim.mesh import folded_elements, meshing

    cell = snowflake.unit_cell(snowflake.published("Chen2026").crystal)
    cell.core = [((None, None, None), (None, -10.0, None))]  # all far: f = 3
    settings = meshing.preset("smoke", coarsening=True, order=3)
    mesh = meshing.generate(cell, settings)
    straightened = mesh.straightened
    assert straightened > 0 and folded_elements(mesh) == 0
    volume = Integrate(CF(1), mesh)
    mesh.UnsetDeformation()
    mesh.Curve(3)  # fully curved, folds and all
    assert abs(Integrate(CF(1), mesh) - volume) < 1e-3 * volume
    assert folded_elements(mesh) > 0
    meshing.curve(mesh, cell, settings)  # as a saved run curves its mesh when it loads: the same elements
    assert mesh.straightened == straightened and folded_elements(mesh) == 0


def test_a_film_is_its_outline_extruded_into_prisms_with_named_faces():
    """mesh.film: the volume and the area of each named face are those of the box; the prisms are not mirrored. By
    default one layer of prisms above the mirror plane ``sym_z``, and a stack's faces named after the layers they
    part."""
    from netgen.occ import WorkPlane, X, Y
    from ngsolve import BND, Det, Integrate, specialcf

    from phofo_sim.mesh.film import extrude_film, extrude_stack, is_film

    outline = WorkPlane().Rectangle(3.0, 2.0).Face()
    outline.name = "sin"
    outline.edges.Min(X).name, outline.edges.Max(X).name = "sym_x", "outer"
    outline.edges.Min(Y).name = "sym_y"  # the edge y = 2 is left unnamed: "free"
    for mirror_z in (True, False):
        mesh = extrude_film(outline, 0.1, 0.4, layers=3, mirror_z=mirror_z)
        height = 0.05 if mirror_z else 0.1
        assert mesh.GetMaterials() == ("sin",)
        assert Integrate(1, mesh) == pytest.approx(6 * height, rel=1e-12)
        assert Integrate(Det(specialcf.JacobianMatrix(3)), mesh) > 0
        areas = {name: Integrate(1, mesh, definedon=mesh.Boundaries(name)) for name in set(mesh.GetBoundaries())}
        expected = {"sym_x": 2 * height, "outer": 2 * height, "sym_y": 3 * height, "free": 6 + 3 * height}
        if mirror_z:
            expected["sym_z"] = 6.0
        else:
            expected["free"] += 6.0
        assert areas == pytest.approx(expected, rel=1e-12), mirror_z
        normal = specialcf.normal(3)
        assert Integrate(normal[0], mesh, definedon=mesh.Boundaries("outer")) == pytest.approx(2 * height, rel=1e-12)

    outline = WorkPlane().Rectangle(1.0, 1.0).Face()
    outline.name = "sin"
    film = extrude_film(outline, 0.2, 0.5)
    assert sorted({round(p.p[2], 12) for p in film.ngmesh.Points()}) == [0.0, 0.1]
    assert set(film.GetBoundaries()) == {"sym_z", "free"}
    assert is_film(film) and is_film(film, ["sin"]) and not is_film(film, ["another"])
    stack = extrude_stack(outline, [("glass", 1.0, 1), ("metal", 0.5, 1)], 0.5)
    areas = {name: Integrate(1, stack, BND, definedon=stack.Boundaries(name)) for name in set(stack.GetBoundaries())}
    assert areas == pytest.approx({"sym_z": 1.0, "glass_metal": 1.0, "free": 1.0 + 4 * 1.5}, rel=1e-12)
    assert is_film(stack, ["metal"])


def test_a_stack_is_its_layers_extruded_with_the_faces_between_them_named():
    """mesh.film.extrude_stack: each layer's volume and region, the face between two regions with both sides, none
    between two layers of one region, a graded layer's prisms as given, and the top and bottom faces."""
    from netgen.occ import WorkPlane, X
    from ngsolve import BND, Det, Integrate, specialcf

    from phofo_sim.mesh.film import extrude_stack

    outline = WorkPlane().Rectangle(3.0, 2.0).Face()
    outline.edges.Min(X).name = "sym_x"
    layers = [("glass", 1.0, [4.0, 2.0, 1.0]), ("glass", 0.5, 1), ("metal", 0.1, 2)]
    mesh = extrude_stack(outline, layers, 0.5, between=["inside", "contact"], bottom="outer")
    assert sorted(mesh.GetMaterials()) == ["glass", "metal"]
    volumes = {r: Integrate(1, mesh, definedon=mesh.Materials(r)) for r in ("glass", "metal")}
    assert volumes == pytest.approx({"glass": 9.0, "metal": 0.6}, rel=1e-12)
    assert Integrate(Det(specialcf.JacobianMatrix(3)), mesh) > 0
    areas = {name: Integrate(1, mesh, BND, definedon=mesh.Boundaries(name)) for name in set(mesh.GetBoundaries())}
    assert areas == pytest.approx({"outer": 6.0, "contact": 6.0, "sym_x": 3.2, "free": 6.0 + 1.6 * 8}, rel=1e-12)
    names = list(mesh.GetMaterials())
    for index in range(mesh.ngmesh.GetNFaceDescriptors()):
        face = mesh.ngmesh.FaceDescriptor(index + 1)
        if face.bcname == "contact":
            assert (names[face.domin - 1], names[face.domout - 1]) == ("glass", "metal")
    heights = sorted({round(p.p[2], 12) for p in mesh.ngmesh.Points()})
    assert heights == pytest.approx([0.0, 4 / 7, 6 / 7, 1.0, 1.5, 1.55, 1.6])


def test_a_film_needs_named_faces_and_a_thickness_and_a_stack_layers_and_one_name_between_each_two():
    from netgen.occ import WorkPlane

    from phofo_sim.mesh.film import extrude_film, extrude_stack

    outline = WorkPlane().Rectangle(1.0, 1.0).Face()
    with pytest.raises(ValueError, match="face.name"):
        extrude_film(outline, 0.1, 0.5)
    outline.name = "sin"
    with pytest.raises(ValueError, match="positive thickness"):
        extrude_film(outline, 0.0, 0.5)
    with pytest.raises(ValueError, match="at least one layer"):
        extrude_stack(outline, [], 0.5)
    with pytest.raises(ValueError, match="faces between them"):
        extrude_stack(outline, [("a", 1.0, 1), ("b", 1.0, 1)], 0.5, between=[])
    with pytest.raises(ValueError, match="positive thickness"):
        extrude_stack(outline, [("a", 1.0, [1.0, -1.0])], 0.5)


def test_a_film_is_not_one_if_any_domain_of_a_region_has_tetrahedra_and_its_triangles_turn_counterclockwise():
    """Two domains may have one name (two solids of one material): `is_film` looks at both."""
    from types import SimpleNamespace

    from netgen.meshing import Element3D, MeshPoint, Pnt
    from netgen.meshing import Mesh as NetgenMesh

    from phofo_sim.mesh.film import _counterclockwise, is_film

    def mesh_of(second: int) -> SimpleNamespace:
        """A prism in domain 1 and a tetrahedron or a prism (`second` corners) in domain 2, both named "sin"."""
        mesh = NetgenMesh(dim=3)
        corners = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (0, 1, 1)]
        first = [mesh.Add(MeshPoint(Pnt(x, y, z))) for x, y, z in corners]
        other = [mesh.Add(MeshPoint(Pnt(x + 2, y, z))) for x, y, z in corners]
        mesh.Add(Element3D(1, first))
        mesh.Add(Element3D(2, other[:second]))
        return SimpleNamespace(ngmesh=mesh, GetMaterials=lambda: ("sin", "sin"))

    assert is_film(mesh_of(6), ["sin"]) and is_film(mesh_of(6))
    assert not is_film(mesh_of(4), ["sin"]) and not is_film(mesh_of(4))

    # the prisms and their outward side faces need counter-clockwise triangles, whichever way netgen gives them
    coordinates = [(0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 1.0, 0.0)]
    assert _counterclockwise([[0, 1, 2], [0, 2, 1]], coordinates) == [[0, 1, 2], [1, 2, 0]]


def test_a_named_edge_inside_a_glued_outline_is_refused_and_free_is_no_name():
    """A film has no face between two faces of its outline: a name there would be lost. "free" is what no name means."""
    from netgen.occ import Glue, WorkPlane, X
    from ngsolve import BND, Integrate

    from phofo_sim.mesh.film import extrude_film

    def outline(seam: str):
        left = WorkPlane().Rectangle(1.0, 1.0).Face()
        right = WorkPlane().MoveTo(1.0, 0.0).Rectangle(1.0, 1.0).Face()
        left.name, right.name = "left", "right"
        left.edges.Max(X).name = seam
        return Glue([left, right])

    with pytest.raises(ValueError, match=r"\['seam'\] lie inside the outline"):
        extrude_film(outline("seam"), 0.1, 0.5)
    mesh = extrude_film(outline("free"), 0.1, 0.5)
    assert sorted(mesh.GetMaterials()) == ["left", "right"]
    areas = {name: Integrate(1, mesh, BND, definedon=mesh.Boundaries(name)) for name in set(mesh.GetBoundaries())}
    assert areas == pytest.approx({"sym_z": 2.0, "free": 2.0 + 6 * 0.05}, rel=1e-12)


def test_a_patterned_stack_starts_on_the_whole_outline_and_nests():
    """The first layer covers every face (a face it left bare got a bottom and a top face on no prisms, in the top
    layer's region); a layer without a pattern may lie on one that lists every face (once said to hang in the air);
    a pad on part of the stack has its top and its sides named."""
    from netgen.occ import Glue, WorkPlane
    from ngsolve import BND, Integrate

    from phofo_sim.mesh.film import extrude_stack

    pad = WorkPlane().Rectangle(1.0, 1.0).Face()
    bare = WorkPlane().MoveTo(1.0, 0.0).Rectangle(1.0, 1.0).Face()
    pad.name, bare.name = "pad", "bare"
    outline = Glue([pad, bare])
    with pytest.raises(ValueError, match="first layer must cover the whole outline"):
        extrude_stack(outline, [("al", 0.1, 1, ["pad"])], 0.5)
    every = extrude_stack(outline, [("si", 0.2, 1, ["pad", "bare"]), ("al", 0.1, 1)], 0.5)
    assert Integrate(1, every, definedon=every.Materials("al")) == pytest.approx(0.2, rel=1e-12)
    with pytest.raises(ValueError, match="hang in the air"):
        extrude_stack(outline, [("si", 0.2, 1), ("ox", 0.1, 1, ["pad"]), ("al", 0.1, 1)], 0.5)
    mesh = extrude_stack(outline, [("si", 0.2, 1), ("al", 0.1, 1, ["pad"])], 0.5, edges="pad_side")
    areas = {name: Integrate(1, mesh, BND, definedon=mesh.Boundaries(name)) for name in set(mesh.GetBoundaries())}
    assert areas == pytest.approx({"sym_z": 2.0, "si_al": 1.0, "pad_side": 0.1, "free": 2.0 + 6 * 0.2 + 3 * 0.1})


def test_a_thin_film_declared_whole_region_is_warned_about():
    """A 40 nm film as a whole-region feature asks for 20 nm tetrahedra all over it: the mesher warns before meshing
    (whole_region_costs), and a thick slab of the same footprint is not warned about."""
    from netgen.occ import Box, Glue, Pnt

    from phofo_sim.materials import Isotropic, Vacuum
    from phofo_sim.mesh.meshing import preset, region_sizes, whole_region_costs
    from phofo_sim.model import Structure
    from phofo_sim.model import features as F

    def costs(thickness):
        film = Box(Pnt(0, 0, 0), Pnt(4, 4, thickness)).mat("film")
        air = (Box(Pnt(0, 0, 0), Pnt(4, 4, 1)) - film).mat("air")
        across = F.across("film", [((2, 2, 0), (2, 2, thickness))], "thickness", "film", whole_region=True)
        solid = Isotropic("metal", E=100e9, nu=0.3, rho=8000)
        structure = Structure(Glue([film, air]), {"film": solid, "air": Vacuum()}, features=[across],
                              nominal={"mechanics": 3e9})  # fmt: skip
        settings = preset("smoke")
        return whole_region_costs(structure, settings, region_sizes(structure, settings))

    assert len(costs(0.04)) == 1 and "whole_region=True" in costs(0.04)[0]
    assert costs(0.5) == []


def _strip_on_block(prisms):
    """A crystal block in vacuum (quarter model) with a 40 nm strip electrode on its top: as a Film, or drawn."""
    from netgen.occ import Axes, Box, Glue, Pnt, WorkPlane

    from phofo_sim.geom import primitives as P
    from phofo_sim.materials import Isotropic, Vacuum, electrode_metal
    from phofo_sim.model import Film, Structure

    block = Box(Pnt(0, 0, -0.1), Pnt(1, 0.5, 0.1)).mat("crystal")
    if prisms:
        strip = WorkPlane(Axes((0, 0, 0.1), n=(0, 0, 1), h=(1, 0, 0))).Rectangle(0.6, 0.25).Face()
        shape = Glue([block, (Box(Pnt(0, 0, -1), Pnt(2, 1.5, 1)) - block).mat("vacuum"), strip])
        for face in shape.faces:
            c = face.center
            if abs(c.z - 0.1) < 1e-9 and c.x < 0.6 and c.y < 0.25:
                face.name = "electrode_top"
    else:
        film = Box(Pnt(0, 0, 0.1), Pnt(0.6, 0.25, 0.14)).mat("metal")
        for face in film.faces:
            face.name = "electrode_top"
        shape = Glue([block, film, (Box(Pnt(0, 0, -1), Pnt(2, 1.5, 1)) - block - film).mat("vacuum")])
    P.name_outside_faces(shape, mirrors=("x", "y"), outer={"x": 2.0, "y": 1.5, "z": (-1.0, 1.0)})
    materials = {
        "crystal": Isotropic("crystal", E=150e9, nu=0.3, rho=4000, dielectric=10.0),
        "metal": electrode_metal("Nb"),
        "vacuum": Vacuum(),
    }
    films = (Film("electrode_top", 0.04, "metal"),) if prisms else ()
    return Structure(shape, materials, mirrors=("x", "y"), nominal={"mechanics": 5e9}, films=films)


def test_a_film_is_grown_as_prisms_with_its_volume_and_names():
    """model.Film: the strip is two layers of prisms of exactly its volume, its faces named after its footprint,
    the faces renamed for the meshing given back theirs; the capacitance as with the film drawn (2 % at smoke).
    mesh.meshing.films_grown renames the faces beside the footprint for the meshing; an error while meshing (once
    outside the try that restored them) leaves no temporary name on the user's geometry. A film's region must have
    a material, and the films of a structure share their thickness and layers."""
    from collections import Counter

    from ngsolve import CF, Integrate

    from phofo_sim.mesh.meshing import FILM_BARE, films_grown
    from phofo_sim.model import Film, Structure
    from phofo_sim.physics import piezo

    structure = _strip_on_block(prisms=True)
    model = structure.mesh("smoke", quiet=True)
    mesh = model.mesh
    kinds = Counter(str(element.type) for element in mesh.Elements())
    assert kinds["ET.PRISM"] > 0
    assert Integrate(CF(1), mesh, definedon=mesh.Materials("metal")) == pytest.approx(0.6 * 0.25 * 0.04, rel=1e-6)
    assert not any(name.startswith(FILM_BARE) for name in mesh.GetBoundaries())
    assert not any((face.name or "").startswith(FILM_BARE) for face in structure.geometry.faces)
    electrodes = piezo.Electrodes({"top": ["electrode_top"]})
    grown = piezo.capacitance(model, electrodes).matrix[0, 0]
    drawn = piezo.capacitance(_strip_on_block(prisms=False).mesh("smoke", quiet=True), electrodes).matrix[0, 0]
    assert grown == pytest.approx(drawn, rel=0.05)

    structure = _strip_on_block(prisms=True)
    before = [face.name for face in structure.geometry.faces]
    with pytest.raises(RuntimeError, match="netgen failed"), films_grown(structure) as (layer, renamed):
        assert layer is not None and renamed
        assert any((face.name or "").startswith(FILM_BARE) for face in structure.geometry.faces)
        raise RuntimeError("netgen failed")
    assert [face.name for face in structure.geometry.faces] == before

    good = _strip_on_block(prisms=True)
    with pytest.raises(ValueError, match="no material"):
        Structure(good.geometry, good.materials, mirrors=("x", "y"), films=(Film("electrode_top", 0.04, "gold"),))
    with pytest.raises(ValueError, match="share their thickness"):
        Structure(good.geometry, good.materials, mirrors=("x", "y"),
                  films=(Film("electrode_top", 0.04, "metal"), Film("electrode_top", 0.05, "metal")))  # fmt: skip
    with pytest.raises(ValueError, match="positive thickness"):
        Film("electrode_top", 0.0, "metal")
