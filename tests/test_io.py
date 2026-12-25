"""phofo_sim/io: run folders. A saved run must load back with the same results, each checked against the rebuilt
model (modes: residuals to round-off; bands: a re-solved wavevector); a model that is not the one they were
computed on, or code that has changed results since, is flagged."""

import json

import numpy as np
import pytest
from conftest import BREATHING

import phofo_sim as ps
from phofo_sim import SimulationWarning, bloch, driven, environment, mechanics
from phofo_sim.geom import nanobeam
from phofo_sim.io import runs


@pytest.fixture(scope="module")
def plate():
    """The hand-built plate (below) on the smoke mesh, 600 elements."""
    return hand_built_plate().mesh("smoke", quiet=True)


@pytest.fixture(scope="module")
def saved(plate, tmp_path_factory):
    """Two modes of the hand-built plate in the breathing class, saved. Nothing here changes the model or modes."""
    modes = mechanics.solve(plate, near=400e6, n_modes=2, symmetry=BREATHING, quiet=True)
    folder = ps.save(tmp_path_factory.mktemp("runs") / "plate", plate=modes, notes="test")
    return modes, folder


def test_a_saved_run_loads_back_with_the_same_modes(saved, tmp_path, monkeypatch):
    """A run keeps the geometry of a structure that no builder made (BREP) and what it declares; on load the mesh
    is curved with that geometry, so the modes solve the reloaded model to round-off, and the shape gets the names
    of its regions and faces back from the mesh. Code that has changed results since the run was saved, a copy of
    phofo_sim without a commit, and a mesh reloaded without its curving (straight elements change the matrices
    little, residual 2e-7, under the convergence limit, but enough) are flagged."""
    modes, folder = saved
    model = modes.model
    assert (folder / runs.GEOMETRY).exists()
    run = ps.load(folder, quiet=True)
    loaded = run["plate"]
    assert len(loaded) == len(modes) > 0
    assert np.allclose(loaded.frequencies, modes.frequencies, rtol=1e-14)
    assert loaded.residuals.max() < 1e-10  # the fields solve the rebuilt, recurved model
    assert np.array_equal(modes[0].field.vec.FV().NumPy(), loaded[0].field.vec.FV().NumPy())
    assert run.model.mesh.ne == model.mesh.ne
    assert "plate" in runs.table(folder.parent)
    assert run.checks["plate"].startswith("residuals up to")
    assert loaded.parameters["near"] == 400e6  # how they were solved, for a rerun
    structure, before = run.model.structure, model.structure
    assert [s.name for s in structure.geometry.solids] == ["si"]
    assert sorted({f.name for f in structure.geometry.faces}) == sorted({f.name for f in before.geometry.faces})
    assert structure.mirrors == before.mirrors and structure.name == "hand-built plate"
    assert [f.name for f in structure.features] == ["plate thickness"] and structure.features[0].whole_region
    assert structure.features[0].segments == before.features[0].segments
    silicon, original = run.model.materials["si"], model.materials["si"]
    assert np.array_equal(silicon.stiffness, original.stiffness) and silicon.permittivity == original.permittivity
    assert silicon.thermal.conductivity == original.thermal.conductivity and silicon.thermal.curve is None
    assert np.allclose(silicon.film_stress, original.film_stress)
    manifest = json.loads((folder / runs.MANIFEST).read_text(encoding="utf-8"))
    assert manifest["format"] == runs.FORMAT
    with pytest.raises(TypeError, match="Cannot save"):
        ps.save(tmp_path / "plate", plate=42)

    runs._warn_about_changes(manifest)  # the code the run was saved with: nothing new
    manifest["changes_results"] = manifest["changes_results"][1:]  # as if saved before the first entry
    with pytest.warns(SimulationWarning, match="saved before 1 change"):
        runs._warn_about_changes(manifest)
    with monkeypatch.context() as patch:  # an installed package reads its own copy, not one beside it
        for name in ("package", "beside"):
            (tmp_path / name).mkdir()
            (tmp_path / name / "CHANGELOG.md").write_text(f"- **changes results** {name}\n", encoding="utf-8")
        patch.setattr(runs, "CHANGELOGS", [tmp_path / name / "CHANGELOG.md" for name in ("package", "beside")])
        assert runs._changes_results() == ["**changes results** package"]

    with monkeypatch.context() as patch:
        patch.setattr(environment, "git_revision", lambda: None)
        with pytest.warns(SimulationWarning, match="does not record which commit"):
            no_commit = ps.save(tmp_path / "no_commit", plate=modes)
    assert json.loads((no_commit / runs.MANIFEST).read_text(encoding="utf-8"))["code"]["git"] is None

    def straight(path, structure, settings):
        from netgen.meshing import Mesh as NetgenMesh
        from ngsolve import Mesh

        ngmesh = NetgenMesh()
        ngmesh.Load(str(path))
        return Mesh(ngmesh)

    monkeypatch.setattr(runs, "_load_mesh", straight)
    with pytest.warns(SimulationWarning, match="no longer solve the reassembled problem"):
        ps.load(folder, quiet=True)


def test_bands_with_measures_save_and_load_and_check_themselves(tmp_path, chan_mirror_cell):
    """bloch.solve(measures=...) evaluates a function on every mode: two boxes that split the cell give shares that
    add up to 1, beside the frequencies, and a run folder keeps them. Bands are a kind of result without fields:
    reloaded, they are checked by solving their first wavevector again. These start at Γ with a window from 0, so
    they hold the rigid mode, a few hundred Hz of round-off that differ from run to run and once failed the check."""
    from phofo_sim.solve.eigen.modes import share_in

    model = chan_mirror_cell
    middle = nanobeam.published("Chan2012").width / 4
    bands = bloch.solve(
        model,
        k=bloch.path("Γ", "X", n=1),
        physics="mechanics",
        symmetry={"y": "symmetric", "z": "symmetric"},
        window=(0.0, 6e9),
        quiet=True,
        measures={"inner": share_in(high=(None, middle, None)), "outer": share_in(low=(None, middle, None))},
    )
    inner, outer = bands.measured("inner"), bands.measured("outer")
    assert inner.shape == bands.frequencies().shape and np.isfinite(inner).any()
    assert np.allclose((inner + outer)[np.isfinite(inner)], 1.0, atol=1e-9)
    assert np.all((inner[np.isfinite(inner)] > 0) & (inner[np.isfinite(inner)] < 1))
    with pytest.raises(ValueError, match="No measure"):
        bands.measured("nonsense")

    run = ps.load(ps.save(tmp_path / "cell", bands=bands), quiet=True)
    loaded = run["bands"]
    for label in bands.labels:
        for saved, again in zip(bands.classes[label]["frequencies"], loaded.classes[label]["frequencies"]):
            assert np.array_equal(saved, again)
    assert np.allclose(loaded.k, bands.k) and loaded.tick_labels == bands.tick_labels
    assert np.allclose(loaded.measured("inner"), inner, equal_nan=True)
    assert run.checks["bands"].startswith("first wavevector re-solved: frequencies agree")


def test_a_mechanical_mode_is_drawn_extending_whatever_its_sign(saved):
    """The sign of a mode is arbitrary: plot_modes draws the half of the cycle in which the plate extends (its volume
    grows), for the mode as solved and for its negative alike. (On the breathing modes of the run above.)"""
    from phofo_sim.plotting.modes import _drawn_phase, _volume_change

    modes, _ = saved
    model, mode = modes.model, modes[0]
    for sign in (1, -1):
        phase, _ = _drawn_phase(model, mode, sign, largest=1.0)
        assert phase in (1, -1) and _volume_change(model, mode, phase) > 0


def hand_built_plate():
    """A structure that no builder made: an eighth of a silicon plate 2 x 1.2 x 0.22 µm with a round hole through
    its middle (curved walls, so a mesh reloaded without its curving would show), clamped at its far end, with a
    thickness feature, the silicon's thermal constants and a film stress."""
    from netgen.occ import Axes, Cylinder, Pnt, Vec

    from phofo_sim.geom import primitives as P
    from phofo_sim.materials import Silicon

    plate = P.box((0, 0, 0), (1.0, 0.6, 0.11)) - Cylinder(Axes(Pnt(0, 0, -1), Vec(0, 0, 1)), 0.25, 2)
    plate = plate.mat("si")
    P.name_outside_faces(plate, mirrors=("x", "y", "z"), outer={"x": 1.0}, free="free")
    return ps.Structure(
        plate,
        {"si": Silicon(film_stress=-50e6)},
        mirrors=("x", "y", "z"),
        features=[ps.features.thickness("plate thickness", 0.6, 0.4, 0.22, "si")],
        nominal={"mechanics": 400e6},
        name="hand-built plate",
    )


def test_a_rebuilt_structure_keeps_its_stack_and_its_ports(tmp_path):
    """A periodic cell lit by a plane wave needs its planar layers (Structure.stack), which no builder rebuilds: the
    run keeps them, and the rebuilt structure has them back (complex permittivities too). A run saved without a
    stack loads without one. A waveguide is rebuilt from its recipe with its ports."""
    from phofo_sim.geom import metasurface
    from phofo_sim.geom import primitives as P
    from phofo_sim.materials import Isotropic

    disk = metasurface.Inclusion([P.circle(0.0, 0.0, 0.15)], Isotropic(n=3.0), "disk")
    layer = metasurface.Layer(0.2, Isotropic(n=1.2 + 0.1j), "layer", [disk])
    model = metasurface.cell({"x": 0.6, "y": 0.5}, [layer], 1.5, substrate=Isotropic(n=1.5)).mesh("smoke", quiet=True)
    record, _ = runs._model_part(model, tmp_path)
    record = runs.decode(json.loads(json.dumps(runs.encode(record))))
    assert runs._rebuild(record, tmp_path).stack == model.structure.stack
    del record["stack"]  # as runs saved before it was kept
    assert runs._rebuild(record, tmp_path).stack is None

    structure = nanobeam.in_line(None, waveguide=1.5, width=0.529, mirror=True)
    record = {"recipe": runs.decode(json.loads(json.dumps(runs.encode(structure.recipe)))), "materials": {}}
    again = runs._rebuild_from_recipe(record)
    assert again.recipe == structure.recipe and again.ports == structure.ports
    assert [s.name for s in again.geometry.solids] == [s.name for s in structure.geometry.solids]
    assert len(again.geometry.faces) == len(structure.geometry.faces)

    # ports added to a builder's structure, with windows and directions of their own
    window = {"y": (None, 0.6)}
    structure = driven.ports.add(structure, (0.15,), 0.2, names=["inner"], windows=window, directions=(1,), solver="2d")
    record["recipe"] = runs.decode(json.loads(json.dumps(runs.encode(structure.recipe))))
    again = runs._rebuild_from_recipe(record)
    assert again.ports == structure.ports and again.ports[1].window == ((None, 0.6), (None, None))
    assert [port.solver for port in again.ports] == ["slab", "2d"]


def test_a_soft_mode_is_checked_against_its_round_off_level():
    """A MHz bending mode in a mesh whose elements are stiff up to GHz: A x is a small difference of large terms,
    so matrices reassembled with other last digits move its residual far above 1e-10 (played here by a field off in
    its last digits). The reload limit follows the round-off level of the residual: this mode still passes, and a
    field that is really off does not."""
    from phofo_sim.benchmarks import elastic_box
    from phofo_sim.io.kinds import _residual, reload_limit
    from phofo_sim.linalg.operators import free_dof_indices, to_scipy
    from phofo_sim.materials import Silicon
    from phofo_sim.solve.eigen.modes import _gridfunction

    mesh = elastic_box.build_mesh(element_size=0.1, curve_order=1, box_size=(6.0, 0.2, 0.1))  # a beam 6 µm long
    problem = mechanics.forms(mesh, {"si": Silicon()}, order=2, clamped=["x_faces"], free=["y_faces", "z_faces"])
    result = problem.solve(near=30e6, n_modes=1)  # its first bending mode, 21 MHz
    free = free_dof_indices(problem.space)
    a_abs = abs(to_scipy(problem.a.mat, free))
    vector = _gridfunction(problem.space, result.vectors[:, 0], free).vec.FV().NumPy()
    frequency, solved = result.frequencies[0].real, result.residuals[0]
    assert 15e6 < frequency < 30e6 and solved < 1e-9

    def reloaded(noise):  # (residual, its round-off level) of the field with a relative error `noise`
        off = vector * (1 + noise * np.random.default_rng(0).standard_normal(len(vector)))
        return _residual(problem, a_abs, off, frequency, reference=30e6)

    residual, floor = reloaded(1e-13)  # a few hundred times machine precision
    assert reload_limit(solved) < residual < reload_limit(solved, floor)  # flagged without the level, not with it
    residual, floor = reloaded(1e-9)
    assert residual > reload_limit(solved, floor)


# --------------------------------------------------------------------------------------------------- releases


def assert_loads_back(releases, folder):
    """The releases saved in one run load back with their displacements and stresses, checked in equilibrium."""
    run = ps.load(ps.save(folder, **releases), quiet=True)
    point = (0.6, 0.4, 0.05)
    for name, released in releases.items():
        loaded = run[name]
        assert np.array_equal(loaded.displacement.vec.FV().NumPy(), released.displacement.vec.FV().NumPy())
        assert loaded.stress_at(point) == pytest.approx(released.stress_at(point), rel=1e-10, abs=1e-3)
        assert loaded.nonlinear == released.nonlinear and loaded.order == released.order
        assert run.checks[name].startswith("equilibrium on the rebuilt model"), run.checks[name]
    return run


def test_releases_load_back_in_equilibrium_and_modes_on_one_bring_it_along(plate, tmp_path, monkeypatch):
    """The plate under its film stress, released two ways and saved in one run. A run keeps a release's
    displacement and how it was made; on load the stress is computed again from it and the release checked by its
    own equations on the rebuilt model: to round-off, linear or nonlinear (stiffened: the slow test below). Saved alone, modes solved on a
    release take it into the run ("<name>_prestress"); on load they are checked with the saved release, and the
    model is not released again. Stiffer silicon in the manifest: the saved displacement is no longer in
    equilibrium (the film stress, kept beside the stiffness, stays as it was)."""
    from phofo_sim.io import kinds

    releases = {
        "linear": mechanics.release(plate, quiet=True),
        "nonlinear": mechanics.release(plate, quiet=True, nonlinear=True),
    }
    assert_loads_back(releases, tmp_path / "column")
    assert releases["nonlinear"].info["stable"]

    modes = mechanics.solve(plate, near=400e6, n_modes=2, symmetry=BREATHING, prestress=releases["linear"], quiet=True)
    folder = ps.save(tmp_path / "modes", bending=modes)

    def no_release(*args, **kwargs):
        raise AssertionError("the model was released again")

    with monkeypatch.context() as patch:
        patch.setattr(kinds, "prestress_from_record", no_release)
        run = ps.load(folder, quiet=True)
    assert run.names == ["bending_prestress", "bending"]
    assert run["bending"].prestress is run["bending_prestress"]
    assert run["bending"].residuals.max() < 1e-10

    path = ps.save(tmp_path / "stiffer", linear=releases["linear"]) / runs.MANIFEST
    manifest = json.loads(path.read_text(encoding="utf-8"))
    material = next(iter(manifest["structure"]["materials"].values()))
    material["stiffness"] = (np.asarray(material["stiffness"]) * 1.01).tolist()
    path.write_text(json.dumps(manifest), encoding="utf-8")
    with pytest.warns(SimulationWarning, match="not in equilibrium"):
        ps.load(path.parent, quiet=True)


@pytest.mark.slow
def test_a_stiffened_release_loads_back_in_equilibrium(plate, tmp_path):
    """As the releases above, a stiffened one (2 s): checked with the geometric stiffness of its own stress."""
    run = assert_loads_back({"stiffened": mechanics.release(plate, quiet=True, stiffen=True)}, tmp_path / "stiffened")
    assert "stiffened" in run["stiffened"].info


def test_a_thermal_release_keeps_its_stress_and_says_it_is_not_checked(tmp_path):
    from ngsolve import x, y
    from small_models import COLUMN, COLUMN_G, beam_column

    model, _, _ = beam_column(10e6, maxh=0.2)
    heated = mechanics.release(model, temperature=COLUMN_G * y * (x * x - COLUMN["length"] ** 2 / 4), quiet=True)
    run = ps.load(ps.save(tmp_path / "heated", heated=heated), quiet=True)
    assert run.checks["heated"].startswith("not checked: made with a temperature field")
    point = (2.5, 0.05, 0.05)
    assert run["heated"].stress_at(point) == pytest.approx(heated.stress_at(point), rel=1e-12)


def test_materials_keep_their_piezoelectric_constants_and_alpha():
    """Once saved without them: a LiNbO3 run loaded as not piezoelectric, its electrostatics on the optical ε, and
    a cooldown without α(T). The known α(T) are kept by name, any other as samples."""
    from phofo_sim.materials import Isotropic, LithiumNiobate, Silicon, electrode_metal, silicon_expansions
    from phofo_sim.physics.mechanics.cooldown import SampledExpansion, known_expansion

    def through_json(material):
        return runs._material(runs.decode(json.loads(json.dumps(runs.encode(runs._material_record(material))))))

    crystal = LithiumNiobate()
    again = through_json(crystal)
    for name in ("piezoelectric", "dielectric", "electro_optic", "stiffness"):
        assert np.array_equal(getattr(again, name), getattr(crystal, name)), name
    assert again.thermal_expansion is None and crystal.thermal_expansion is None
    assert through_json(Silicon()).thermal_expansion is known_expansion("Si")
    assert through_json(electrode_metal("Al")).thermal_expansion is known_expansion("Al")
    made_up = Isotropic("made up", E=70e9, nu=0.3, rho=2700, thermal_expansion=lambda T: 1.5 * silicon_expansions(T))
    sampled = through_json(made_up).thermal_expansion
    assert isinstance(sampled, SampledExpansion)
    T = np.geomspace(4.0, 293.15, 50)
    assert sampled(T) == pytest.approx(made_up.thermal_expansion(T), rel=1e-3, abs=1e-12)
    old = runs._material_record(Silicon())
    for name in ("piezoelectric", "dielectric", "electro_optic", "thermal_expansion"):
        del old[name]
    assert runs._material(old).thermal_expansion is None  # a run saved before they were kept


def test_cooldown_releases_and_modes_on_their_shape_load_back(tmp_path):
    """Once: a cooldown release did not load (its materials had lost α(T)), and modes solved inside
    ``Release.shape()`` were checked against the drawn mesh, and failed. α(T) kept as samples: checked to
    SAMPLED_RELOAD_LIMIT. A run folder whose materials lack α(T) (saved before it was kept) loads, with a warning,
    and the release is not checked."""
    from small_models import block_eighth

    from phofo_sim.materials import Isotropic, electrode_metal, silicon_expansions

    model = block_eighth((1.0, 0.6, 0.4), electrode_metal("Al"), region="al")
    released = mechanics.release(model, order=2, cooldown=mechanics.Cooldown(to=4.0), quiet=True)
    symmetric = {"x": "symmetric", "y": "symmetric", "z": "symmetric"}
    with released.shape():
        shrunk = mechanics.solve(model, near=1e9, n_modes=2, symmetry=symmetric, order=2, quiet=True)
    run = ps.load(ps.save(tmp_path / "cold", cold=released, shrunk=shrunk), quiet=True)
    assert run.checks["cold"].startswith("equilibrium on the rebuilt model"), run.checks["cold"]
    assert run.checks["shrunk"].endswith("on the released shape") and "NOT" not in run.checks["shrunk"]
    point = (0.5, 0.3, 0.2)
    assert run["cold"].stress_at(point) == pytest.approx(released.stress_at(point), rel=1e-12, abs=1e-3)

    layer = Isotropic("layer", E=70e9, nu=0.3, rho=2700, thermal_expansion=lambda T: silicon_expansions(T) + 3e-6)
    model = block_eighth((1.0, 0.6, 0.4), layer, region="layer")
    released = mechanics.release(model, order=2, cooldown=mechanics.Cooldown(to=4.0), quiet=True)
    folder = ps.save(tmp_path / "made_up", cold=released)
    run = ps.load(folder, quiet=True)
    assert "from its samples" in run.checks["cold"] and "NOT" not in run.checks["cold"], run.checks["cold"]
    path = folder / runs.MANIFEST
    manifest = json.loads(path.read_text(encoding="utf-8"))
    del manifest["structure"]["materials"]["layer"]["thermal_expansion"]
    path.write_text(json.dumps(manifest), encoding="utf-8")
    with pytest.warns(SimulationWarning, match="have no α"):
        run = ps.load(folder, quiet=True)
    assert run.checks["cold"].startswith("NOT checked")
    assert np.array_equal(run["cold"].displacement.vec.FV().NumPy(), released.displacement.vec.FV().NumPy())


def test_piezoelectric_modes_keep_their_potential(tmp_path):
    """Once: a mode's potential was not saved, so g0 of reloaded modes had no electro-optic part. A coupled solve is
    checked on the coupled problem; a potential of piezo.potentials comes back on its own space."""
    from test_piezo import ELECTRODES, F0, FP, SYMMETRIC, plate

    from phofo_sim import piezo

    model = plate(True)
    coupled = mechanics.solve(model, near=FP, n_modes=1, symmetry=SYMMETRIC, order=2, quiet=True,
                              piezoelectric=ELECTRODES)  # fmt: skip
    afterwards = mechanics.solve(model, near=F0, n_modes=1, symmetry=SYMMETRIC, order=2, quiet=True)
    piezo.potentials(afterwards, ELECTRODES, quiet=True)
    run = ps.load(ps.save(tmp_path / "piezo", coupled=coupled, afterwards=afterwards), quiet=True)
    assert run.checks["coupled"].startswith("residuals up to") and "NOT" not in run.checks["coupled"]
    assert run["coupled"].residuals.max() < 1e-9
    point = model.mesh(0.1, 0.1, 0.3)
    for name, modes in (("coupled", coupled), ("afterwards", afterwards)):
        loaded = run[name][0]
        assert loaded.potential is not None, name
        assert loaded.potential(run.model.mesh(0.1, 0.1, 0.3)) == pytest.approx(modes[0].potential(point), rel=1e-12)
    assert run.model.materials["plate"].is_piezoelectric


# ------------------------------------------------------------------------------------------------------ films


def test_a_film_run_keeps_its_face_and_its_releases_and_modes(tmp_path):
    """A run on a film (mechanics.film): its mesh, curved again on load with the face it was meshed from (here a
    quarter of an annulus: curved edges), its releases checked by their equations, and its modes solved on the
    nonlinear release by their residuals, with that release."""
    from netgen.occ import WorkPlane
    from ngsolve import CF, Integrate

    from phofo_sim.materials import Isotropic
    from phofo_sim.physics.mechanics import film

    annulus = (WorkPlane().Circle(10.0).Face() - WorkPlane().Circle(4.0).Face()) * film_quarter(10.0)
    film.name_mirror_edges(annulus, ("x", "y"))
    for edge in annulus.edges:
        if not edge.name:
            edge.name = "outer" if max(np.hypot(v.p[0], v.p[1]) for v in edge.vertices) > 9.9 else "free"
    nitride = Isotropic("SiN", n=2.0, E=250e9, nu=0.23, rho=2800.0, film_stress=1e9)
    sheet = film.from_face(annulus, nitride, 0.1, mirrors=("x", "y"), size=1.0)
    linear = film.release(sheet, nonlinear=False, quiet=True)
    nonlinear = film.release(sheet, quiet=True)
    modes = film.solve(sheet, near=20e6, n_modes=2, symmetry={"x": "symmetric", "y": "symmetric"},
                       prestress=nonlinear, quiet=True)  # fmt: skip
    run = ps.load(ps.save(tmp_path / "annulus", linear=linear, nonlinear=nonlinear, modes=modes), quiet=True)
    loaded = run.model
    assert loaded.face is not None and loaded.curve == 3 and loaded.mirrors == ("x", "y")
    assert Integrate(CF(1), loaded.mesh) == pytest.approx(Integrate(CF(1), sheet.mesh), rel=1e-12)  # curved again
    for name in ("linear", "nonlinear"):
        assert run.checks[name].startswith("equilibrium on the reloaded film"), run.checks[name]
        assert run[name].stress_at((7.0, 1.0)) == pytest.approx(locals()[name].stress_at((7.0, 1.0)), rel=1e-10)
    assert run["modes"].prestress is run["nonlinear"]
    assert np.allclose(run["modes"].frequencies, modes.frequencies, rtol=1e-14)
    assert run.checks["modes"].startswith("residuals reloaded") and "NOT" not in run.checks["modes"]


def film_quarter(radius):
    """The quarter x, y > 0 of the plane, as a square face to cut an outline with."""
    from netgen.occ import Rectangle

    return Rectangle(radius, radius).Face()


# ------------------------------------------------------------------------------------------- heat and tables


def test_a_temperature_field_and_a_photothermal_table_save_and_load(tmp_path):
    """The heated bar's temperature rise (not checkable without its heat source, and said so) and its photothermal
    table: back as they were."""
    from phofo_sim import thermal
    from phofo_sim.benchmarks import heated_bar
    from phofo_sim.physics.optomechanics.photothermal import photothermal

    model = heated_bar.build_model(0.25, 2)
    source = thermal.uniform(model, ["si"])
    heating = thermal.heat(model, source, 2e-5, quiet=True)
    modes = mechanics.solve(model, near=1.5e9, n_modes=1, symmetry=BREATHING, order=2, q_min=0, quiet=True)
    table = photothermal(model, source, modes)
    run = ps.load(ps.save(tmp_path / "heat", state=heating.state, modes=modes, forces=table), quiet=True)
    assert np.array_equal(run["state"].rise.vec.FV().NumPy(), heating.state.rise.vec.FV().NumPy())
    assert run.checks["state"].startswith("not checked: a run does not keep its heat source")
    assert run["forces"].rows == table.rows and run["forces"].source.label == table.source.label
    assert run["forces"].table() == table.table()


# builders whose structures carry the recipe of another, which calls them
RECIPE_OF_ANOTHER = {"snowflake.waveguide_cell": "snowflake.unit_cell"}


def test_every_builder_is_registered_under_the_name_its_recipe_gives():
    """ps.load builds a saved structure again from its recipe through geom.registry: each public function of a
    builder module that returns a Structure is registered as "<module>.<function>", and each design class it takes
    under its class name. A builder that wrote its name in a recipe but was not registered would be saved as a
    structure that no builder made (its geometry as a BREP file, without selectors and ports), silently."""
    import inspect
    import re
    from pathlib import Path

    from phofo_sim import geom
    from phofo_sim.geom import registry

    for module_name in geom.__all__:
        module = getattr(geom, module_name)
        for name in getattr(module, "__all__", []):
            function = getattr(module, name)
            if inspect.isfunction(function) and inspect.signature(function).return_annotation == "Structure":
                if f"{module_name}.{name}" in RECIPE_OF_ANOTHER:
                    assert RECIPE_OF_ANOTHER[f"{module_name}.{name}"] in registry.BUILDERS
                else:
                    assert registry.BUILDERS.get(f"{module_name}.{name}") is function, f"{module_name}.{name}"
    for name, function in registry.BUILDERS.items():
        assert function.__module__ == f"phofo_sim.geom.{name.split('.')[0]}"
    expected = {"ChanDesign", "HoleList", "SlicedDesign", "CorrugatedDesign", "SnowflakeCrystal", "CHoleCavity"}
    assert expected | {"Disk", "PedestalDisk", "SlabDesign"} <= set(registry.DESIGNS)
    from phofo_sim.geom import nanobeam

    cell = nanobeam.unit_cell(nanobeam.published("Chan2012"), "defect")
    assert registry.structure_from(cell.recipe).recipe == cell.recipe
    named = set()
    for source in (Path(ps.__file__).parent / "geom").glob("*.py"):
        named |= set(re.findall(r'"builder": "([a-z_]+\.[a-z_]+)"', source.read_text(encoding="utf-8")))
    assert len(named) >= 10 and named <= set(runs._builders())
