"""Prestressed mechanics: the film stress of a material, its release (mechanics.release), the modes of the released
structure (mechanics.solve with prestress=) and their dissipation dilution.

The model is a silicon nitride string, 10 µm x 200 nm x 100 nm, doubly clamped, of which one octant is meshed
(about 300 elements). Its exact answers: the released stress σ (1 − ν) along it and none across, and the modes of an
Euler-Bernoulli beam under tension and its dilution, both exact (phofo_sim/benchmarks/stressed_beam.py: the usual
closed form for the dilution is 8% off for this string, λ = 0.05).
"""

import sys

import numpy as np
import pytest
from small_models import COLUMN, COLUMN_E, COLUMN_G, STRING, beam_column
from small_models import NITRIDE_E as E
from small_models import NITRIDE_FILM as FILM
from small_models import NITRIDE_NU as NU
from small_models import NITRIDE_RHO as RHO
from small_models import STRING_LENGTH as LENGTH
from small_models import STRING_THICKNESS as THICKNESS
from small_models import STRING_WIDTH as WIDTH

import phofo_sim as ps
from phofo_sim import mechanics
from phofo_sim.benchmarks import stressed_beam
from phofo_sim.geom import primitives as P
from phofo_sim.linalg.pardiso import mkl_available
from phofo_sim.materials import Isotropic, film_stress_voigt
from phofo_sim.messages import SimulationWarning

ORDER = 2
OUT_OF_PLANE = {"x": "symmetric", "y": "symmetric", "z": "antisymmetric"}  # the odd flexural modes that move in z
MIDDLE = (0.5, 0.02, 0.01)  # a point near the middle of the string


def beam(mirrors, clamped_at, length, film_stress=FILM, maxh=0.1):
    """A straight beam of the string's cross-section, cut by the mirror planes given, as a Model: from x = 0 to
    length, clamped ("outer") on the faces x = clamped_at, free on every other outside face; maxh: element size (µm)."""
    from netgen.occ import OCCGeometry
    from ngsolve import Mesh

    shape = P.box((0, 0, 0), (length, WIDTH / 2, THICKNESS / 2)).mat("sin")
    P.name_outside_faces(shape, mirrors=mirrors)
    for face in shape.faces:
        if (face.name or "").startswith("sym_"):
            continue
        face.name = "outer" if any(P.on_plane(face, 0, value) for value in clamped_at) else "free"
    mesh = Mesh(OCCGeometry(shape).GenerateMesh(maxh=maxh))
    nitride = Isotropic("SiN", n=2.0, E=E, nu=NU, rho=RHO, film_stress=film_stress)
    return ps.Model.from_mesh(mesh, {"sin": nitride}, mirrors=mirrors, nominal={"mechanics": 30e6})


@pytest.fixture(scope="module")
def string():
    """One octant of the doubly clamped string, and its release: (model, released)."""
    model = beam(("x", "y", "z"), clamped_at=[LENGTH / 2], length=LENGTH / 2)
    return model, mechanics.release(model, order=ORDER, quiet=True)


# ------------------------------------------------------------------------------------------------- the film stress


def test_a_film_stress_is_biaxial_a_voigt_vector_or_a_function_of_z():
    assert np.array_equal(film_stress_voigt(1.1e9), [1.1e9, 1.1e9, 0, 0, 0, 0])
    assert np.array_equal(film_stress_voigt((1e9, 2e9, 0, 0, 0, 3e8)), [1e9, 2e9, 0, 0, 0, 3e8])
    assert film_stress_voigt(lambda z: 1e9 + 2e9 * z)(0.1) == (1.2e9, 1.2e9, 0.0, 0.0, 0.0, 0.0)
    assert film_stress_voigt(None) is None
    with pytest.raises(ValueError, match="one number .* or a Voigt 6-vector"):
        film_stress_voigt((1e9, 1e9, 0))
    nitride = Isotropic("SiN", E=E, nu=NU, rho=RHO, film_stress=FILM)
    assert [c.value for c in nitride.constants if c.name == "film stress before release"] == [FILM]


# ------------------------------------------------------------------------------------------------- the release


def test_a_released_string_keeps_its_stress_along_it_and_loses_it_across(string):
    """σ_xx = σ (1 − ν) in the middle of the string, where every other component is zero. A film stress written as a
    function of z, constant here, gives the stress of the number."""
    model, released = string
    stress = released.stress_at(MIDDLE)
    assert stress[0] == pytest.approx(FILM * (1 - NU), rel=3e-3)  # the clamped ends raise it by 0.15%
    assert np.abs(stress[1:]).max() < 1e-6 * FILM
    assert released.info["residual"] < 1e-8
    assert 0 < released.largest_displacement < 1e-3  # under a nanometre: the string narrows and thins
    assert "mean, after" in released.table()
    model.materials["sin"].film_stress = film_stress_voigt(lambda z: FILM + 0 * z)
    try:
        again = mechanics.release(model, order=ORDER, quiet=True)
    finally:
        model.materials["sin"].film_stress = film_stress_voigt(FILM)
    assert again.stress_at(MIDDLE) == pytest.approx(released.stress_at(MIDDLE), rel=1e-9, abs=1.0)


def test_a_scaled_release_is_the_release_of_a_scaled_film_stress(string):
    """The release is linear: Release.scaled(f) is the release from f times the film stress, and the modes on it
    are those on that release; a saved run keeps the factor."""
    model, released = string
    half = released.scaled(0.5)
    model.materials["sin"].film_stress = film_stress_voigt(FILM / 2)
    try:
        again = mechanics.release(model, order=ORDER, quiet=True)
    finally:
        model.materials["sin"].film_stress = film_stress_voigt(FILM)
    assert half.stress_at(MIDDLE) == pytest.approx(again.stress_at(MIDDLE), rel=1e-9, abs=1.0)
    assert half.largest_displacement == pytest.approx(again.largest_displacement, rel=1e-9)
    assert half.scale == 0.5 and half.scaled(4).scale == 2.0
    assert released.stress_at(MIDDLE)[0] == pytest.approx(FILM * (1 - NU), rel=3e-3)  # the original is untouched
    on_half, on_again = (
        mechanics.solve(model, near=30e6, n_modes=1, symmetry=OUT_OF_PLANE, prestress=p, quiet=True)
        for p in (half, again)
    )
    assert on_half[0].frequency.real == pytest.approx(on_again[0].frequency.real, rel=1e-9)
    assert "scaled × 0.5" in half.table()
    from phofo_sim.physics.mechanics.records import prestress_from_record, prestress_record

    record = prestress_record(half)
    assert record == {"release": {"order": ORDER, "scale": 0.5}}
    assert prestress_from_record(model, record).stress_at(MIDDLE) == pytest.approx(
        half.stress_at(MIDDLE), rel=1e-9, abs=1.0
    )


def test_a_release_and_a_prestress_are_checked(string):
    """A release needs a film stress and something that holds the model; a prestress must be of this model and six
    Voigt values. Under 2 GPa of compression the string is far beyond its buckling stress: ω² < 0, and a warning
    says so."""
    without = beam(("x", "y", "z"), clamped_at=[LENGTH / 2], length=LENGTH / 2, film_stress=None)
    with pytest.raises(ValueError, match="has a film stress"):
        mechanics.release(without, quiet=True)
    loose = beam(("y", "z"), clamped_at=[], length=1.0)  # free at both ends: it can slide along x
    with pytest.raises(ValueError, match="Nothing holds this model in place"):
        mechanics.release(loose, quiet=True)
    model, released = string
    other = beam(("x", "y", "z"), clamped_at=[LENGTH / 2], length=LENGTH / 2)
    with pytest.raises(ValueError, match="made on another model"):
        mechanics.solve(other, near=20e6, symmetry=OUT_OF_PLANE, prestress=released, quiet=True)
    with pytest.raises(ValueError, match="six Voigt values"):
        mechanics.solve(model, near=20e6, symmetry=OUT_OF_PLANE, prestress=1e9, quiet=True)
    with pytest.warns(SimulationWarning, match="negative eigenvalue"):
        mechanics.solve(model, near=1e6, n_modes=2, symmetry=OUT_OF_PLANE, order=ORDER, prestress=(-2e9, 0, 0, 0, 0, 0),
                        q_min=0, quiet=True)  # fmt: skip


# ------------------------------------------------------------------------------------------------- prestressed modes


def test_the_modes_of_a_released_string_are_those_of_a_beam_under_tension(string):
    """The frequencies and the dissipation dilution of the first two odd flexural modes, against the exact
    Euler-Bernoulli beam under the released stress: 0.03% and 0.3% apart, from shear and the solid clamp."""
    model, released = string
    stress = released.stress_at(MIDDLE)[0]
    modes = mechanics.solve(
        model, near=20e6, n_modes=3, symmetry=OUT_OF_PLANE, order=ORDER, prestress=released, q_min=0, quiet=True
    )
    for mode, n in zip(modes, (1, 3)):
        assert mode.frequency.real == pytest.approx(stressed_beam.frequency(n, stress, **STRING), rel=1e-3)
        assert mode.diagnostics["dilution"] == pytest.approx(stressed_beam.dilution(n, stress, **STRING), rel=1e-2)
    assert "dilution" in modes.table()
    assert modes.prestress is released and modes[:1].prestress is released
    assert modes.parameters["prestress"] == {"release": {"order": ORDER}}
    # the same stress given as a uniform one: the release differs from it only near the clamps
    uniform = mechanics.solve(
        model,
        near=20e6,
        n_modes=3,
        symmetry=OUT_OF_PLANE,
        order=ORDER,
        prestress=(stress, 0, 0, 0, 0, 0),
        q_min=0,
        quiet=True,
    )
    assert uniform.frequencies.real[:2] == pytest.approx(modes.frequencies.real[:2], rel=1e-3)
    # without the stress the string is a beam: its first mode is far below
    plain = mechanics.solve(model, near=5e6, n_modes=3, symmetry=OUT_OF_PLANE, order=ORDER, q_min=0, quiet=True)
    assert plain[0].frequency.real < 0.4 * modes[0].frequency.real
    assert "dilution" not in plain[0].diagnostics


def test_a_cantilever_does_not_feel_the_film_stress():
    """A beam clamped at one end relaxes all of its stress, so its modes are those without stress. With the stress
    of the film itself, which is not in equilibrium on the free surfaces, they would be several times higher."""
    model = beam(("y", "z"), clamped_at=[0.0], length=LENGTH / 2)
    released = mechanics.release(model, order=ORDER, quiet=True)
    assert np.abs(released.stress_at((2.5, 0.02, 0.01))).max() < 1e-6 * FILM
    options = dict(near=1e6, n_modes=2, symmetry={"y": "symmetric", "z": "antisymmetric"}, order=ORDER, q_min=0)
    plain = mechanics.solve(model, quiet=True, **options)
    relaxed = mechanics.solve(model, prestress=released, quiet=True, **options)
    of_the_film = mechanics.solve(model, prestress=(FILM, FILM, 0, 0, 0, 0), quiet=True, **options)
    assert relaxed.frequencies.real == pytest.approx(plain.frequencies.real, rel=1e-4)
    assert relaxed[0].diagnostics["dilution"] == pytest.approx(1.0, abs=1e-3)
    assert of_the_film[0].frequency.real > 3 * plain[0].frequency.real


# ------------------------------------------------------------------------------------------------- stiffened release

# The beam-column (small_models.beam_column): bent by a temperature, under a film stress along it.


def column_stress(kl):
    """The film stress (Pa) that puts k L = kl on the beam-column; negative kl: compression."""
    return np.sign(kl) * (kl / COLUMN["length"]) ** 2 * COLUMN_E * COLUMN["width"] ** 2 / 12


@pytest.mark.slow  # 4 s each: the default run keeps the nonlinear release below buckling, the same beam-column
@pytest.mark.parametrize("kl", [8.0, -4.0])  # pulled; pushed at 41% of its Euler load (kL = 2π)
def test_a_stiffened_release_bends_a_beam_column_as_its_exact_deflection(kl):
    """Pulled, the beam bends 0.39 times as far as the linear release says; pushed, 1.67 times. The stiffened release
    gets that ratio to 0.4%. The linear release is 0.2% stiffer than beam theory (the clamp holds the cross-section;
    shear deformation, +0.5% by Timoshenko, takes part of that back), and the ratio differs from beam theory's by
    0.4% (pulled) and 0.3% (pushed), 0.09% and 0.07% at twice the length: terms of order (w/L)² that beam theory
    leaves out, not an error of the release."""
    from ngsolve import x, y

    model, exact, exact_linear = beam_column(column_stress(kl))
    heating = COLUMN_G * y * (x * x - COLUMN["length"] ** 2 / 4)
    linear_release = mechanics.release(model, order=ORDER, temperature=heating, quiet=True)
    stiffened = mechanics.release(model, order=ORDER, temperature=heating, quiet=True, stiffen=True)
    centre = (0.0, 0.0, COLUMN["thickness"] / 4)
    w_linear, w_stiffened = linear_release.displacement_at(centre)[1], stiffened.displacement_at(centre)[1]
    assert w_linear == pytest.approx(exact_linear, rel=4e-3)
    assert w_stiffened == pytest.approx(exact, rel=8e-3)
    assert w_stiffened / w_linear == pytest.approx(exact / exact_linear, rel=6e-3)
    assert stiffened.info["stiffened"]["passes"] <= 4 and not stiffened.info["stiffened"]["buckles"]
    assert "stiffened by its own stress" in stiffened.table()
    with pytest.raises(ValueError, match="cannot be scaled"):
        stiffened.scaled(0.5)
    from phofo_sim.physics.mechanics.records import prestress_record

    assert prestress_record(stiffened)["release"]["stiffen"] is True


@pytest.mark.slow  # 4 s
def test_a_stiffened_release_beyond_buckling_warns():
    """Pushed beyond its Euler load the fixed point is the unstable equilibrium: it bends the wrong way, and the
    release warns that it buckles."""
    model, _, _ = beam_column(column_stress(-1.1 * 2 * np.pi))
    with pytest.warns(SimulationWarning, match="stiffened release buckles"):
        stiffened = mechanics.release(model, order=ORDER, quiet=True, stiffen=True)
    assert stiffened.info["stiffened"]["buckles"]


# ------------------------------------------------------------------------------------------------- nonlinear release


def test_a_nonlinear_release_below_buckling_bends_a_beam_column_as_its_exact_deflection():
    """Below buckling and with small deflections the nonlinear release is the stiffened one: pushed at 41% of its
    Euler load, the beam-column bends as the exact deflection, to the stiffened release's accuracy, with Newton
    straight from the linear release."""
    from ngsolve import x, y

    model, exact, _ = beam_column(column_stress(-4.0), maxh=0.2)  # 0.09% off; 0.12% at 0.1, five times longer
    heating = COLUMN_G * y * (x * x - COLUMN["length"] ** 2 / 4)
    released = mechanics.release(model, order=ORDER, temperature=heating, quiet=True, nonlinear=True)
    assert released.displacement_at((0.0, 0.0, COLUMN["thickness"] / 4))[1] == pytest.approx(exact, rel=8e-3)
    assert released.info["load_steps"] == [1.0] and len(released.info["newton"]) <= 4
    assert released.info["stable"] and not released.info["imperfection"]
    assert released.info["negative_eigenvalues"] == (0 if MKL else None)
    assert "geometrically nonlinear" in released.table()
    with pytest.raises(ValueError, match="cannot be scaled"):
        released.scaled(0.5)
    from phofo_sim.physics.mechanics.records import prestress_record

    assert prestress_record(released)["release"]["nonlinear"] is True


MKL = mkl_available()  # then the release counts the negative eigenvalues of its tangent
EULER_STRESS = np.pi**2 * COLUMN_E * COLUMN["width"] ** 2 / (3 * COLUMN["length"] ** 2)  # clamped: 210.6 MPa


def assert_euler_post_buckling(released, seed):
    """The beam-column pushed at 1.5 times its Euler stress bows out by (2L/π) √((|σ0| - σ_cr)/E) at its centre, the
    stress along its axis falls back to the Euler stress, and the shape is stable."""
    length = COLUMN["length"]
    bow = released.displacement_at((0.0, 0.0, COLUMN["thickness"] / 4))[1] + seed
    assert abs(bow) == pytest.approx(2 * length / np.pi * np.sqrt(0.5 * EULER_STRESS / COLUMN_E), rel=0.02)
    assert released.stress_at((2.5, 0.0, 0.05))[0] == pytest.approx(-EULER_STRESS, rel=0.02)
    assert released.info["stable"] and len(released.info["load_steps"]) > 1
    assert released.info["negative_eigenvalues"] == (0 if MKL else None)


def imperfect(seed):
    """An imperfection of `seed` µm at the centre of the beam-column, in the shape of its buckling mode."""
    from ngsolve import CF, cos, x

    return (CF(0.0), seed * (1 + cos(2 * np.pi * x / COLUMN["length"])) / 2, CF(0.0))


@pytest.mark.slow
def test_a_nonlinear_release_past_buckling_bows_a_beam_as_euler_post_buckling():
    """Pushed at 1.5 times its Euler stress, from a 4 nm imperfection, the beam bows out as Euler's post-buckling
    (to 1.5%; 5% at 1.2 times, where the imperfection weighs more), and the stress along its axis falls back to the
    Euler stress (to 1.3%). The shape is stable. About 15 s."""
    model, _, _ = beam_column(-1.5 * EULER_STRESS)
    released = mechanics.release(model, order=ORDER, quiet=True, nonlinear=True, imperfection=imperfect(0.004))
    assert_euler_post_buckling(released, 0.004)
    assert released.info["imperfection"]


@pytest.mark.slow
@pytest.mark.parametrize("failing", ["_arc_length", "_past_onset"])
def test_the_load_ramp_takes_over_past_buckling(failing, monkeypatch):
    """The fallbacks of the nonlinear release past buckling end on the same shape: the load ramp on from the onset
    when the arc-length continuation fails, and the ramp from zero when the start at the onset does."""
    nonlinear = sys.modules["phofo_sim.physics.mechanics.nonlinear"]

    monkeypatch.setattr(nonlinear, failing, lambda *arguments: None)
    model, _, _ = beam_column(-1.5 * EULER_STRESS)
    released = mechanics.release(model, order=ORDER, quiet=True, nonlinear=True, imperfection=imperfect(0.004))
    assert_euler_post_buckling(released, 0.004)


@pytest.mark.slow
def test_a_failed_last_arc_length_step_is_taken_again_from_where_it_started(monkeypatch):
    """Newton failing on the last arc-length step, the one onto the full load, after it has moved the shape: the
    continuation goes back to the shape it held and takes a shorter step, and ends on the same buckle without the
    load ramp."""
    nonlinear = sys.modules["phofo_sim.physics.mechanics.nonlinear"]
    newton_steps, failed = nonlinear._newton_steps, []

    def fail_once(form, displacement, free, backend, newton, *tolerance):
        if not failed and sys._getframe(1).f_code.co_name == "_arc_length":
            failed.append(True)
            displacement.vec.FV().NumPy()[free] *= -3.0  # as a Newton that went astray leaves it
            newton.append(1.0)
            return False
        return newton_steps(form, displacement, free, backend, newton, *tolerance)

    def no_ramp(*arguments, **keywords):
        raise AssertionError("the load ramp took over")

    monkeypatch.setattr(nonlinear, "_newton_steps", fail_once)
    monkeypatch.setattr(nonlinear, "_ramp", no_ramp)
    model, _, _ = beam_column(-1.5 * EULER_STRESS)
    released = mechanics.release(model, order=ORDER, quiet=True, nonlinear=True, imperfection=imperfect(0.004))
    assert failed
    assert_euler_post_buckling(released, 0.004)


@pytest.mark.slow
def test_a_straight_beam_past_buckling_has_one_negative_eigenvalue(monkeypatch):
    """Left on its straight shape at 1.5 times its Euler stress (every way to the buckled shape taken away), the
    perfect beam-column is unstable, and the release says so: one negative eigenvalue of its tangent, counted by
    PARDISO (the next mode in its class, symmetric in x, buckles at 4 times the Euler stress)."""
    nonlinear = sys.modules["phofo_sim.physics.mechanics.nonlinear"]

    monkeypatch.setattr(nonlinear, "_past_onset", lambda *arguments: None)
    monkeypatch.setattr(nonlinear, "_ramp", lambda *arguments, **keywords: [1.0])
    model, _, _ = beam_column(-1.5 * EULER_STRESS)
    with pytest.warns(SimulationWarning, match="ends on an unstable shape"):
        released = mechanics.release(model, order=ORDER, quiet=True, nonlinear=True)
    assert not released.info["stable"] and min(released.info["lowest"]) < 0
    if MKL:
        assert released.info["negative_eigenvalues"] == 1


# ------------------------------------------------------------------------------------------------- the PML share


def test_the_pml_share_of_every_prestressed_mode_is_measured_with_the_pml_on_the_mesh():
    """The dilution of a mode is integrated without the PML on the mesh (it stretches gradients). It left the mesh
    that way, so the modes after the first of a class had their share in the PML measured without it: a third to a
    half of the share measured with it."""
    import dataclasses

    from conftest import BREATHING, three_holes

    from phofo_sim.benchmarks import chan2012
    from phofo_sim.geom import nanobeam
    from phofo_sim.physics.problem import apply_pml
    from phofo_sim.solve.eigen.modes import pml_share

    structure = nanobeam.cavity(three_holes(), material=chan2012.chan_silicon())
    structure = dataclasses.replace(structure, pml=dataclasses.replace(structure.pml, mechanical_strength=2.0))
    model = structure.mesh("smoke", quiet=True)
    modes = mechanics.solve(
        model,
        window=(3.0e9, 4.5e9),
        n_modes=2,
        symmetry=BREATHING,
        q_min=0,
        prestress=[100e6, 0, 0, 0, 0, 0],
        quiet=True,
    )
    assert len(modes) >= 2
    for mode in modes:
        apply_pml(model.mesh, model.pml("mechanics"))
        assert mode.pml_share == pytest.approx(pml_share(model, "mechanics", mode.field), rel=1e-9)
