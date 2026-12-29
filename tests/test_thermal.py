"""Heat (physics/thermal) and thermal stress (mechanics.release with temperature=), against exact answers.

The heated bar (benchmarks.heated_bar) is in test_benchmarks.py. Here:
* a box with a uniform temperature rise: free, it expands as α ΔT r with no stress; clamped, it carries
  σ = -C : (α ΔT I). Both exact in the element space, with the anisotropic stiffness of silicon.
* a doubly clamped string cooled by ΔT carries σ_xx = -E α ΔT, and its modes are those of the beam under that
  tension (benchmarks.stressed_beam), as for a released film (test_prestress.py).
* a heated bar released: compressed along its axis, and the thermal release is marked as such.
* the heated bar with an optical source: E = cos(πx/L) ŷ in the bar absorbs as cos², whose temperature is exact in
  1D; the thermo-optic shift is then -ω (dn/dT / n) R_th; the same absorption on the bar's sides heats it nearly
  alike.
"""

import numpy as np
import pytest
from small_models import optical_field

import phofo_sim as ps
from phofo_sim import mechanics, thermal
from phofo_sim.benchmarks import heated_bar, stressed_beam
from phofo_sim.geom import primitives as P
from phofo_sim.materials import Isotropic, Silicon, ThermalConstants

DELTA_T = 10.0  # K
BOX = (0.4, 0.3, 0.2)  # µm, the octant


def box_model(far_faces):
    """The octant of a silicon box with mirror planes x, y, z = 0; the far faces "free" or "outer" (clamped)."""
    from netgen.occ import OCCGeometry
    from ngsolve import Mesh

    shape = P.box((0, 0, 0), BOX).mat("si")
    P.name_outside_faces(shape, mirrors=("x", "y", "z"), free=far_faces)
    mesh = Mesh(OCCGeometry(shape).GenerateMesh(maxh=0.1))
    return ps.Model.from_mesh(mesh, {"si": Silicon()}, mirrors=("x", "y", "z"), nominal={"mechanics": 10e9})


def test_a_free_box_expands_by_alpha_delta_t_without_stress_and_a_clamped_one_carries_minus_c_alpha_delta_t():
    model = box_model("free")
    released = mechanics.release(model, order=2, temperature=DELTA_T, quiet=True)
    alpha = model.materials["si"].thermal.expansion
    point = (0.3, 0.2, 0.1)
    assert released.displacement_at(point) == pytest.approx(alpha * DELTA_T * np.array(point), rel=1e-9)
    assert np.abs(released.stress_at(point)).max() < 1e-6 * 166e9 * alpha * DELTA_T
    assert "thermal stress" in released.table()
    model = box_model("outer")
    released = mechanics.release(model, order=2, temperature=DELTA_T, quiet=True)
    silicon = model.materials["si"]
    expected = -silicon.thermal.expansion * DELTA_T * (silicon.stiffness @ [1, 1, 1, 0, 0, 0])
    assert expected[:3] == pytest.approx([expected[0]] * 3) and expected[0] < 0  # compressive, the same each way
    assert released.stress_at((0.2, 0.15, 0.1)) == pytest.approx(expected, abs=1e-9 * abs(expected[0]))
    assert released.largest_displacement < 1e-12


def test_a_release_on_a_prestress_releases_only_the_new_strain():
    """And a release for a temperature needs thermal constants."""
    model = box_model("free")
    plain = mechanics.release(model, order=2, temperature=DELTA_T, quiet=True)
    on_nothing = mechanics.release(model, order=2, temperature=DELTA_T, prestress=(0,) * 6, quiet=True)
    point = (0.3, 0.2, 0.1)
    assert on_nothing.displacement_at(point) == pytest.approx(plain.displacement_at(point), rel=1e-12)
    model.materials["si"] = Silicon(film_stress=1e8)
    film = mechanics.release(model, order=2, quiet=True)
    assert np.abs(film.displacement_at(point)).max() > 0
    nothing_new = mechanics.release(model, order=2, temperature=0.0, prestress=film, quiet=True)
    assert np.abs(nothing_new.displacement_at(point)).max() < 1e-12  # the film is not released a second time
    model.materials["si"] = Silicon(T=30)  # no thermal set below 250 K
    with pytest.raises(ValueError, match="thermal constants"):
        mechanics.release(model, temperature=DELTA_T, quiet=True)


def test_a_heated_solid_takes_its_expansion_from_its_curve_and_one_without_any_is_refused():
    """α(T) as a tensor: a clamped box carries -C : α ΔT, with α that of each axis; without an α the release raises
    (it gave no stress, silently)."""

    def alpha(T):
        return np.outer(np.ones_like(T), [1e-6, 2e-6, 3e-6, 0, 0, 0])

    model = box_model("outer")
    constants = dict(E=70e9, nu=0.3, rho=2700, thermal=ThermalConstants(1.0, 700.0))
    layer = model.materials["si"] = Isotropic("layer", thermal_expansion=alpha, **constants)
    released = mechanics.release(model, order=2, temperature=DELTA_T, quiet=True)
    expected = -DELTA_T * (layer.stiffness @ alpha(np.array([293.15]))[0])
    assert released.stress_at((0.2, 0.15, 0.1)) == pytest.approx(expected, abs=1e-9 * abs(expected[0]))
    model.materials["si"] = Isotropic("layer", **constants)
    with pytest.raises(ValueError, match="expansion of layer is not known"):
        mechanics.release(model, order=2, temperature=DELTA_T, quiet=True)


def test_along_a_curve_without_an_expansion_the_strain_is_that_of_the_materials_own_curve():
    """k follows a curve that gives no α: the strain is the integral of the material's α(T); without one, only what
    needs α raises."""
    from phofo_sim.physics.thermal.curves import ThermalCurve

    def constants(T):
        return ThermalConstants(1.0 + 0.01 * (T - 300), 700.0, temperature=T, curve=constants)

    solid = dict(E=70e9, nu=0.3, rho=2700, thermal=constants(300.0))
    curve = ThermalCurve(Isotropic("glass", thermal_expansion=lambda T: 1e-9 * T, **solid), 300.0, 400.0)
    assert curve.strain(360.0) == pytest.approx(1e-9 * (360.0**2 - 300.0**2) / 2, rel=1e-9)
    curve = ThermalCurve(Isotropic("glass", **solid), 300.0, 400.0)
    assert curve.k(350.0) == pytest.approx(1.5)
    with pytest.raises(ValueError, match="expansion of glass is not known"):
        curve.strain  # noqa: B018


# --------------------------------------------------------------------- a cooled string, as a beam under tension

LENGTH, WIDTH, THICKNESS = 10.0, 0.2, 0.1  # µm: the string of test_prestress.py
E, NU, RHO, ALPHA = 250e9, 0.23, 3100.0, 4e-6
COOLING = -1000.0  # K: σ_xx = -E α ΔT = 1 GPa of tension (the test is linear; the numbers only set the scale)
OUT_OF_PLANE = {"x": "symmetric", "y": "symmetric", "z": "antisymmetric"}


@pytest.fixture(scope="module")
def cooled_string():
    from netgen.occ import OCCGeometry
    from ngsolve import Mesh

    shape = P.box((0, 0, 0), (LENGTH / 2, WIDTH / 2, THICKNESS / 2)).mat("sin")
    P.name_outside_faces(shape, mirrors=("x", "y", "z"), outer={"x": LENGTH / 2}, free="free")
    mesh = Mesh(OCCGeometry(shape).GenerateMesh(maxh=0.1))
    nitride = Isotropic(
        "SiN", n=2.0, E=E, nu=NU, rho=RHO, thermal=ThermalConstants(20.0, 700.0, ALPHA, source="test values")
    )
    model = ps.Model.from_mesh(mesh, {"sin": nitride}, mirrors=("x", "y", "z"), nominal={"mechanics": 30e6})
    return model, mechanics.release(model, order=2, temperature=COOLING, quiet=True)


def test_a_cooled_clamped_string_carries_minus_e_alpha_delta_t_and_has_the_modes_of_a_beam_under_tension(
    cooled_string,
):
    model, released = cooled_string
    stress = released.stress_at((0.5, 0.02, 0.01))
    assert stress[0] == pytest.approx(-E * ALPHA * COOLING, rel=5e-3)  # the clamped ends raise it by 0.3%
    assert np.abs(stress[1:]).max() < 1e-3 * stress[0]  # uniaxial: free to contract across
    stress = stress[0]
    modes = mechanics.solve(
        model, near=20e6, n_modes=3, symmetry=OUT_OF_PLANE, order=2, prestress=released, q_min=0, quiet=True
    )
    beam = dict(length=LENGTH, thickness=THICKNESS, modulus=E, density=RHO)
    for mode, n in zip(modes, (1, 3)):
        assert mode.frequency.real == pytest.approx(stressed_beam.frequency(n, stress, **beam), rel=1e-3)
    assert modes.parameters["prestress"] == {"release": {"order": 2, "thermal": True}}


def test_a_heated_bar_clamped_at_its_ends_is_compressed():
    """A slender bar between clamps keeps its length: its axial stress is uniform, -E<100> α <T>, with <T> the mean
    temperature (R_th of a uniform source times the power), 2/3 of the peak."""
    model = heated_bar.build_model(0.25, 2)
    response = thermal.respond(model, thermal.uniform(model, ["si"]), quiet=True)
    power = 1e-3
    released = mechanics.release(model, order=2, temperature=response.static_temperature(power), quiet=True)
    silicon = model.materials["si"]
    c11, c12 = silicon.stiffness[0, 0], silicon.stiffness[0, 1]
    e100 = (c11 - c12) * (c11 + 2 * c12) / (c11 + c12)
    mean = power * response.thermal_resistance(0).real
    expected = -e100 * silicon.thermal.expansion * mean
    for x in (0.2, 0.8, 1.4):  # along the bar, away from the clamp at 2 µm
        assert released.stress_at((x, 0.05, 0.05))[0] == pytest.approx(expected, rel=0.05)


# --------------------------------------------------------------------------- heat sources from an optical field


def cos_squared_temperature(material, x):
    """T (K/W) of the full bar heated as cos²(π x / L), 1 W absorbed, T = 0 at the ends."""
    k = material.thermal.conductivity
    L, area = heated_bar.LENGTH * 1e-6, heated_bar.WIDTH * heated_bar.THICKNESS * 1e-12
    q0 = 2 / (area * L)  # q = q0 cos² = q0 (1 + cos(2πx/L)) / 2 integrates to 1 W
    x = np.asarray(x) * 1e-6
    return q0 * (L**2 / 4 - x**2) / (4 * k) + q0 * L**2 / (8 * np.pi**2 * k) * (np.cos(2 * np.pi * x / L) + 1)


@pytest.fixture(scope="module")
def bar_with_light():
    model = heated_bar.build_model(0.25, 3)
    mode = optical_field(model)
    return model, mode, thermal.respond(model, thermal.absorption(model, mode), order=3, quiet=True)


def test_absorption_of_an_optical_field_heats_as_its_energy_density(bar_with_light):
    """And the thermo-optic shift is dn/dT / n times the temperature weighted by the mode."""
    model, mode, response = bar_with_light
    silicon = model.materials["si"]
    for x in (0.0, 0.7, 1.5):
        assert response.at((x, 0.1, 0.1)).real == pytest.approx(cos_squared_temperature(silicon, x), rel=2e-4)
    shift = response.thermo_optic_shift(mode, response.temperature(0))  # rad/s per watt absorbed
    expected = -2 * np.pi * mode.frequency * silicon.thermal.dn_dT / np.sqrt(silicon.permittivity)
    assert shift / response.thermal_resistance(0) == pytest.approx(expected, rel=1e-9)
    assert shift.real < 0  # heating lowers the frequency


def test_the_thermo_optic_shift_beside_a_dispersive_metal_is_the_exact_one():
    """A layer of glass (0.3 µm, n = 1.5) on 0.15 µm of a Drude metal between two mirrors, with light along the layers:
    sin(nkx) in the glass, sinh in the metal, and the resonance n cot(nka) = -κ coth(κkb), κ = √-ε(ω). The shift of
    glass 1 K warmer is that of the root with ε following the frequency, as `optical_energy` has it; without the
    metal's dispersion it came out 17% too large."""
    from types import SimpleNamespace

    from netgen.occ import Glue, OCCGeometry
    from ngsolve import CF, GridFunction, HCurl, Mesh, sin, sinh, x
    from scipy.optimize import brentq

    from phofo_sim.units import optical_frequency

    glass, metal, index, dn_dT, plasma = 0.3, 0.15, 1.5, 1e-5, 12.6  # µm, µm, -, 1/K, ω_p / c in 1/µm

    def resonance(n):
        """The k (1/µm) of the mode with a quarter to half a wave in the glass."""

        def mismatch(k):
            kappa = np.sqrt((plasma / k) ** 2 - 1)
            return n / np.tan(n * k * glass) + kappa / np.tanh(kappa * k * metal)

        return brentq(mismatch, 0.501 * np.pi / (n * glass), 0.999 * np.pi / (n * glass), xtol=1e-14, rtol=1e-14)

    k, step = resonance(index), 1e-4
    exact = (resonance(index + step) - resonance(index - step)) / (2 * step) * dn_dT / k  # dω/ω per K

    layers = [P.box((0, 0, 0), (glass, 0.1, 0.1)).mat("glass"), P.box((glass, 0, 0), (glass + metal, 0.1, 0.1))]
    shape = Glue([layers[0], layers[1].mat("metal")])
    P.name_outside_faces(shape, mirrors=("y", "z"), outer={"x": (0, glass + metal)}, free="free")
    drude = Isotropic("Drude metal", permittivity=1 - (plasma / k) ** 2, E=78e9, nu=0.44, rho=19320.0)
    drude.dispersion = 2 * (plasma / k) ** 2
    drude.thermal = ThermalConstants(300.0, 130.0)
    warm = Isotropic("glass", n=index, E=70e9, nu=0.17, rho=2200.0)
    warm.thermal = ThermalConstants(1.4, 700.0, dn_dT=dn_dT)
    mesh = Mesh(OCCGeometry(shape).GenerateMesh(maxh=0.06))
    model = ps.Model.from_mesh(mesh, {"glass": warm, "metal": drude}, mirrors=("y", "z"))
    kappa = np.sqrt((plasma / k) ** 2 - 1)
    amplitude = np.sin(index * k * glass) / np.sinh(kappa * k * metal)
    light = {"glass": sin(index * k * x), "metal": amplitude * sinh(kappa * k * (glass + metal - x))}
    field = GridFunction(HCurl(mesh, order=3, complex=True))
    field.Set(CF((0, mesh.MaterialCF(light), 0)))
    mode = SimpleNamespace(field=field, frequency=optical_frequency(k**2))

    response = thermal.respond(model, thermal.uniform(model, ["glass"]), quiet=True)
    shift = response.thermo_optic_shift(mode, CF(1.0))
    assert shift / (2 * np.pi * mode.frequency.real) == pytest.approx(exact, rel=1e-4)
    drude.thermal = ThermalConstants(300.0, 130.0, dn_dT=dn_dT)  # n = i√-ε: this changes the loss, not the frequency
    lossy = response.thermo_optic_shift(mode, CF(1.0))
    assert lossy.real == pytest.approx(shift.real, rel=1e-12) and abs(lossy.imag) > 0.01 * abs(shift)
    heated = response.temperature(0)
    functional = response.thermo_optic_functional(mode) @ heated.vec.FV().NumPy()
    assert functional == pytest.approx(response.thermo_optic_shift(mode, heated), rel=1e-9)
    drude.dispersion = 0.0
    without = response.thermo_optic_shift(mode, CF(1.0))
    assert (without / shift).real == pytest.approx(1.171, abs=0.005)


def test_the_thermo_optic_shifts_of_the_thermal_modes_add_up_to_the_static_shift(bar_with_light):
    from phofo_sim.physics.thermal import thermo_optic

    model, mode, response = bar_with_light
    source = thermal.absorption(model, mode)
    modes = thermal.modes(model, n_modes=response.info["unknowns"] - 3, source=source, order=3, quiet=True)
    G, per_watt = thermo_optic.mode_couplings(modes, mode)
    static = response.thermo_optic_shift(mode, response.temperature(0)).real  # rad/s per watt
    assert per_watt.sum() == pytest.approx(static, rel=1e-4)
    assert abs(per_watt[0]) > 0.9 * abs(static)  # the slowest mode carries most of a smooth heating
    silicon = model.materials["si"]
    bound = 2 * np.pi * mode.frequency * silicon.thermal.dn_dT / np.sqrt(silicon.permittivity)
    assert np.all(G <= bound * (1 + 1e-9))  # G_θ: ω dn/dT / n times an average of T_k / max |T_k|


def test_surface_absorption_on_the_sides_heats_the_bar_nearly_alike(bar_with_light):
    model, mode, volume = bar_with_light
    surface = thermal.respond(model, thermal.surface_absorption(model, mode, ["free"]), order=3, quiet=True)
    # "free" are the bar's outer sides (its end at x = L/2 is "outer"): they heat as cos² along x, as the volume
    assert surface.thermal_resistance(0).real == pytest.approx(volume.thermal_resistance(0).real, rel=0.03)


# ----------------------------------------------------------------------- constants along their curves (curves.py)

T_BATH, K_BATH, K_SLOPE = 30.0, 20.0, 0.05  # k = K_BATH (1 + K_SLOPE (T - T_BATH)): 5% per kelvin
A_BATH, A_SLOPE, DN_BATH = 1e-7, 0.1, 1e-5  # α and dn/dT grow by 10% per kelvin


def along_a_curve(T):
    """Thermal constants that change linearly with temperature, so that the heated bar has an exact solution."""
    rise = T - T_BATH
    grows = 1 + A_SLOPE * rise
    return ThermalConstants(
        K_BATH * (1 + K_SLOPE * rise), 20.0, A_BATH * grows, DN_BATH * grows, temperature=T, curve=along_a_curve
    )


@pytest.fixture(scope="module")
def heated_along_a_curve():
    material = Isotropic("curved", n=3.48, E=130e9, nu=0.25, rho=2330.0, thermal=along_a_curve(T_BATH))
    model = heated_bar.build_model(0.25, 3, material)
    source = thermal.uniform(model, ["si"])
    return model, source, thermal.heat(model, source, 2e-5, quiet=True)


def test_heat_follows_the_conductivity_curve_exactly(heated_along_a_curve):
    """Kirchhoff: U = ∫ k dT = K (ΔT + β ΔT² / 2) obeys -U'' = q, so U = q (L²/4 - x²) / 2 along the bar. The small
    signal around the heating is its derivative; the strain and the index change are the integrals of α and dn/dT
    along the curve."""
    model, source, heating = heated_along_a_curve
    L, area = heated_bar.LENGTH * 1e-6, heated_bar.WIDTH * heated_bar.THICKNESS * 1e-12
    for x in (0.0, 1.0, 1.5):
        u = heating.power / (area * L) / 2 * (L**2 / 4 - (x * 1e-6) ** 2)
        exact = (np.sqrt(1 + 2 * K_SLOPE * u / K_BATH) - 1) / K_SLOPE
        assert heating.at((x, 0.1, 0.1)) == pytest.approx(exact, rel=1e-5)
    assert heating.converged and heating.iterations <= 8  # Newton: quadratic, then 2 steps after resampling
    assert heating.maximum() < 0.96 * heating.linear_maximum  # k grows with T: less heating than at the bath's k
    # the small signal around the heating is its derivative
    response = thermal.respond(model, source, 0.0, around=heating, quiet=True)
    step = heating.power * 1e-4
    up = thermal.heat(model, source, heating.power + step, quiet=True)
    point = (0.5, 0.1, 0.1)
    derivative = (up.at(point) - heating.at(point)) / step
    assert response.at(point).real == pytest.approx(derivative, rel=1e-4)
    state = heating.state
    for x in (0.0, 1.2):
        point = model.mesh(x, 0.1, 0.1)
        rise = heating.rise(point)
        integral = rise + A_SLOPE * rise**2 / 2  # ∫ (1 + γ (T - T0)) dT from T0
        assert state.thermal_strain("si")(point) == pytest.approx(A_BATH * integral, rel=1e-6)
        assert state.index_change("si")(point) == pytest.approx(DN_BATH * integral, rel=1e-6)


def test_without_a_curve_heat_is_the_linear_solution_and_silicon_carries_its_curve():
    model = heated_bar.build_model(
        0.25, 2, Isotropic("flat", n=3.48, E=130e9, nu=0.25, rho=2330.0, thermal=ThermalConstants(20.0, 20.0, 1e-7))
    )
    source = thermal.uniform(model, ["si"])
    heating = thermal.heat(model, source, 2e-5, quiet=True)
    response = thermal.respond(model, source, 0.0, quiet=True)
    assert heating.iterations == 0 and not heating.state.curves
    assert heating.at((0.5, 0.1, 0.1)) == pytest.approx(2e-5 * response.at((0.5, 0.1, 0.1)).real, rel=1e-12)
    cold = Silicon(T=30, casimir_length=0.3)
    assert cold.thermal.follows_curve and cold.thermal.temperature == 30
    warmer = cold.thermal.at(31.0)
    assert warmer.heat_capacity > cold.thermal.heat_capacity and warmer.conductivity > cold.thermal.conductivity
    assert warmer.temperature == 31.0 and warmer.follows_curve


def test_cold_silicon_heats_from_a_bath_near_the_end_of_its_data():
    """From a 4 K bath the margin below the bath would leave the conductivity data (from 1 K): the curves are
    sampled no further than the data, and the heating obeys Kirchhoff's ∫ k dT = q L² / 8 at the middle of the bar."""
    material = Silicon(T=4, casimir_length=0.3)
    model = heated_bar.build_model(0.25, 2, material)
    heating = thermal.heat(model, thermal.uniform(model, ["si"]), 2e-5, quiet=True)
    assert heating.converged and heating.maximum() > 12  # the margin of a quarter of the rise: below 1 K
    curve = heating.state.curves["si"]
    assert curve.low == material.thermal.limits[0] == 1.0 and curve.high > 4 + heating.maximum()
    L, area = heated_bar.LENGTH * 1e-6, heated_bar.WIDTH * heated_bar.THICKNESS * 1e-12
    temperatures = np.linspace(4, 4 + heating.at((0.0, 0.1, 0.1)), 2001)
    k = np.array([material.thermal.at(T).conductivity for T in temperatures])
    integral = np.sum((k[1:] + k[:-1]) / 2 * np.diff(temperatures))
    assert integral == pytest.approx(heating.power / (area * L) * L**2 / 8, rel=2e-3)  # 5e-4 off at order 2
    heating.rise.vec.FV().NumPy()[:] = -3.5  # a rise that is itself below the data: 0.5 K
    with pytest.raises(ValueError, match="data cover 1-1681 K"):
        heating.state.cover()


def test_thermo_optic_steady_states_of_a_straight_line_are_the_roots_of_the_cubic():
    """With Δω = c P the steady state P ((Δ₀ - c P)² + κ²/4) = ħω₀ κ_abs κ_e P_in / ħω_L is a cubic: one root, or
    three (bistable: two stable, the middle one unstable) on the side the heating shifts the cavity to."""
    from phofo_sim.physics.thermal import thermo_optic
    from phofo_sim.units import HBAR

    slope, omega0 = -2 * np.pi * 5e9 / 1e-6, 2 * np.pi * 194e12  # rad/s per W absorbed: a red shift
    kappa, kappa_e, kappa_abs, power = 2 * np.pi * 1e9, 2 * np.pi * 0.4e9, 2 * np.pi * 0.1e9, 50e-6
    cavity = dict(input_power=power, omega0=omega0, kappa=kappa, kappa_e=kappa_e, kappa_abs=kappa_abs)
    curve = thermo_optic.ThermoOpticCurve.linear(slope, 1e-3)
    detunings = np.array([-6.0, -5.0, 0.0, 2.0]) * kappa
    states = thermo_optic.steady_states(curve, detunings=detunings, **cavity)
    for detuning, row in zip(detunings, states.states):
        drive = omega0 * kappa_abs * kappa_e * power / (omega0 + detuning)
        roots = np.roots([slope**2, -2 * detuning * slope, detuning**2 + kappa**2 / 4, -drive])
        real = np.sort(roots[np.abs(roots.imag) < 1e-9 * np.abs(roots).max()].real)
        assert np.sort([s["absorbed"] for s in row]) == pytest.approx(real, rel=1e-9)
        assert all(s["photons"] == pytest.approx(s["absorbed"] / (HBAR * omega0 * kappa_abs)) for s in row)
    assert list(states.bistable) == [True, True, False, False]
    assert [s["stable"] for s in states.states[0]] == [True, False, True]
    sweep = thermo_optic.steady_states(curve, detunings=np.linspace(-6, 2, 81) * kappa, **cavity)
    up, down = sweep.follow(+1), sweep.follow(-1)  # hysteresis: swept from the blue side the hot branch holds on
    assert down[0] > 10 * up[0] and up[-1] == pytest.approx(down[-1])


def test_a_slow_scan_jumps_where_the_bistable_window_ends():
    """A laser swept slowly (2000 τ) across a bistable cavity jumps where a branch of steady states ends: swept down
    at the red end of the window, up at its blue end (Scan.jumps). The jump takes a few τ, so at this rate it is spread
    over many points of the scan, none of them a jump on its own. Below the threshold of bistability there is no
    jump, even for a scan fast enough to cross the resonance's flank within a few τ."""
    from phofo_sim.physics.thermal import thermo_optic

    slope, omega0, tau = -2 * np.pi * 5e9 / 1e-6, 2 * np.pi * 194e12, 1e-6
    kappa, kappa_e, kappa_abs = 2 * np.pi * 1e9, 2 * np.pi * 0.4e9, 2 * np.pi * 0.1e9
    curve = thermo_optic.ThermoOpticCurve.linear(slope, 1e-3)
    cavity = dict(omega0=omega0, kappa=kappa, kappa_e=kappa_e, kappa_abs=kappa_abs)
    red, blue = -8 * kappa, 1 * kappa

    def jumps(power, start, stop, duration):
        def detuning(t):
            return start + (stop - start) * t / duration

        result = thermo_optic.scan(curve, power, detuning, (0.0, duration), tau=tau, **cavity)
        assert np.abs(np.diff(result.transmission)).max() < 0.5 * np.ptp(result.transmission)  # no single step
        return result.jumps

    window = thermo_optic.steady_states(curve, 8e-6, np.linspace(red, blue, 901), **cavity)
    bistable = window.detunings[window.bistable]
    down, up = jumps(8e-6, blue, red, 2000 * tau), jumps(8e-6, red, blue, 2000 * tau)
    # A branch ends slowly (critical slowing down), so a finite rate jumps a little past its end, in the sweep's way
    assert len(down) == 1 and bistable.min() - 0.15 * kappa < down[0] <= bistable.min()
    assert len(up) == 1 and bistable.max() <= up[0] < bistable.max() + 0.15 * kappa
    assert len(jumps(0.5e-6, blue, red, 200 * tau)) == 0  # below the threshold: no window at all


def test_a_scan_with_several_thermal_times_of_one_tau_is_the_scan_with_that_tau():
    """Modes of one time τ, whatever their shares, are one mode of time τ; tau and modes go one at a time."""
    from phofo_sim.physics.thermal import thermo_optic

    slope, omega0, tau = -2 * np.pi * 5e9 / 1e-6, 2 * np.pi * 194e12, 1e-6
    kappa = 2 * np.pi * 1e9
    cavity = dict(omega0=omega0, kappa=kappa, kappa_e=0.4 * kappa, kappa_abs=0.1 * kappa)
    curve = thermo_optic.ThermoOpticCurve.linear(slope, 1e-3)

    def detuning(t):
        return (1 - 9 * t / (50 * tau)) * kappa

    options = dict(points=2001, **cavity)
    one = thermo_optic.scan(curve, 8e-6, detuning, (0.0, 50 * tau), tau=tau, **options)
    split = thermo_optic.scan(curve, 8e-6, detuning, (0.0, 50 * tau), modes=([tau, tau], [0.3, 0.7]), **options)
    assert len(one.jumps) == 1  # it crosses the window and falls off the hot branch
    assert split.shifts == pytest.approx(one.shifts, rel=1e-6, abs=1e-6 * np.abs(one.shifts).max())
    assert split.tau == pytest.approx(tau)
    with pytest.raises(ValueError, match="not both"):
        thermo_optic.scan(curve, 8e-6, detuning, (0.0, tau), **cavity)
    with pytest.raises(ValueError, match="finite and positive"):
        thermo_optic.scan(curve, 8e-6, detuning, (0.0, tau), modes=([np.inf, tau], [0.5, 0.5]), **cavity)


def test_a_cavity_switched_on_heats_as_the_reduced_model_by_the_shift_of_its_ritz_vectors(bar_with_light):
    """Below bistability, on resonance, the absorbed power stays constant to second order in the shift: the shift
    after switching on is then the reduced model's step response, weighted by the thermo-optic functional. Its Ritz
    vectors' shifts (mode_couplings of the reduced model) add up to the static shift; one time τ misses by 3e-3."""
    from phofo_sim.physics.thermal import pulses, thermo_optic

    model, mode, response = bar_with_light
    source = thermal.absorption(model, mode)
    tau = thermal.modes(model, n_modes=1, source=source, order=3, quiet=True).taus[0]
    reduced = thermal.reduce(model, source, times=(tau / 1000, 5 * tau), order=3, quiet=True)
    _, per_watt = thermo_optic.mode_couplings(reduced, mode)
    static = response.thermo_optic_shift(mode, response.temperature(0)).real  # rad/s per W
    assert per_watt.sum() == pytest.approx(static, rel=1e-6)
    kappa = 2 * np.pi * 1e9
    cavity = dict(omega0=2 * np.pi * 194e12, kappa=kappa, kappa_e=kappa / 2, kappa_abs=kappa / 2, points=201)
    curve = thermo_optic.ThermoOpticCurve.linear(static, 1e-3)
    times = np.linspace(0.0, 5 * tau, 201)
    functional = response.thermo_optic_functional(mode).real
    step = functional @ (reduced.vectors @ reduced.amplitudes(pulses.Step(1.0), times))  # rad/s per W

    def switched_on(**thermal_times):
        result = thermo_optic.scan(
            curve, 1e-12, lambda t: 0.0, (0.0, 5 * tau), switched_on=True, **thermal_times, **cavity
        )
        assert abs(result.shifts[-1]) < 1e-6 * kappa
        return np.abs(result.shifts - result.absorbed[0] * step).max() / abs(result.absorbed[0] * static)

    assert switched_on(modes=(reduced.taus, per_watt)) < 1e-6
    assert switched_on(tau=tau) > 1e-3


def test_particle_states_are_the_crossings_of_its_absorption_and_its_heating():
    """σ = σ₀ + σ₁ (T - T₀) on a linear heating ΔT = R P has the one state ΔT = R I σ₀ / (1 - R I σ₁), stable below
    R I σ₁ = 1. A σ(T) peaked above T₀ (a resonance the heating tunes into) gives three states where the heating
    line crosses it three times: two stable, the middle one not, and the branches swept up and down differ."""
    from phofo_sim.physics.thermal import particle

    bath, resistance = 300.0, 1e6  # K/W
    temperatures = np.linspace(300.0, 1400.0, 1101)
    sigma0, sigma1 = 2e-14, 5e-17  # m², m²/K
    powers, rises = np.array([2e-3]), np.array([resistance * 2e-3])
    intensities = np.array([1e9, 5e9, 1e10])  # R I σ₁ = 0.05, 0.25, 0.5
    states = particle.particle_states(
        temperatures, sigma0 + sigma1 * (temperatures - bath), powers, rises, intensities, bath
    )
    for intensity, row in zip(intensities, states.states):
        (state,) = row
        assert state["rise"] == pytest.approx(resistance * intensity * sigma0 / (1 - resistance * intensity * sigma1))
        assert state["stable"]
        assert state["absorbed"] * resistance == pytest.approx(state["rise"])
    peaked = 1e-14 + 1.2e-13 / (1 + ((temperatures - 900.0) / 120.0) ** 2)
    sweep = np.linspace(1e9, 1e10, 91)
    states = particle.particle_states(temperatures, peaked, powers, rises, sweep, bath)
    assert states.bistable.any() and not states.bistable.all()
    for row in states.states:
        if len(row) == 3:
            assert [s["stable"] for s in row] == [True, False, True]
        for s in row:
            assert s["rise"] == pytest.approx(resistance * s["absorbed"])  # on the heating line
    up, down = states.follow(+1), states.follow(-1)
    window = states.bistable
    assert np.all(down[window] > up[window] + 100)  # swept down it stays hot through the window
    assert np.allclose(up[~window], down[~window])
    # one intensity gives the states of a list of one
    states = particle.particle_states([300.0, 400.0, 500.0], [1e-14, 1e-14, 1e-14], [1e-5], [100.0], 1e9, bath=300.0)
    assert states.intensities.shape == (1,) and states.bistable.shape == (1,)
    assert states.states[0][0]["rise"] == pytest.approx(100.0)  # R I σ = 1e7 K/W × 1e9 W/m² × 1e-14 m²
    assert "1 intensities" in states.table()


# ------------------------------------------------------------------------------------------- a periodic cell


def test_a_periodic_cell_heats_as_the_exact_bar():
    """A bar cell, periodic along x, T = 0 on its sides y = ±w/2, heated as 1 + sin(Kx) with K = 2π/a: the exact
    T is a parabola across the bar plus sin(Kx) times cosh profiles, at Ω = 0 and where the diffusion length is the
    half width. Insulated ends would not give the sin(Kx) part, whose slope is nonzero at x = ±a/2."""
    from ngsolve import cos, x

    from phofo_sim.model import Structure

    a, w, t = 0.5, 0.4, 0.2  # µm
    shape = P.box((-a / 2, 0, 0), (a / 2, w / 2, t / 2)).mat("si")
    P.name_outside_faces(shape, mirrors=("y", "z"), periodic={"x": a}, outer={"y": w / 2}, free="free")
    cell = Structure(
        geometry=shape,
        materials={"si": Silicon()},
        mirrors=("y", "z"),
        periodic={"x": a},
        nominal={"mechanics": 30e9, "optics": 200e12},
        name="periodic bar",
    )
    model = cell.mesh("smoke", order=3, quiet=True)
    K = 2 * np.pi / a
    omegas = [0.0, 2e9]
    source = thermal.from_density(model, 1 + cos(K * (x - a / 4)), ["si"])
    response = thermal.respond(model, source, omegas, quiet=True)
    silicon = model.materials["si"]
    k, C = silicon.thermal.conductivity, silicon.volumetric_heat_capacity
    q0, kx, h = 1 / (a * w * t * 1e-18), K * 1e6, w / 2 * 1e-6  # 1 W in the full cell

    def exact(px, py, omega):
        def across(gamma2):  # f'' - γ² f = -q0/k, f(±h) = 0
            g = np.sqrt(gamma2 + 0j)
            return q0 / (k * gamma2) * (1 - np.cosh(g * py * 1e-6) / np.cosh(g * h))

        damping = -1j * omega * C / k
        uniform = q0 / (2 * k) * (h**2 - (py * 1e-6) ** 2) if omega == 0 else across(damping)
        return uniform + across(kx**2 + damping) * np.sin(kx * px * 1e-6)

    for i, omega in enumerate(omegas):
        peak = abs(exact(a / 4, 0.0, omega))
        for px in (-0.2, -0.125, 0.0, 0.1, 0.24):
            for py in (0.0, 0.1, 0.18):
                assert abs(response.at((px, py, 0.05), i) - exact(px, py, omega)) < 1e-3 * peak
