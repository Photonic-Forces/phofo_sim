"""phofo_sim/materials: material constants against their sources (values from BENCHMARK_DATA.md)."""

import warnings

import numpy as np
import pytest

from phofo_sim import SimulationWarning
from phofo_sim.materials import (
    PHOTOELASTIC_SETS,
    Air,
    GaAs,
    Silicon,
    Vacuum,
    algaas_primo2021,
    casimir_length,
    silicon_conductivity,
    silicon_dn_dT,
    silicon_elastic_constants,
    silicon_expansion,
    silicon_heat_capacity,
    silicon_refractive_index,
    silicon_thermal,
)

# ------------------------------------------------------------------------------------------------- silicon optics


def test_silicon_index_and_dn_dT_against_frey_and_komma():
    """Frey's fit at 1550 nm; below 40 K the index is the integral of Komma's dn/dT, which meets Frey's slope at 40 K
    and has his dependence on the wavelength; at room temperature dn/dT is the slope of Frey's fit."""
    for temperature, expected in ((295, 3.4788), (200, 3.4633), (100, 3.4519), (30, 3.4489)):
        assert silicon_refractive_index(1.55, temperature) == pytest.approx(expected, abs=1e-4), f"T = {temperature} K"
    # at 20 K the index follows Komma's dn/dT from 40 K down: 7e-5 below Frey's fit (3.44896; his table: 3.4490)
    assert silicon_refractive_index(1.55, 20) == pytest.approx(3.44896 - 7e-5, abs=1e-5)

    for wavelength in (1.55, 1.31):
        assert silicon_refractive_index(wavelength, 39.9999) == pytest.approx(
            silicon_refractive_index(wavelength, 40.0), abs=1e-8
        )
        for T in (3.0, 7.0, 12.0, 20.0, 27.5, 38.0):  # not at 5 K, where dn/dT has a kink
            slope = (
                silicon_refractive_index(wavelength, T + 0.01) - silicon_refractive_index(wavelength, T - 0.01)
            ) / 0.02
            assert slope == pytest.approx(silicon_dn_dT(T, wavelength), rel=1e-3)
    # the Frey fit has a pole at 21.384 K (λ_3 passes through zero): the index does not follow the fit there
    assert silicon_refractive_index(1.55, 21.384) == pytest.approx(silicon_refractive_index(1.55, 21.3), abs=1e-6)
    temperatures = np.linspace(1, 60, 60)
    assert np.all(np.diff([silicon_refractive_index(1.55, T) for T in temperatures]) > 0)  # n rises with T

    slope = (silicon_refractive_index(1.55, 296.0) - silicon_refractive_index(1.55, 294.0)) / 2.0
    assert Silicon().thermal.dn_dT == pytest.approx(slope, rel=0.02)

    # Komma 2012 at 1550 nm: 1e-8 1/K at 5 K (their text); the other points read from the inset of their Fig. 4
    for T, value in ((5, 1.0e-8), (10, 8.32e-8), (20, 1.53e-6), (30, 7.03e-6)):
        assert silicon_dn_dT(T) == pytest.approx(value, rel=0.01)
    assert silicon_dn_dT(2) == silicon_dn_dT(5)  # the lowest point is kept below it
    assert silicon_dn_dT(39.999) == pytest.approx(silicon_dn_dT(40.0), rel=1e-4)  # it meets the slope of Frey
    ratio = silicon_dn_dT(40, 1.31) / silicon_dn_dT(40)  # and has Frey's dependence on the wavelength
    assert silicon_dn_dT(20, 1.31) / silicon_dn_dT(20) == pytest.approx(ratio)


# ------------------------------------------------------------------------------------------------- silicon mechanics


def test_elastic_constants_of_silicon_and_an_isotropic_solid():
    """Hall's constants and the Young's moduli along [100] and [110] they give; slowest_sound_speed and
    fastest_sound_speed of an isotropic solid: √(μ/ρ) and √((λ + 2μ)/ρ) in every direction."""
    for temperature, expected, tolerance in ((298, (165.64, 63.94, 79.51), 0.03), (4.2, (167.54, 64.92, 80.24), 0.02)):
        c11, c12, c44 = (c / 1e9 for c in silicon_elastic_constants(temperature))
        assert (c11, c12, c44) == pytest.approx(expected, abs=tolerance), f"T = {temperature} K"

    # Hall's 25 °C constants give E<100> = 130.0 and E<110> = 169.0 GPa (BENCHMARK_DATA.md).
    along_100 = Silicon(T=298, orientation=0)
    along_110 = Silicon(T=298, orientation=45)
    assert youngs_modulus_along_x(along_100.stiffness) / 1e9 == pytest.approx(130.0, abs=0.2)
    assert youngs_modulus_along_x(along_110.stiffness) / 1e9 == pytest.approx(169.0, abs=0.2)

    from phofo_sim.materials import Isotropic, fastest_sound_speed, slowest_sound_speed

    E, nu, rho = 170e9, 0.28, 2329
    material = Isotropic("iso", E=E, nu=nu, rho=rho)
    shear = E / (2 * (1 + nu))
    longitudinal = E * (1 - nu) / ((1 + nu) * (1 - 2 * nu))
    assert slowest_sound_speed(material) == pytest.approx(np.sqrt(shear / rho), rel=1e-9)
    assert fastest_sound_speed(material) == pytest.approx(np.sqrt(longitudinal / rho), rel=1e-9)


def youngs_modulus_along_x(stiffness):
    """E along x = 1 / S11, with S the compliance (inverse stiffness)."""
    return 1 / np.linalg.inv(stiffness)[0, 0]


# ------------------------------------------------------------------------------------------------- photoelastic


def test_photoelastic_sets_and_an_isotropic_photoelastic_tensor():
    """The published sets; an isotropic tensor has p44 from p11 and p12 and turns into itself."""
    assert (PHOTOELASTIC_SETS["biegelsen1974"].p11, PHOTOELASTIC_SETS["biegelsen1974"].p12) == (-0.094, 0.017)
    # Biegelsen reports q = -ε² p; at 3.39 µm, q1111 = +13.0 with ε = 11.758
    s = PHOTOELASTIC_SETS["biegelsen1974"]
    assert -(s.permittivity_of_measurement**2) * s.p11 == pytest.approx(13.0, abs=0.05)

    from phofo_sim.materials import Isotropic
    from phofo_sim.materials.tensors import rotate_voigt_about_z

    material = Isotropic("iso", n=3.48, E=170e9, nu=0.28, rho=2329, photoelastic=(-0.094, 0.017))
    p = material.photoelastic
    assert (p[0, 0], p[0, 1], p[3, 3]) == pytest.approx((-0.094, 0.017, -0.0555))
    assert rotate_voigt_about_z(p, 30.0) == pytest.approx(p, abs=1e-15)  # the same in every direction
    assert Isotropic("no p", n=3.48, E=170e9, nu=0.28, rho=2329).photoelastic is None
    with pytest.raises(ValueError, match="p11, p12"):
        Isotropic("cubic", n=3.48, photoelastic=(-0.094, 0.017, -0.051))


# ------------------------------------------------------------------------------------------------- thermal constants


def test_the_index_above_300_K_rises_as_the_fit_of_li():
    """Li 1980 from 300 to 750 K, joined to Frey's fit at 300 K; outside the fits' ranges a warning."""
    from phofo_sim.materials.silicon import _li_index

    # Li 1980, Table 1 (n) and Table 2 (dn/dT, 1e-4 1/K) at 293, 400, 600 and 750 K: his eq. (22) as it is here
    for wavelength, n, slope in (
        (1.50, (3.4799, 3.5010, 3.5460, 3.5816), (1.835, 2.095, 2.357, 2.370)),
        (1.55, (3.4757, 3.4966, 3.5413, 3.5766), (1.818, 2.078, 2.340, 2.352)),
    ):
        for T, n_table, slope_table in zip((293.0, 400.0, 600.0, 750.0), n, slope, strict=True):
            assert _li_index(wavelength, T) == pytest.approx(n_table, abs=1.5e-4)
            rise = _li_index(wavelength, T + 0.5) - _li_index(wavelength, T - 0.5)
            assert rise * 1e4 == pytest.approx(slope_table, abs=3e-3)
    for wavelength in (1.55, 1.31, 3.0):
        # continuous with the Frey fit at 300 K, in n and in dn/dT
        assert silicon_refractive_index(wavelength, 300.0001) == pytest.approx(
            silicon_refractive_index(wavelength, 300.0), abs=1e-7
        )
        assert silicon_dn_dT(300.0001, wavelength) == pytest.approx(silicon_dn_dT(300.0, wavelength), rel=1e-5)
        for T in (310.0, 319.0, 450.0, 601.4, 740.0):  # n is the integral of dn/dT, also where the Frey fit has poles
            slope = (
                silicon_refractive_index(wavelength, T + 0.01) - silicon_refractive_index(wavelength, T - 0.01)
            ) / 0.02
            assert slope == pytest.approx(silicon_dn_dT(T, wavelength), rel=1e-4)
    # at 1.55 µm: Li's slope times 0.966, the ratio of the Frey slope to his at 300 K
    assert silicon_dn_dT(300.0) == pytest.approx(1.776e-4, rel=1e-3)
    assert silicon_dn_dT(400.0) / 2.078e-4 == pytest.approx(0.966, abs=2e-3)
    assert silicon_dn_dT(600.0) / 2.340e-4 == pytest.approx(0.966, abs=2e-3)
    temperatures = np.linspace(250.0, 750.0, 501)
    slopes = np.array([silicon_dn_dT(T) for T in temperatures])
    assert np.all(slopes > 1.6e-4) and np.all(slopes < 2.4e-4) and np.all(np.abs(np.diff(slopes)) < 5e-7)  # per K
    with pytest.warns(SimulationWarning, match="outside the range"):  # beyond Li's fit: the slope at 750 K is kept
        assert silicon_dn_dT(900.0) == pytest.approx(silicon_dn_dT(750.0))
    with warnings.catch_warnings():
        warnings.simplefilter("error")  # dn/dT is a slope over ±0.5 K: its upper point is not what the range is about
        Silicon(T=300.0)
        for T in (301.0, 319.0, 601.4, 750.0):  # Li 1980 from 300 to 750 K
            silicon_dn_dT(T)
    for T, wavelength in ((751.0, 1.55), (320.0, 1.15), (295.0, 6.0)):
        with pytest.warns(SimulationWarning, match="outside the range"):
            silicon_refractive_index(wavelength, T)


def test_the_thermal_constants_reproduce_the_papers_tables():
    import warnings

    # Desai 1986, Table 4: 20.007 J/(mol K) at 298.15 K, 0.481 at 30 K
    assert silicon_heat_capacity(298.15) * 28.0855e-3 == pytest.approx(20.007, rel=1e-6)
    assert silicon_heat_capacity(30) * 28.0855e-3 == pytest.approx(0.481, rel=1e-6)
    # Desai 1986, Table 5 (the solid above 300 K): 22.258 at 400 K, 26.569 at 1000 K, 28.930 at the melting point
    for T, cp in ((300, 20.066), (400, 22.258), (1000, 26.569), (1687, 28.930)):
        assert silicon_heat_capacity(T) * 28.0855e-3 == pytest.approx(cp, rel=1e-6)
    with warnings.catch_warnings():
        warnings.simplefilter("error")  # a cavity at 295 K heated by tens of K stays inside the tables
        assert 20.066 < silicon_heat_capacity(320.0) * 28.0855e-3 < 21.324
    with pytest.warns(SimulationWarning, match="outside Desai's tables"):
        assert silicon_heat_capacity(1700.0) == silicon_heat_capacity(1687.0)
    # Middelmann 2015, Table II (sample 2), 1e-9 1/K: their fit reproduces it to 1e-9
    for T, alpha in ((28.15, -40.9), (78.15, -476.2), (123.15, -6.8), (293.15, 2556.1)):
        assert silicon_expansion(T) * 1e9 == pytest.approx(alpha, abs=1.0)
    # Lyon 1977, Table II, 1e-8 1/K; White's T³ below 14 K
    for T, alpha in ((30, -5.29), (78, -47.40), (300, 261.6)):
        assert silicon_expansion(T, "lyon1977") * 1e8 == pytest.approx(alpha, abs=1e-9)
    assert silicon_expansion(10, "lyon1977") == pytest.approx(4.8e-13 * 1000)
    # the default below 18 K, where Middelmann's uncertainty is larger than α: Lyon and White, positive
    assert silicon_expansion(10) == pytest.approx(4.8e-13 * 1000)
    assert silicon_expansion(16) == pytest.approx(0.111e-8, abs=1e-17)
    assert silicon_expansion(18) == pytest.approx(-1.83e-9, rel=0.01)  # Middelmann's fit from 18 K
    # above Lyon's table, Okada & Tokumaru 1984 joined to it at 340 K: their formula 4.258e-6 at 1000 K
    assert silicon_expansion(340.0) == pytest.approx(silicon_expansion(340.0 - 1e-9), rel=1e-6)
    assert silicon_expansion(1000.0) == pytest.approx(4.258e-6 + 0.041e-6, rel=2e-3)
    # Glassbrenner & Slack 1964, Table I (W/(cm K)), from 50 K up
    for T, k in ((50, 26.0), (100, 9.5), (300, 1.56), (1681, 0.216)):
        assert silicon_conductivity(T) == pytest.approx(100 * k)
    # Ho, Powell & Liley 1972, p. 394 (W/(cm K)), below the digitized TPRC curve (from 3.01 K); none below 1 K
    for T, k in ((1, 0.0693), (2, 0.454), (3.01, 1.0)):
        assert silicon_conductivity(T) == pytest.approx(100 * k)
    # the digitized curve ends on Glassbrenner & Slack's value at 50 K: no step there
    assert silicon_conductivity(50 - 1e-9) == pytest.approx(silicon_conductivity(50), rel=1e-6)
    assert silicon_conductivity(45.51) == pytest.approx(3025.0)
    with pytest.raises(ValueError, match="data cover 1-1681 K"):
        silicon_conductivity(0.9)
    with pytest.raises(ValueError, match="lyon1977"):
        silicon_expansion(30, "nonsense")


def test_silicon_thermal_constants_by_temperature():
    assert Silicon().thermal.heat_capacity == pytest.approx(silicon_heat_capacity(295))
    assert Silicon(T=30).thermal is None and not Silicon(T=30).is_thermal  # no default below 250 K without a size
    # the zipper of Jansen 2026 (SI §6): the simulation's 23.01 W/(m K) and 17.13 J/(kg K)
    cold = Silicon(T=30, density=2330, casimir_length=casimir_length(0.335, 0.220), expansion="lyon1977")
    assert cold.thermal.conductivity == pytest.approx(23.01, abs=0.01)
    assert cold.thermal.heat_capacity == pytest.approx(17.13, abs=0.01)
    assert cold.thermal.expansion == pytest.approx(-5.29e-8)
    assert cold.volumetric_heat_capacity == pytest.approx(2330 * 17.126, rel=1e-4)
    assert any(c.name == "thermal conductivity" for c in cold.constants)  # shown by summary()
    # the boundary limit lowers k at room temperature too, and never raises it
    assert silicon_conductivity(295, casimir_length(0.5, 0.22)) < silicon_conductivity(295)
    with pytest.raises(ValueError, match="casimir_length"):
        Silicon(thermal="nonsense")

    si = Silicon()
    k, cp = si.thermal.conductivity, si.thermal.heat_capacity
    length = si.thermal.diffusion_length(2 * np.pi * 5e6, si.density)
    assert length == pytest.approx(np.sqrt(2 * k / (2329 * cp) / (2 * np.pi * 5e6)))
    assert 2e-6 < length < 2.5e-6  # about 2 µm at 5 MHz


def test_silicon_curve_sampled_at_once_gives_what_each_call_gives():
    """ThermalCurve samples silicon's curve through its table (all temperatures in one pass): the values of the calls
    to round-off, and their warnings (above 750 K for dn/dT, above 1500 K for α, at 1.15 µm above 300 K)."""
    temperatures = np.concatenate([np.linspace(1, 1681, 401), [5, 18, 40, 50, 293.15, 300, 340, 750, 1500]])
    for options in (
        dict(casimir_length=0.3),
        dict(wavelength=1.15, expansion="lyon1977"),
        dict(thermo_optic="duh2020"),
    ):
        thermal = silicon_thermal(30.0, **options)
        with warnings.catch_warnings(record=True) as each:
            warnings.simplefilter("always")
            sets = [thermal.at(T) for T in temperatures]
        with warnings.catch_warnings(record=True) as at_once:
            warnings.simplefilter("always")
            k, heat_capacity, expansion, dn_dT, density = thermal.sample(temperatures)
        assert np.array_equal(k, [s.conductivity for s in sets]), options
        assert np.array_equal(heat_capacity, [s.heat_capacity for s in sets])
        assert np.array_equal(expansion, [s.expansion for s in sets])
        assert dn_dT == pytest.approx([s.dn_dT for s in sets], rel=1e-10)  # 3e-11: a difference of n over 1 K
        assert np.all(np.isnan(density))  # the material's
        assert [str(w.message) for w in at_once] == [str(w.message) for w in each] != []


def test_vacuum_air_gaas_and_algaas():
    vacuum, air = Vacuum(), Air()
    assert vacuum.permittivity == 1.0 and vacuum.thermal is None and not vacuum.is_solid
    assert air.permittivity == pytest.approx(1.000268**2)
    assert air.is_thermal and not air.is_solid
    assert air.thermal.conductivity == pytest.approx(0.0257, abs=3e-4)  # air at 20 °C
    assert air.volumetric_heat_capacity == pytest.approx(1.204 * 1006, rel=5e-3)
    assert not Air(thermal=None).is_thermal and Air(n=1.0).permittivity == 1.0

    assert GaAs().thermal.conductivity == 55.0 and GaAs(thermal=None).thermal is None
    algaas = algaas_primo2021()
    assert algaas.stiffness[0, 1] == pytest.approx(96.42e9) and algaas.stiffness[3, 3] == pytest.approx(30.44e9)
    assert (algaas.thermal.conductivity, algaas.thermal.expansion, algaas.density) == (28.12, 5.36e-6, 4224.0)


def test_diamond_against_its_sources_and_burek2016s_rotation():
    """[110] along x: C'11 = (C11 + C12)/2 + C44, and p'11 by Burek 2016's Eq. S3, (p11 + p12 + 2 p44)/2 at 45°.
    α is Jacobson & Stoupin 2019's fit 1 at 293.15 K; dn/dT is Ruf 2000's (1/n) dn/dT = 3.2e-6 1/K times n."""
    from phofo_sim.materials import Diamond

    diamond = Diamond()
    c11, c12, c44 = 1079e9, 124e9, 578e9
    assert diamond.stiffness[0, 0] == pytest.approx((c11 + c12) / 2 + c44)
    assert diamond.stiffness[2, 2] == pytest.approx(c11) and diamond.stiffness[5, 5] == pytest.approx((c11 - c12) / 2)
    assert diamond.photoelastic[0, 0] == pytest.approx((-0.249 + 0.043 - 2 * 0.172) / 2)
    assert Diamond(orientation=0.0).photoelastic[0, 0] == pytest.approx(-0.249)
    assert Diamond(stiffness=(1076e9, 125e9, 578e9)).stiffness[2, 2] == pytest.approx(1076e9)
    x = np.array([0.0096, 0.2656, 2.6799, 2.3303]) * 1e-6
    theta = np.array([159.3, 548.5, 1237.9, 2117.8]) / 293.15
    einstein = theta**2 * np.exp(theta) / np.expm1(theta) ** 2
    assert diamond.thermal.expansion == pytest.approx(float(x @ einstein), rel=1e-3)
    assert diamond.thermal.dn_dT == pytest.approx(3.2e-6 * 2.3875)
    assert diamond.permittivity == pytest.approx(2.3875**2) and diamond.density == 3512.0


def test_cite_names_the_source_of_a_given_value_and_an_unset_constant_says_so():
    """A paper's value given to a constructor takes its source by name; an α that a set does not give is not 0."""
    from phofo_sim.materials import Silicon, Water

    silicon = Silicon(stiffness=(166e9, 64e9, 80e9)).cite("(C11, C12, C44)", "Chan et al., APL 101, 081115 (2012)")
    assert [c.source for c in silicon.constants if c.name == "(C11, C12, C44)"] == [
        "Chan et al., APL 101, 081115 (2012)"
    ]
    with pytest.raises(ValueError, match="no constant"):
        silicon.cite("stiffnesss", "x")
    alpha = [c for c in Water().constants if c.name == "thermal expansion α"][0]
    assert alpha.value == "not set" and "not given" in alpha.source


def test_the_expansion_of_heating_is_the_sets_or_that_of_the_curve_and_never_a_silent_zero():
    """ThermalConstants.expansion, 0 too; else α(T) at the set's temperature, or at 293.15 K; else an error."""
    from phofo_sim.materials import Isotropic, Quartz, ThermalConstants

    def solid(thermal, curve=None):
        return Isotropic("solid", E=70e9, nu=0.3, rho=2700, thermal=thermal, thermal_expansion=curve)

    def along_z(T):
        return np.outer(1e-8 * T, [1, 1, 2, 0, 0, 0])

    isotropic = np.array([1, 1, 1, 0, 0, 0])
    assert np.array_equal(solid(ThermalConstants(1.0, 1.0, 2e-6), along_z).heating_expansion(), 2e-6 * isotropic)
    assert np.array_equal(solid(ThermalConstants(1.0, 1.0, 0.0), along_z).heating_expansion(), 0 * isotropic)
    unset = ThermalConstants(1.0, 1.0)
    assert solid(unset, lambda T: 1e-8 * T).heating_expansion() == pytest.approx(2.9315e-6 * isotropic)
    warm = ThermalConstants(1.0, 1.0, temperature=400.0)
    assert solid(warm, along_z).heating_expansion() == pytest.approx(4e-6 * np.array([1, 1, 2, 0, 0, 0]))
    for unknown in (solid(unset), Quartz()):
        with pytest.raises(ValueError, match="expansion of .* is not known"):
            unknown.heating_expansion()


def test_tensors_set_after_construction_are_normalized():
    """A dielectric constant, e or r assigned after construction takes the constructor's forms (a scalar ε becomes
    a 3 x 3 matrix): the coupled forms read the arrays. A piezoelectric material without a dielectric constant is
    named."""
    from phofo_sim.materials import Isotropic, electrode_metal

    material = Isotropic("Si", n=3.48, E=170e9, nu=0.28, rho=2329)
    material.dielectric = 11.7
    np.testing.assert_allclose(material.dielectric, 11.7 * np.eye(3))
    material.piezoelectric = np.arange(18.0)
    assert material.piezoelectric.shape == (3, 6)
    material.electro_optic = [0.0] * 18
    assert material.electro_optic.shape == (6, 3)
    material.dielectric = None
    assert material.dielectric is None
    nb = electrode_metal("Nb")
    assert nb.density == 8570.0 and nb.dielectric.shape == (3, 3)
    with pytest.raises(ValueError):
        electrode_metal("Cu")

    from phofo_sim.materials import Material, stiffened_christoffel_matrix

    crystal = Material("bare", 4.0, density=3000.0, stiffness=np.eye(6) * 1e11, piezoelectric=np.ones((3, 6)))
    with pytest.raises(ValueError, match="bare is piezoelectric but has no dielectric constant"):
        stiffened_christoffel_matrix(crystal, [0, 0, 1])


# ------------------------------------------------------------------------------------------------- turned crystals


def test_crystals_turned_by_a_rotation_or_with_z_in_the_film_plane():
    """A rotation turns the cubic stiffness and p (and GaAs's e and r) as rotate_voigt does; about z it is the
    orientation. crystal_z_at puts the crystal's Z at the angle from x, in the film; the cut's axis along the
    normal z."""
    from phofo_sim.materials import rotate_piezoelectric, rotate_voigt, rotation_about

    R = rotation_about([1.0, 1.0, 0.0], 35.0)
    turned, plain = Silicon(rotation=R), Silicon()
    assert turned.stiffness == pytest.approx(rotate_voigt(plain.stiffness, R), abs=1e-3)
    assert turned.photoelastic == pytest.approx(rotate_voigt(plain.photoelastic, R), abs=1e-15)
    assert Silicon(rotation=rotation_about("z", 30.0)).stiffness == pytest.approx(
        Silicon(orientation=30.0).stiffness, abs=1e-3
    )
    gaas = GaAs(stiffness="cubic", rotation=R)
    assert gaas.stiffness == pytest.approx(rotate_voigt(GaAs(stiffness="cubic").stiffness, R), abs=1e-3)
    assert gaas.piezoelectric == pytest.approx(rotate_piezoelectric(GaAs().piezoelectric, R), abs=1e-15)
    with pytest.raises(ValueError, match="not both"):
        GaAs(orientation=10.0, rotation=R)
    with pytest.raises(ValueError, match="not both"):
        Silicon(orientation=10.0, rotation=R)

    from phofo_sim.materials import LithiumNiobate, crystal_z_at, cut

    for normal, axis in (("x", 0), ("y", 1)):
        R = crystal_z_at(30.0, normal)
        assert R[:, 2] == pytest.approx([np.cos(np.radians(30)), np.sin(np.radians(30)), 0.0], abs=1e-15)
        assert R[:, axis] == pytest.approx([0.0, 0.0, 1.0], abs=1e-15)
    assert crystal_z_at(0.0) == pytest.approx(cut("x", -90.0))
    assert LithiumNiobate(rotation=crystal_z_at(90.0)).dielectric == pytest.approx(
        LithiumNiobate(rotation=cut("x")).dielectric
    )
    with pytest.raises(ValueError, match="normal"):
        crystal_z_at(0.0, "z")


def test_hexagonal_c66_sapphire_oxide_and_film_stress():
    """c66 given apart from (c11 - c12)/2; sapphire's Wachtman constants, c along z; a thermal oxide's static ε; an
    electrode with a film stress."""
    from phofo_sim.materials import (
        electrode_metal,
        hexagonal_voigt_matrix,
        rotation_about,
        sapphire_crystal,
        thermal_oxide,
        trigonal_voigt_matrix,
    )

    assert hexagonal_voigt_matrix(139e9, 78e9, 74e9, 115e9, 25.6e9)[5, 5] == pytest.approx(30.5e9)
    assert hexagonal_voigt_matrix(139e9, 78e9, 74e9, 115e9, 25.6e9, c66=30e9)[5, 5] == 30e9
    sapphire = sapphire_crystal()
    assert sapphire.stiffness == pytest.approx(
        trigonal_voigt_matrix(496.8e9, 163.6e9, 110.9e9, -23.5e9, 498.1e9, 147.4e9)
    )
    assert np.diag(sapphire.dielectric) == pytest.approx([9.34, 9.34, 11.58]) and sapphire.density == 3986.0
    assert sapphire_crystal(rotation_about("z", 30.0)).name == "sapphire (c-plane)"
    oxide = thermal_oxide()
    assert oxide.dielectric == pytest.approx(3.9 * np.eye(3))
    assert "Sze" in [c.source for c in oxide.constants if c.name == "dielectric constant"][0]
    aluminium = electrode_metal("Al", film_stress=1e8)
    assert aluminium.film_stress == pytest.approx([1e8, 1e8, 0, 0, 0, 0])
    assert aluminium.stiffness == pytest.approx(electrode_metal("Al").stiffness)
