"""The materials of the photothermal cases (materials/dispersive.py, optical_data.py) and silicon in the visible.

Each dispersion against numbers its own source (or a data sheet of the same material) prints, and the papers' values
against the classes: BENCHMARK_DATA.md, "Materials for heat in time and nanoparticles".
"""

import dataclasses
import warnings

import numpy as np
import pytest

from phofo_sim import SimulationWarning
from phofo_sim.materials import (
    Aluminium,
    CalciumFluoride,
    FusedSilica,
    Glycerol,
    Gold,
    Quartz,
    Sapphire,
    Silicon,
    SiliconNitride,
    Water,
    silicon_dn_dT,
    silicon_duh_index,
    silicon_refractive_index,
)
from phofo_sim.materials import optical_data as data

SOURCES = [  # (dispersion, wavelength (µm), n, tolerance)
    (data.FUSED_SILICA, 0.532, 1.4607, 1e-4),  # Heraeus Suprasil data sheet, 20 °C
    (data.FUSED_SILICA, 0.6328, 1.4570, 1e-4),  # the same
    (data.FUSED_SILICA, 0.6328, 1.457021, 2e-5),  # Corning 7980 data sheet, 22 °C
    (data.SAPPHIRE_ORDINARY, 0.532, 1.7717, 1e-4),  # Crystran: No at 0.532 µm
    (data.SAPPHIRE_ORDINARY, 0.6328, 1.7659, 2e-4),  # the same at 0.633 µm
    (data.QUARTZ_ORDINARY, 0.532, 1.547, 1e-3),  # Crystran: No
    (data.QUARTZ_ORDINARY, 0.6328, 1.543, 1e-3),  # Crystran and Korth
    (data.CALCIUM_FLUORIDE, 0.6328, 1.43288, 2e-5),  # Korth at 633 nm
    (data.WATER, 0.525, 1.334, 2.5e-3),  # Hale & Querry's table (25 °C) against Daimon & Masumura (20 °C)
    (data.WATER, 0.65, 1.331, 2.5e-3),
]


def test_each_dispersion_gives_the_index_its_sources_print():
    """Against data sheets (SOURCES), and the ones without a data sheet against published values: aluminium at the
    HeNe line, Rakić 1995, 1.4482 + 7.5367i as refractiveindex.info gives it; Luke et al.'s Si₃N₄ at 1550 nm:
    1.9963; glycerol at the sodium D line: the handbook's n_D = 1.4746 at 20 °C, which Gupta et al.'s fit (the one
    formula 5 here) lies 0.003 below."""
    for dispersion, wavelength, n, tolerance in SOURCES:
        assert dispersion.nk(wavelength).real == pytest.approx(n, abs=tolerance), (dispersion.name, wavelength)
    assert data.ALUMINIUM.nk(0.6328) == pytest.approx(1.4482 + 7.5367j, abs=1e-3)
    assert Aluminium(0.6328).permittivity == pytest.approx((1.4482 + 7.5367j) ** 2, rel=1e-3)
    assert data.SILICON_NITRIDE.nk(1.55).real == pytest.approx(1.9963, abs=1e-4)
    assert data.GLYCEROL.nk(0.5893).real == pytest.approx(1.4746, abs=5e-3)
    with pytest.raises(ValueError, match="outside the range"):
        Aluminium(wavelength=1.9)  # the rows kept end at 1.771 µm


def test_a_dispersion_knows_its_kinds_is_its_own_key_and_a_table_returns_its_rows():
    """A table refuses wavelengths beyond its rows."""
    with pytest.raises(ValueError, match="unknown kind of dispersion 'formula 3'"):
        dataclasses.replace(data.WATER, kind="formula 3")
    assert {data.GOLD: "gold"}[data.GOLD] == "gold"  # a table is an array: hashed and compared as the object it is
    assert data.GOLD == data.GOLD and data.GOLD != data.ALUMINIUM
    with pytest.raises(dataclasses.FrozenInstanceError):
        data.GOLD.kind = "formula 1"
    for w, n, k in data._JOHNSON_CHRISTY_GOLD[[10, 30, 40]]:
        assert data.GOLD.nk(w) == pytest.approx(complex(n, k), abs=1e-12)
    for w, n, k in data._GREEN_SILICON[[0, 33, 90]]:
        assert data.SILICON_VISIBLE.nk(w) == pytest.approx(complex(n, k), abs=1e-12)
    with pytest.raises(ValueError, match="outside the range"):
        data.GOLD.nk(2.5)
    with pytest.raises(ValueError, match="outside the range"):
        Glycerol(wavelength=0.8)


def test_zograf_2017s_constants_are_aspnes_silicon_johnson_christy_gold_and_malitson_silica():
    """Zograf et al. 2017 (Methods), at 632.8 nm: ε_Si = 15.072 + 0.152i, ε_Au = -11.573 + 1.259i, ε_glass = 2.123."""
    assert FusedSilica(0.6328).permittivity.real == pytest.approx(2.123, abs=2e-4)
    gold = Gold(0.6328).permittivity  # Johnson & Christy, linear in λ between 616.8 and 659.5 nm
    assert gold.real == pytest.approx(-11.573, rel=0.015) and gold.imag == pytest.approx(1.259, rel=0.01)
    # silicon: Aspnes & Studna's rows at 619.9 and 652.5 nm (3.906 + 0.022i, 3.847 + 0.016i), linear in λ
    f = (0.6328 - 0.6199) / (0.6525 - 0.6199)
    aspnes = complex(3.906 + f * (3.847 - 3.906), 0.022 + f * (0.016 - 0.022)) ** 2
    assert aspnes == pytest.approx(15.072 + 0.152j, abs=0.01)
    green = Silicon(wavelength=0.6328, thermal=None).permittivity  # Green 2008: k 20% below Aspnes
    assert green.real == pytest.approx(15.072, rel=5e-3) and green.imag == pytest.approx(0.152, rel=0.2)


def test_silicon_below_1100_nm_is_green_2008_with_its_absorption():
    with pytest.warns(SimulationWarning, match="dn/dT at 0.532 µm is extrapolated from Frey 2006's fit") as caught:
        si = Silicon(wavelength=0.532)
    ours = [str(w.message) for w in caught if issubclass(w.category, SimulationWarning)]
    assert len(ours) == 1 and "refractive index" not in ours[0]  # the index is Green's: only dn/dT is extrapolated
    assert "dn/dT: extrapolated from Frey 2006's 1.1-5.6 µm fit at 0.532 µm" in si.thermal.source
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", SimulationWarning)
        assert si.thermal.dn_dT == silicon_dn_dT(295.0, 0.532)  # the value itself is Frey's fit there, as before
    n, k = 4.151, 3.3108e-2  # Green 2008's row at 0.53 µm, next to 0.54 µm's 4.112, 3.0295e-2
    assert np.sqrt(si.permittivity).real == pytest.approx(n + (4.112 - n) * 0.2, abs=1e-9)
    assert np.sqrt(si.permittivity).imag == pytest.approx(k + (3.0295e-2 - k) * 0.2, abs=1e-9)
    assert Silicon(wavelength=1.55).permittivity == silicon_refractive_index(1.55, 295.0) ** 2  # Frey, as before


def test_duh_2020s_index_of_hot_silicon_at_561_nm():
    """Duh et al. 2020, Methods, Eqs. 1-2: n = 2.88e-4 (T - 300) + 3.98, k = 1.04e-2 exp(T / 353 K)."""
    assert silicon_duh_index(300.0) == pytest.approx(3.98 + 1.04e-2 * np.exp(300 / 353) * 1j)
    assert silicon_duh_index(700.0) == pytest.approx(3.98 + 2.88e-4 * 400 + 1.04e-2 * np.exp(700 / 353) * 1j)
    with pytest.warns(SimulationWarning, match="extrapolated"):
        silicon_duh_index(1200.0)
    hot = Silicon(T=600.0, wavelength=0.561, optics="duh2020")
    assert hot.permittivity == pytest.approx(silicon_duh_index(600.0) ** 2)
    assert hot.thermal.dn_dT == 2.88e-4 and hot.thermal.at(400.0).dn_dT == 2.88e-4  # along the curve too
    with pytest.raises(ValueError, match="561"):
        Silicon(wavelength=0.6328, optics="duh2020")


def test_the_reference_sets_hold_their_sources_values():
    gold = Gold().thermal
    assert (gold.conductivity, gold.density) == (317.0, 19320.0)  # Ho, Powell & Liley 1972; NIST XCOM
    assert gold.heat_capacity == pytest.approx(129.06, abs=0.01)  # 25.42 J/(mol K) / 196.967 g/mol
    water = Water().thermal  # NIST WebBook at 298 K
    assert (water.conductivity, water.heat_capacity, water.density) == (0.60627, 4181.4, 997.09)
    assert Aluminium().thermal.heat_capacity == pytest.approx(897.2, abs=0.1)  # JANAF 24.209 J/(mol K)
    assert Sapphire().thermal.heat_capacity == 779.0  # Ditmars 1982, 300 K
    assert Sapphire().thermal.conductivity == pytest.approx(np.sqrt(35.1 * 33.0))
    assert Quartz().thermal.conductivity == pytest.approx(np.sqrt(11.7 * 6.5))
    assert CalciumFluoride().thermal.conductivity == 9.71
    assert FusedSilica().thermal.conductivity == 1.38
    assert SiliconNitride().thermal.conductivity == 3.0


def test_each_papers_set_is_what_the_paper_used_and_the_rest_from_the_reference():
    from phofo_sim.materials.dispersive import paper_set
    from phofo_sim.materials.gold import _GOLD_REFERENCE

    baffou = Gold(thermal="baffou2011")
    assert baffou.volumetric_heat_capacity == pytest.approx(19320.0 * 129.0)
    assert Water(thermal="baffou2011").volumetric_heat_capacity == pytest.approx(1000.0 * 4187.0)
    setoura = Sapphire(thermal="setoura2013").thermal  # k only: ρ and c_p are the reference set's
    assert setoura.conductivity == 42.0 and setoura.heat_capacity == 779.0 and "from the reference" in setoura.source
    assert Sapphire(thermal="rouxel2020").volumetric_heat_capacity == pytest.approx(3.1e6)  # given as ρ c_p
    assert Gold(thermal="panais2023").volumetric_heat_capacity == pytest.approx(2.49e6)
    fiedler = SiliconNitride(thermal="fiedler2025")
    assert fiedler.thermal.conductivity == 32.0 and fiedler.volumetric_heat_capacity == pytest.approx(3440.0 * 700.0)
    with pytest.raises(ValueError, match="Unknown thermal set"):
        Gold(thermal="nobody2000")
    # a paper's set gives ρ c_p, or c_p and the density
    with pytest.raises(ValueError, match="ρ c_p alone"):
        paper_set("both", "nobody", _GOLD_REFERENCE, volumetric=2.5e6, density=19300.0)
    given = paper_set("only", "nobody", _GOLD_REFERENCE, volumetric=2.5e6)
    assert given.density == 19320.0 and given.density * given.heat_capacity == pytest.approx(2.5e6)
    assert given.conductivity == 317.0 and "k from the reference set" in given.source


def test_the_liquids_and_calcium_fluoride_are_no_solids_and_each_can_take_a_given_permittivity():
    for material in (Water(), Glycerol(), CalciumFluoride()):
        assert material.is_thermal and not material.is_solid
    assert Gold(permittivity=-11.573 + 1.259j).permittivity == -11.573 + 1.259j
    water = Water(0.6328, "baffou2011", 1.78)  # by place: wavelength, thermal, permittivity, as each of them takes
    assert (water.wavelength, water.thermal.conductivity, water.permittivity) == (0.6328, 0.60, 1.78)
    assert water.name == "water (0.6328 µm)" and SiliconNitride().name == "SiN (0.532 µm)"


@pytest.mark.parametrize("metal, name", [(Gold, "Au"), (Aluminium, "Al")])
def test_a_metal_with_light_and_heat_is_the_solid_of_its_electrode(metal, name):
    """One set of constants: `Gold()` moves, and expands when heated, as `electrode_metal("Au")` does."""
    from phofo_sim.materials import ElasticConstants, electrode_metal, isotropic_stiffness
    from phofo_sim.physics.mechanics.cooldown import expansion_record

    whole, electrode = metal(), electrode_metal(name)
    assert whole.is_solid and whole.is_thermal and whole.permittivity.imag > 0
    assert np.array_equal(whole.stiffness, electrode.stiffness) and whole.density == electrode.density
    assert np.array_equal(metal(mechanics="4K").stiffness, electrode_metal(name, "4K").stiffness)
    assert np.array_equal(whole.heating_expansion(), electrode.heating_expansion())
    assert expansion_record(whole.thermal_expansion) == name  # a run folder keeps it by its name
    assert not any(c.value == "not set" for c in whole.constants)  # the summary: α is known
    # without mechanics: light and heat only
    still = metal(mechanics=None)
    assert still.is_thermal and not still.is_solid and still.permittivity == whole.permittivity
    # a film's own constants
    film = metal(mechanics=ElasticConstants(60e9, 0.4, source="our film"), film_stress=1e8)
    assert film.stiffness == pytest.approx(isotropic_stiffness(60e9, 0.4))
    assert film.film_stress == pytest.approx([1e8, 1e8, 0, 0, 0, 0])
    assert [c.source for c in film.constants if c.name == "Young's modulus E"] == ["given: our film"]
    with pytest.raises(ValueError, match="Unknown elastic set '77K'"):
        metal(mechanics="77K")
    with pytest.raises(ValueError, match="film stress needs elastic constants"):
        metal(mechanics=None, film_stress=1e8)


def test_silica_sapphire_and_quartz_are_one_material_each_with_one_density():
    """The oxide film and the sapphire substrate are `FusedSilica` and `Sapphire` without heat."""
    from phofo_sim.materials import crystal_z_at, sapphire_crystal, sapphire_expansion, thermal_oxide

    glass, oxide = FusedSilica(), thermal_oxide()
    assert np.array_equal(glass.stiffness, oxide.stiffness) and np.array_equal(glass.dielectric, oxide.dielectric)
    assert oxide.permittivity == 1.444**2 and oxide.thermal is None and oxide.name == "SiO2 (type II, 1300 K)"
    assert thermal_oxide(dielectric=4.2).dielectric == pytest.approx(4.2 * np.eye(3))
    assert glass.heating_expansion()[:3] == pytest.approx(5.3e-7, rel=0.02)  # SRM 739

    sapphire, substrate = Sapphire(), sapphire_crystal()
    assert np.array_equal(sapphire.stiffness, substrate.stiffness) and substrate.thermal is None
    T = np.array([4.0, 77.0, 300.0, 700.0])
    assert np.array_equal(sapphire.thermal_expansion(T), sapphire_expansion("c-plane")(T))
    a_plane = Sapphire(rotation=crystal_z_at(0.0))  # c along x
    assert a_plane.thermal_expansion(T) == pytest.approx(sapphire_expansion("a-plane")(T), abs=1e-18)
    tilted = Sapphire(rotation=crystal_z_at(30.0)).heating_expansion()  # c at 30° in the plane
    tensor = np.array([[tilted[0], tilted[5]], [tilted[5], tilted[1]]])
    assert np.linalg.eigvalsh(tensor) == pytest.approx([5.062e-6, 5.802e-6], rel=1e-3)

    for material in (glass, oxide, sapphire, substrate, Quartz()):
        assert material.is_solid
        assert material.thermal is None or material.thermal.density == material.density
    for still in (FusedSilica(mechanics=None), Sapphire(mechanics=None), Quartz(mechanics=None)):
        assert still.is_thermal and not still.is_solid and not still.is_piezoelectric and still.dielectric is not None
    with pytest.raises(ValueError, match="give it to Material"):
        Sapphire(mechanics="mine")


def test_silicon_nitride_is_a_film_with_constants_that_can_be_given():
    from phofo_sim.materials import SILICON_NITRIDE_THERMAL_SETS, ElasticConstants, isotropic_stiffness

    film = SiliconNitride(film_stress=1.1e9)
    assert film.is_solid and film.film_stress == pytest.approx([1.1e9, 1.1e9, 0, 0, 0, 0])
    assert film.stiffness == pytest.approx(isotropic_stiffness(255e9, 0.23))
    assert SiliconNitride(mechanics="vlassak1992").stiffness == pytest.approx(isotropic_stiffness(222e9, 0.28))
    own = SiliconNitride(mechanics=ElasticConstants(240e9, 0.25), expansion=2.3e-6)
    assert own.stiffness == pytest.approx(isotropic_stiffness(240e9, 0.25))
    assert own.heating_expansion()[:3] == pytest.approx(2.3e-6) and own.thermal.conductivity == 3.0
    # α near room temperature, the mean of six films, with every paper's set; no α(T), so a cooldown refuses it
    assert np.mean([1.45, 1.28, 1.06, 1.51, 1.29, 1.55]) == pytest.approx(1.36, abs=0.005)
    for name in SILICON_NITRIDE_THERMAL_SETS:
        assert SiliconNitride(thermal=name).heating_expansion()[:3] == pytest.approx(1.36e-6)
    assert film.thermal_expansion is None
    assert not SiliconNitride(mechanics=None).is_solid
    with pytest.raises(ValueError, match="part of its thermal set"):
        SiliconNitride(thermal=None, expansion=2.3e-6)


def test_the_surface_damping_of_small_gold_spheres_is_berciauds():
    """Berciaud et al. 2005: γ(R) = γ₀ + A v_F / R with ħΩ_p 9.0 eV, ħγ₀ 70 meV, v_F 1.4 nm/fs, A = 0.25."""
    from phofo_sim.materials import gold_surface_damped

    bulk = Gold(0.52).permittivity
    assert gold_surface_damped(bulk, 0.52, 1e6) == pytest.approx(bulk, abs=1e-8)  # a 1 m sphere: 2e-10 eV
    small = Gold(0.52, radius=0.005)
    assert small.permittivity.imag > bulk.imag  # the surface damps: more loss
    # by hand: ħω = 1.23984/0.52 eV, ħ A v_F / R = 6.5821e-16 * 0.25 * 1.4e6 / 5e-9 eV = 46.07 meV
    w, s = 1.239841984 / 0.52, 6.582119569e-16 * 0.25 * 1.4e6 / 5e-9
    expected = bulk + 81 / (w**2 + 1j * w * 0.07) - 81 / (w**2 + 1j * w * (0.07 + s))
    assert small.permittivity == pytest.approx(expected, abs=1e-12)
    assert Gold(0.52, radius=0.005, surface_damping=0.75).permittivity.imag > small.permittivity.imag
    given = Gold(0.52, permittivity=-4.0 + 2.5j, radius=0.005)  # the correction on a given bulk ε
    assert given.permittivity == pytest.approx(gold_surface_damped(-4.0 + 2.5j, 0.52, 0.005))
    with pytest.raises(ValueError, match="positive"):
        Gold(radius=0.0)


def test_air_and_fused_silica_follow_their_papers_curves_in_t():
    """Lemmon & Jacobsen 2004's check value (Table V: 26.3529 mW/(m K), air at 300 K and zero density, which the
    1 atm residual raises by 0.1%) and NSRDS-8's Table 14; both sets lie on their curves from 300 K."""
    from phofo_sim.materials import Air, FusedSilica, air_conductivity, fused_silica_thermal

    assert air_conductivity(300.0) == pytest.approx(0.0263529, rel=2e-3)
    assert air_conductivity(1548.0) == pytest.approx(0.094, rel=1e-3)  # the top of Duh 2020's Table 1 range
    assert fused_silica_thermal(900.0).conductivity == pytest.approx(2.48)
    assert fused_silica_thermal(255.0).conductivity == pytest.approx(1.29, abs=0.005)  # Duh 2020's low end
    for material in (Air(thermal="lemmon2004"), FusedSilica(thermal="powell1966")):
        assert material.thermal.follows_curve and material.thermal.temperature == 300.0
        assert material.thermal.at(700.0).conductivity > 1.3 * material.thermal.conductivity
