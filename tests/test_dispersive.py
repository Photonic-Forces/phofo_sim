"""ε(ω) in the optical solves (``dispersive=True``): against the exact Mie pole and spectrum of a metal sphere, and against
solves with the materials made anew at each frequency."""

import dataclasses
import warnings

import numpy as np
import pytest
from ngsolve import CF, H1, FESpace, GridFunction, x, y, z

import phofo_sim as ps
from phofo_sim import driven, modal, optics
from phofo_sim.benchmarks import mie_absorption, mie_sphere, plasmon_modes
from phofo_sim.geom import metasurface
from phofo_sim.geom import primitives as P
from phofo_sim.materials import Aluminium, Drude, DrudeModel, FusedSilica, Gold, Isotropic, Silicon, Vacuum, Water
from phofo_sim.materials.optical_data import GOLD, optical_data_from_record
from phofo_sim.mesh.meshing import preset
from phofo_sim.messages import SimulationWarning
from phofo_sim.model import PMLSpec, Structure
from phofo_sim.physics.optics.mode_volume import ModeVolume
from phofo_sim.physics.optomechanics.g0 import Coupling
from phofo_sim.physics.problem import pml_set
from phofo_sim.physics.thermal.sources import optical_energy
from phofo_sim.units import SPEED_OF_LIGHT, optical_frequency, quality_factor

RADIUS = mie_sphere.SPHERE_RADIUS
GUESS = 0.857 - 0.221j  # µm⁻¹, near the dipole plasmon of the sphere at ε = -2.6 + 0.1i
ALONG_Z = {"x": "pmc", "y": "pmc", "z": "pec"}


def hertz(wavelength):
    return SPEED_OF_LIGHT / wavelength * 1e6


# ------------------------------------------------------------------------------------------------- the materials
def test_a_material_taken_to_another_wavelength_is_the_one_made_there():
    for make, there in ((Gold, 0.65), (Aluminium, 0.5), (FusedSilica, 0.8), (Water, 0.6), (Silicon, 1.31)):
        moved, made = make().at(there), make(wavelength=there)
        assert moved.permittivity == pytest.approx(made.permittivity, rel=1e-12), make
        assert make().at(frequency=hertz(there)).permittivity == pytest.approx(made.permittivity, rel=1e-9), make
    assert Gold(permittivity=-5 + 1j).optical_data is None
    with pytest.raises(ValueError):
        Gold().at(50.0)


def test_epsilon_at_a_complex_frequency():
    """A Drude metal is evaluated there. Data is continued to first order, here checked with a Drude metal as data: off by
    the second derivative, ½ (ω''/ω')² ω² ∂²ε/∂ω² = 3 (ω''/ω')² ω_p²/ω² without damping."""
    drude = DrudeModel(9.5, 2.16e15, 1.7e13, "metal")
    frequency = 560e12 * (1 - 0.04j)
    value, slope = drude.at(frequency)
    assert value == pytest.approx(9.5 - 2.16e15**2 / (frequency * (frequency + 1.7e13j)), rel=1e-12)
    ahead = drude.at(frequency * (1 + 1e-6))[0]
    assert slope == pytest.approx((ahead - value) / 1e-6, rel=1e-4)
    on_axis, slope = drude.at(560e12)
    second = 3 * 0.04**2 * (2.16e15 / 560e12) ** 2
    assert abs(on_axis - 0.04j * slope - value) == pytest.approx(second, rel=0.1)
    on_axis, slope = GOLD.at(560e12)
    assert GOLD.at(frequency)[0] == pytest.approx(on_axis - 0.04j * slope, rel=1e-9)


def test_a_lorentz_term_is_exact_at_a_complex_frequency():
    """The gold of Lalanne et al. 2019, Fig. 7a, as printed there, and its slope against a difference."""
    omega = 2.84e15 * (1 - 0.022j)
    printed = 6 - 1.317e16**2 / (omega**2 + 6.216e13j * omega)
    printed -= 1.5 * 4.572e15**2 / (omega**2 - 4.572e15**2 + 1.332e15j * omega)
    gold = plasmon_modes.antenna_metals()[1]
    value, slope = gold.optical_data.at(omega / 2 / np.pi)
    assert value == pytest.approx(printed, rel=1e-12)
    ahead, behind = (gold.optical_data.at(omega * (1 + step) / 2 / np.pi)[0] for step in (1e-5, -1e-5))
    assert slope == pytest.approx((ahead - behind) / 2e-5, rel=1e-7)
    assert "Lorentz term 1: resonance" in [constant.name for constant in gold.constants]
    for wrong in ((1.5, 7e14), (1.5, 0.0, 2e14), (1.5, 7e14, -1.0)):
        with pytest.raises(ValueError, match="a Lorentz term is"):
            Drude(6.0, 2e15, 1e13, lorentz=[wrong])


def test_optical_data_comes_back_from_its_record():
    import json

    from phofo_sim.io.runs import decode, encode

    bound = Drude(6.0, 2.1e15, 9.9e12, lorentz=[(1.5, 7.3e14, 2.1e14)])
    materials = (Gold(), Gold(radius=0.02), Silicon(), Drude(9.5, 2.16e15, 1.7e13), bound, Water())
    for data in (m.optical_data for m in materials):
        again = optical_data_from_record(decode(json.loads(json.dumps(encode(data.record())))))
        assert again.at(500e12) == data.at(500e12) and again.limits == data.limits
    assert optical_data_from_record(None) is None


# ------------------------------------------------------------------------------------------------- the modes
def drude():
    """A Drude metal with ε near -2.6 where the sphere has its plasmon."""
    there = SPEED_OF_LIGHT * 1e6 * GUESS.real / 2 / np.pi
    return Drude(1.0, there * np.sqrt(3.6), there * 0.03, wavelength=2 * np.pi / GUESS.real, stiffness=np.eye(6) * 1e11,
                 density=19320.0, photoelastic=np.zeros((6, 6)))  # fmt: skip


def exact_pole(data, radius=RADIUS):
    """The dipole plasmon of a sphere whose ε follows the frequency, in Hz: the root of the Mie resonance condition with
    ε at the complex frequency of the root itself."""

    def mismatch(k):
        eps = data.at(complex(optical_frequency(k**2)))[0]
        return np.log(mie_sphere._resonance_near(GUESS, 1, "TM", (eps,), (radius,)) / k)

    k, step = GUESS, 1e-6
    for _ in range(50):
        off = mismatch(k)
        change = -off * step / (mismatch(k * (1 + step)) - off)
        k = k * np.exp(change)
        if abs(change) < 1e-12:
            return complex(optical_frequency(k**2))
    raise AssertionError("no root")


@pytest.fixture(scope="module")
def plasmon():
    """(The model, the settled dipole plasmon of a Drude sphere from 4% off, the exact frequency.)"""
    metal = drude()
    exact = exact_pole(metal.optical_data)
    structure = Structure(
        mie_sphere.geometry(0.2, pml_outer_radius=3.0, octant=True),
        {"si": metal, "air": Vacuum(), "pml": Vacuum()},
        mirrors=("x", "y", "z"),
        pml=PMLSpec(regions=("pml",), radius=1.0, thickness=2.0, optical_strength=3j),
        nominal={"optics": exact.real},
        zones={"si": 0.2, "air": 0.4, "pml": 0.7},
        name="Drude sphere octant",
    )
    model = structure.mesh("smoke", quiet=True)
    options = dict(symmetry=ALONG_Z, order=3, q_min=0, quiet=True)
    modes = optics.solve(model, near=1.04 * exact.real, n_modes=1, dispersive=True, **options)
    return model, modes, exact


def test_the_plasmon_of_a_drude_sphere_is_the_mie_pole(plasmon):
    model, modes, exact = plasmon
    (mode,) = modes
    assert abs(mode.frequency / exact - 1) < 2e-4  # 6e-5
    assert mode.Q == pytest.approx(quality_factor(exact), rel=1e-3)
    assert mode.permittivities["si"] == pytest.approx(model.materials["si"].optical_data.at(mode.frequency), rel=1e-5)
    assert mode.residual < 1e-9
    assert "each mode's own frequency" in modes.table()
    assert model.for_mode(mode).materials["si"].permittivity == mode.permittivities["si"][0]
    assert model.materials["si"].permittivity != mode.permittivities["si"][0]  # the model stays as it was


def test_several_modes_each_settle_at_their_own_epsilon():
    """The modes of a silicon strip in a metal box, 201 to 277 THz: each is the mode of the model made with silicon's ε at
    its own frequency, which moves it by up to 1% from where one ε for all puts it."""
    from test_driven import _strip

    structure = _strip(0.2645, 0.11)
    structure.materials.update({r: Silicon() for r in structure.materials if r.startswith("core")})
    model = structure.mesh("smoke", quiet=True)
    options = dict(symmetry={"y": "pec", "z": "pmc"}, order=2, q_min=0, quiet=True)
    modes = optics.solve(model, near=230e12, n_modes=5, dispersive=True, **options)
    assert len(modes) == 5 and len({round(m.frequency.real / 1e9) for m in modes}) == 5
    fixed = optics.solve(model, near=230e12, n_modes=5, **options)
    for mode in modes:
        there = optics.solve(model.at(mode.frequency), near=1.0002 * mode.frequency.real, n_modes=1, **options)[0]
        assert there.frequency == pytest.approx(mode.frequency, rel=1e-6)
        assert mode.permittivities["core"][0] == pytest.approx(Silicon().at(frequency=mode.frequency).permittivity)
    assert max(min(abs(f / m.frequency - 1) for f in fixed.frequencies) for m in modes) > 1e-3


def test_what_is_computed_from_a_dispersive_mode_takes_its_own_epsilon(plasmon):
    """The shift of the plasmon with the radius, against the exact pole of a larger sphere, ε following ω; and the energy
    and the mode volume, against the model with that ε."""
    model, (mode,), _ = plasmon
    data, step = model.materials["si"].optical_data, 1e-4
    exact = np.log(exact_pole(data, RADIUS * (1 + step)) / exact_pole(data, RADIUS * (1 - step))) / (2 * step)
    solid = model.mesh.Materials("si")
    dilation = GridFunction(FESpace([H1(model.mesh, order=3, complex=True, definedon=solid)] * 3))
    for component, value in zip(dilation.components, (x, y, z)):
        component.Set(value, definedon=solid)
    coupling = Coupling(model, 3, 9, 8)
    try:
        with pml_set(model.mesh, model.pml("optics")):
            prepared = coupling.prepared(mode)
            extended = coupling.extension.extend(CF(tuple(dilation.components)))
            own = coupling.for_mode(mode)
            assert own is not coupling and own.extension is coupling.extension and own.for_mode(mode) is own
            shifts = own.shifts(mode.field, prepared, dilation.components, extended, [], dissipative=True)
    finally:
        coupling.close()
    assert prepared["mass_product"] == pytest.approx(1, abs=1e-9)  # xᵀ M x with the M of this mode
    assert abs(shifts["moving_boundary_qnm"] - exact) < 5e-3 * abs(exact)

    at_mode = model.for_mode(mode)
    unmarked = dataclasses.replace(mode, permittivities=None)
    assert optical_energy(model, mode) == pytest.approx(optical_energy(at_mode, unmarked), rel=1e-12)
    volumes = [ModeVolume(*pair).volume((0.1, 0.1, 0.3)) for pair in ((model, mode), (at_mode, unmarked))]
    assert volumes[0] == pytest.approx(volumes[1], rel=1e-9)


def test_dispersive_modes_are_saved_with_their_epsilon(plasmon, tmp_path):
    model, modes, _ = plasmon
    folder = ps.save(tmp_path / "plasmon", plasmon=modes)
    with warnings.catch_warnings():
        warnings.simplefilter("error")  # the residual with the reassembled M of this mode holds
        run = ps.load(folder, quiet=True)
    again = run["plasmon"][0]
    assert again.permittivities == modes[0].permittivities and again.residual < 1e-9
    data = run["plasmon"].model.materials["si"].optical_data
    assert data == model.materials["si"].optical_data


def test_what_a_dispersive_mode_solve_refuses(plasmon):
    model = plasmon[0]
    with pytest.raises(ValueError, match="not a window"):
        optics.solve(model, window=(30e12, 50e12), symmetry=ALONG_Z, dispersive=True)
    plain = model._with_materials({**model.materials, "si": Isotropic(permittivity=-2.6)}, None)
    with pytest.raises(ValueError, match="no material of the model has optical data"):
        optics.solve(plain, near=40e12, symmetry=ALONG_Z, dispersive=True)


def test_a_metal_with_epsilon_from_elsewhere_gives_a_warning(plasmon):
    from phofo_sim.physics.optics.dispersion import warn_if_metals_off

    model = plasmon[0]
    here = model.materials["si"].wavelength
    with pytest.warns(SimulationWarning, match="dispersive=True"):
        warn_if_metals_off(model, [hertz(here), hertz(0.8 * here)], "the light at")
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        warn_if_metals_off(model, [hertz(here), hertz(0.98 * here)], "the light at")


# ------------------------------------------------------------------------------------------------- the driven solves
@pytest.fixture(scope="module")
def gold_sphere():
    """A quarter of a gold sphere of radius 50 nm in water, its materials made at 530 nm."""
    radius, longest = 0.05, 0.65 / 1.33
    start, thickness = radius + 0.25 * longest, 0.75 * longest
    gold, water = Gold(0.53), Water(0.53)
    structure = mie_absorption.sphere_structure(
        mie_absorption.geometry(radius, 0.4 * radius, start, start + thickness),
        {"sphere": gold, "medium": water, "pml": water},
        0.4 * radius, 1.2 * radius, start, thickness, hertz(0.53), "gold sphere",
    )  # fmt: skip
    return structure.mesh("smoke", settings=preset("smoke", order=2), quiet=True), radius


def test_the_spectrum_of_a_gold_sphere_in_water_is_mies(gold_sphere):
    """σ_abs and σ_ext across the plasmon, each wavelength with the ε of gold and of water there; with the ε of 530 nm the
    absorption at 650 nm would be 8 times the exact one."""
    model, radius = gold_sphere
    wavelengths = np.array([0.45, 0.53, 0.57, 0.65])
    wave = driven.plane_wave((0, 0, 1), (1, 0, 0), background=model.materials["medium"])
    response = driven.solve(model, wave, hertz(wavelengths), quiet=True, dispersive=True)
    sigma = driven.cross_sections(response)
    for i, wavelength in enumerate(wavelengths):
        gold, water = Gold(wavelength).permittivity, Water(wavelength).permittivity.real
        size = 2 * np.pi * np.sqrt(water) / wavelength * radius
        extinction, absorption = mie_absorption.mie_efficiencies(gold, water, size)
        assert sigma["absorption"][i] / (np.pi * radius**2) == pytest.approx(absorption, rel=1e-2), wavelength
        assert sigma["extinction"][i] / (np.pi * radius**2) == pytest.approx(extinction, rel=1e-2), wavelength
    assert "ε at each frequency" in response.table()
    # one frequency: as the model made with that ε
    wave = driven.plane_wave((0, 0, 1), (1, 0, 0), background=Water(0.65))
    alone = driven.solve(response.model_at(3), wave, hertz(0.65), quiet=True)
    assert np.allclose(alone.solutions[:, 0], response.solutions[:, 3], rtol=0, atol=1e-9 * abs(alone.solutions).max())
    heat = driven.heat_source(response, 3)
    assert list(heat.volume) == ["sphere"]

    with pytest.raises(ValueError, match="one ε for all frequencies"):
        modal.aaa(response)
    with pytest.raises(ValueError, match="one ε for all frequencies"):
        modal.project(response, [])


def test_what_a_dispersive_driven_solve_refuses(gold_sphere):
    model = gold_sphere[0]
    water = model.materials["medium"]
    number = driven.plane_wave((0, 0, 1), (1, 0, 0), background=water.permittivity.real)
    with pytest.raises(ValueError, match="Give plane_wave the materials"):
        driven.solve(model, number, hertz(0.6), quiet=True, dispersive=True)
    wave = driven.plane_wave((0, 0, 1), (1, 0, 0), background=water)
    with pytest.raises(ValueError):  # outside the data of gold or water, before the first solve
        driven.solve(model, wave, [hertz(0.6), hertz(0.1)], quiet=True, dispersive=True)
    with pytest.raises(ValueError, match="for the optics"):
        driven.solve(model, driven.point_force((0, 0, 0), (0, 0, 1), 0.01), 1e9, quiet=True, dispersive=True)


def test_a_periodic_cell_takes_epsilon_at_each_frequency():
    """A film of a Drude material (ε from 3.4 to 4.9 here) on silica: R and T of the transfer matrix with the ε of each
    frequency."""
    film, glass = Drude(6.0, 4e14, 1e13, wavelength=1.0), FusedSilica(1.0)
    layer = metasurface.Layer(0.2, Vacuum(), "layer", [metasurface.Inclusion([P.rectangle(5, 5)], film, "film")])
    structure = metasurface.cell({"x": 0.4, "y": 0.4}, [layer], 1.0, substrate=glass)
    model = structure.mesh("smoke", quiet=True)
    frequencies = hertz(np.array([1.2, 1.0, 0.8]))
    wave = driven.incidence(theta=0, polarization="s")
    response = driven.solve(model, wave, frequencies, order=3, quiet=True, dispersive=True)
    for i, frequency in enumerate(frequencies):
        there = (glass.at(frequency=frequency).permittivity.real, film.at(frequency=frequency).permittivity, 1.0)
        k0 = 2 * np.pi * frequency / SPEED_OF_LIGHT * 1e-6
        exact = driven.Stack((0.0, 0.2), there).field(k0, response.k_parallel[i], wave.polarization, "above", 0.0)
        assert response.reflectance[i] == pytest.approx(exact.efficiencies()["R"], abs=5e-3)
        assert response.transmittance[i] == pytest.approx(exact.efficiencies()["T"], abs=5e-3)
    assert np.allclose(response.balance, 1, atol=5e-3)
    # a Stack that does not follow the model's media
    structure.stack = dataclasses.replace(structure.stack, optical_data=())
    with pytest.raises(ValueError, match="optical data of its media"):
        driven.solve(model, wave, frequencies, quiet=True, dispersive=True)


def test_the_modes_of_a_port_take_epsilon_at_each_frequency():
    """A silicon strip in a box: the port's mode and what it is measured with, as of the model made at that frequency."""
    from test_driven import _strip

    structure = _strip(0.2645, 0.11)
    structure.materials.update({r: Silicon() for r in structure.materials if r.startswith("core")})  # and the port's
    model = structure.mesh("smoke", quiet=True)
    te_like, frequencies = {"y": "pec", "z": "pmc"}, [194e12, 215e12]
    source = driven.ports.source("port1")
    options = dict(symmetry=te_like, order=1, quiet=True)
    swept = driven.solve(model, source, frequencies, dispersive=True, **options)
    for i, frequency in enumerate(frequencies):
        alone = driven.solve(model.at(frequency), source, frequency, **options)
        own, other = (r.port_modes.mode("port1", frequency) for r in (swept, alone))
        assert own.effective_index == pytest.approx(other.effective_index, rel=1e-9)
        assert np.allclose(swept.solutions[:, i], alone.solutions[:, 0], rtol=0, atol=1e-6 * abs(alone.solutions).max())
        measured = [driven.ports.measure(r).transmission("port1") for r in (swept, alone)]
        assert measured[0][i] == pytest.approx(measured[1][0], rel=1e-6)
    fixed = driven.solve(model, source, frequencies[1], **options).port_modes.mode("port1", frequencies[1])
    assert abs(fixed.effective_index - own.effective_index) > 1e-3  # the ε of 194 THz is another one
