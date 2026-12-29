"""g0 with a dispersive metal, against the exact plasmon of a sphere, and the dispersion of the materials' data.

A small metal sphere has a dipole plasmon whose frequency hardly depends on its size: ω follows from ε(ω) ≈ -2. With
ε held at one frequency, as in the eigenproblem, a dilation shifts it by -1 instead. The exact shifts are those of the
root of the Mie resonance condition when ε follows the frequency; no integral of the field enters them.
"""

import numpy as np
import pytest
from ngsolve import CF, H1, Conj, FESpace, GridFunction, Integrate, x, y, z

from phofo_sim import optics
from phofo_sim.benchmarks import mie_sphere
from phofo_sim.materials import Aluminium, FusedSilica, Gold, Isotropic, Vacuum
from phofo_sim.materials.optical_data import FUSED_SILICA, GOLD
from phofo_sim.model import PMLSpec, Structure
from phofo_sim.physics.optomechanics.g0 import Coupling
from phofo_sim.physics.problem import pml_set
from phofo_sim.physics.thermal.sources import optical_energy
from phofo_sim.units import optical_frequency

RADIUS = mie_sphere.SPHERE_RADIUS
PERMITTIVITY = -2.6 + 0.1j
DISPERSION = 2 * (1 - PERMITTIVITY)  # ω ∂ε/∂ω of a Drude metal without loss, ε = 1 - (ω_p / ω)²
P11, P12 = 0.12, 0.27  # any numbers: they test the photoelastic term
R33 = 3e-7  # m/V, any number: with a potential of 1 V/µm, Δ(1/ε)_zz = 0.3
POTENTIAL_PHASE = np.exp(0.9j)


def root(permittivity, radius=RADIUS):
    """The dipole plasmon of the sphere, k in µm⁻¹, for an ε that does not depend on the frequency."""
    return mie_sphere._resonance_near(0.857 - 0.221j, 1, "TM", (permittivity,), (radius,))


@pytest.fixture(scope="module")
def plasmon():
    """(The model, the mode, the shifts of a dilation, what they were divided by.)"""
    metal = Isotropic("Drude metal", permittivity=PERMITTIVITY, E=78e9, nu=0.44, rho=19320.0, photoelastic=(P11, P12))
    metal.dispersion = DISPERSION
    metal.electro_optic = np.zeros((6, 3))
    metal.electro_optic[2, 2] = R33
    exact = optical_frequency(root(PERMITTIVITY) ** 2)
    structure = Structure(
        mie_sphere.geometry(0.2, pml_outer_radius=3.0, octant=True),
        {"si": metal, "air": Vacuum(), "pml": Vacuum()},
        mirrors=("x", "y", "z"),
        pml=PMLSpec(regions=("pml",), radius=1.0, thickness=2.0, optical_strength=3j),
        nominal={"optics": exact.real},
        zones={"si": 0.2, "air": 0.4, "pml": 0.7},
        name="metal sphere octant",
    )
    model, order = structure.mesh("smoke", quiet=True), 3
    along_z = {"x": "pmc", "y": "pmc", "z": "pec"}
    modes = optics.solve(model, near=exact.real, n_modes=2, symmetry=along_z, order=order, q_min=0, quiet=True)
    mode = min(modes, key=lambda m: abs(m.frequency - exact))
    assert abs(mode.frequency - exact) < 1e-3 * abs(exact)

    solid = model.mesh.Materials("si")
    dilation = GridFunction(FESpace([H1(model.mesh, order=order, complex=True, definedon=solid)] * 3))
    for component, value in zip(dilation.components, (x, y, z)):
        component.Set(value, definedon=solid)
    potential = GridFunction(H1(model.mesh, order=order, complex=True, definedon=solid))
    potential.Set(-POTENTIAL_PHASE * z, definedon=solid)  # a field of 1 V/µm along z
    coupling = Coupling(model, order, 3 * order, 2 * order + 2)
    try:
        with pml_set(model.mesh, model.pml("optics")):
            prepared = coupling.prepared(mode)
            extended = coupling.extension.extend(CF(tuple(dilation.components)))
            shifts = coupling.shifts(
                mode.field, prepared, dilation.components, extended, dissipative=True, potential=potential
            )
    finally:
        coupling.close()
    return model, mode, shifts, prepared


def exact_shifts():
    """dω̃/ω̃ of a dilation when ε follows the frequency: (moving boundary, photoelastic).

    k = K(ε) / R, so d ln k = -d ln R + a (dε + ω ∂ε/∂ω d ln k) with a = ∂ ln K / ∂ε, solved for d ln k.
    """
    k, step = root(PERMITTIVITY), 1e-5
    a = (root(PERMITTIVITY * (1 + step)) - root(PERMITTIVITY * (1 - step))) / (2 * step * PERMITTIVITY * k)
    of_strain = -(PERMITTIVITY**2) * (P11 + 2 * P12)  # Δε of the strain S = 1 of the dilation
    return -1 / (1 - a * DISPERSION), a * of_strain / (1 - a * DISPERSION)


def test_the_coupling_of_a_plasmon_matches_the_exact_sphere(plasmon):
    """The frequency's hold on ε takes 82% off the shift. The surface form needs a finer mesh: 5% here, 0.1% at half
    the size; with 1/ε of the metal taken as 1 it had the other sign. The photoelastic term was off by its imaginary
    part when ε² was conjugated with the motion."""
    _, _, shifts, prepared = plasmon
    boundary, photoelastic = exact_shifts()
    assert boundary == pytest.approx(-0.17507 - 0.00253j, abs=1e-4)
    assert abs(prepared["dispersion_share"] - (1 + boundary)) < 1e-3
    for key in ("moving_boundary", "moving_boundary_qnm"):
        assert abs(shifts[key] - boundary) < 4e-3 * abs(boundary), key
    assert abs(shifts["moving_boundary_surface_qnm"] - boundary) < 0.08 * abs(boundary)
    assert abs(shifts["photoelastic_qnm"] - photoelastic) < 2e-3 * abs(photoelastic)


def test_the_electro_optic_term_conjugates_the_motion_and_not_the_loss(plasmon):
    """In a field of 1 V/µm along z, Δε_zz = -ε² r33 E_z: the term is ½ ε² r33 E_z* ∫ |E_z|² over the norm, with the
    ε² of the lossy metal as it is. Conjugating that too turns its phase by 4 Im ε / Re ε, 9 degrees here."""
    model, mode, shifts, prepared = plasmon
    along_z = mode.field[2]
    overlap = Integrate(along_z * Conj(along_z), model.mesh, order=6, definedon=model.mesh.Materials("si"))
    expected = 0.5 * PERMITTIVITY**2 * R33 * 1e6 * np.conj(POTENTIAL_PHASE) * complex(overlap).real / prepared["norm"]
    assert abs(shifts["electro_optic"] - expected) < 1e-6 * abs(expected)


def test_heat_and_g0_divide_by_the_same_energy(plasmon):
    """`optical_energy`, for the thermo-optic shift, is the norm of the real g0, with its dispersive part: without it
    the integral of ε|E|² over a plasmon is close to 0 or negative."""
    model, mode, _, prepared = plasmon
    assert optical_energy(model, mode) == pytest.approx(prepared["norm"], rel=1e-6)
    assert prepared["norm"] > 0


def test_metals_have_the_dispersion_of_their_data():
    """Of a formula the derivative; of gold's table within 15% of a Drude model with ε∞ = 9.5, ħω_p = 8.95 eV and
    ħγ = 69 meV; none for a dielectric, or outside the data."""
    n, step = np.sqrt(FUSED_SILICA.permittivity(1.55)).real, 1e-3
    dn = (FUSED_SILICA.nk(1.55 + step) - FUSED_SILICA.nk(1.55 - step)).real / (2 * step)
    assert FUSED_SILICA.slope(1.55) == pytest.approx(-2 * n * 1.55 * dn, rel=1e-5)
    assert FUSED_SILICA.slope(6.7).real > 0  # at the end of the range
    with pytest.raises(ValueError, match="outside the range"):
        GOLD.slope(2.5)
    for wavelength in (0.65, 0.8, 1.0, 1.55):
        w = 1.239842 / wavelength  # eV
        drude = 8.95**2 * (2 * w**2 + 0.069j * w) / (w**2 + 0.069j * w) ** 2
        assert abs(Gold(wavelength).dispersion - drude) < 0.15 * abs(drude), wavelength
    assert Gold(0.8, permittivity=-24 + 1.5j).dispersion == Gold(0.8).dispersion
    assert Gold(5.0, permittivity=-900 + 90j).dispersion == 0
    assert Aluminium(0.6328).dispersion.real > 0 and FusedSilica(1.55).dispersion == 0


def test_a_small_gold_sphere_has_the_dispersion_of_its_surface_damping():
    """The slope of the whole ε(ω, R) between two wavelengths 0.02% apart, less that of the bulk data there."""
    low, high = 0.8 * (1 - 1e-4), 0.8 * (1 + 1e-4)
    added = [Gold(w, radius=0.005).permittivity - Gold(w).permittivity for w in (low, high)]
    expected = -(added[1] - added[0]) / np.log(high / low)
    assert Gold(0.8, radius=0.005).dispersion - Gold(0.8).dispersion == pytest.approx(expected, rel=1e-5)
