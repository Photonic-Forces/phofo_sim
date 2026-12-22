"""The sums over thermal modes (om.thermal_mode_forces, thermo_optic.mode_couplings) against the integrals they
replace.

The photothermal force and the thermo-optic shift are linear in the temperature, so for the thermal modes they are
assembled once as functionals on the thermal space and applied to each mode's DOF vector. Each must be the integral
of that mode's field (om.thermal_force, ThermalModes.thermo_optic_shift), on the heated bar of
benchmarks.heated_bar.
"""

import numpy as np
import pytest
from small_models import optical_field

from phofo_sim import mechanics, thermal
from phofo_sim.benchmarks import heated_bar
from phofo_sim.physics.optomechanics import thermal_force, thermal_mode_forces
from phofo_sim.physics.thermal import thermo_optic

SYMMETRIC = {"x": "symmetric", "y": "symmetric", "z": "symmetric"}


def test_the_force_of_each_thermal_mode_is_thermal_force_of_its_field():
    model = heated_bar.build_model(0.25, 2)
    source = thermal.uniform(model, ["si"])
    thermal_modes = thermal.modes(model, n_modes=12, source=source, order=2, quiet=True)
    modes = mechanics.solve(model, near=1.5e9, n_modes=2, symmetry=SYMMETRIC, order=2, q_min=0, quiet=True)
    omega = 2 * np.pi * 1e9
    coefficients = thermal_modes.coefficients(omega)
    for mode in modes:
        totals, volumes = thermal_mode_forces(model, thermal_modes, mode, omega)
        each = [thermal_force(model, thermal_modes.field(k), mode) for k in range(len(thermal_modes))]
        expected = np.array([total for total, _ in each]) * coefficients
        expected_volumes = np.array([volume for _, volume in each]) * coefficients
        # to round-off of the largest: a thermal mode whose force nearly cancels is a small difference of integrals
        assert totals == pytest.approx(expected, rel=1e-10, abs=1e-12 * np.abs(expected).max())
        assert volumes == pytest.approx(expected_volumes, rel=1e-10, abs=1e-12 * np.abs(expected_volumes).max())
        assert np.abs(totals).max() > 0
    # a mode that the even temperature cannot push: every force is 0, as thermal_force says
    sideways = mechanics.solve(
        model, near=1.5e9, n_modes=1, symmetry=dict(SYMMETRIC, y="antisymmetric"), order=2, q_min=0, quiet=True
    )
    totals, volumes = thermal_mode_forces(model, thermal_modes, sideways[0], omega)
    assert not totals.any() and not volumes.any()


def test_the_coupling_of_each_thermal_mode_is_the_shift_of_its_field():
    model = heated_bar.build_model(0.25, 3)
    light = optical_field(model)
    source = thermal.absorption(model, light)
    modes = thermal.modes(model, n_modes=12, source=source, order=3, quiet=True)
    G, per_watt = thermo_optic.mode_couplings(modes, light)
    shifts = np.array([modes.thermo_optic_shift(light, modes.field(k)).real for k in range(len(modes))])
    largest = np.abs(modes.vectors[: model.mesh.nv]).max(axis=0)
    expected = np.abs(shifts) / largest
    assert G == pytest.approx(expected, rel=1e-10, abs=1e-12 * expected.max())  # round-off of the largest, as above
    expected = shifts * modes.weights * modes.taus
    assert per_watt == pytest.approx(expected, rel=1e-10, abs=1e-12 * np.abs(expected).max())
    # the functional is that of any field of the problem: the static response too
    response = thermal.respond(model, source, order=3, quiet=True)
    direct = response.thermo_optic_shift(light, response.temperature(0))
    assert response.thermo_optic_functional(light) @ response.temperature(0).vec.FV().NumPy() == pytest.approx(
        direct, rel=1e-10
    )
