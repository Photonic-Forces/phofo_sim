"""A gold sphere in water in a plane wave against the Mie series: a FEM solve, not part of the default run.

The gold sphere of benchmarks/mie_absorption.py at the benchmark's smoke level and on its plasmon alone: σ_abs and
σ_ext, the heat source made of the absorbed density, and what ``driven.solve`` refuses of a plane wave. What needs
no solve is tests/test_plane_wave.py; the benchmark at every size parameter is ``pytest -m slow`` in
test_benchmarks.py.

python -m pytest tests/manual/test_plane_wave_sphere.py -s
"""

from __future__ import annotations

import numpy as np
import pytest

from phofo_sim import driven, units
from phofo_sim.benchmarks import mie_absorption, references

GOLD_SIZE = 0.75  # x = n_medium k R of the gold sphere in water: on its plasmon


@pytest.fixture(scope="module")
def gold():
    """The benchmark's quarter gold sphere in water at smoke level, solved at one frequency."""
    sphere = mie_absorption.SPHERES["gold"]
    model = mie_absorption.build("gold", "smoke")
    k = GOLD_SIZE / (np.sqrt(sphere["medium"]) * sphere["radius"])  # µm⁻¹
    frequency = float(k * units.SPEED_OF_LIGHT / units.METRES_PER_MICROMETRE / (2 * np.pi))
    wave = driven.plane_wave((0, 0, 1), (1, 0, 0), background=sphere["medium"])
    order = mie_absorption.LEVELS["smoke"]["order"]
    response = driven.solve(model, wave, [frequency], order=order, quiet=True)
    return sphere, model, wave, response


def test_a_gold_sphere_absorbs_and_extinguishes_as_mie_says(gold):
    sphere, model, wave, response = gold
    assert response.symmetry == {"x": "pec", "y": "pmc"}  # taken from the wave
    sigma = driven.cross_sections(response)
    q_ext, q_abs = mie_absorption.mie_efficiencies(sphere["permittivity"], sphere["medium"], GOLD_SIZE)
    area = np.pi * sphere["radius"] ** 2
    tolerance = references("mie_absorption")["smoke"]["rel_tol"]
    assert sigma["absorption"][0] / area == pytest.approx(q_abs, rel=tolerance)
    assert sigma["extinction"][0] / area == pytest.approx(q_ext, rel=tolerance)
    assert sigma["scattering"][0] > 0
    assert "σ_abs" in response.table()
    with pytest.raises(ValueError, match="cross_sections"):
        response.power()


def test_the_heat_source_carries_the_power_absorbed(gold):
    sphere, model, wave, response = gold
    source = driven.heat_source(response, 0)
    absorbed = driven.cross_sections(response)["absorption"][0] * 1e-12 * wave.intensity()  # W
    assert 1e-18 / source.scale == pytest.approx(absorbed, rel=1e-6)  # the density is q in W/m³, on µm³


def test_a_plane_wave_refuses_the_wrong_class_and_a_pml_that_is_not_background(gold):
    sphere, model, wave, response = gold
    with pytest.raises(ValueError, match="symmetry class"):
        driven.solve(model, wave, [3e14], symmetry={"x": "pmc", "y": "pmc"}, quiet=True)
    other = driven.plane_wave((0, 0, 1), (1, 0, 0), background=1.0)
    with pytest.raises(ValueError, match="PML region 'pml'"):
        driven.solve(model, other, [3e14], quiet=True)
