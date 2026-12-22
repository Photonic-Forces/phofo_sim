"""ps.convergence: a study refines a structure from a preset, and the state it records shows in the report of every
later mesh of that structure at that preset."""

import pytest
from small_models import HALF_THICKNESS, HALF_WIDTH, LENGTH, strip

import phofo_sim as ps


def volume(model):
    """The silicon volume (µm³): the same on every mesh of the box, so it converges."""
    from ngsolve import CoefficientFunction, Integrate

    return {"volume": Integrate(CoefficientFunction(1.0), model.mesh, definedon=model.mesh.Materials("si"))}


def elements(model):
    """The number of elements: never converges."""
    return {"elements": model.mesh.ne}


def test_a_converged_quantity_marks_the_preset():
    structure = strip()
    assert structure.mesh("smoke", quiet=True).report.convergence == "unknown"
    study = ps.convergence(structure, volume, preset="smoke", tolerance=1e-6, factors=(1.5,), quiet=True)
    assert study.passed and len(study.runs) == 2
    assert study.reference.values["volume"] == pytest.approx(LENGTH * HALF_WIDTH * HALF_THICKNESS, rel=1e-9)
    report = structure.mesh("smoke", quiet=True).report
    assert report.convergence.startswith("yes (volume, smoke")
    assert "convergence yes" in report.status_line()
    assert structure.mesh("medium", quiet=True).report.convergence == "unknown"  # another preset: not studied


def test_a_quantity_that_moves_is_reported_with_its_change():
    """And a tolerance is needed for every quantity."""
    structure = strip()
    study = ps.convergence(
        structure, elements, preset="smoke", tolerance=1e-3, factors=(1.5,), name="count", quiet=True
    )
    assert not study.passed
    assert structure.mesh("smoke", quiet=True).report.convergence.startswith("no (count: elements")
    assert "NOT CONVERGED" in study.table()
    with pytest.raises(ValueError, match="No tolerance"):
        ps.convergence(structure, volume, preset="smoke", tolerance={"other": 1e-3}, factors=(1.5,), quiet=True)
