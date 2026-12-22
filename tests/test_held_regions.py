"""Held regions (Structure.held): regions that do not move, and clamp a moving solid where it touches them.

A silicon bar in air, its end against a held silicon block: the bar is a cantilever. Its first out-of-plane
bending frequency against the same bar clamped at the model's outer wall, and against Euler-Bernoulli; the held
block has no displacement, the faces between them are named "held", and g0's extension of the displacement into
the air is zero in the held block.
"""

import numpy as np
import pytest
from netgen.occ import Glue
from ngsolve import CF, Conj, InnerProduct, Integrate
from small_models import ISOTROPIC

import phofo_sim as ps
from phofo_sim import mechanics
from phofo_sim.geom import primitives as P
from phofo_sim.materials import Isotropic, Vacuum
from phofo_sim.model import HELD_BOUNDARY
from phofo_sim.physics.optomechanics.g0 import Extension

START, LENGTH, HALF_WIDTH, THICKNESS = 0.3, 2.0, 0.15, 0.22  # µm: the bar from x = START, the block before it


def cantilever_structure(held=("anchor",), start=START, bar=ISOTROPIC):
    """The bar from x = start, against a held block from x = 0 (start = 0: no block, the bar against the outer
    wall)."""
    end = start + LENGTH + 0.3
    solid = P.box((start, 0, -THICKNESS / 2), (start + LENGTH, HALF_WIDTH, THICKNESS / 2)).mat("bar")
    parts, materials = [solid], {"bar": bar, "air": Vacuum()}
    if start:
        parts.append(P.box((0, 0, -THICKNESS / 2), (start, HALF_WIDTH, THICKNESS / 2)).mat("anchor"))
        materials["anchor"] = ISOTROPIC
    air = P.box((0, 0, -0.5), (end, 0.5, 0.5))
    for part in parts:
        air = air - part
    shape = Glue([*parts, air.mat("air")])
    P.name_outside_faces(shape, mirrors=("y",), outer={"x": (0, end), "y": 0.5, "z": (-0.5, 0.5)})
    return ps.Structure(
        shape,
        materials,
        mirrors=("y",),
        held=held if start else (),
        nominal={"optics": 194e12, "mechanics": 80e6},
        name="held cantilever",
    )


def first_bending(structure):
    model = structure.mesh("smoke", quiet=True)
    return model, mechanics.solve(model, near=60e6, n_modes=1, symmetry={"y": "symmetric"}, quiet=True)


@pytest.fixture(scope="module")
def cantilever():
    return first_bending(cantilever_structure())


def test_a_bar_against_a_held_block_is_a_cantilever(cantilever):
    """The first bending mode out of the plane: as with the bar clamped at the outer wall (to 3e-3: the meshes
    differ; 1.4e-3 at smoke), and Euler-Bernoulli's 1.8751² / (2π L²) √(E t² / 12 ρ) within 3% (the bar is 9
    thicknesses long)."""
    model, modes = cantilever
    assert model.structure.solid_regions() == ["bar"]  # what moves; what is solid includes the held block
    assert sorted(model.structure.solid_regions(held=True)) == ["anchor", "bar"]
    assert HELD_BOUNDARY in model.mesh.GetBoundaries()
    assert HELD_BOUNDARY in model.mechanical_conditions({"y": "symmetric"})["clamped"]
    stiffness = 170e9 * (THICKNESS * 1e-6) ** 2 / (12 * 2329)
    expected = 1.8751**2 / (2 * np.pi * (LENGTH * 1e-6) ** 2) * np.sqrt(stiffness)
    assert modes[0].frequency.real == pytest.approx(expected, rel=0.03)
    _, clamped = first_bending(cantilever_structure(start=0))
    assert modes[0].frequency.real == pytest.approx(clamped[0].frequency.real, rel=3e-3)


def test_the_held_block_does_not_move_in_the_extension(cantilever):
    """g0's extension of the displacement into the air is zero in the held block, and not in the air."""
    model, modes = cantilever
    u = modes[0].field
    extension = Extension(model, order=modes.order)
    try:
        extended = extension.extend(CF(tuple(u.components)))
    finally:
        extension.close()
    square = InnerProduct(extended, Conj(extended))
    held = Integrate(square, model.mesh, definedon=model.mesh.Materials("anchor"))
    air = Integrate(square, model.mesh, definedon=model.mesh.Materials("air"))
    assert abs(air) > 0
    assert abs(held) < 1e-12 * abs(air)  # zero but for round-off


def test_a_held_region_must_have_a_material_and_one_can_be_given_by_its_name():
    with pytest.raises(ValueError, match="no material"):
        cantilever_structure(held=("nowhere",))
    assert cantilever_structure(held="anchor").held == ("anchor",)
    with pytest.raises(ValueError, match=r"\['nowhere'\]"):  # the name, not its letters
        cantilever_structure(held="nowhere")


def test_a_release_leaves_the_held_block_out():
    """mechanics.release on a structure with a held region: the bar alone gets unknowns, clamped where it meets the
    block (before 13 December 2026 the block got unknowns too, with nothing to hold it)."""
    stressed = Isotropic("stressed Si", E=170e9, nu=0.28, rho=2329, film_stress=(1e8, 0, 0, 0, 0, 0))
    model = cantilever_structure(bar=stressed).mesh("smoke", quiet=True)
    released = mechanics.release(model, quiet=True)
    u = CF(tuple(released.displacement.components))
    square = InnerProduct(u, Conj(u))
    assert abs(Integrate(square, model.mesh, definedon=model.mesh.Materials("bar"))) > 0  # the bar lengthens
    assert Integrate(square, model.mesh, definedon=model.mesh.Materials("anchor")) == 0  # no unknowns there
