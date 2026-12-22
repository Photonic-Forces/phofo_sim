"""Solving on the released shape (physics/mechanics/shape.py): against exact answers.

A free block that a cooldown shrinks by 2 % in every direction is, released, the same block 2 % smaller and free of
stress: on its released shape every frequency, mechanical and optical, is the drawn block's over (1 - 0.02).
"""

import numpy as np
import pytest
from small_models import block_eighth

import phofo_sim as ps
from phofo_sim import mechanics, optics
from phofo_sim.geom import primitives as P
from phofo_sim.materials import Isotropic, Vacuum, silicon_expansions

SHRINK = -0.02  # the block contracts 2 % more than silicon from 293.15 K to 4 K
COLD = 4.0


def shrinking(T):
    """α(T): silicon's plus a constant, so that the block contracts by SHRINK more from 293.15 to 4 K."""
    return silicon_expansions(T) - SHRINK / (293.15 - COLD)


BLOCK = Isotropic("block", n=2.0, E=70e9, nu=0.3, rho=2700, thermal_expansion=shrinking)
MAGNETIC_MIRRORS = {"x": "pmc", "y": "pmc", "z": "pmc"}
SIZE = (1.0, 0.6, 0.4)  # µm: the block's eighth, mirror planes x, y and z through its centre


def block_model(air=0.0, maxh=0.15, size=SIZE):
    """The block's eighth, alone (its outside faces free) or in a box of air `air` wider than SIZE ("outer"
    outside)."""
    return block_eighth(size, BLOCK, maxh=maxh, air=air, outer_size=SIZE, nominal={"mechanics": 2e9, "optics": 2e14})


@pytest.fixture(scope="module")
def block_in_air():
    """The block's eighth in a closed box of air, and its release at order 2: (model, released)."""
    model = block_model(air=0.3)
    return model, mechanics.release(model, order=2, cooldown=mechanics.Cooldown(to=COLD), quiet=True)


def lowest(modes, count):
    """The lowest `count` frequencies, without the near-zero gradient modes of a closed box (optics)."""
    frequencies = np.sort(modes.frequencies.real)
    return frequencies[frequencies > 1e-3 * frequencies.max()][:count]


def test_the_air_follows_the_block_and_the_modes_of_the_shrunk_block_scale_as_its_size(block_in_air):
    """On the released shape the block is 2 % smaller and its mechanical modes 2 % higher; the air follows the block,
    the outside of the box and the mirror planes stay. Off it, the mesh is as drawn again. A released shape that is
    already on, or one that folds the mesh, is refused."""
    from ngsolve import Integrate

    model, released = block_in_air
    symmetry = {"x": "symmetric", "y": "symmetric", "z": "symmetric"}
    drawn_volume = np.prod(SIZE)
    block = model.mesh.Materials("block")
    with released.shape() as deformation:
        mesh = model.mesh
        at = lambda *p: np.array(deformation(mesh(*p)))  # noqa: E731
        corner = np.array(SIZE) * 0.999
        assert at(*corner) == pytest.approx(SHRINK * corner, rel=1e-3)  # the block's corner, from inside
        far = np.array(SIZE) + 0.3
        assert np.abs(at(*(far * 0.9999))).max() < 1e-6  # the air box's corner stays
        on_mirror = at(0.0, 0.8, 0.5)
        assert abs(on_mirror[0]) < 1e-12  # the air on the mirror plane x = 0 stays on it
        assert abs(on_mirror[1]) > 1e-4  # and moves along it
        assert Integrate(1.0, mesh, definedon=block) == pytest.approx(drawn_volume * (1 + SHRINK) ** 3, rel=1e-9)
        with pytest.raises(ValueError, match="already on a released shape"), released.shape():
            pass
        shrunk = mechanics.solve(model, near=1e9, n_modes=2, symmetry=symmetry, order=2, prestress=released,
                                 quiet=True)  # fmt: skip
    assert Integrate(1.0, model.mesh, definedon=block) == pytest.approx(drawn_volume, rel=1e-12)
    drawn = mechanics.solve(model, near=1e9, n_modes=2, symmetry=symmetry, order=2, quiet=True)
    assert lowest(shrunk, 2) / lowest(drawn, 2) == pytest.approx(1 / (1 + SHRINK), rel=1e-6)
    assert shrunk.parameters["shape"] == {"release": {"order": 2, "cooldown": released.cooldown.record()}, "scale": 1.0}
    assert "shape" not in drawn.parameters
    assert getattr(model, "released_shape", None) is None
    # grown by 50 x 2 % instead, the block's top (0.4 µm) passes the box's (0.7 µm)
    with pytest.raises(ValueError, match="fold over"), released.shape(scale=-50.0):
        pass
    assert getattr(model, "released_shape", None) is None


def test_the_light_of_the_shrunk_block_in_its_box_is_that_of_a_smaller_block_drawn(block_in_air):
    """In a closed box of air: the air follows, the box stays, so the released shape is the drawn shape of a block 2 %
    smaller in the same box; meshed otherwise, the two agree to the discretization."""
    model, released = block_in_air
    smaller = block_model(air=0.3, size=tuple(s * (1 + SHRINK) for s in SIZE))
    options = dict(near=1.2e14, n_modes=2, symmetry=MAGNETIC_MIRRORS, order=2, quiet=True)  # order 3: 3 x the time
    drawn = optics.solve(smaller, **options)
    with released.shape():
        shrunk = optics.solve(model, **options)
    assert lowest(shrunk, 2) == pytest.approx(lowest(drawn, 2), rel=1e-4)  # measured: 2e-5 (3e-7 at order 3)
    unmoved = optics.solve(model, **options)
    assert np.abs(lowest(unmoved, 2) / lowest(drawn, 2) - 1).max() > 1e-2  # the shape moves them by 2 %


def test_a_face_inside_the_air_is_not_held():
    """The air split in two above the block: the face between the two halves moves with the air (it was once held
    at zero, as every named face was)."""
    from netgen.occ import Glue, OCCGeometry
    from ngsolve import Mesh

    mirrors = ("x", "y", "z")
    block = P.box((0, 0, 0), SIZE).mat("block")
    outer = P.box((0, 0, 0), tuple(s + 0.3 for s in SIZE))
    split = SIZE[2] + 0.1
    lower = (outer * P.box((0, 0, 0), (2, 2, split)) - block).mat("air")
    upper = (outer - P.box((0, 0, 0), (2, 2, split))).mat("air_top")
    shape = Glue([block, lower, upper])
    P.name_outside_faces(shape, mirrors=mirrors, free="outer")
    for face in shape.faces:
        if abs(face.center.z - split) < 1e-9:
            face.name = "sheet"
    mesh = Mesh(OCCGeometry(shape).GenerateMesh(maxh=0.15))
    materials = {"block": BLOCK, "air": Vacuum(), "air_top": Vacuum()}
    model = ps.Model.from_mesh(mesh, materials, mirrors=mirrors, nominal={"mechanics": 2e9, "optics": 2e14})
    released = mechanics.release(model, order=2, cooldown=mechanics.Cooldown(to=COLD), quiet=True)
    with released.shape() as deformation:
        assert abs(deformation(model.mesh(0.3, 0.2, split))[2]) > 0.1 * abs(SHRINK * SIZE[2])
