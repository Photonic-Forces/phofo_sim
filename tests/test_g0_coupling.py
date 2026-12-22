"""phofo_sim/physics/optomechanics/g0.py: the extension of a displacement into the air, and a Coupling used for
several calls of g0.

The extension is three scalar Laplace problems, checked against the vector problem that NGSolve solves; one Coupling
gives the rows of separate calls, with the extension factorized once, and not at all for modes that do not couple.
"""

import numpy as np
import pytest

import phofo_sim as ps
from phofo_sim import mechanics
from phofo_sim.geom import primitives as P
from phofo_sim.physics.optomechanics import g0


def test_the_extension_solves_each_component_as_the_vector_laplace_problem():
    """A displacement of a block continued into the air around it: the scalar problems of the three components,
    factorized once for each distinct set of free DOF (one without mirror planes, three with all of them), give
    the solution of the vector Laplace problem that NGSolve solves on the whole space."""
    for mirrors, factorizations in (((), 1), (("x",), 2), (("x", "y", "z"), 3)):
        check_the_extension(mirrors, factorizations)


def check_the_extension(mirrors, factorizations):
    from netgen.occ import Glue, OCCGeometry
    from ngsolve import CF, BilinearForm, Grad, GridFunction, Mesh, VectorH1, dx, x, y, z

    from phofo_sim.physics.optomechanics.g0 import Extension

    low = tuple(0.0 if axis in mirrors else -0.5 for axis in "xyz")
    block = P.box(tuple(0.0 if axis in mirrors else -0.2 for axis in "xyz"), (0.2, 0.15, 0.1))
    shape = Glue([block.mat("si"), (P.box(low, (0.5, 0.5, 0.5)) - block).mat("air")])
    P.name_outside_faces(shape, mirrors=mirrors, outer={a: (v, 0.5) if v else 0.5 for a, v in zip("xyz", low)})
    mesh = Mesh(OCCGeometry(shape).GenerateMesh(maxh=0.25))
    model = ps.Model.from_mesh(mesh, {"si": ps.materials.Silicon(), "air": ps.materials.Vacuum()}, mirrors=mirrors)
    extension = Extension(model, order=2)
    assert len(extension.factorizations) == factorizations
    displacement = CF((x * (1 + 1j * y), y * (z + 0.3), z * (1 - 0.5j * x)))  # normal part 0 on the mirror planes
    extended = extension.extend(displacement)

    fixed = {axis: "|".join(["outer"] + ([f"sym_{axis}"] if axis in mirrors else [])) for axis in "xyz"}
    space = VectorH1(mesh, order=2, complex=True, **{f"dirichlet{axis}": names for axis, names in fixed.items()})
    u, v = space.TnT()
    air, solid = mesh.Materials("air"), mesh.Materials("si")
    form = BilinearForm(space)
    form += sum(Grad(u)[i, j] * Grad(v)[i, j] for i in range(3) for j in range(3)) * dx(definedon=air)
    form.Assemble()
    free = space.FreeDofs() & space.GetDofs(air) & ~space.GetDofs(solid)
    reference = GridFunction(space)
    reference.Set(displacement, definedon=solid)
    residual = reference.vec.CreateVector()
    residual.data = form.mat * reference.vec
    reference.vec.data -= form.mat.Inverse(free, inverse="umfpack") * residual
    values, expected = extended.vec.FV().NumPy(), reference.vec.FV().NumPy()
    assert np.abs(values - expected).max() < 1e-11 * np.abs(expected).max()
    assert abs(extended(mesh(0.1, 0.05, 0.05))[0] - 0.1 * (1 + 0.05j)) < 1e-12  # the displacement itself in the block
    extension.close()


def test_one_coupling_serves_several_calls_and_is_not_factorized_for_modes_that_do_not_couple(
    three_hole_beam, three_hole_leaky, monkeypatch
):
    """g0 with a Coupling given gives the rows of g0 without one; the extension into the air is factorized once
    for all calls, and not at all while only antisymmetric mechanical modes (symmetry factor 0) are asked for."""
    from conftest import BREATHING

    from phofo_sim import optomechanics as om
    from phofo_sim.physics.optomechanics.g0 import Extension

    model, sound = three_hole_beam
    light, sound = three_hole_leaky[:1], sound[:1]
    sideways = dict(BREATHING, y="antisymmetric")
    odd = mechanics.solve(model, window=(3.0e9, 7.0e9), n_modes=1, symmetry=sideways, quiet=True)
    made = []
    original = Extension.__init__
    monkeypatch.setattr(Extension, "__init__", lambda self, *a, **k: (made.append(1), original(self, *a, **k))[1])

    def same_rows(table, reference_rows):
        assert len(table.rows) == len(reference_rows)
        for row, expected in zip(table.rows, reference_rows):
            for key in ("g_mb", "g_pe", "g_mb_surface", "effective_mass", "x_zpf", "symmetry_factor"):
                assert row[key] == pytest.approx(expected[key], rel=1e-12, abs=0)

    alone, alone_odd = g0(light, sound, quiet=True), g0(light, odd, quiet=True)
    assert len(made) == 1  # none for the antisymmetric mode
    shared = om.Coupling.for_modes(light)
    first = g0(light, odd, quiet=True, coupling=shared)
    assert not shared.factorized and len(made) == 1
    same_rows(first, alone_odd.rows)
    assert all(row["symmetry_factor"] == 0 and row["g_mb"] == 0 and row["effective_mass"] > 0 for row in first.rows)
    same_rows(g0(light, sound, quiet=True, coupling=shared), alone.rows)
    same_rows(g0(light, sound, quiet=True, coupling=shared), alone.rows)
    assert shared.factorized and len(made) == 2  # once for the two calls
    assert abs(alone.rows[0]["g_mb"]) > 0

    saved = dict(model.materials)
    try:  # a Coupling keeps the permittivity it was made with: refused once that changes
        model.materials["si"] = ps.materials.Isotropic("glass", n=1.45, E=70e9, nu=0.17, rho=2200.0)
        with pytest.raises(ValueError, match="make a new one"):
            g0(light, sound, quiet=True, coupling=shared)
    finally:
        model.materials.update(saved)
    shared.close()
    assert not shared.factorized
