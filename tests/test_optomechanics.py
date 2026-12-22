"""phofo_sim/physics/optomechanics/g0.py: the effective mass when a solid runs through the optical PML.

A silicon beam whose light ends in a PML part way along it (as the example in part 3 of notebook 5, and the tethered
zipper): the beam inside the optical PML (si_pml) is ordinary silicon for the mechanics. g0 keeps the optical PML on
the mesh for the shape derivative; its mass integral must still be the mass in real space, or g0 and m_eff are off by
the beam's share in the PML (5% in g0 for a tethered zipper with 8 optical holes, VALIDATION.md).
"""

import numpy as np
import pytest
from ngsolve import Conj, Integrate

import phofo_sim as ps
from phofo_sim import SimulationWarning, mechanics, optics
from phofo_sim.geom import primitives as P
from phofo_sim.physics.optomechanics import g0
from phofo_sim.physics.optomechanics.g0 import largest_displacement
from phofo_sim.physics.problem import apply_pml

W, T = 0.5, 0.22  # µm: the beam's width and thickness
X_LIGHT, PML, X_END, AIR = 0.8, 0.4, 2.0, 0.4  # light up to x = 0.8, its PML to 1.2, the beam on to its anchor at 2


def beam_through_the_optical_pml():
    from netgen.occ import Glue

    beam = P.box((0, 0, 0), (X_END, W / 2, T / 2))
    light = P.box((0, 0, 0), (X_LIGHT, W / 2 + AIR, T / 2 + AIR))
    light_and_pml = P.box((0, 0, 0), (X_LIGHT + PML, W / 2 + AIR + PML, T / 2 + AIR + PML))
    si_far = (beam - light_and_pml).mat("si_far")
    si_far.faces.name = "free"
    shape = Glue(
        [
            (beam * light).mat("si"),
            (beam * (light_and_pml - light)).mat("si_pml"),
            si_far,
            (light - beam).mat("air"),
            (light_and_pml - light - beam).mat("pml"),
        ]
    )
    P.name_outside_faces(shape, mirrors=("x", "y", "z"), outer={"y": W / 2 + AIR + PML, "z": T / 2 + AIR + PML})
    for face in shape.faces:
        if P.on_plane(face, 0, X_END):
            face.name = "outer"
        elif P.on_plane(face, 0, X_LIGHT + PML):
            face.name = "beam_exit" if face.center.y < W / 2 and face.center.z < T / 2 else "free"
    silicon = ps.materials.Silicon()
    return ps.Structure(
        shape,
        {"si": silicon, "si_pml": silicon, "si_far": silicon, "air": ps.materials.Air(), "pml": ps.materials.Air()},
        mirrors=("x", "y", "z"),
        pml=ps.PMLSpec(
            regions=("pml", "si_pml"), thickness=PML, start=(X_LIGHT, W / 2 + AIR, T / 2 + AIR), mechanical_strength=0
        ),
        mechanics_only=("si_far",),
        nominal={"optics": 194e12, "mechanics": 5e9},
        name="beam through the optical PML",
    )


@pytest.fixture(scope="module")
def beam_model():
    return beam_through_the_optical_pml().mesh("smoke", quiet=True)


def test_g0_with_a_solid_in_the_optical_pml(beam_model):
    """The effective mass of a mode that moves in si_pml is the real mass. A moving solid without photoelastic
    constants (a metal electrode) stops g0, unless photoelastic_regions leaves it out: si_far, beyond the light, adds
    nothing to g_pe, so leaving it out changes nothing."""
    import copy

    model = beam_model
    # A plain beam guides the light into the PML: low Q, kept (q_min=0). At element order 1, which the mesh check
    # warns about: what is checked holds at any order, and the optical solve and g0 take a fifth of the time.
    with pytest.warns(SimulationWarning, match="fewer points per wavelength"):
        light = optics.solve(model, near=194e12, n_modes=1, symmetry={"x": "pec", "y": "pec", "z": "pmc"}, q_min=0,
                             order=1, quiet=True)  # fmt: skip
    sideways = {"x": "symmetric", "y": "antisymmetric", "z": "symmetric"}  # bends across y = 0: moves in si_pml
    sound = mechanics.solve(model, window=(1e6, 1e9), n_modes=1, symmetry=sideways, quiet=True)
    row = g0(light, sound, quiet=True).rows[0]

    mesh, u = model.mesh, sound[0].vector()
    apply_pml(mesh, None)
    density = model.materials["si"].density
    regions = {
        r: Integrate(u * Conj(u), mesh, order=6, definedon=mesh.Materials(r)).real for r in model.moving_regions()
    }
    assert regions["si_pml"] > 0.05 * sum(regions.values())  # the test needs motion in the PML
    largest = largest_displacement(mesh, sound[0].field)
    real_mass = model.mass_factor * density * sum(regions.values()) * 1e-18 / largest**2
    # abs=0: pytest.approx's default absolute tolerance (1e-12) would pass any two masses in kg (about 1e-16)
    assert row["effective_mass"] == pytest.approx(real_mass, rel=1e-9, abs=0)

    stretch = {"x": "symmetric", "y": "symmetric", "z": "symmetric"}
    two = mechanics.solve(model, near=1.9e9, n_modes=2, symmetry=stretch, quiet=True)
    before = g0(light, two, quiet=True).rows
    assert len(before) == 2 and abs(before[1]["g_pe"]) > 0
    original = model.materials["si_far"]
    bare = copy.copy(original)
    bare.photoelastic = None
    model.materials["si_far"] = bare
    try:
        with pytest.raises(ValueError, match="photoelastic_regions"):
            g0(light, two, quiet=True)
        after = g0(light, two, quiet=True, photoelastic_regions=["si"]).rows
    finally:
        model.materials["si_far"] = original
    for key in ("g_pe", "g_mb"):
        assert [r[key] for r in after] == pytest.approx([r[key] for r in before], rel=1e-12)
    # a generator, used up by the first mode (g_pe = 0 after it), and a misspelt name, left out silently
    generated = g0(light, two, quiet=True, photoelastic_regions=(r for r in ("si", "si_far"))).rows
    assert [r["g_pe"] for r in generated] == pytest.approx([r["g_pe"] for r in before], rel=1e-12)
    with pytest.raises(ValueError, match="not solid regions"):
        g0(light, two, quiet=True, photoelastic_regions=["Si"])


def test_the_largest_displacement_is_not_missed_on_the_surface_of_the_solid(three_hole_beam):
    """A field evaluated at a vertex is that of one of the elements around it: for a vertex on the surface of the
    beam that can be an element of the air, where the displacement is 0. The largest displacement, which usually is
    on a surface, was missed that way (3.7% for the first mode here, 7.8% in its effective mass)."""
    model, modes = three_hole_beam
    mesh = model.mesh
    points = np.array([v.point for v in mesh.vertices])
    missed = []
    for mode in modes:
        values = np.asarray(mode.vector()(mesh(points[:, 0], points[:, 1], points[:, 2])))
        located = np.sqrt((np.abs(values) ** 2).sum(axis=1)).max()
        largest = largest_displacement(mesh, mode.field)
        assert largest >= located * (1 - 1e-12)
        missed.append(1 - located / largest)
    assert max(missed) > 0.01
