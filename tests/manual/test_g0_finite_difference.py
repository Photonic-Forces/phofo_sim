"""The complex coupling against a finite difference of the complex eigenvalue.

The volume form of the moving-boundary term is the derivative of the discrete optical eigenvalue when the mesh moves
with the displacement continued into the air. So deforming the mesh by ±δ times the in-phase motion Re(c u) and
solving again must give the same complex dω̃/dδ, real and imaginary part, up to the δ² of the central difference.
The unconjugated surface form is a different discretization of the same derivative: within 10% of |dω̃| for
these modes of Q 3 to 31 (field traces at the surface), its imaginary part much less well.

On the three-hole beam (smoke): leaky optical modes (Q 2 to 30). Three optical solves per case, about 20 s.

python -m pytest tests/manual/test_g0_finite_difference.py -s
"""

import numpy as np
import pytest
from ngsolve import GridFunction, VectorH1

from phofo_sim import optics
from phofo_sim.physics.optomechanics.g0 import Coupling
from phofo_sim.physics.problem import pml_set

STEP = 1e-4  # µm: the largest displacement of the mesh in the finite difference


def deformed_frequency(model, optical, deformation, scale):
    """The complex frequency of the optical mode closest to `optical` on the mesh moved by scale × deformation."""
    field = GridFunction(deformation.space)
    field.vec.data = scale * deformation.vec
    model.mesh.SetDeformation(field)
    try:
        modes = optics.solve(
            model, near=optical.frequency.real, n_modes=4, symmetry=optical.symmetry, q_min=0, quiet=True
        )
    finally:
        model.mesh.UnsetDeformation()
    return min((m.frequency for m in modes), key=lambda f: abs(f - optical.frequency))


@pytest.mark.parametrize(("optical_index", "mechanical_index"), [(0, 1), (2, 1), (1, 3)])
def test_the_complex_moving_boundary_term_is_the_derivative_of_the_complex_eigenvalue(
    three_hole_beam, three_hole_leaky, optical_index, mechanical_index
):
    model, sound = three_hole_beam
    if getattr(model.mesh, "straightened", 0):
        pytest.skip("the mesh already carries a deformation (straightened elements)")
    optical, mechanical = three_hole_leaky[optical_index], sound[mechanical_index]
    coupling = Coupling.for_modes(three_hole_leaky[:1], sound[:1])
    try:
        with pml_set(model.mesh, model.pml("optics")):
            prepared = coupling.prepare_optical(optical)
            motion = coupling.prepare_mechanical(mechanical, dissipative=True)
            (in_phase, extended), _ = motion["parts"]
            shifts = coupling.shifts(optical.field, prepared, in_phase.components, extended, dissipative=True)
    finally:
        coupling.close()
    # The in-phase motion as a real deformation of the mesh, normalized to a largest vertex displacement of 1 µm.
    deformation = GridFunction(VectorH1(model.mesh, order=extended.space.globalorder))
    deformation.vec.FV().NumPy()[:] = extended.vec.FV().NumPy().real
    vertices = deformation.vec.FV().NumPy().reshape(3, -1)[:, : model.mesh.nv]
    unit = 1 / np.sqrt((vertices**2).sum(axis=0)).max()
    omega = 2 * np.pi * complex(optical.frequency)
    predicted = {
        name: omega * shifts[key] * unit
        for name, key in (("volume", "moving_boundary"), ("surface, E·E", "moving_boundary_surface_qnm"))
    }
    differences = {}
    for step in (STEP, STEP / 2):
        plus, minus = (deformed_frequency(model, optical, deformation, s * step * unit) for s in (1, -1))
        differences[step] = 2 * np.pi * (plus - minus) / (2 * step)  # dω̃/dδ, rad/s per µm
    richardson = (4 * differences[STEP / 2] - differences[STEP]) / 3
    print(
        f"\noptical {optical.number} (Q {optical.Q:.1f}), mechanical {mechanical.number} "
        f"(residual {motion['phase_residual']:.3g}): dω̃/dδ in rad/s per µm"
    )
    print(
        f"  finite difference, δ = {STEP:g}, {STEP / 2:g} µm, Richardson: "
        f"{differences[STEP]:.8e}  {differences[STEP / 2]:.8e}  {richardson:.8e}"
    )
    for name, value in predicted.items():
        error = value - richardson
        print(
            f"  {name:13} {value:.8e}  Re error {error.real / abs(richardson):+.2e}, "
            f"Im error {error.imag / abs(richardson.imag):+.2e} of Im"
        )
    volume = predicted["volume"]
    assert abs(volume.real - richardson.real) < 1e-5 * abs(richardson)
    assert abs(volume.imag - richardson.imag) < 1e-4 * abs(richardson.imag)
    surface = predicted["surface, E·E"]
    assert abs(surface - richardson) < 0.1 * abs(richardson)  # a different discretization: Q 3 to 31
