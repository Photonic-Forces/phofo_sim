"""phofo_sim/physics: the weak forms. The PML reaches the mechanical stiffness, a problem without one is factorized
in real arithmetic with the same modes, the boundary conditions do what they say, and the mirror conditions on
oblique planes (physics/mechanics/constraints.py) give the exact modes of an isotropic box turned by 30° about z.

The measured asymmetry of every form is in VALIDATION.md.
"""

import numpy as np
import pytest
from conftest import build_beam_with_pml_mesh, cartesian_pml
from small_models import ISOTROPIC, assert_same_modes, solved_both_ways

from phofo_sim import mechanics, optics
from phofo_sim.benchmarks import elastic_box
from phofo_sim.materials import Silicon, Vacuum

# ------------------------------------------------------------------------------------------------- the PML


def largest_imaginary_part(form):
    """max |Im A_ij| / max |Re A_ij| of an assembled form: 0 for a real matrix."""
    _, _, values = form.mat.COO()
    values = np.asarray(values)
    return np.abs(values.imag).max() / np.abs(values.real).max()


def test_the_pml_reaches_the_mechanical_stiffness(beam_with_pml_mesh):
    """With a PML, the stiffness matrix must become complex: the stretching acts on the strain. Such a problem is
    factorized in complex numbers, also when real arithmetic is asked for."""
    from phofo_sim.physics.problem import apply_pml

    silicon = Silicon()
    with_pml = mechanics.forms(  # the beam octant: symmetric in x and z, antisymmetric in y
        build_beam_with_pml_mesh(),
        {"si": silicon, "si_pml": silicon},
        order=2,
        symmetric=["sym_x", "sym_z"],
        antisymmetric=["sym_y"],
        free=["outer"],
        pml={"si_pml": cartesian_pml((1, 1e3, 1e3), 1j)},
    )
    assert largest_imaginary_part(with_pml.a) > 0.1
    assert largest_imaginary_part(with_pml.m) > 0.1
    try:
        problem = beam_octant(beam_with_pml_mesh, pml={"si_pml": cartesian_pml((1, 1e3, 1e3), 1j)})
        info = problem.solve(near=3e9, n_modes=2, real_arithmetic=True).info
    finally:
        apply_pml(beam_with_pml_mesh, None)
    assert info["symmetry"] == info["factorized_as"] == "complex_symmetric"


def test_pml_set_puts_back_the_pml_that_was_on_the_mesh(beam_with_pml_mesh):
    """A measurement that needs the mesh without its PML must leave it as it was, also after an error."""
    from ngsolve import CF, Integrate

    from phofo_sim.physics.problem import apply_pml, current_pml, pml_set

    mesh = beam_with_pml_mesh
    layer = {"si_pml": cartesian_pml((1, 1e3, 1e3), 1j)}

    def volume():  # of the PML region, stretched while a PML is set
        return complex(Integrate(CF(1), mesh, definedon=mesh.Materials("si_pml")))

    apply_pml(mesh, None)
    bare = volume()
    apply_pml(mesh, layer)
    stretched = volume()
    assert abs(stretched - bare) > 1e-3 * abs(bare)
    with pytest.raises(RuntimeError), pml_set(mesh, None):
        assert volume() == pytest.approx(bare) and current_pml(mesh) is None
        raise RuntimeError
    assert volume() == pytest.approx(stretched) and current_pml(mesh) == layer
    apply_pml(mesh, None)


# ------------------------------------------------------------------------------------------------- real arithmetic


def beam_octant(mesh, pml=None):
    """The mechanics of the beam octant (symmetric in x and z, antisymmetric in y), with or without its PML."""
    silicon = Silicon()
    return mechanics.forms(
        mesh,
        {"si": silicon, "si_pml": silicon},
        order=2,
        symmetric=["sym_x", "sym_z"],
        antisymmetric=["sym_y"],
        free=["outer"],
        pml=pml,
    )


def test_a_real_problem_is_factorized_in_real_arithmetic_with_the_same_modes(beam_with_pml_mesh):
    """Without a PML A and M are real, though stored in complex numbers: asked for (``real_arithmetic=True``), with
    a real shift A - σM is factorized as real symmetric (PARDISO type -2, a smaller factor), and the modes are those
    of the complex factorization, which stays the default. The declared symmetry is still reported, and the memory
    predicted with the option is that of the real factor."""
    from phofo_sim.linalg import eigen, pardiso

    problem = beam_octant(beam_with_pml_mesh)
    assert problem.symmetry == "complex_symmetric"
    found, declared = solved_both_ways(problem, near=3e9, n_modes=3)
    assert found.info["symmetry"] == found.info["factorization"]["declared_symmetry"] == "complex_symmetric"
    assert found.info["factorized_as"] == "real_symmetric" and declared.info["factorized_as"] == "complex_symmetric"
    assert_same_modes(found, declared)
    shift = problem.eigenvalue_of(3e9)
    assert eigen.factorization_symmetry(problem.a.mat, problem.m.mat, shift * (1 + 1e-3j), "complex_symmetric") == (
        "complex_symmetric"
    )
    if pardiso.mkl_available():
        assert found.info["factorization"]["matrix_type"] == -2
        real_gb = problem.predict_memory(3e9, n_modes=3, real_arithmetic=True)[1]
        assert real_gb == pytest.approx(found.info["factorization"]["predicted_gb"] + found.info["krylov_gb"])
        assert real_gb < problem.predict_memory(3e9, n_modes=3)[1]


# ------------------------------------------------------------------------------------------------- boundary conditions


def fixed_dof_count(space):
    """Number of DOF that exist (are used) but are fixed by a Dirichlet condition."""
    from ngsolve import COUPLING_TYPE

    used = sum(1 for d in range(space.ndof) if space.CouplingType(d) != COUPLING_TYPE.UNUSED_DOF)
    return used - sum(space.FreeDofs())


def test_each_mechanical_condition_fixes_the_right_components(beam_with_pml_mesh):
    """On the plane sym_x: symmetric fixes u_x only, antisymmetric u_y and u_z, clamped all three, free none.

    (Wrapping the space in NGSolve's Compress once dropped such conditions without any error.)"""
    from ngsolve import H1

    mesh = beam_with_pml_mesh
    materials = {"si": Silicon(), "si_pml": Silicon()}
    scalar = H1(mesh, order=2, definedon=mesh.Materials("si|si_pml"), dirichlet="sym_x")
    per_component = fixed_dof_count(scalar)  # DOF of one scalar field on the plane sym_x
    assert per_component > 0
    for condition, components_fixed in (("symmetric", 1), ("antisymmetric", 2), ("clamped", 3), ("free", 0)):
        lists = {"free": ["sym_y", "sym_z", "outer"]}
        lists.setdefault(condition, []).append("sym_x")
        problem = mechanics.forms(mesh, materials, order=2, **lists)
        assert fixed_dof_count(problem.space) == components_fixed * per_component, condition


# ------------------------------------------------------------------------------------------------- input mistakes


def test_every_outside_boundary_needs_an_optical_condition(slab_in_air_mesh):
    """Leaving sym_y and sym_z out would silently make them PMC walls; it must be an error instead."""
    with pytest.raises(ValueError, match=r"\['sym_y', 'sym_z'\] on the outside of the mesh have no optical"):
        optics.forms(slab_in_air_mesh, {"si": Silicon(), "air": Vacuum(), "pml": Vacuum()}, pec=["outer", "sym_x"])


# -------------------------------------------------------------------------------------------- oblique mirror planes


@pytest.mark.parametrize("faces", ["symmetric", pytest.param("antisymmetric", marks=pytest.mark.slow)])
def test_an_isotropic_box_turned_by_30_degrees_keeps_its_exact_modes(faces):
    exact = elastic_box.exact_frequencies(ISOTROPIC, n_modes=10, faces=faces)
    mesh = elastic_box.build_mesh(element_size=0.3, curve_order=4, turned=30)  # the benchmark's box, turned about z
    problem = mechanics.forms(mesh, {"si": ISOTROPIC}, order=4, **{faces: ["x_faces", "y_faces", "z_faces"]})
    assert problem.constraint is not None and "oblique mirror planes ['x_faces', 'y_faces']" in problem.description
    computed = np.sort(problem.solve(near=0.5 * exact[0], n_modes=12).frequencies.real)[:10]
    # measured 2.1e-4 (symmetric) at element size 0.3, a quarter of the time of 0.2 (1.4e-4 / 3.1e-4); 1e-6 at 0.14
    assert np.max(np.abs(computed / exact - 1)) < 1e-3
