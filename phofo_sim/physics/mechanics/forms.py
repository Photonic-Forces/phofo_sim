r"""The mechanical eigenproblem: elastic vibrations of the solid regions, in weak form.

The equation for the displacement u of a mode at angular frequency ω = 2π f:

.. math::

    -\nabla \cdot \sigma = \rho \, \omega^2 u, \qquad \sigma = C : S, \qquad
    S = \tfrac{1}{2} \left( \nabla u + \nabla u^T \right),

with C the stiffness tensor (Pa) and ρ the density (kg/m³) of each solid region. The weak form: u is a mode when
a(u, v) = λ m(u, v) for every test displacement v, with the two integrals

.. math::

    a(u, v) &= \int \sigma(u) : S(v) \, / \rho_\mathrm{ref} \, dx, \\
    m(u, v) &= \int (\rho / \rho_\mathrm{ref}) \, u \cdot v \, dx.

With u written as a sum of the basis functions φ_j of the mesh, u = Σ_j x_j φ_j, and each φ_i in turn as the test
displacement, this is the matrix problem A x = λ M x, with A_ij = a(φ_j, φ_i) and M_ij = m(φ_j, φ_i): the matrices
of the two integrals (physics/optics/forms.py writes this step out).

ρ_ref is the density of the first solid material (by region name). Dividing both sides by it changes nothing
physically, but keeps λ = ω² / 10¹² (lengths in µm, constants in SI units), the same scaling as the initial
exploration, which gives the same matrices for a single material.

Notes for reading the code:

* Only regions whose material is solid (has a stiffness and a density) carry displacement unknowns; air does not.
* Every boundary on the outside of the mesh that touches a solid region needs one of four conditions, and must
  be listed in exactly one of `symmetric`, `antisymmetric`, `clamped` or `free`::

      condition       fixed on the boundary            free on the boundary (holds by itself)
      symmetric       normal displacement = 0          tangential displacement; tangential traction = 0
      antisymmetric   tangential displacement = 0      normal displacement; normal traction = 0
      clamped         all of the displacement = 0      nothing
      free            nothing                          all of it; traction = 0 (a free surface)

  For the plane x = 0: symmetric fixes u_x, antisymmetric fixes u_y and u_z. Across the plane, a symmetric mode
  has u_x odd and u_y, u_z even (the motion is its own mirror image); an antisymmetric mode the other way round.
  Zero traction is the natural condition of this weak form, so what is "free" needs nothing in the code; it is
  still listed, so that a forgotten boundary is an error instead of a silent free surface.
  Surfaces between a solid and air inside the mesh are free surfaces and need no listing.
* Symmetric and antisymmetric planes must be flat; the code finds their normal from the mesh. On a plane
  normal to x, y or z the condition fixes whole displacement components (a Dirichlet condition). On any other
  plane it mixes the components, and is imposed exactly as a linear constraint on the unknowns instead
  (mechanics/constraints.py). Splitting a model by a mirror plane is only exact if the material is mirror
  symmetric about that plane too; a warning says when a crystal orientation breaks this (cubic silicon is not
  mirror symmetric about planes at 30° or 60°).
* The displacement is three scalar H1 fields (u_x, u_y, u_z), not NGSolve's VectorH1: a PML does not stretch the
  gradient of a VectorH1 field (VALIDATION.md, "The mechanical PML of omc_ngs";
  tests/test_eigenvalue_forms.py checks the scalar fields), and each component carries its own boundary conditions.
* Stress and strain are written in Voigt notation (6-vectors), so one 6 x 6 matrix C handles any crystal
  orientation. No complex conjugate appears: with a PML the matrices are complex symmetric, A = Aᵀ.
  (NGSolve's InnerProduct would conjugate, and break that.)
* With `bloch` (the bands of a unit cell), each component is Bloch-periodic and the matrices are Hermitian.
* A and M use one explicit quadrature rule, of order 2·order + 2, as in the optics (VALIDATION.md).
* With `prestress`, a static stress the structure carries, A gets one more term, the geometric stiffness
  (prestress.py): the modes of a string under tension, of a released film.
* With `piezoelectric`, a fourth field, the electric potential on every region, joins the displacement, with the
  terms of physics/piezo/coupled.py: the matrices stay symmetric (indefinite), M gets a zero block.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np
from ngsolve import CF, H1, BilinearForm, FESpace, Parameter, Sym, TaskManager, dx, grad

from ... import units
from ...linalg.operators import free_dof_indices
from ...materials import is_mirror_symmetric
from ...mesh import outside_boundaries, plane_normal
from ...messages import warn
from ...units import AXES
from ..problem import (
    EigenProblem,
    apply_pml,
    check_boundaries_exist,
    check_each_boundary_listed_once,
    check_materials_cover_mesh,
    has_loss,
    pml_orientation,
    quadrature_rule,
    symmetry_of,
    wrap_periodic,
)
from .constraints import mirror_constraint
from .prestress import geometric_stiffness, stress_matrix

if TYPE_CHECKING:
    from collections.abc import Mapping, Sequence

    from ngsolve import CoefficientFunction, Mesh
    from ngsolve.comp.pml import PML
    from numpy.typing import ArrayLike, NDArray

    from ...materials import Material
    from ..piezo.coupled import PiezoCoupling
    from ..problem import BlochCondition

COMPONENTS = AXES  # the displacement components u_x, u_y, u_z
ENGINEERING_SHEAR = np.array([1, 1, 1, 2, 2, 2.0])
"""A Voigt strain (xx, yy, zz, yz, xz, xy) with tensor shears times this: with engineering shears (doubled)."""
TENSOR_SHEAR = np.array([1, 1, 1, 0.5, 0.5, 0.5])
"""A Voigt strain with engineering shears times this: with tensor shears (halved)."""


def displacement_gradient(components: Sequence[CoefficientFunction]) -> CoefficientFunction:
    """The 3 x 3 matrix ∂u_i/∂x_j of a displacement.

    Parameters
    ----------
    components : sequence of CoefficientFunction
        The three components (u_x, u_y, u_z) of the displacement.

    Returns
    -------
    CoefficientFunction
        The 3 x 3 matrix; row i is the gradient of u_i.
    """
    return CF(tuple(grad(c) for c in components), dims=(3, 3))  # row i is the gradient of u_i


def voigt_strain(components: Sequence[CoefficientFunction]) -> CoefficientFunction:
    """Strain as a Voigt 6-vector, from the components of a displacement.

    Parameters
    ----------
    components : sequence of CoefficientFunction
        The three components (u_x, u_y, u_z) of the displacement.

    Returns
    -------
    CoefficientFunction
        The strain (S_xx, S_yy, S_zz, 2 S_yz, 2 S_xz, 2 S_xy).
    """
    S = Sym(displacement_gradient(components))
    return CF((S[0, 0], S[1, 1], S[2, 2], 2 * S[1, 2], 2 * S[0, 2], 2 * S[0, 1]))


def component_conditions(
    mesh: Mesh, conditions: Mapping[str, Sequence[str]]
) -> tuple[
    dict[str, list[str]], list[tuple[str, NDArray[np.floating], str]], list[tuple[str, NDArray[np.floating], str]]
]:
    """Which displacement components are zero on which boundary, from the conditions of `forms`.

    Parameters
    ----------
    mesh : ngsolve.Mesh
        The mesh; the normal of each mirror plane is found from it.
    conditions : dict of str to list of str
        The boundary names under ``"symmetric"``, ``"antisymmetric"`` and ``"clamped"``, as for `forms`.

    Returns
    -------
    zero_on : dict of str to list of str
        ``{component: [boundary names]}``: the boundaries on which each component is zero.
    oblique : list of tuple
        The oblique planes as (name, normal, kind), whose condition mixes the components.
    planes : list of tuple
        Every mirror plane as (name, normal, its direction as text).
    """
    zero_on = {c: list(conditions["clamped"]) for c in COMPONENTS}
    oblique, planes = [], []
    for plane in list(conditions["symmetric"]) + list(conditions["antisymmetric"]):
        kind = "symmetric" if plane in conditions["symmetric"] else "antisymmetric"
        normal = plane_normal(mesh, plane)
        axis = int(np.argmax(np.abs(normal)))
        if abs(normal[axis]) > 1 - 1e-9:  # a plane normal to x, y or z fixes whole components
            fixed = [COMPONENTS[axis]] if kind == "symmetric" else [c for c in COMPONENTS if c != COMPONENTS[axis]]
            for component in fixed:
                zero_on[component].append(plane)
            direction = COMPONENTS[axis]
        else:
            oblique.append((plane, normal, kind))
            direction = "(" + ", ".join(f"{c:.3f}" for c in normal) + ")"
        planes.append((plane, normal, direction))
    return zero_on, oblique, planes


def reference_density(materials: Mapping[str, Material]) -> float:
    """The density ρ_ref, which A and M are divided by: that of the first solid region, by region name.

    Parameters
    ----------
    materials : dict of str to Material
        ``{region name: Material}``.

    Returns
    -------
    float
        The density in kg/m³.
    """
    return materials[min(region for region, material in materials.items() if material.is_solid)].density


def forms(
    mesh: Mesh,
    materials: Mapping[str, Material],
    order: int = 2,
    symmetric: Sequence[str] = (),
    antisymmetric: Sequence[str] = (),
    clamped: Sequence[str] = (),
    free: Sequence[str] = (),
    pml: Mapping[str, PML] | None = None,
    bloch: BlochCondition | None = None,
    quadrature_order: int | None = None,
    prestress: ArrayLike | CoefficientFunction | None = None,
    regions: Sequence[str] | None = None,
    piezoelectric: PiezoCoupling | None = None,
    stiffness_factors: Mapping[str, float] | None = None,
) -> EigenProblem:
    """Assemble the mechanical eigenproblem on a mesh.

    Every boundary on the outside of the mesh that touches a solid region must be in exactly one of the four
    lists. For example, the octant of a cavity with the symmetric class in x and z and the antisymmetric class
    in y: ``symmetric=["sym_x", "sym_z"], antisymmetric=["sym_y"], free=["outer"]``.

    Parameters
    ----------
    mesh : ngsolve.Mesh
        An NGSolve mesh with lengths in µm.
    materials : dict of str to Material
        ``{region name: Material}`` for every region of the mesh; only solid ones get unknowns (those of
        `regions`, if given).
    order : int, default 2
        Polynomial order of the elements (2 or 3 are typical).
    symmetric, antisymmetric, clamped, free : sequence of str, default ()
        Boundary names per condition (the table in the module docstring).
    pml : dict, optional
        ``{region name: NGSolve pml transformation}``, for solid PML regions.
    bloch : BlochCondition, optional
        A BlochCondition (physics/problem.py) for the bands of a unit cell.
    quadrature_order : int, optional
        Integration order. Default: 2·order + 2.
    prestress : array_like of float, shape (6,), or CoefficientFunction, optional
        The static stress the solids carry, in Pa, as a Voigt stress (xx, yy, zz, yz, xz, xy): six numbers for a
        uniform stress, or a coefficient function such as ``Release.stress()`` of ``mechanics.release``. It adds
        the geometric stiffness to A (prestress.py).
    regions : sequence of str, optional
        The solid regions that move; default every solid. The others are held still (``Structure.held``): they get
        no unknowns, and their faces on the outside of the mesh need no condition.
    piezoelectric : PiezoCoupling, optional
        Solve the displacement and the electric potential together (``piezo.coupled.coupling_settings``): the space
        gets a fourth component, the scaled potential on every region of the mesh.
    stiffness_factors : dict of str to float, optional
        ``{region: factor}`` on the stiffness of some solid regions: a layer not yet put down in a stage of a
        cooldown (``cooldown.UNBORN``), kept in the solve to ride along.

    Returns
    -------
    EigenProblem
        The assembled problem; call ``.solve(near=frequency_in_Hz)`` on it.

    Raises
    ------
    ValueError
        If a region of the mesh has no material, or a material is given for a region that is not in the mesh; if a
        condition names a boundary that is not in the mesh; if no region has a solid material; or if a boundary
        on the outside of the mesh that touches a solid region is not in exactly one of the lists.

    Warns
    -----
    SimulationWarning
        If the material of a solid region is not mirror symmetric about a symmetric or antisymmetric plane: a model
        cut at that plane then does not give the modes of the full structure.
    """
    check_materials_cover_mesh(mesh, materials)
    conditions = {
        "symmetric": list(symmetric),
        "antisymmetric": list(antisymmetric),
        "clamped": list(clamped),
        "free": list(free),
    }
    check_boundaries_exist(mesh, [name for names in conditions.values() for name in names], "displacement condition")
    solid_regions = sorted(region for region, material in materials.items() if material.is_solid)
    if regions is not None:  # the solids that move: not the held ones (Structure.held)
        solid_regions = [region for region in solid_regions if region in set(regions)]
    if not solid_regions:
        raise ValueError("No region has a solid material (with stiffness and density), so there is nothing to vibrate.")
    solid_outside = [name for name, touching in outside_boundaries(mesh).items() if touching & set(solid_regions)]
    lists = dict(conditions)
    if bloch is not None:
        check_boundaries_exist(mesh, bloch.boundaries, "periodic condition")
        lists["periodic"] = list(bloch.boundaries)
    check_each_boundary_listed_once(lists, solid_outside, "mechanical")

    zero_on, oblique, planes = component_conditions(mesh, conditions)
    for plane, normal, direction in planes:
        for region in solid_regions:
            if not is_mirror_symmetric(materials[region].stiffness, normal):
                warn(
                    f"The material of region {region!r} is not mirror symmetric about the plane {plane!r} "
                    f"(normal {direction}): for example a cubic crystal and a plane that is not along its axes or "
                    f"their 45° diagonals. Then the symmetric and antisymmetric modes are coupled, and a model "
                    f"cut at this plane does not give the modes of the full structure. Model the full structure "
                    f"across this plane instead, or use a crystal orientation that has this mirror."
                )

    orientation = pml_orientation(mesh, pml)  # -1 on mirrored PML elements (swept layers), else None
    sign = 1 if orientation is None else orientation
    apply_pml(mesh, pml)

    solids = mesh.Materials("|".join(solid_regions))
    component_spaces = [
        wrap_periodic(H1(mesh, order=order, complex=True, definedon=solids, dirichlet="|".join(zero_on[c])), bloch)
        for c in COMPONENTS
    ]
    displacement_space = FESpace(component_spaces)  # the three components u_x, u_y, u_z together
    if piezoelectric is None:
        space = displacement_space
        constraint = mirror_constraint(mesh, component_spaces, space, oblique) if oblique else None
        u, v = space.TnT()  # trial displacement (the unknown) and test displacement, each a tuple of 3 components
    else:
        from ..piezo.electrostatics import floating_constraint

        if oblique:
            raise NotImplementedError("Piezoelectricity with oblique mirror planes is not built yet.")
        potential = wrap_periodic(
            H1(mesh, order=order, complex=True, dirichlet="|".join(piezoelectric.dirichlet)), bloch
        )
        space = FESpace([*component_spaces, potential])
        trial, test = space.TnT()
        u, v, phi, psi = trial[:3], test[:3], trial[3], test[3]
        constraint = floating_constraint(
            mesh, space, piezoelectric.floating, free_dof_indices(space), pin=piezoelectric.pinned
        )
    strain_u, strain_v = voigt_strain(u), voigt_strain(v)
    u_vector, v_vector = CF(tuple(u)), CF(tuple(v))

    density_scale = reference_density(materials)
    static_stress = None if prestress is None else stress_matrix(prestress) / density_scale
    quadrature_order = quadrature_order or 2 * order + 2
    rule = quadrature_rule(quadrature_order)
    a = BilinearForm(space)
    m = BilinearForm(space)
    constants = []  # every material constant of the forms: one with an imaginary part decides the symmetry
    # One integral per solid region, each with its own constants.
    for region in solid_regions:
        material = materials[region]
        factor = (stiffness_factors or {}).get(region)
        own = material.stiffness if factor is None else factor * material.stiffness
        stiffness = CF(tuple((own / density_scale).ravel()), dims=(6, 6))
        constants += [own, material.density]
        where = dx(definedon=mesh.Materials(region), intrules=rule)
        a += sign * (stiffness * strain_u) * strain_v * where  # σ : S(v) / ρ_ref, as a Voigt dot product
        if static_stress is not None:
            a += sign * geometric_stiffness(static_stress, u, v) * where
        m += sign * (material.density / density_scale) * u_vector * v_vector * where
    if piezoelectric is not None:
        from ..piezo.coupled import add_coupling

        add_coupling(a, mesh, piezoelectric, strain_u, strain_v, phi, psi, density_scale, rule, sign)
        constants += [*piezoelectric.piezoelectric.values(), *piezoelectric.dielectric.values()]
        # NGSolve builds each form's matrix graph from the elements its integrals cover; φ lives in the air too, so
        # M gets an exactly zero term there to share A's graph (the shifted matrix A - σM is taken entry by entry).
        m += Parameter(0.0) * phi * psi * dx(intrules=rule)
    with TaskManager():
        a.Assemble()
        m.Assemble()

    return EigenProblem(
        physics="mechanics",
        space=space,
        a=a,
        m=m,
        symmetry=symmetry_of(pml, bloch, has_loss(constants)),
        eigenvalue_of=units.mechanical_eigenvalue,
        frequency_of=units.mechanical_frequency,
        quadrature_order=quadrature_order,
        constraint=constraint,
        potential_scale=None if piezoelectric is None else piezoelectric.scale,
        displacement_space=None if piezoelectric is None else displacement_space,
        description=f"mechanics: H1 x H1 x H1 order {order} on {solid_regions}, "
        + ", ".join(f"{c} {names}" for c, names in conditions.items() if names)
        + f", PML on {sorted(pml or {})}, reference density {density_scale:g} kg/m³"
        + f", quadrature order {quadrature_order}"
        + (", Bloch-periodic" if bloch else "")
        + (", with the geometric stiffness of a static stress" if prestress is not None else "")
        + (f", oblique mirror planes {[name for name, _, _ in oblique]} as constraints" if oblique else "")
        + (
            f", piezoelectric: potential H1 on all regions, {piezoelectric.parities}, scale {piezoelectric.scale:.3g} V"
            if piezoelectric is not None
            else ""
        ),
    )
