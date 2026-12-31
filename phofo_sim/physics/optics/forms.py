r"""The optical eigenproblem: Maxwell's equations for the electric field E of a mode, in weak form.

The equation (non-magnetic materials, μ = 1):

.. math::

    \nabla \times \nabla \times E = k^2 \varepsilon E, \qquad k = 2 \pi f / c,

with ε the relative permittivity of each region. Multiplying by a test field v and integrating by parts gives
the weak form: E is a mode when a(E, v) = k² m(E, v) for every test field v, with the two integrals

.. math::

    a(E, v) &= \int (\nabla \times E) \cdot (\nabla \times v) \, dx, \\
    m(E, v) &= \int \varepsilon \, E \cdot v \, dx.

The finite elements turn the integrals into matrices. The mesh gives a set of basis functions φ_j, each nonzero on
a few elements only. E is written as a sum of them, E = Σ_j x_j φ_j, and the test fields are the same functions,
one at a time. That is one equation for each φ_i: together A x = λ M x, with λ = k² (in µm⁻²), x the vector of the
coefficients x_j, and

.. math::

    A_{ij} &= a(\varphi_j, \varphi_i) = \int (\nabla \times \varphi_j) \cdot (\nabla \times \varphi_i) \, dx, \\
    M_{ij} &= m(\varphi_j, \varphi_i) = \int \varepsilon \, \varphi_j \cdot \varphi_i \, dx.

So A and M are the matrices of the two integrals. In the code and in the other docstrings an integral in E and v
that is labelled "A:" or "M:" stands for the matrix it gives in this way.

Notes for reading the code:

* E lives in an H(curl) space (Nédélec elements): the tangential component of E is continuous across element
  faces, the normal component may jump, as at a dielectric interface.
* Every boundary on the outside of the mesh is either PEC or PMC, and must be listed in `pec` or `pmc`:

  - PEC (perfect electric conductor): tangential E = 0. The code imposes it by fixing those unknowns.
  - PMC (perfect magnetic conductor): tangential H = 0, that is n x curl E = 0. This is the natural condition of
    the weak form: it holds by itself wherever nothing is imposed, so the code fixes nothing there. It is still
    listed, so that every boundary's condition is written down, and a forgotten boundary is an error instead of
    a silent PMC wall.

  Interfaces between two regions inside the mesh (silicon against air) need no condition.
* On a mirror-symmetry plane, PEC and PMC select the two symmetry classes of modes. For the plane x = 0::

      PEC:  E_y = E_z = 0 on the plane;  across it E_x is even, E_y and E_z are odd
      PMC:  E_x = 0 on the plane;        across it E_x is odd,  E_y and E_z are even

  A model with three mirror planes has 2³ = 8 classes; together they give every mode of the full structure.
* No complex conjugate appears in A or M. With a PML (complex coordinate stretching) the matrices are complex
  symmetric, A = Aᵀ, not Hermitian. That is what the fast solver path needs, and the solver checks it.
* With `bloch` (the bands of a unit cell), the periodic faces carry the Bloch phase exp(i k·T): NGSolve's
  Periodic space applies it, conjugated on the test functions, so the matrices are Hermitian instead.
* A and M use one explicit quadrature rule, of order 2·order + 2. g0 takes shape derivatives of this eigenvalue,
  which must use the same rule, so the rule is recorded in the EigenProblem.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

from ngsolve import BilinearForm, HCurl, TaskManager, curl, dx

from ... import units
from ...mesh import outside_boundaries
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

if TYPE_CHECKING:
    from collections.abc import Mapping, Sequence
    from typing import Any

    from ngsolve import CoefficientFunction, FESpace, Mesh
    from ngsolve.comp.pml import PML

    from ...materials import Material
    from ..problem import BlochCondition


def optical_space(
    mesh: Mesh,
    order: int,
    pec: Sequence[str],
    bloch: BlochCondition | None = None,
    regions: Sequence[str] | None = None,
) -> FESpace:
    """The space of E that `forms` assembles on: H(curl), complex, PEC fixed, Bloch-periodic with `bloch`.

    A field saved as its coefficients is read back on this space, made with the same arguments.

    Parameters
    ----------
    mesh : ngsolve.Mesh
        The mesh.
    order : int
        Polynomial order of the elements.
    pec : sequence of str
        The boundaries with tangential E = 0, whose unknowns are fixed.
    bloch : BlochCondition, optional
        The Bloch phases of the periodic faces.
    regions : sequence of str, optional
        Where E is defined. Default: everywhere.

    Returns
    -------
    ngsolve.FESpace
        The space.
    """
    definedon = {} if regions is None else {"definedon": mesh.Materials("|".join(regions))}
    return wrap_periodic(HCurl(mesh, order=order, complex=True, dirichlet="|".join(pec), **definedon), bloch)


def forms(
    mesh: Mesh,
    materials: Mapping[str, Material],
    order: int = 2,
    pec: Sequence[str] = ("outer",),
    pmc: Sequence[str] = (),
    pml: Mapping[str, PML] | None = None,
    quadrature_order: int | None = None,
    bloch: BlochCondition | None = None,
    regions: Sequence[str] | None = None,
) -> EigenProblem:
    """Assemble the optical eigenproblem on a mesh.

    Parameters
    ----------
    mesh : ngsolve.Mesh
        An NGSolve mesh with lengths in µm.
    materials : dict of str to Material
        ``{region name: Material}`` for every region of the mesh, PML regions included.
    order : int, default 2
        Polynomial order of the elements (2 or 3 are typical).
    pec : sequence of str, default ("outer",)
        Boundary names with tangential E = 0 (module docstring). Together with `pmc` they must list every boundary
        on the outside of the mesh, each once.
    pmc : sequence of str, default ()
        Boundary names with tangential H = 0 (module docstring).
    pml : dict of str to ngsolve.comp.pml.PML, optional
        ``{region name: NGSolve pml transformation}``, for example
        ``{"pml": ngsolve.pml.Radial(origin=(0, 0, 0), rad=1.0, alpha=1j)}``.
    quadrature_order : int, optional
        Integration order. Default: 2·order + 2.
    bloch : BlochCondition, optional
        A BlochCondition (physics/problem.py) for the bands of a unit cell; its periodic faces then count as
        having a condition.
    regions : sequence of str, optional
        The region names where E is defined. Default: all. Leave out a solid that reaches beyond the air and the
        optical PML, where the light has died out (``Structure.mechanics_only``): it then adds no optical
        unknowns. Its surface must be listed in `pec`.

    Returns
    -------
    EigenProblem
        The assembled problem; call ``.solve(near=frequency_in_Hz)`` on it.

    Raises
    ------
    ValueError
        If a region of the mesh has no material, or a material is given for a region that is not in the mesh; if a
        condition or the PML names a boundary or a region that is not in the mesh; or if a boundary on the outside
        of the mesh is not in exactly one of `pec`, `pmc` and the periodic faces of `bloch`.
    """
    check_materials_cover_mesh(mesh, materials)
    pec, pmc = list(pec), list(pmc)
    check_boundaries_exist(mesh, pec, "PEC condition")
    check_boundaries_exist(mesh, pmc, "PMC condition")
    lists = {"pec": pec, "pmc": pmc}
    if bloch is not None:
        check_boundaries_exist(mesh, bloch.boundaries, "periodic condition")
        lists["periodic"] = list(bloch.boundaries)
    check_each_boundary_listed_once(lists, outside_boundaries(mesh), "optical")
    quadrature_order = quadrature_order or 2 * order + 2

    # Only PEC is imposed (as fixed unknowns); PMC holds by itself on the boundaries that are not fixed.
    # regions: where the field is defined (default everywhere); beyond them, where the light has died out, none
    space = optical_space(mesh, order, pec, bloch, regions)
    a, m = assembled_forms(space, materials, pml, quadrature_order)

    return EigenProblem(
        physics="optics",
        space=space,
        a=a,
        m=m,
        symmetry=symmetry_of(pml, bloch, has_loss(m.permittivity for m in materials.values())),
        eigenvalue_of=units.optical_eigenvalue,
        frequency_of=units.optical_frequency,
        quadrature_order=quadrature_order,
        description=f"optics: HCurl order {order}, PEC on {pec}, PMC on {pmc}, PML on {sorted(pml or {})}, "
        f"quadrature order {quadrature_order}" + (", Bloch-periodic" if bloch else ""),
    )


def assembled_forms(
    space: FESpace,
    materials: Mapping[str, Material],
    pml: Mapping[str, PML] | None,
    quadrature_order: int,
    regions: Sequence[str] | None = None,
) -> tuple[BilinearForm, BilinearForm]:
    """The two integrals a and m of the module docstring, assembled on a space of E.

    Parameters
    ----------
    space : ngsolve.FESpace
        The space of E (`optical_space`).
    materials : dict of str to Material
        ``{region name: Material}`` for every region of the mesh.
    pml : dict of str to ngsolve.comp.pml.PML, or None
        The PML of each region, as for `forms`. It is set on the mesh.
    quadrature_order : int
        Integration order.
    regions : sequence of str, optional
        The regions to integrate over. Default: all.

    Returns
    -------
    tuple of ngsolve.BilinearForm
        The assembled (a, m).
    """
    sign, volume = _prepared_volume(space.mesh, pml, quadrature_order, regions)
    E, v = space.TnT()  # trial field (the unknown E) and test field
    a = BilinearForm(space)
    a += sign * curl(E) * curl(v) * dx(**volume)
    with TaskManager():
        a.Assemble()
    permittivity = {region: material.permittivity for region, material in materials.items()}
    return a, mass_form(space, permittivity, pml, quadrature_order, regions)


def _prepared_volume(
    mesh: Mesh, pml: Mapping[str, PML] | None, quadrature_order: int, regions: Sequence[str] | None
) -> tuple[CoefficientFunction | int, dict[str, Any]]:
    """Sets the PML on the mesh. Returns the sign of the integrands and the options of ``dx``."""
    orientation = pml_orientation(mesh, pml)  # -1 on mirrored PML elements (swept layers), else None
    apply_pml(mesh, pml)
    volume = {"intrules": quadrature_rule(quadrature_order)}
    if regions is not None:
        volume["definedon"] = mesh.Materials("|".join(regions))
    return (1 if orientation is None else orientation), volume


def mass_form(
    space: FESpace,
    permittivity: Mapping[str, complex],
    pml: Mapping[str, PML] | None,
    quadrature_order: int,
    regions: Sequence[str] | None = None,
) -> BilinearForm:
    """The integral m of the module docstring alone, assembled on a space of E: all that changes with ε.

    Parameters
    ----------
    space : ngsolve.FESpace
        The space of E (`optical_space`).
    permittivity : dict of str to complex
        ``{region name: ε}``; 0 in a region not named.
    pml : dict of str to ngsolve.comp.pml.PML, or None
        The PML of each region, as for `forms`. It is set on the mesh.
    quadrature_order : int
        Integration order.
    regions : sequence of str, optional
        The regions to integrate over. Default: all.

    Returns
    -------
    ngsolve.BilinearForm
        The assembled m.
    """
    sign, volume = _prepared_volume(space.mesh, pml, quadrature_order, regions)
    E, v = space.TnT()
    m = BilinearForm(space)
    m += sign * space.mesh.MaterialCF(dict(permittivity), default=0) * E * v * dx(**volume)  # no complex conjugate
    with TaskManager():
        m.Assemble()
    return m
