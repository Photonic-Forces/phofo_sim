r"""Prestressed mechanics: the geometric stiffness of a static stress, and the dissipation dilution it gives a mode.

A structure that carries a static stress σ (a released film of silicon nitride under tension, a compressed device
layer) vibrates differently from the same structure without it. To first order in the vibration u, the stress adds
one term to the stiffness, the geometric stiffness:

.. math::

    A: \quad \underbrace{\int \sigma(u) : S(v) \, / \rho_\mathrm{ref} \, dx}_{\text{elastic (forms.py)}}
       \; + \; \underbrace{\int \sigma_{jl} \, \partial_j u_k \, \partial_l v_k \, / \rho_\mathrm{ref} \, dx}
         _{\text{geometric}}

The geometric term is the static stress σ working on the rotation of the material.

For a string under tension σ along x that moves in z, the second term is ∫ σ ∂_x u_z ∂_x v_z: the wave equation
of a string. A tensile stress stiffens, a compressive one softens; where it softens a mode to zero frequency the
structure buckles (the eigenvalue turns negative, and the mode solve warns).

σ must be the stress the structure really carries: in equilibrium, with zero traction on its free surfaces. For a
film that is released that is not the stress of the film, but what ``mechanics.release`` makes of it. A stress that
is not in equilibrium gives frequencies that depend on rigid rotations, and are wrong.

The term has no complex conjugate, like the elastic one, so the matrices stay complex symmetric; the gradients of
the scalar H1 fields are stretched by a PML as in the elastic term.

Dissipation dilution. The energy of a mode is stored in two ways: as elastic energy, W_elastic = ½ ∫ S : C : S,
which a lossy material dissipates at its intrinsic rate 1/Q_int, and in the geometric term,
W_geometric = ½ ∫ σ_jl ∂_j u_k ∂_l u_k, against the static stress, which is lossless. So:

.. math::

    Q = D_Q \, Q_\mathrm{int}, \qquad D_Q = 1 + W_\mathrm{geometric} / W_\mathrm{elastic}

(Fedorov et al., PRB 99, 054107 (2019), Eq. 7-9). D_Q is far above 1 for the flexural modes of a string or membrane
under tension, and about 1 for torsional and longitudinal modes and for the GHz modes of a cavity.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np
from ngsolve import CF, InnerProduct, Integrate, TaskManager, grad

from ..problem import pml_set

if TYPE_CHECKING:
    from collections.abc import Sequence

    from ngsolve import CoefficientFunction
    from numpy.typing import ArrayLike

    from ...model import Model
    from ...results import Mode


def uniform_stress(stress: ArrayLike) -> tuple[float, ...]:
    """A uniform static stress as six Voigt values in Pa, checked.

    Parameters
    ----------
    stress : array_like of float, shape (6,)
        The stress (xx, yy, zz, yz, xz, xy) in Pa.

    Returns
    -------
    tuple of float
        The six values, as a tuple of numbers.

    Raises
    ------
    ValueError
        If `stress` is not six numbers.
    """
    values = np.asarray(stress, dtype=float)
    if values.shape != (6,):
        raise ValueError(
            "A prestress is the result of mechanics.release(model), or a uniform stress as six Voigt values in Pa "
            f"(xx, yy, zz, yz, xz, xy), e.g. (830e6, 0, 0, 0, 0, 0) for a string along x; got {stress!r}."
        )
    return tuple(float(value) for value in values)


def stress_matrix(stress: ArrayLike | CoefficientFunction) -> CoefficientFunction:
    """A static stress as a 3 x 3 coefficient function in Pa, from a Voigt stress.

    Parameters
    ----------
    stress : array_like of float, shape (6,), or CoefficientFunction
        The Voigt stress in Pa: six numbers (a uniform stress), or a coefficient function of six components
        (xx, yy, zz, yz, xz, xy), such as ``Release.stress()``.

    Returns
    -------
    CoefficientFunction
        The symmetric 3 x 3 stress in Pa.

    Raises
    ------
    ValueError
        If `stress` is not six numbers, or is a coefficient function that does not have six components.
    """
    if not isinstance(stress, CF):
        stress = CF(uniform_stress(stress))
    if stress.dim != 6:
        raise ValueError(f"A prestress has six Voigt components; this coefficient function has {stress.dim}.")
    s = stress
    return CF((s[0], s[5], s[4], s[5], s[1], s[3], s[4], s[3], s[2]), dims=(3, 3))


def geometric_stiffness(
    stress: CoefficientFunction, u: Sequence[CoefficientFunction], v: Sequence[CoefficientFunction]
) -> CoefficientFunction:
    """The integrand σ_jl ∂_j u_k ∂_l v_k of the geometric stiffness, without a complex conjugate.

    Parameters
    ----------
    stress : CoefficientFunction
        The static stress as a 3 x 3 matrix (`stress_matrix`).
    u, v : sequence of CoefficientFunction
        The three components of the trial and of the test displacement.

    Returns
    -------
    CoefficientFunction
        The integrand, to multiply by ``dx``.
    """
    return sum((stress * grad(a)) * grad(b) for a, b in zip(u, v))


def dilution(model: Model, mode: Mode, stress: ArrayLike | CoefficientFunction, order: int) -> float:
    """The dissipation dilution factor D_Q = 1 + W_geometric / W_elastic of one mechanical mode under a static stress.

    Both energies are integrated over the solids outside the mechanical PML, with ``|·|²`` of the complex field, so
    a leaky mode has a D_Q too.

    Parameters
    ----------
    model : Model
        The Model the mode was solved on.
    mode : Mode
        A mechanical Mode (its field: the components u_x, u_y, u_z).
    stress : array_like of float, shape (6,), or CoefficientFunction
        The static stress the modes were solved with: a Voigt stress in Pa as `stress_matrix` takes it.
    order : int
        The element order of the solve (the integration order is 2·order + 2, as for the matrices).

    Returns
    -------
    float
        D_Q.

    Notes
    -----
    1 for a mode without elastic energy to speak of is not a case that occurs: every vibration strains the
    material.
    """
    from .forms import voigt_strain  # here: forms.py imports this module

    mesh, materials = model.mesh, model.materials
    components = mode.field.components
    sigma = stress_matrix(stress)
    strain = voigt_strain(components)
    geometric = sum(InnerProduct(sigma * grad(c), grad(c)) for c in components)
    elastic_energy, geometric_energy = 0.0, 0.0
    # without the PML (the gradients of a field are stretched while one is set), and back to what the solve left
    # after: the next mode's share in the PML is measured as the first one's
    with pml_set(mesh, None), TaskManager():
        for region in model.moving_regions():
            stiffness = CF(tuple(materials[region].stiffness.ravel()), dims=(6, 6))
            integrand = CF((InnerProduct(stiffness * strain, strain), geometric))
            elastic, against_stress = Integrate(integrand, mesh, order=2 * order + 2, definedon=mesh.Materials(region))
            elastic_energy += float(np.real(elastic))
            geometric_energy += float(np.real(against_stress))
    return 1.0 + geometric_energy / elastic_energy
