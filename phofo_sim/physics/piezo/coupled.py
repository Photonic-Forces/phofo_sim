r"""The coupled equations of piezoelectricity: the displacement and the potential solved together.

With test functions (v, ψ), u on the moving solids and φ on every region:

.. math::

    \int S(v) : c : S(u) + \int S(v) : e^T \nabla\varphi &= \omega^2 \int \rho \, v \cdot u, \\
    \int \nabla\psi \cdot e : S(u) - \int \varepsilon_0 \nabla\psi \cdot \varepsilon_r \nabla\varphi &= 0,

the first the motion with the stress T = c S - eᵀE, the second Gauss's law with D = e S + ε E, taken with a minus
sign. The matrices are then

.. math::

    \begin{pmatrix} K_{uu} & K_{u\varphi} \\ K_{u\varphi}^T & -K_{\varphi\varphi} \end{pmatrix}
    \begin{pmatrix} u \\ \varphi \end{pmatrix}
    = \omega^2 \begin{pmatrix} M & 0 \\ 0 & 0 \end{pmatrix} \begin{pmatrix} u \\ \varphi \end{pmatrix}:

symmetric (complex symmetric with a PML, Hermitian with Bloch phases; with both general, but complex symmetric where
every phase is ±1) and indefinite, with a singular mass matrix. The shift-invert eigensolver needs nothing else: (A - σM)⁻¹M sends a vector that is only φ to 0, an eigenvalue it never
returns.

Scaling. In the units of the mechanics (µm, A and M divided by ρ_ref), φ in volts would make K_φφ about 10⁹ times
smaller than K_uu. The potential is solved as φ = s φ̃ with s = √(c_ref / (10¹² ε₀ ε_ref)) (c_ref and ε_ref the
largest diagonal stiffness and relative permittivity of the first piezoelectric region): then K_φφ is of the size of
K_uu, and K_uφ of K times it, with K² = e² / (c ε). `PiezoCoupling.scale` is s in volts; a mode's potential is
multiplied back by it.

Mirror planes give the potential the parity of `electrostatics.mode_parities`; electrodes are grounded or floating
as `Electrodes` says (floating ones by the constraint of `electrostatics.floating_constraint`), or driven
(`coupled_problem`, for the admittance and the static response). The charge on a driven or grounded electrode is the
reaction of Gauss's law there, read from the φ rows of A (`CoupledProblem.charge`).
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import TYPE_CHECKING

import numpy as np
from ngsolve import GridFunction, dx, grad

from ...linalg.operators import free_dof_indices
from .electrostatics import (
    CHARGE_UNITS,
    EPSILON_0,
    PER_MICROMETRE,
    Electrodes,
    boundary_vertices,
    dielectric_constants,
    matrix_cf,
    mechanical_class,
    mode_parities,
    parse_parities,
    piezoelectric_regions,
    potential_conditions,
    set_boundary_values,
    static_dielectric,
    terminal_images,
)

if TYPE_CHECKING:
    from collections.abc import Mapping, Sequence

    import scipy.sparse as sp
    from ngsolve import BilinearForm, CoefficientFunction, Mesh
    from numpy.typing import NDArray

    from ...model import Model
    from ..problem import BlochCondition, EigenProblem


@dataclass
class PiezoCoupling:
    """What ``mechanics.forms`` needs to add the potential to the displacement.

    Parameters
    ----------
    piezoelectric : dict of str to ndarray, shape (3, 6)
        e of each piezoelectric moving solid, C/m².
    dielectric : dict of str to ndarray, shape (3, 3)
        ε_r of every region of the mesh.
    dirichlet : list of str
        Boundaries where φ is given (zero, or a voltage on `driven`).
    floating : dict of str to list of str
        The floating electrodes and their surfaces.
    pinned : bool
        Nothing fixes φ: it is set to 0 at one vertex.
    parities : dict of str to str
        The potential's parity on each mirror plane.
    scale : float
        s in volts: φ = s φ̃.
    driven : dict of str to list of str, default {}
        Electrodes at a given voltage (the admittance) and their surfaces.
    """

    piezoelectric: dict[str, NDArray[np.floating]]
    dielectric: dict[str, NDArray[np.floating]]
    dirichlet: list[str]
    floating: dict[str, list[str]]
    pinned: bool
    parities: dict[str, str]
    scale: float
    driven: dict[str, list[str]] = field(default_factory=dict)


def coupling_settings(
    model: Model,
    electrodes: Electrodes | None,
    symmetry: Mapping[str, str] | None = None,
    parities: Mapping[str, str] | None = None,
    driven: Sequence[str] = (),
    bloch: BlochCondition | None = None,
) -> PiezoCoupling:
    """The PiezoCoupling of a model for one mechanical class (or one potential class).

    Parameters
    ----------
    model : Model
        The model; it needs a piezoelectric moving solid.
    electrodes : Electrodes or None
        The electrodes; None: none, the outer boundary grounded.
    symmetry : dict of str to str, optional
        The mechanical class; the potential's parities follow (`mode_parities`).
    parities : dict of str to str, optional
        The potential's class instead of `symmetry` (the admittance).
    driven : sequence of str, default ()
        Electrodes at a given voltage.
    bloch : BlochCondition, optional
        The Bloch phases of a periodic cell: away from the Γ point they fix the potential's constant, so nothing is
        pinned there.

    Returns
    -------
    PiezoCoupling
        The settings.

    Raises
    ------
    ValueError
        If the model has no piezoelectric moving solid.
    """
    electrodes = electrodes or Electrodes()
    regions = piezoelectric_regions(model)
    if not regions:
        raise ValueError("The model has no piezoelectric moving solid (Material.piezoelectric): nothing to couple.")
    parities = parse_parities(model, parities) if parities is not None else mode_parities(model, symmetry)
    conditions = potential_conditions(model, electrodes, parities, driven, bloch)
    first = model.materials[regions[0]]
    c_ref = float(np.max(np.diag(first.stiffness)))
    eps_ref = float(np.max(np.diag(static_dielectric(first, regions[0]))))
    scale = float(np.sqrt(c_ref / (PER_MICROMETRE**2 * EPSILON_0 * eps_ref)))
    return PiezoCoupling(
        piezoelectric={r: model.materials[r].piezoelectric for r in regions},
        dielectric=dielectric_constants(model),
        dirichlet=conditions.dirichlet,
        floating=conditions.floating,
        pinned=conditions.pinned,
        parities=parities,
        scale=scale,
        driven={name: electrodes.surfaces[name] for name in driven},
    )


def add_coupling(
    a: BilinearForm,
    mesh: Mesh,
    settings: PiezoCoupling,
    strain_u: CoefficientFunction,
    strain_v: CoefficientFunction,
    phi: CoefficientFunction,
    psi: CoefficientFunction,
    density_scale: float,
    rule: dict,
    sign: CoefficientFunction | float = 1,
) -> None:
    """Add K_uφ, K_uφᵀ and -K_φφ (module docstring) to the stiffness form of the mechanics.

    Parameters
    ----------
    a : ngsolve.BilinearForm
        The form of A, not yet assembled.
    mesh : ngsolve.Mesh
        The mesh.
    settings : PiezoCoupling
        The coupling.
    strain_u, strain_v : ngsolve.CoefficientFunction
        Voigt strains of the trial and test displacements.
    phi, psi : ngsolve.CoefficientFunction
        Trial and test potentials (scaled).
    density_scale : float
        ρ_ref.
    rule : dict
        The quadrature rule of the mechanics.
    sign : ngsolve.CoefficientFunction or float, default 1
        The orientation of mirrored PML elements, as for the mechanics.
    """
    s = settings.scale
    coupling = s * PER_MICROMETRE / density_scale
    for region, e in settings.piezoelectric.items():
        matrix = matrix_cf(e)
        where = dx(definedon=mesh.Materials(region), intrules=rule)
        a += sign * coupling * ((matrix.trans * grad(phi)) * strain_v + (matrix * strain_u) * grad(psi)) * where
    electric = s**2 * PER_MICROMETRE**2 * EPSILON_0 / density_scale
    for region, eps in settings.dielectric.items():
        where = dx(definedon=mesh.Materials(region), intrules=rule)
        a += -sign * electric * (matrix_cf(eps) * grad(phi)) * grad(psi) * where


@dataclass
class CoupledProblem:
    """The coupled forms of a model for one class of the potential, with some electrodes driven (`coupled_problem`).

    Parameters
    ----------
    problem : EigenProblem
        The assembled forms: A, M, the space (u_x, u_y, u_z, φ̃) and the floating electrodes' constraint.
    settings : PiezoCoupling
        The coupling.
    model : Model
        The model.
    density_scale : float
        ρ_ref, which A and M are divided by (``mechanics.forms.reference_density`` of all the materials).

    Attributes
    ----------
    free : ndarray of int
        The free DOF of the space.
    """

    problem: EigenProblem
    settings: PiezoCoupling
    model: Model
    density_scale: float
    free: NDArray[np.integer] = field(init=False, repr=False)

    def __post_init__(self) -> None:
        self.free = free_dof_indices(self.problem.space)

    @property
    def constraint(self) -> sp.csr_matrix | None:
        """The floating electrodes' P (free DOF x unknowns), or None."""
        return self.problem.constraint

    def driven_voltages(self, voltages: Mapping[str, complex]) -> GridFunction:
        """x_V: the field that is the given voltages on the driven electrodes' surfaces (scaled) and 0 elsewhere.

        Parameters
        ----------
        voltages : dict of str to complex
            ``{driven electrode: V}``.

        Returns
        -------
        ngsolve.GridFunction
            On the coupled space.
        """
        field = GridFunction(self.problem.space)
        field.vec[:] = 0
        values = {b: v / self.settings.scale for name, v in voltages.items() for b in self.settings.driven[name]}
        set_boundary_values(field.components[3], self.model.mesh, values)
        return field

    def charges(self, field: GridFunction, electrodes: Mapping[str, Sequence[str]]) -> dict[str, complex]:
        """The charge (C) on each of some electrodes, of the full structure, as the reaction of Gauss's law there.

        Q = -N ∫ D · ∇χ dV, with χ = 1 at the electrode's vertices and 0 at every other DOF, D = e : S(u) - ε₀ ε_r ∇φ
        and N = `terminal_images`. The rows of A that belong to φ are (s · 10⁶ / ρ_ref) ∫ D · ∇ψ (`add_coupling`;
        the mass has none), so Q is read from A x: exact for the discrete solution, in the forms' own quadrature.
        Only an electrode whose potential is given (grounded or driven) has a meaning here.

        Parameters
        ----------
        field : ngsolve.GridFunction
            A solution x on the coupled space (the driven voltages included).
        electrodes : dict of str to list of str
            ``{electrode: its boundaries}``.

        Returns
        -------
        dict of str to complex
            Q in C of each.
        """
        reaction = field.vec.CreateVector()
        reaction.data = self.problem.a.mat * field.vec
        values = reaction.FV().NumPy()
        offset = sum(component.ndof for component in self.problem.space.components[:3])
        scale = self.density_scale / (self.settings.scale * PER_MICROMETRE)
        factor = -terminal_images(self.model, self.settings.parities) * scale * CHARGE_UNITS
        return {
            name: factor * complex(np.sum(values[offset + boundary_vertices(self.model.mesh, surfaces)]))
            for name, surfaces in electrodes.items()
        }


def coupled_problem(
    model: Model,
    electrodes: Electrodes,
    parities: Mapping[str, str] | None,
    driven: Sequence[str],
    order: int,
) -> CoupledProblem:
    """The coupled forms of the mechanical class whose potential has `parities`, with `driven` at given voltages.

    What the admittance and the static response share: parities → mechanical class → `coupling_settings` → the
    model's mechanical conditions → ``mechanics.forms``.

    Parameters
    ----------
    model : Model
        A model with a piezoelectric moving solid.
    electrodes : Electrodes
        The electrodes; those in `driven` are held at a voltage, the others connected as it says.
    parities : dict of str to str, or None
        The parity of the potential on each mirror plane; default even.
    driven : sequence of str
        The driven electrodes.
    order : int
        Element order.

    Returns
    -------
    CoupledProblem
        The assembled forms.
    """
    from ..mechanics.forms import forms as mechanical_forms
    from ..mechanics.forms import reference_density

    parities = parse_parities(model, parities)
    settings = coupling_settings(model, electrodes, parities=parities, driven=list(driven))
    conditions = {
        **model.mechanical_conditions(mechanical_class(model, parities)),
        "regions": model.structure.solid_regions(),
    }
    problem = mechanical_forms(
        model.mesh, model.materials, order=order, pml=model.pml("mechanics"), piezoelectric=settings, **conditions
    )
    return CoupledProblem(problem, settings, model, reference_density(model.materials))
