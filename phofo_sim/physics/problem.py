"""EigenProblem: the assembled matrices of one physics on one mesh, ready to solve.

The physics folders (physics/optics, physics/mechanics) build an EigenProblem with their ``forms``
function. Solving it needs no knowledge of finite elements:

>>> problem = optics.forms(mesh, materials, order=3, pec=["outer"], pmc=[], pml={"pml": pml.Radial(...)})
>>> modes = problem.solve(near=200e12, n_modes=8)      # frequencies in Hz
>>> print(modes.frequencies)                           # complex: Q = Re f / (2 |Im f|) is modes.quality_factors

The helpers at the bottom check the inputs that are easiest to get wrong (region and boundary names, and a
boundary left without a condition), so that a mistake gives a clear error instead of a silently different model.
"""

from __future__ import annotations

from collections.abc import Iterator
from contextlib import contextmanager
from dataclasses import dataclass
from typing import TYPE_CHECKING, Callable

import numpy as np

from ..linalg import eigen
from ..linalg.operators import free_dof_indices, to_scipy

if TYPE_CHECKING:
    from collections.abc import Iterable, Mapping
    from typing import Any

    from ngsolve import ET, BilinearForm, FESpace, GridFunction, IntegrationRule, Mesh
    from ngsolve.comp.pml import PML
    from numpy.typing import ArrayLike
    from scipy.sparse import spmatrix

    from ..linalg.eigen import EigenResult
    from ..materials import Material
    from ..model import Model
    from ..typehints import Physics, SymmetryClass, Window

DEFAULT_Q_MIN = 50.0
"""optics.solve and mechanics.solve drop modes of lower Q: the PML and air-box modes (Q of order 10), which crowd
every shift."""


@dataclass
class EigenProblem:
    """The discrete eigenproblem A x = λ M x of one physics on one mesh.

    Parameters
    ----------
    physics : {"optics", "mechanics"}
        The physics the matrices belong to.
    space : ngsolve.FESpace
        The NGSolve finite-element space of the unknown field.
    a : ngsolve.BilinearForm
        The assembled bilinear form of A (already assembled: the user never assembles).
    m : ngsolve.BilinearForm
        The assembled bilinear form of M.
    symmetry : {"complex_symmetric", "hermitian", "general"}
        What A and M are (see linalg/checks.py).
    eigenvalue_of : callable
        The function frequency in Hz -> λ.
    frequency_of : callable
        The function λ -> complex frequency in Hz.
    quadrature_order : int, optional
        The integration order used for A and M. Default: NGSolve's default for the element order.
    description : str, default ""
        One line saying what was assembled, for reports.
    constraint : scipy sparse matrix, optional
        A sparse real matrix P (free DOF x reduced unknowns) for conditions that no single DOF can carry, such as
        zero normal displacement on an oblique mirror plane. The unknowns are then x = P y, and the solver works
        on Pᵀ A P y = λ Pᵀ M P y (physics/mechanics/constraints.py).
    potential_scale : float, optional
        Mechanics with piezoelectricity: the last component of `space` is the potential divided by this (volts).
    displacement_space : ngsolve.FESpace, optional
        Mechanics with piezoelectricity: the space of the displacement alone, whose components are the first three
        of `space` (a mode's field is put on it).
    """

    physics: Physics
    space: FESpace
    a: BilinearForm
    m: BilinearForm
    symmetry: str
    eigenvalue_of: Callable
    frequency_of: Callable
    quadrature_order: int | None = None
    description: str = ""
    constraint: spmatrix | None = None
    potential_scale: float | None = None
    displacement_space: FESpace | None = None

    @property
    def free_dofs(self) -> int:
        """Number of free degrees of freedom: the size of the matrices that are factorized."""
        if self.constraint is not None:
            return int(self.constraint.shape[1])
        return int(sum(self.space.FreeDofs()))

    def shift_of(self, near: float | None = None, window: Window | None = None) -> tuple[complex, complex | None]:
        """The shift of a solve and its search radius, in eigenvalues: `solve`'s, for its `near` or its `window`.

        Parameters
        ----------
        near : float, optional
            Frequency in Hz to look around.
        window : (float, float), optional
            (f_low, f_high) in Hz, in place of `near`.

        Returns
        -------
        shift : complex
            The eigenvalue of `near`, or the middle of the window's eigenvalues.
        radius : complex or None
            Half the window's width in eigenvalues; None with `near`.

        Raises
        ------
        ValueError
            If both `near` and `window` are given, or neither.
        """
        if (near is None) == (window is None):
            raise ValueError("Give either near= (a frequency in Hz) or window=(f_low, f_high), not both.")
        if window is None:
            return self.eigenvalue_of(near), None
        low, high = (self.eigenvalue_of(f) for f in window)
        return (low + high) / 2, (high - low) / 2

    def solve(
        self,
        near: float | None = None,
        n_modes: int = 6,
        window: Window | None = None,
        q_min: float = 0.0,
        **solver_options: Any,
    ) -> EigenResult:
        """Eigenmodes near a frequency, or all modes in a frequency window.

        One of `near` and `window` is required.

        Parameters
        ----------
        near : float, optional
            Frequency in Hz to look around (the shift).
        n_modes : int, default 6
            Number of modes to find (with a window: the first try).
        window : (float, float), optional
            (f_low, f_high) in Hz, in place of `near`: every mode with its frequency in it, and only those.
        q_min : float, default 0.0
            Drop modes with a lower quality factor (for example 1000 drops air-box and PML modes). Dropped modes
            are listed in ``result.dropped``.
        **solver_options
            For ``linalg.eigen.solve``: ``backend`` (the direct solver), ``tolerance`` (ARPACK's), ``progress``
            and ``expected_solves`` for the progress text, and ``real_arithmetic`` (a smaller factor, slower solves).

        Returns
        -------
        EigenResult
            The frequencies (complex, Hz), Q, residuals and the eigenvectors.

        Raises
        ------
        ValueError
            If both `near` and `window` are given, or neither.

        Warns
        -----
        SimulationWarning
            If modes among those returned did not converge.
        """
        shift, radius = self.shift_of(near, window)
        a, m = self._solver_matrices()
        result = eigen.solve(a, m, shift, n_modes, symmetry=self.symmetry, search_radius=radius, **solver_options)
        del a, m
        if self.constraint is not None:
            # back to the free DOF of the space, for fields and plots
            result.vectors = self.constraint @ result.vectors
            result.free_dofs = free_dof_indices(self.space)
        result.frequencies = np.asarray(self.frequency_of(result.eigenvalues))
        if window is not None:
            inside = (result.frequencies.real >= window[0]) & (result.frequencies.real <= window[1])
            result = result.keep(inside, "outside the window")
        if q_min:
            result = result.keep(result.quality_factors >= q_min, f"Q below {q_min:g}")
        adjective = {"optics": "optical", "mechanics": "mechanical"}.get(self.physics, self.physics)
        eigen.warn_if_unconverged(result, label=adjective)
        return result

    def predict_memory(
        self, near: float, n_modes: int = 6, real_arithmetic: bool = False
    ) -> tuple[int, float, float | None]:
        """The memory that the factorization of `solve` and the eigensolver's vectors will need, without factorizing.

        Parameters
        ----------
        near : float
            The frequency (Hz) the solve is shifted to.
        n_modes : int, default 6
            The number of modes the solve asks for first: up to 10 the eigensolver's vectors are the same.
        real_arithmetic : bool, default False
            As the solve's option (``linalg.eigen.solve``): the factor in real arithmetic, when A and M are real.

        Returns
        -------
        unknowns : int
            The size of the matrix.
        predicted_gb : float
            GB that the factorization of `solve` and the eigensolver's vectors will need.
        held_gb : float or None
            GB this process holds now.

        See Also
        --------
        phofo_sim.physics.problem.predict_memory : The same for a Model, before its forms are assembled.
        """
        a, m = self._solver_matrices()
        return eigen.predict_memory(a, m, self.eigenvalue_of(near), self.symmetry, n_modes, real_arithmetic)

    def _solver_matrices(self) -> tuple[BilinearForm, BilinearForm] | tuple[spmatrix, spmatrix]:
        """A and M as the solver takes them: the assembled forms, or with a constraint Pᵀ A P and Pᵀ M P (scipy)."""
        if self.constraint is None:
            return self.a, self.m
        free = free_dof_indices(self.space)
        P = self.constraint
        # P is real, so Pᵀ A P keeps A's symmetry: complex symmetric stays complex symmetric, Hermitian Hermitian.
        return (P.T @ to_scipy(self.a.mat, free) @ P).tocsr(), (P.T @ to_scipy(self.m.mat, free) @ P).tocsr()


def predict_memory(
    model: Model,
    physics: Physics,
    symmetry: SymmetryClass,
    near: float,
    order: int | None = None,
    k: str | ArrayLike | None = None,
    n_modes: int = 6,
    real_arithmetic: bool = False,
) -> tuple[int, float, float | None]:
    """How much memory the factorization of one solve will need, before running it.

    Exported as ``ps.predict_memory``. The factorization is almost all the memory of a solve, and each symmetry
    class is a factorization of its own. The eigensolver's vectors are counted with it (at least 44 complex
    vectors of the unknowns: 6.5 GB for 9.3 million).

    Parameters
    ----------
    model : Model
        A meshed structure.
    physics : {"optics", "mechanics"}
        The physics of the solve.
    symmetry : dict of str to str
        One symmetry class, as for ``optics.solve`` and ``mechanics.solve``.
    near : float
        The frequency in Hz the solve is shifted to: its ``near=``, or the middle of its window. The prediction
        hardly depends on it.
    order : int, optional
        Element order. Default: the mesh settings'.
    k : str or array_like of float, optional
        For a periodic cell: the wavevector of the Bloch problem, as ``bloch.solve`` takes it (``"Γ"``, ``"X"``,
        or a 3-vector in µm⁻¹). The other wavevectors of a band structure have the same unknowns.
    n_modes : int, default 6
        The number of modes the solve asks for first. Up to 10 modes the eigensolver's vectors are the same; a
        solve that asks for more, or widens its search, holds two more vectors per mode.
    real_arithmetic : bool, default False
        For a solve with ``real_arithmetic=True`` (``linalg.eigen.solve``): the factor in real arithmetic, when the
        problem is real (no PML or losses; no Bloch condition, or one at Γ or the zone edge).

    Returns
    -------
    unknowns : int
        The size of the matrix.
    predicted_gb : float
        The GB MKL PARDISO predicts for factorizing it, and the GB of the eigensolver's vectors.
    held_gb : float or None
        The GB this process holds now. The solve needs the sum of the two, which is what ``ps.limit_memory``
        compares with its limit.

    Notes
    -----
    Needs MKL: without it a RuntimeError says so (the other solvers do not predict their memory).

    Examples
    --------
    >>> symmetry = {"x": "pec", "y": "pec", "z": "pmc"}
    >>> unknowns, predicted_gb, held_gb = ps.predict_memory(model, "optics", symmetry, near=194e12)
    """
    from ..solve.eigen.modes import model_forms  # here: modes.py imports the forms, and those import this module

    bloch = None
    if k is not None:
        from ..solve.eigen.bloch import wavevectors

        bloch = model.bloch_condition(wavevectors(k, list(model.structure.lattice.values()))[0][0])
    problem = model_forms(model, physics, symmetry, order or model.settings.order, bloch)
    return problem.predict_memory(near, n_modes, real_arithmetic)


# --------------------------------------------------------------------------------------------- input checks


def check_materials_cover_mesh(mesh: Mesh, materials: Mapping[str, Material]) -> None:
    """Every region (NGSolve "material") of the mesh must have a Material, and every given name must exist.

    Parameters
    ----------
    mesh : ngsolve.Mesh
        The mesh.
    materials : dict of str to Material
        The materials given, as ``{region name: Material}``.

    Raises
    ------
    ValueError
        If a region of the mesh has no material, or a material is given for a region that is not in the mesh.
    """
    regions = set(mesh.GetMaterials())
    missing = sorted(regions - set(materials))
    unknown = sorted(set(materials) - regions)
    if missing:
        raise ValueError(
            f"No material given for the mesh regions {missing}. The mesh has the regions {sorted(regions)}."
        )
    if unknown:
        raise ValueError(
            f"Materials were given for regions that are not in the mesh: {unknown}. The mesh has the "
            f"regions {sorted(regions)}."
        )


def check_boundaries_exist(mesh: Mesh, names: Iterable[str], what: str = "boundary condition") -> None:
    """Every boundary name used in a boundary condition must exist in the mesh (a typo would mean no condition).

    Parameters
    ----------
    mesh : ngsolve.Mesh
        The mesh.
    names : iterable of str
        The boundary names the condition uses.
    what : str, default "boundary condition"
        What the names are for, for the error message.

    Raises
    ------
    ValueError
        If a name is not a boundary of the mesh.
    """
    boundaries = set(mesh.GetBoundaries())
    unknown = sorted(set(names) - boundaries)
    if unknown:
        raise ValueError(
            f"The {what} names boundaries that are not in the mesh: {unknown}. "
            f"The mesh has the boundaries {sorted(boundaries)}."
        )


def check_each_boundary_listed_once(lists: Mapping[str, Iterable[str]], required: Iterable[str], what: str) -> None:
    """Each boundary in `required` must appear in exactly one of the condition lists.

    Parameters
    ----------
    lists : dict of str to list of str
        The condition lists, as ``{condition name: [boundary names]}``, for example
        ``{"pec": [...], "pmc": [...]}``.
    required : iterable of str
        The boundaries that need a condition.
    what : str
        Either ``"optical"`` or ``"mechanical"``, for the error message.

    Raises
    ------
    ValueError
        If a boundary is in more than one list, or a boundary of `required` is in none.
    """
    seen = {}
    for condition, names in lists.items():
        for name in names:
            seen.setdefault(name, []).append(condition)
    doubled = {name: conditions for name, conditions in seen.items() if len(conditions) > 1}
    if doubled:
        listing = ", ".join(f"{name!r} in {' and '.join(c)}" for name, c in sorted(doubled.items()))
        raise ValueError(f"A boundary can have only one {what} condition, but {listing}.")
    missing = sorted(set(required) - set(seen))
    if missing:
        options = " or ".join(lists)
        raise ValueError(
            f"The boundaries {missing} on the outside of the mesh have no {what} condition. "
            f"List each of them in {options}."
        )


def apply_pml(mesh: Mesh, pml: Mapping[str, PML] | None) -> None:
    """Set the perfectly matched layers on the mesh.

    Every other region gets no PML: one left on the mesh by an earlier solve is removed.

    Parameters
    ----------
    mesh : ngsolve.Mesh
        The mesh.
    pml : dict of str to ngsolve.comp.pml.PML, or None
        The layers, as ``{region name: NGSolve pml transformation}``, or None for no PML.

    Raises
    ------
    ValueError
        If a PML region is not in the mesh.

    Notes
    -----
    NGSolve stores the PML on the mesh itself, and uses it when a form is assembled. That is why the forms
    functions assemble right after setting it: optics and mechanics can use different PML strengths on the same
    mesh, and a form assembled later would otherwise pick up the other physics' PML. A measurement that needs the
    mesh in another state for a moment uses `pml_set`, which puts back what was there.
    """
    pml = pml or {}
    regions = set(mesh.GetMaterials())
    for region in pml:
        if region not in regions:
            raise ValueError(f"PML region {region!r} is not in the mesh, which has the regions {sorted(regions)}.")
    for region in regions:
        if region in pml:
            mesh.SetPML(pml[region], definedon=region)
        else:
            mesh.UnSetPML(region)
    _remember_pml(mesh, dict(pml) or None)


# What apply_pml last set on each mesh: NGSolve cannot be asked. On the mesh itself, or here by its id if the mesh
# takes no attributes.
_SET_ON: dict[int, dict[str, PML] | None] = {}


def _remember_pml(mesh: Mesh, pml: Mapping[str, PML] | None) -> None:
    try:
        mesh._phofo_pml = pml
    except AttributeError:
        _SET_ON[id(mesh)] = pml


def current_pml(mesh: Mesh) -> dict[str, PML] | None:
    """The PML that apply_pml last set on the mesh (None: none, or none set through apply_pml).

    Parameters
    ----------
    mesh : ngsolve.Mesh
        The mesh.

    Returns
    -------
    dict of str to ngsolve.comp.pml.PML, or None
        As `apply_pml` takes it.
    """
    return getattr(mesh, "_phofo_pml", _SET_ON.get(id(mesh)))


@contextmanager
def pml_set(mesh: Mesh, pml: Mapping[str, PML] | None) -> Iterator[None]:
    """The PML set on the mesh for the ``with`` block, and what was there before put back after it.

    For the integrals that need the mesh without its PML (a mass, an energy outside the PML) or with the optical
    one (g0's shape derivative). Setting it and leaving it changed what the next measurement saw: the share in the
    PML of the modes after the first of a prestressed solve was measured without the PML.

    Parameters
    ----------
    mesh : ngsolve.Mesh
        The mesh.
    pml : dict of str to ngsolve.comp.pml.PML, or None
        As for `apply_pml`.

    Yields
    ------
    None
    """
    before = current_pml(mesh)
    apply_pml(mesh, pml)
    try:
        yield
    finally:
        apply_pml(mesh, before)


@dataclass
class BlochCondition:
    """Bloch-periodic boundaries, for the bands of a unit cell.

    The field on one periodic face equals the field on its copy times a phase, u(r + T) = exp(i k·T) u(r), for
    each translation T of the cell. The matrices are then Hermitian instead of complex symmetric; with a PML
    they are general, except at real phases (±1), where they stay complex symmetric (`symmetry_of`).

    Parameters
    ----------
    boundaries : list of str
        Names of the periodic faces, e.g. ``["periodic_x"]``.
    phases : list of complex
        One complex phase exp(i k·T) per periodic identification of the mesh, in NGSolve's order (``bloch.phases``
        computes them from the mesh).
    """

    boundaries: list[str]
    phases: list[complex]


def wrap_periodic(space: FESpace, bloch: BlochCondition | None) -> FESpace:
    """The space with Bloch-periodic faces, or the space itself when `bloch` is None.

    Parameters
    ----------
    space : ngsolve.FESpace
        The finite-element space of the field.
    bloch : BlochCondition or None
        The Bloch phases of the periodic faces.

    Returns
    -------
    ngsolve.FESpace
        NGSolve's Periodic space of `space` with the phases of `bloch`, or `space` itself. A real or imaginary
        part of a phase below 1e-12 is taken as 0 (`exact_phase`).
    """
    if bloch is None:
        return space
    from ngsolve import Periodic

    return Periodic(space, phase=[exact_phase(p) for p in bloch.phases])


def exact_phase(phase: complex) -> complex:
    """A Bloch phase without the rounding error of exp(i k·T): a real or imaginary part below 1e-12 becomes 0.

    At the zone edge exp(iπ) is -1 + 1.2e-16j; with that phase the matrices had imaginary parts of 1e-17 of their
    largest value, and were factorized in complex numbers. With -1 they are real, and factorized in real arithmetic
    (`linalg.eigen.factorization_symmetry`).

    Parameters
    ----------
    phase : complex
        A phase exp(i k·T).

    Returns
    -------
    complex
        The phase, with a real or imaginary part below 1e-12 set to 0.
    """
    phase = complex(phase)
    real = 0.0 if abs(phase.real) < 1e-12 else phase.real
    imaginary = 0.0 if abs(phase.imag) < 1e-12 else phase.imag
    return complex(real, imaginary)


def real_phases(bloch: BlochCondition) -> bool:
    """Whether every Bloch phase is real (±1: Γ, the zone edge, a cell lit at k∥ = 0), as the space takes it.

    The test is on the phases `wrap_periodic` gives NGSolve (`exact_phase`), so it holds exactly when the space's
    periodic coupling is real: exp(iπ) = -1 + 1.2e-16j counts as -1, as it does in the space.

    Parameters
    ----------
    bloch : BlochCondition
        The Bloch condition of the periodic faces.

    Returns
    -------
    bool
        True if no phase has an imaginary part after `exact_phase`.
    """
    return all(exact_phase(p).imag == 0 for p in bloch.phases)


def has_loss(constants: Iterable[object]) -> bool:
    """Whether any material constant has an imaginary part: a permittivity 12 + 0.5j, a complex stiffness.

    Parameters
    ----------
    constants : iterable of number or array_like
        The constants that enter the forms.

    Returns
    -------
    bool
        True if one of them has a nonzero imaginary part.
    """
    return any(bool(np.any(np.imag(np.asarray(value)) != 0)) for value in constants)


def symmetry_of(pml: Mapping[str, PML] | None, bloch: BlochCondition | None, lossy: bool = False) -> str:
    """The symmetry of the matrices: complex symmetric, Hermitian (Bloch phases, nothing lossy) or general.

    A Bloch condition ties each periodic unknown to its copy times the phase, and the test function to its copy
    times the conjugate phase. With complex phases that makes the matrices Hermitian, or with a PML or a lossy
    material neither Hermitian nor symmetric: both put complex numbers in the forms, which have no complex
    conjugate. With real phases (±1, `real_phases`) the coupling is real, so those complex symmetric matrices stay
    complex symmetric.

    Parameters
    ----------
    pml : dict of str to ngsolve.comp.pml.PML, or None
        The PML of each region, as for `apply_pml`.
    bloch : BlochCondition or None
        The Bloch condition of the periodic faces.
    lossy : bool, optional
        Whether a material constant of the forms is complex (`has_loss`). Default: False.

    Returns
    -------
    str
        ``"complex_symmetric"`` without `bloch`, or with real phases and a PML or a loss; ``"hermitian"`` with
        `bloch` and neither; ``"general"`` with complex phases and a PML or a loss.
    """
    if bloch is None:
        return "complex_symmetric"
    if not pml and not lossy:
        return "hermitian"
    return "complex_symmetric" if real_phases(bloch) else "general"


def quadrature_rule(order: int) -> dict[ET, IntegrationRule]:
    """The integration rule of a given order on tetrahedra and prisms (swept PML layers), for ``dx(intrules=...)``.

    Parameters
    ----------
    order : int
        The integration order.

    Returns
    -------
    dict of ngsolve.ET to ngsolve.IntegrationRule
        The rule for ``ET.TET`` and the rule for ``ET.PRISM``.
    """
    from ngsolve import ET, IntegrationRule

    return {ET.TET: IntegrationRule(ET.TET, order), ET.PRISM: IntegrationRule(ET.PRISM, order)}


def pml_orientation(mesh: Mesh, pml: Mapping[str, PML] | None) -> GridFunction | None:
    """The sign of each element of the PML regions, to multiply the integrands by.

    Parameters
    ----------
    mesh : ngsolve.Mesh
        The mesh.
    pml : dict of str to ngsolve.comp.pml.PML, or None
        The PML of each region, as for `apply_pml`.

    Returns
    -------
    ngsolve.GridFunction or None
        A coefficient function that is -1 on the mirrored elements (det J < 0) of the PML regions and +1
        elsewhere; None when the PML has no mirrored elements (tetrahedra never are).

    Notes
    -----
    netgen's swept PML layers are mirrored prisms. Without a PML NGSolve integrates over ``|det J|``, but with the
    PML set it assembles with the signed det J, so each mirrored element's contribution changes sign, as if the PML
    had negative ε and μ: a surface wave then binds to the face where the PML starts and draws the cavity mode into
    the PML (VALIDATION.md, "Swept PML layers"). Multiplying by this sign undoes that. Computed with the PML unset,
    so det J is that of the element map; cached on the mesh.
    """
    if not pml:
        return None
    key = (mesh.ne, tuple(sorted(pml)))
    cached = getattr(mesh, "_phofo_pml_orientation", None)
    if cached is not None and cached[0] == key:
        return cached[1]
    from ngsolve import L2, Det, GridFunction, Integrate, specialcf

    from ..mesh.measurements import _element_regions

    with pml_set(mesh, None):
        det = np.asarray(Integrate(Det(specialcf.JacobianMatrix(3)), mesh, element_wise=True, order=2).NumPy()).real
        sign = np.where((det < 0) & np.isin(_element_regions(mesh), list(pml)), -1.0, 1.0)
        orientation = None
        if (sign < 0).any():
            orientation = GridFunction(L2(mesh, order=0))  # one value per element, in element order
            orientation.vec.FV().NumPy()[:] = sign
        try:
            mesh._phofo_pml_orientation = (key, orientation)
        except AttributeError:
            pass
        return orientation
