r"""The electric potential of piezoelectricity: its space, its boundary conditions and its Laplace operator.

In the quasi-static approximation the field of a piezoelectric crystal is E = -∇φ, and Gauss's law with no free
charge in the dielectrics, ∇·D = 0 with D = e:S + ε₀ε_r E, gives the potential φ of a strain S:

.. math::

    \int \varepsilon_0 \varepsilon_r \nabla\psi \cdot \nabla\varphi \, dV = \int \nabla\psi \cdot (e : S) \, dV
    \qquad \text{for every test potential } \psi,

with ε_r the relative permittivity at the mechanical frequency (``Material.dielectric``, the clamped crystal's) and
e the piezoelectric matrix (``Material.piezoelectric``). φ lives on every region of the mesh, solids and air: the
field leaks out of the crystal.

Lengths in µm, as everywhere: the form assembled here is ∫ ∇ψ · ε_r ∇φ dx with ∇ in 1/µm, and the right-hand side of
a strain is divided by ε₀ · 10⁶ (the conversion of ∇ in 1/µm to 1/m), so φ comes out in volts.

Boundaries:

* electrodes: named surfaces of the mesh at one potential each (`Electrodes`), outside faces or faces inside the
  mesh (a film between two regions): grounded (φ = 0), floating (one unknown potential, no net charge: a constraint
  on the unknowns, `floating_constraint`), or driven at a given voltage (`capacitance`, the admittance, `static`);
* the outer boundary of the mesh ("outer"): grounded by default (a grounded box around the device), or insulating
  (D·n = 0, the natural condition). A boundary named "free" (a solid surface that is the outside of the mesh) is
  always insulating;
* mirror planes: φ even (natural, ∂φ/∂n = 0) or odd (φ = 0 on the plane, a Dirichlet condition: also on an
  oblique plane, since φ is a scalar). Which one a mechanical mode needs follows from its class and from how the
  crystal's e looks in the mirror (`mode_parities`, `materials.tensors.piezoelectric_mirror_parity`).

The operator is assembled without a PML: the potential is quasi-static, and a region of a mechanical or optical PML is
plain dielectric to it. Its integrals take the quadrature of order 2p (`potential_quadrature`), exact for ∇φ · ∇ψ on
straight elements; the coupled forms of the mechanics take 2p + 2, as the mechanics does.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import TYPE_CHECKING

import numpy as np
import scipy.sparse as sp
from ngsolve import BND, CF, H1, BilinearForm, GridFunction, LinearForm, TaskManager, dx, grad

from ...linalg.direct import factorize
from ...linalg.operators import free_dof_indices, to_scipy
from ...materials.base import EPSILON_0
from ...materials.tensors import piezoelectric_mirror_parity
from ...messages import warn
from ..problem import check_boundaries_exist, pml_set, quadrature_rule

if TYPE_CHECKING:
    from collections.abc import Mapping, Sequence

    from ngsolve import CoefficientFunction, FESpace, Mesh
    from numpy.typing import NDArray

    from ...materials import Material
    from ...model import Model
    from ..problem import BlochCondition

PER_MICROMETRE = 1e6
"""∇ in 1/µm to 1/m."""
CUBIC_MICROMETRE = 1e-18
"""A volume in µm³ to m³."""
CHARGE_UNITS = PER_MICROMETRE * CUBIC_MICROMETRE
"""An integral of (C/m² times ∇ in 1/µm) over µm³ to coulombs: 10⁻¹²."""
CAPACITANCE_UNITS = EPSILON_0 * PER_MICROMETRE**2 * CUBIC_MICROMETRE
"""∫ ∇a · ε_r ∇b over µm³, ∇ in 1/µm, to ε₀ ∫ ∇a · ε_r ∇b in SI (F per V²): ε₀ 10⁻⁶."""
AT_GAMMA = 1e-12
"""How close to 1 every Bloch phase must be for a cell at the Γ point (where the phases fix no constant)."""

CONNECTIONS = ("grounded", "floating")
OUTER = ("grounded", "insulating")


@dataclass
class Electrodes:
    """The electrodes of a model and how they are connected.

    Words used throughout physics/piezo: a *terminal* is an electrode that is not floating (`terminals`): one whose
    potential is set from outside, 0 V while modes are solved; a *driven* electrode is one at a given voltage in a
    solve (`capacitance`, `admittance`, `static`), which may be any electrode, a floating one too (it is held at its
    voltage then).

    Parameters
    ----------
    surfaces : dict of str to list of str, default {}
        ``{electrode name: boundary names of the mesh}``: metal surfaces, each at one potential. A thin metal film is
        a surface; its mass and its resistance are left out. A single name is taken as a list of one.
    connection : {"grounded", "floating"} or dict of str to str, default "grounded"
        How each electrode is connected while a mode is solved: grounded (shorted to the ground, φ = 0: the series
        resonance) or floating (open: one potential, no net charge: the parallel resonance). One word for all, or
        one per electrode name (the others grounded).
    outer : {"grounded", "insulating"}, default "grounded"
        The outer boundary of the mesh: a grounded box, or D·n = 0.

    Attributes
    ----------
    connections : dict of str to str
        The connection of every electrode, one word each.

    Examples
    --------
    >>> pads = Electrodes({"left": ["pad_left"], "right": ["pad_right"]})
    >>> open_circuit = Electrodes(pads.surfaces, connection="floating")
    """

    surfaces: Mapping[str, Sequence[str]] = field(default_factory=dict)
    connection: str | Mapping[str, str] = "grounded"
    outer: str = "grounded"
    connections: dict[str, str] = field(init=False)

    def __post_init__(self) -> None:
        self.surfaces = {
            name: [names] if isinstance(names, str) else list(names) for name, names in self.surfaces.items()
        }
        connections = (
            dict.fromkeys(self.surfaces, self.connection) if isinstance(self.connection, str) else dict(self.connection)
        )
        unknown = sorted(set(connections) - set(self.surfaces))
        if unknown:
            raise ValueError(f"A connection is given for {unknown}, which are not electrodes: {sorted(self.surfaces)}.")
        for name in self.surfaces:
            connections.setdefault(name, "grounded")
        for name, how in connections.items():
            if how not in CONNECTIONS:
                raise ValueError(f"Electrode {name!r}: connection must be one of {CONNECTIONS}, not {how!r}.")
        self.connections = connections
        if self.outer not in OUTER:
            raise ValueError(f"outer must be one of {OUTER}, not {self.outer!r}.")

    def boundaries(self, names: Sequence[str] | None = None) -> list[str]:
        """The boundary names of some electrodes (default: all).

        Parameters
        ----------
        names : sequence of str, optional
            Electrode names.

        Returns
        -------
        list of str
            Their surfaces.
        """
        return [b for name in (self.surfaces if names is None else names) for b in self.surfaces[name]]

    @property
    def terminals(self) -> list[str]:
        """The electrodes that are not floating: those a voltage can be put on."""
        return [name for name, how in self.connections.items() if how == "grounded"]

    @property
    def floating(self) -> list[str]:
        """The floating electrodes."""
        return [name for name, how in self.connections.items() if how == "floating"]

    def with_connection(self, connection: str | Mapping[str, str]) -> Electrodes:
        """The same electrodes, connected otherwise.

        Parameters
        ----------
        connection : str or dict of str to str
            As for the constructor.

        Returns
        -------
        Electrodes
            A new object.
        """
        return Electrodes(self.surfaces, connection, self.outer)


# --------------------------------------------------------------------------------------------- the dielectric


def dielectric_constants(model: Model, regions: Sequence[str] | None = None) -> dict[str, NDArray[np.floating]]:
    """The relative permittivity at the mechanical frequency of every region, as 3 x 3 matrices.

    A material without ``dielectric`` gets the real part of its optical permittivity, with a warning that names the
    regions (at each call; the solvers call this once per solve): right for vacuum and air, a few per cent off for a
    semiconductor (silicon: 11.7 against 12.1 at 1550 nm).

    Parameters
    ----------
    model : Model
        The model.
    regions : sequence of str, optional
        The regions; default all of the mesh.

    Returns
    -------
    dict of str to ndarray of float, shape (3, 3)
        ``{region: ε_r}``.

    Raises
    ------
    ValueError
        If a region without ``dielectric`` has a permittivity with a real part of zero or below (a metal): a metal
        region cannot carry the potential; make its surface an electrode instead.
    """
    values, guessed = {}, []
    for region in regions or model.mesh.GetMaterials():
        material = model.materials[region]
        values[region] = static_dielectric(material, region)
        if material.dielectric is None:
            guessed.append(region)
    if guessed:
        warn(
            f"No dielectric constant at the mechanical frequency for the regions {sorted(set(guessed))}: the "
            f"electrostatics takes the real part of their optical permittivity. Give Material(dielectric=...)."
        )
    return values


def static_dielectric(material: Material, region: str = "") -> NDArray[np.floating]:
    """The relative permittivity of a material at the mechanical frequency, 3 x 3 (`dielectric_constants`).

    Parameters
    ----------
    material : Material
        The material.
    region : str, default ""
        Its region, for the error message.

    Returns
    -------
    ndarray of float, shape (3, 3)
        ``material.dielectric``, or the real part of its optical permittivity times the identity.

    Raises
    ------
    ValueError
        If the material is a metal without a dielectric constant.
    """
    if material.dielectric is not None:
        return np.asarray(material.dielectric, dtype=float)
    real = complex(material.permittivity).real
    if real <= 0:
        raise ValueError(
            f"Region {region!r} ({material.name}) is a metal (Re ε = {real:g}): it cannot carry the potential. Make "
            f"its surface an electrode, or give the material a dielectric constant."
        )
    return real * np.eye(3)


def matrix_cf(matrix: NDArray[np.floating]) -> CoefficientFunction:
    """A constant matrix (ε_r, e) as an NGSolve coefficient function of its shape."""
    matrix = np.asarray(matrix, dtype=float)
    return CF(tuple(matrix.ravel()), dims=matrix.shape)


def potential_quadrature(order: int) -> int:
    """The quadrature order of the potential's own integrals (∇φ · ε ∇ψ, the charges): 2p (module docstring)."""
    return 2 * order


def dielectric_overlap(
    model: Model, dielectric: Mapping[str, NDArray[np.floating]], a: GridFunction, b: GridFunction
) -> complex:
    """∫ ∇a · ε_r ∇b dx over the mesh (µm³, ∇ in 1/µm), region by region, without a PML.

    Times `CAPACITANCE_UNITS` it is ε₀ ∫ ∇a · ε_r ∇b in SI: a capacitance between two potentials of 1 V, or twice
    the electric energy of one potential.

    Parameters
    ----------
    model : Model
        The model.
    dielectric : dict of str to ndarray, shape (3, 3)
        ε_r of every region (`dielectric_constants`).
    a, b : ngsolve.GridFunction
        Two potentials (no complex conjugate is taken).

    Returns
    -------
    complex
        The integral.
    """
    from ...solve.eigen.modes import integrate

    order = potential_quadrature(a.space.globalorder)
    with pml_set(model.mesh, None):
        return sum(
            complex(
                integrate(
                    (matrix_cf(eps) * grad(a)) * grad(b),
                    model.mesh,
                    order=order,
                    definedon=model.mesh.Materials(region),
                )
            )
            for region, eps in dielectric.items()
        )


# --------------------------------------------------------------------------------------------- mirror planes


def piezoelectric_regions(model: Model) -> list[str]:
    """The solid regions that move and are piezoelectric.

    Parameters
    ----------
    model : Model
        The model.

    Returns
    -------
    list of str
        Their names, sorted.
    """
    return sorted(r for r in model.structure.solid_regions() if model.materials[r].is_piezoelectric)


def mirror_signs(model: Model) -> dict[str, int]:
    """How the piezoelectric matrix of the model looks in each mirror plane: +1 the same, -1 the opposite.

    Parameters
    ----------
    model : Model
        The model.

    Returns
    -------
    dict of str to int
        ``{mirror name: sign}``.

    Raises
    ------
    ValueError
        If a mirror plane is no symmetry of a piezoelectric region (`piezoelectric_mirror_parity` gives None), or
        the piezoelectric regions disagree about it: the model cannot be cut there.
    """
    regions = piezoelectric_regions(model)
    signs = {}
    for name, plane in model.mirrors.items():
        found = {r: piezoelectric_mirror_parity(model.materials[r].piezoelectric, plane.normal) for r in regions}
        kinds = set(found.values())
        if None in kinds or len(kinds) > 1:
            raise ValueError(
                f"The mirror plane {name!r} (normal {np.round(plane.normal, 3)}) is no symmetry of the piezoelectric "
                f"crystal ({found}: +1 a mirror of the crystal, -1 one that turns the sign of e, None neither). "
                f"Model the full structure across this plane, or turn the crystal."
            )
        signs[name] = kinds.pop() if kinds else 1
    return signs


def mode_parities(model: Model, symmetry: Mapping[str, str] | None) -> dict[str, str]:
    """The parity of the potential of a mechanical mode on each mirror plane, from the mode's class.

    A mode that is symmetric about a plane (u is its own mirror image) polarizes the crystal like its mirror image
    when e is unchanged by the mirror, and opposite when e turns its sign. So φ is even when (symmetric, +1) or
    (antisymmetric, -1), and odd otherwise.

    Parameters
    ----------
    model : Model
        The model.
    symmetry : dict of str to str, or None
        The mechanical class, as ``mode.symmetry``.

    Returns
    -------
    dict of str to str
        ``{mirror name: "even" or "odd"}``.
    """
    signs = mirror_signs(model)
    classes = model.structure.parse_symmetry(symmetry, "mechanics")
    return {name: "even" if (classes[name] == "symmetric") == (signs[name] == 1) else "odd" for name in model.mirrors}


def mechanical_class(model: Model, parities: Mapping[str, str]) -> dict[str, str]:
    """The mechanical class whose modes have potentials of these parities (the inverse of `mode_parities`).

    Parameters
    ----------
    model : Model
        The model.
    parities : dict of str to str
        ``{mirror name: "even" or "odd"}``.

    Returns
    -------
    dict of str to str
        ``{mirror name: "symmetric" or "antisymmetric"}``.
    """
    parities = parse_parities(model, parities)
    signs = mirror_signs(model)
    return {
        name: "symmetric" if (parities[name] == "even") == (signs[name] == 1) else "antisymmetric"
        for name in model.mirrors
    }


def odd_planes(parities: Mapping[str, str]) -> int:
    """The number of mirror planes on which the potential is odd."""
    return sum(1 for value in parities.values() if value == "odd")


def terminal_images(model: Model, parities: Mapping[str, str]) -> float:
    """How many copies of an electrode on the piece make the terminal in the full structure.

    An image across a plane where the potential is even is the same terminal (at the same voltage); an image across
    an odd plane is another electrode, at the opposite voltage, and is not counted. So the charge of a terminal, its
    capacitance and its transduction are those of the piece times ``mass_factor / 2^(odd planes)``.

    Parameters
    ----------
    model : Model
        The model.
    parities : dict of str to str
        The potential's parity on each mirror plane.

    Returns
    -------
    float
        The factor.
    """
    return model.mass_factor / 2 ** odd_planes(parities)


def parse_parities(model: Model, parities: Mapping[str, str] | None) -> dict[str, str]:
    """A potential class with a parity for every mirror plane: "even" where none is given.

    Parameters
    ----------
    model : Model
        The model.
    parities : dict of str to str, or None
        ``{mirror name: "even" or "odd"}``.

    Returns
    -------
    dict of str to str
        The parities.

    Raises
    ------
    ValueError
        For a plane the model does not have, or a word that is neither "even" nor "odd".
    """
    parities = dict(parities or {})
    unknown = sorted(set(parities) - set(model.mirrors))
    if unknown:
        raise ValueError(f"The model has no mirror plane {unknown}; its planes are {list(model.mirrors)}.")
    for name, value in parities.items():
        if value not in ("even", "odd"):
            raise ValueError(f"The potential is 'even' or 'odd' about a mirror plane, not {value!r} ({name}).")
    return {name: parities.get(name, "even") for name in model.mirrors}


# --------------------------------------------------------------------------------------------- boundary conditions


def dirichlet_boundaries(
    model: Model, electrodes: Electrodes, parities: Mapping[str, str], driven: Sequence[str] = ()
) -> list[str]:
    """The boundaries where φ is given: grounded and driven electrodes, odd mirror planes, a grounded outside.

    Parameters
    ----------
    model : Model
        The model.
    electrodes : Electrodes
        The electrodes.
    parities : dict of str to str
        The parity of φ on each mirror plane.
    driven : sequence of str, default ()
        Electrodes at a given voltage (taken as grounded if `electrodes` says floating).

    Returns
    -------
    list of str
        Boundary names.

    Raises
    ------
    ValueError
        If an electrode surface is not a boundary of the mesh.
    """
    check_boundaries_exist(model.mesh, electrodes.boundaries(), "electrode")
    names = [f"sym_{name}" for name, parity in parities.items() if parity == "odd"]
    if electrodes.outer == "grounded" and "outer" in model.mesh.GetBoundaries():
        names.append("outer")
    for name in electrodes.surfaces:
        if name in driven or electrodes.connections[name] == "grounded":
            names += electrodes.surfaces[name]
    return list(dict.fromkeys(names))


@dataclass
class PotentialConditions:
    """The boundary conditions of the potential in one solve (`potential_conditions`).

    Parameters
    ----------
    dirichlet : list of str
        Boundaries where φ is given (`dirichlet_boundaries`).
    floating : dict of str to list of str
        The floating electrodes that are not driven, and their surfaces.
    pinned : bool
        Nothing fixes φ: it is set to 0 at one vertex (only E = -∇φ has a meaning then).
    """

    dirichlet: list[str]
    floating: dict[str, list[str]]
    pinned: bool


def potential_conditions(
    model: Model,
    electrodes: Electrodes,
    parities: Mapping[str, str],
    driven: Sequence[str] = (),
    bloch: BlochCondition | None = None,
) -> PotentialConditions:
    """The Dirichlet boundaries, the floating electrodes, and whether φ must be pinned.

    φ is known only up to a constant when no boundary of the mesh fixes it (no grounded or driven electrode, an
    insulating outside, no odd plane) and, in a periodic cell, at the Γ point (every Bloch phase 1); away from Γ
    the phases fix the constant. Then it is pinned at one vertex; every field E = -∇φ is unchanged by it.

    Parameters
    ----------
    model : Model
        The model.
    electrodes : Electrodes
        The electrodes.
    parities : dict of str to str
        The parity of φ on each mirror plane.
    driven : sequence of str, default ()
        Electrodes at a given voltage.
    bloch : BlochCondition, optional
        The Bloch phases of a periodic cell.

    Returns
    -------
    PotentialConditions
        The conditions.

    Raises
    ------
    ValueError
        If an electrode surface is not a boundary of the mesh, or two conductors touch (`check_conductors_apart`).
    """
    dirichlet = dirichlet_boundaries(model, electrodes, parities, driven)
    present = set(model.mesh.GetBoundaries())
    at_gamma = bloch is None or all(abs(complex(p) - 1) < AT_GAMMA for p in bloch.phases)
    pinned = not [b for b in dirichlet if b in present] and at_gamma
    floating = {name: electrodes.surfaces[name] for name in electrodes.floating if name not in driven}
    check_conductors_apart(model.mesh, floating, {name: electrodes.surfaces[name] for name in driven})
    return PotentialConditions(dirichlet, floating, pinned)


def boundary_vertices(mesh: Mesh, boundaries: Sequence[str]) -> NDArray[np.integer]:
    """The vertex numbers of the mesh on some boundaries, sorted.

    For an H1 space on the whole mesh they are also the DOF numbers of the vertex values.

    Parameters
    ----------
    mesh : ngsolve.Mesh
        The mesh.
    boundaries : sequence of str
        Boundary names.

    Returns
    -------
    ndarray of int
        The vertices.
    """
    wanted = set(boundaries)
    found = {v.nr for element in mesh.Elements(BND) if element.mat in wanted for v in element.vertices}
    return np.array(sorted(found), dtype=int)


def check_conductors_apart(
    mesh: Mesh, floating: Mapping[str, Sequence[str]], driven: Mapping[str, Sequence[str]]
) -> None:
    """Raise if a floating electrode shares a vertex with a driven one or with another floating one.

    One conductor cannot be both driven and floating, nor two floating conductors at once. (A floating electrode that
    reaches a boundary where φ = 0 is held at 0 V instead, `floating_constraint`.)

    Parameters
    ----------
    mesh : ngsolve.Mesh
        The mesh.
    floating, driven : dict of str to list of str
        ``{electrode: its boundary names}``.

    Raises
    ------
    ValueError
        If they touch.
    """
    if not floating:
        return
    vertices = {name: set(boundary_vertices(mesh, surfaces)) for name, surfaces in {**driven, **floating}.items()}
    names = list(floating)
    for k, name in enumerate(names):
        for other in driven:
            if vertices[name] & vertices[other]:
                raise ValueError(
                    f"The floating electrode {name!r} touches the driven electrode {other!r}: one conductor cannot "
                    "be both. Make them one electrode, or leave a gap between them."
                )
        for other in names[k + 1 :]:
            if vertices[name] & vertices[other]:
                raise ValueError(
                    f"The floating electrodes {name!r} and {other!r} touch: they are one conductor. Make them one "
                    "electrode, or leave a gap between them."
                )


def set_boundary_values(target: GridFunction, mesh: Mesh, values: Mapping[str, complex]) -> None:
    """Set a potential on several boundaries at once: ``{boundary: value}``, by one ``Set`` over all of them.

    NGSolve's ``Set`` clears the whole vector first, so one call per boundary would keep only the last.

    Parameters
    ----------
    target : ngsolve.GridFunction
        An H1 function (or a component of one).
    mesh : ngsolve.Mesh
        The mesh.
    values : dict of str to complex
        The value on each boundary.
    """
    if not values:
        return
    target.Set(mesh.BoundaryCF(dict(values), default=0), BND, definedon=mesh.Boundaries("|".join(values)))


# --------------------------------------------------------------------------------------------- floating electrodes


def floating_constraint(
    mesh: Mesh,
    space: FESpace,
    floating: Mapping[str, Sequence[str]],
    free: NDArray[np.integer] | None = None,
    pin: bool = False,
) -> sp.csr_matrix | None:
    """The matrix P that puts each floating electrode at one unknown potential: free DOF = P × (fewer unknowns).

    On an electrode's surface φ is one constant: its vertex values are one unknown, its higher-order DOF are zero
    (a constant has no higher-order part). The other free DOF stay as they are. With the test functions in the same
    reduced space, the net charge on each floating electrode is zero by itself (the natural condition). As the
    oblique mirror planes of the mechanics (mechanics/constraints.py), the solver works on Pᵀ A P.

    An electrode that reaches a boundary where φ = 0 (a mirror plane on which the potential is odd, or a grounded
    face) is at 0 V everywhere: cut by an odd plane, it is its own image at the opposite voltage, so it cannot float.
    All its DOF are then held at 0, as for a grounded electrode.

    Parameters
    ----------
    mesh : ngsolve.Mesh
        The mesh.
    space : ngsolve.FESpace
        The H1 space of φ on the whole mesh, or a product space whose last component it is.
    floating : dict of str to list of str
        ``{electrode: its boundary names}``; electrodes that do not touch (`check_conductors_apart`).
    free : ndarray of int, optional
        The free DOF of `space` (default: its own).
    pin : bool, default False
        Also fix the potential at one vertex to 0, when nothing else fixes it (only E = -∇φ has a meaning then).

    Returns
    -------
    scipy.sparse.csr_matrix or None
        P, real, free DOF x reduced unknowns; None without floating electrodes and without `pin`.

    Raises
    ------
    ValueError
        If a floating electrode has no vertex at all.
    """
    if not floating and not pin:
        return None
    free = free_dof_indices(space) if free is None else np.asarray(free)
    layout = _PotentialLayout(mesh, space)
    row_of = {int(d): i for i, d in enumerate(free)}
    held: set[int] = set()  # free rows held at 0
    electrodes: dict[str, list[int]] = {}  # free rows of each floating electrode's vertex values
    for name, boundaries in floating.items():
        on_it = layout.dofs_on(boundaries)
        vertices = [d for d in on_it if layout.is_vertex(d)]
        if not vertices:
            raise ValueError(f"The floating electrode {name!r} has no vertex in the mesh.")
        at_zero = any(d not in row_of for d in vertices)  # it reaches a boundary where φ = 0
        for d in on_it:
            if d not in row_of:
                continue
            if at_zero or not layout.is_vertex(d):
                held.add(row_of[d])
            else:
                electrodes.setdefault(name, []).append(row_of[d])
    if pin:  # the first free vertex DOF that no electrode holds
        taken = held.union(*electrodes.values())
        held.add(next(i for i, d in enumerate(free) if layout.is_vertex(d) and i not in taken))
    return _reduction(len(free), held, electrodes.values())


@dataclass
class _PotentialLayout:
    """Where the potential's DOF are in its space: an H1 space on the whole mesh, alone or the last component."""

    mesh: Mesh
    space: FESpace

    def __post_init__(self) -> None:
        components = _components(self.space)
        self.potential = components[-1] if components else self.space
        self.offset = sum(c.ndof for c in components[:-1]) if components else 0

    def dofs_on(self, boundaries: Sequence[str]) -> list[int]:
        """The global DOF of the potential on these boundaries."""
        dofs = self.potential.GetDofs(self.mesh.Boundaries("|".join(boundaries)))
        return [self.offset + d for d in np.flatnonzero(np.array(dofs))]

    def is_vertex(self, dof: int) -> bool:
        """Whether a global DOF is a vertex value of the potential (the first DOF of H1, by vertex number)."""
        return 0 <= dof - self.offset < self.mesh.nv


def _reduction(rows: int, held: set[int], groups) -> sp.csr_matrix:
    """P: each row its own column, but a held row none and the rows of a group one shared column (in row order)."""
    group_of = {row: k for k, members in enumerate(groups) for row in members}
    columns, group_column, entries = 0, {}, []
    for row in range(rows):
        if row in held:
            continue
        if row in group_of:
            k = group_of[row]
            if k not in group_column:
                group_column[k] = columns
                columns += 1
            entries.append((row, group_column[k]))
        else:
            entries.append((row, columns))
            columns += 1
    r, c = (np.array([e[i] for e in entries], dtype=int) for i in (0, 1))
    return sp.csr_matrix((np.ones(len(entries)), (r, c)), shape=(rows, columns))


def _components(space: FESpace) -> tuple:
    """The component spaces of a product space; () for a plain space."""
    try:
        return tuple(space.components)
    except Exception:  # NGSolve raises its own NgException for a space that is not a product
        return ()


# --------------------------------------------------------------------------------------------- the operator


def laplace_form(model: Model, space: FESpace, order: int, dielectric: Mapping[str, NDArray] | None = None):
    """∫ ∇ψ · ε_r ∇φ dx over every region, assembled without a PML.

    Parameters
    ----------
    model : Model
        The model.
    space : ngsolve.FESpace
        The potential's space.
    order : int
        Element order (the quadrature is `potential_quadrature`).
    dielectric : dict of str to ndarray, shape (3, 3), optional
        ε_r of every region; default `dielectric_constants`.

    Returns
    -------
    ngsolve.BilinearForm
        Assembled.
    """
    phi, psi = space.TnT()
    form = BilinearForm(space)
    rule = quadrature_rule(potential_quadrature(order))
    for region, eps in (dielectric if dielectric is not None else dielectric_constants(model)).items():
        where = dx(definedon=model.mesh.Materials(region), intrules=rule)
        form += (matrix_cf(eps) * grad(phi)) * grad(psi) * where
    with pml_set(model.mesh, None), TaskManager():
        form.Assemble()
    return form


def strain_source(
    model: Model, displacement: Sequence[CoefficientFunction], test: CoefficientFunction
) -> CoefficientFunction | None:
    """The integrand (e : S(u)) · ∇ψ / (ε₀ · 10⁶) of a displacement, summed over the piezoelectric regions.

    Parameters
    ----------
    model : Model
        The model.
    displacement : sequence of ngsolve.CoefficientFunction
        u_x, u_y, u_z (µm).
    test : ngsolve.CoefficientFunction
        The test potential ψ (or any H1 function).

    Returns
    -------
    ngsolve.CoefficientFunction or None
        The integrand, with the piezoelectric matrix of each region where it is; None without such regions.
    """
    from ..mechanics.forms import voigt_strain

    regions = piezoelectric_regions(model)
    if not regions:
        return None
    strain = voigt_strain(displacement)
    matrices = {r: matrix_cf(model.materials[r].piezoelectric / (EPSILON_0 * PER_MICROMETRE)) for r in regions}
    e = model.mesh.MaterialCF(matrices, default=matrix_cf(np.zeros((3, 6))))
    return (e * strain) * grad(test)


class PotentialSolver:
    """The potential of the model for many sources and one set of boundary conditions, with one factorization.

    Parameters
    ----------
    model : Model
        The model.
    electrodes : Electrodes
        The electrodes and their connection.
    parities : dict of str to str
        The parity of φ on each mirror plane (``"even"``/``"odd"``).
    driven : sequence of str, default ()
        Electrodes whose potential is given (`solve`'s `voltages`).
    order : int, optional
        Element order; default the mesh settings'.
    backend : str, default "auto"
        The direct solver.

    Attributes
    ----------
    pinned : bool
        Whether nothing fixed the potential, so that it was set to 0 at one vertex: then only its gradient means
        anything.
    dielectric : dict of str to ndarray, shape (3, 3)
        ε_r of every region, as the operator has it.
    """

    def __init__(
        self,
        model: Model,
        electrodes: Electrodes,
        parities: Mapping[str, str],
        driven: Sequence[str] = (),
        order: int | None = None,
        backend: str = "auto",
    ) -> None:
        self.model, self.electrodes, self.driven = model, electrodes, list(driven)
        self.parities = parse_parities(model, parities)
        self.order = order or model.settings.order
        conditions = potential_conditions(model, electrodes, self.parities, driven)
        self.pinned = conditions.pinned
        self.dielectric = dielectric_constants(model)
        self.space = H1(model.mesh, order=self.order, complex=True, dirichlet="|".join(conditions.dirichlet))
        self.form = laplace_form(model, self.space, self.order, self.dielectric)
        self.free = free_dof_indices(self.space)
        self.constraint = floating_constraint(model.mesh, self.space, conditions.floating, self.free, self.pinned)
        matrix = to_scipy(self.form.mat, self.free)
        if self.constraint is not None:
            matrix = (self.constraint.T @ matrix @ self.constraint).tocsr()
        self.factorization = factorize(matrix, "complex_symmetric", None, backend)

    def close(self) -> None:
        """Free the factorization."""
        if self.factorization is not None:
            self.factorization.close()
            self.factorization = None

    def __enter__(self) -> PotentialSolver:
        return self

    def __exit__(self, *_: object) -> None:
        self.close()

    def solve(
        self, source: CoefficientFunction | None = None, voltages: Mapping[str, complex] | None = None
    ) -> GridFunction:
        """The potential of a source ∫ f(ψ) dx (an integrand linear in the test function) and electrode voltages.

        Parameters
        ----------
        source : ngsolve.CoefficientFunction, optional
            A function of the test potential ``self.space.TestFunction()``: the right-hand side's integrand, as
            `strain_source` gives it.
        voltages : dict of str to complex, optional
            ``{driven electrode: voltage in V}``; the others of `driven` are at 0.

        Returns
        -------
        ngsolve.GridFunction
            φ in volts.

        Raises
        ------
        ValueError
            If a voltage is given for an electrode that is not driven.
        """
        phi = GridFunction(self.space)
        phi.vec[:] = 0
        voltages = dict(voltages or {})
        for name in voltages:
            if name not in self.driven:
                raise ValueError(f"Electrode {name!r} is not driven; the driven ones are {self.driven}.")
        surfaces = self.electrodes.surfaces
        set_boundary_values(phi, self.model.mesh, {b: v for name, v in voltages.items() for b in surfaces[name]})
        rhs = np.zeros(len(self.free), dtype=complex)
        if source is not None:
            form = LinearForm(self.space)
            form += source * dx(intrules=quadrature_rule(potential_quadrature(self.order)))
            with pml_set(self.model.mesh, None), TaskManager():
                form.Assemble()
            rhs += form.vec.FV().NumPy()[self.free]
        if voltages:
            residual = phi.vec.CreateVector()
            residual.data = self.form.mat * phi.vec
            rhs -= residual.FV().NumPy()[self.free]
        if self.constraint is not None:
            rhs = self.constraint.T @ rhs
        solution = self.factorization.solve(rhs)
        if self.constraint is not None:
            solution = self.constraint @ solution
        values = phi.vec.FV().NumPy()
        values[self.free] += solution
        return phi

    def potential_of(self, displacement: Sequence[CoefficientFunction]) -> GridFunction:
        """The potential (V) of a displacement (µm), with the electrodes of this solver.

        Parameters
        ----------
        displacement : sequence of ngsolve.CoefficientFunction
            u_x, u_y, u_z.

        Returns
        -------
        ngsolve.GridFunction
            φ in volts per unit of the displacement.
        """
        source = strain_source(self.model, displacement, self.space.TestFunction())
        return self.solve(source)
