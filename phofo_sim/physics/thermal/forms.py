r"""The heat equation in weak form: conduction in the regions whose material has thermal constants.

For the temperature rise T (K) above the bath, with the time convention e^{-iΩt} of solve/driven:

.. math::

    -i \Omega \, \rho c_p \, T - \nabla \cdot (k \nabla T) = q,

with q the absorbed power density (W/m³). The weak form, for every test function v:

.. math::

    K &: \quad \int k \, \nabla T \cdot \nabla v \, dV
         \quad \left( + \int h \, T v \, dS \text{ on convective and radiating faces} \right) \\
    C &: \quad \int \rho c_p \, T v \, dV

    (K - i \Omega C) \, T &= \int q v \, dV
        \qquad \text{(a driven response; } \Omega = 0 \text{ the static one)} \\
    K T &= (1 / \tau) \, C T
        \qquad \text{(the thermal modes, with their times } \tau \text{)}

K and C stand for the matrices of these integrals: with T and v written in the basis functions φ_j of the mesh,
K_ij is the first integral with φ_j for T and φ_i for v, and T becomes the vector of its coefficients
(physics/optics/forms.py writes this step out).

The matrices are assembled in SI units on the µm mesh: K with k · 1e-6 (one µm from the volume over two from the
gradients), C with ρ c_p · 1e-18 and a convective face with h · 1e-12. So T comes out in kelvin for a load in watts
(∫ q v dV with q normalized per watt, physics/thermal/sources.py), and the eigenvalues are 1/τ in 1/s.

Which regions: those whose material `is_thermal` (``Material.thermal`` set). Vacuum and the default Silicon below
250 K have none, so the heat flows only in the solids, as in a cryostat; ``Air()`` conducts.

Boundary conditions:

* T = 0, the bath, by default on the faces of "outer" that belong to a solid: where the mechanics is clamped. Where
  "outer" bounds conducting air (``Air()``), it is insulating unless listed in `convective` (Ortiz et al. 2024: T
  fixed at the clamps, h = 5 W/(m² K) on the air box). `fixed` (names) fixes T on every face of those boundaries
  instead, e.g. ``["outer", "sym_z"]`` for a temperature odd about z = 0.
* every other face is insulating, the natural condition: free surfaces, the faces between a solid and vacuum, and
  the mirror planes. The absorbed power density ``ε|E|²`` is even under every mirror whatever the class of the
  optical mode, so T is always even: zero normal heat flux on the plane. One thermal solve serves every mode.
* "convective" ``{boundary: h in W/(m² K)}``: -k ∂T/∂n = h T on those faces; h a number or an NGSolve
  CoefficientFunction that varies over the face.
* "radiating" ``{boundary: emissivity ε}``: -k ∂T/∂n = εσ[(T₀ + T)⁴ - T₀⁴] on those faces, to surroundings at the
  bath temperature T₀ (that of the material's thermal set, ``ThermalConstants.temperature``, which must be given).
  The matrices here hold its linearization h_rad = 4εσT₀³ (``radiative_coefficient``), at the local temperature
  T₀ + ΔT with a `state`; ``thermal.heat`` and ``thermal.transient`` solve the full T⁴ term (Piller et al. 2020 and
  Kanellopulos et al. 2025 use the linear h_rad).
* "interfaces" ``{boundary: G in W/(m² K)}``: an interface conductance on named faces between two thermal regions,
  -k₁ ∂T₁/∂n₁ = G (T₁ - T₂), T jumping across them (physics/thermal/parts.py: T is then one H1 space per part).
* periodic cells: periodic (the same T on both faces).
* a PML has no meaning for heat: a solid in a PML region is ordinary material, as in ``mechanics.release``; air in
  one is air.

The field is one scalar H1 space (complex, so that K - iΩC is a matrix of the same space; the values of K and C are
real), or with interfaces a compound of one H1 space per part (``Parts``). The quadrature is of order 2·order, exact
for both integrands on straight elements.
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Any

import numpy as np
from ngsolve import BND, BilinearForm, Parameter, TaskManager, ds, dx, grad
from scipy.constants import Stefan_Boltzmann as STEFAN_BOLTZMANN

from ...linalg.linear import FILM_RESIDUAL_LIMIT, RESIDUAL_LIMIT
from ...linalg.operators import free_dof_indices
from ...mesh.film import is_film
from ..problem import apply_pml, check_boundaries_exist, check_materials_cover_mesh, quadrature_rule
from .parts import Parts

if TYPE_CHECKING:
    from collections.abc import Iterable, Mapping, Sequence

    from ngsolve import FESpace, Mesh
    from numpy.typing import NDArray

    from ...materials import Material
    from ..problem import BlochCondition
    from .curves import ThermalState


def radiative_coefficient(emissivity: float, temperature: float) -> float:
    """The linearized radiative loss h_rad = 4εσT³ of a face, in W/(m² K): εσ[(T + δT)⁴ - T⁴] ≈ h_rad δT.

    Parameters
    ----------
    emissivity : float
        The emissivity ε of the face, between 0 and 1.
    temperature : float
        The absolute temperature T, in K.

    Returns
    -------
    float
        The coefficient h_rad, in W/(m² K).
    """
    return 4 * emissivity * STEFAN_BOLTZMANN * temperature**3


def radiated(emissivity: float, bath: float, rise: Any) -> Any:
    """The radiated flux εσ[(T₀ + ΔT)⁴ - T₀⁴], in W/m², for a rise ΔT above the bath T₀.

    Written as εσ ΔT (4T₀³ + 6T₀²ΔT + 4T₀ΔT² + ΔT³), so that a small rise keeps its digits.

    Parameters
    ----------
    emissivity : float
        The emissivity ε of the face.
    bath : float
        The bath temperature T₀, in K.
    rise : float, ndarray or ngsolve.CoefficientFunction
        The rise ΔT, in K.

    Returns
    -------
    float, ndarray or ngsolve.CoefficientFunction
        The flux, of the type of `rise`.
    """
    return emissivity * STEFAN_BOLTZMANN * rise * (4 * bath**3 + 6 * bath**2 * rise + 4 * bath * rise**2 + rise**3)


def thermal_regions(materials: Mapping[str, Material]) -> list[str]:
    """The regions where heat flows: those whose material has thermal constants (``Material.is_thermal``).

    Parameters
    ----------
    materials : dict of str to Material
        The material of each region, as ``{region: Material}``.

    Returns
    -------
    list of str
        The names of the thermal regions, sorted.
    """
    return sorted(region for region, material in materials.items() if material.is_thermal)


class ThermalProblem:
    """The assembled heat equation on a mesh: from `forms`.

    Parameters
    ----------
    space : ngsolve.FESpace
        The space of T on the thermal regions: H1, or with interfaces a compound of one H1 space per part.
    k : ngsolve.BilinearForm
        The assembled BilinearForm of K (conduction, with the convective faces), SI.
    c : ngsolve.BilinearForm
        The assembled BilinearForm of C (heat capacity), SI.
    regions : list of str
        The thermal regions.
    fixed : list of str
        The boundaries with T = 0 everywhere on them ([] by default).
    convective : dict of str to float or CoefficientFunction
        The convective boundaries, as ``{boundary: h}``.
    radiating : dict of str to (float, float)
        The radiating boundaries, as ``{boundary: (emissivity, T₀)}``, T₀ the bath temperature in K.
    order : int
        The element order.
    quadrature_order : int
        The integration order of K and C.
    free : ndarray of int
        The indices of the unknowns: the space's free DOF without those of the clamped faces.
    clamped : bool
        True if T = 0 on the faces of "outer" that belong to a solid (the default).
    parts : Parts, optional
        The parts of the thermal regions between interfaces (``parts.Parts``). Default: one part, no interfaces.

    Attributes
    ----------
    residual_limit : float
        Where the thermal solvers' linear solves warn (``linalg.linear``): FILM_RESIDUAL_LIMIT on a film meshed in
        prisms (``mesh.film.is_film``), whose length over its thickness makes the matrix badly conditioned;
        RESIDUAL_LIMIT otherwise.
    """

    def __init__(
        self,
        space: FESpace,
        k: BilinearForm,
        c: BilinearForm,
        regions: list[str],
        fixed: list[str],
        convective: dict[str, float],
        radiating: dict[str, tuple[float, float]],
        order: int,
        quadrature_order: int,
        free: NDArray[np.integer],
        clamped: bool,
        parts: Parts | None = None,
    ) -> None:
        self.space, self.k, self.c = space, k, c
        self.parts = parts if parts is not None else Parts(space.mesh, regions)
        self.regions, self.fixed, self.convective, self.radiating = regions, fixed, convective, radiating
        self.order, self.quadrature_order = order, quadrature_order
        self.free, self.clamped = free, clamped
        film = is_film(space.mesh, regions)
        self.residual_limit = FILM_RESIDUAL_LIMIT if film else RESIDUAL_LIMIT

    @property
    def free_dofs(self) -> int:
        """Number of unknowns: the length of `free`."""
        return len(self.free)

    @property
    def interfaces(self) -> dict[str, float]:
        """The interface conductances, as ``{boundary: G}`` in W/(m² K)."""
        return self.parts.interfaces

    @property
    def vertices(self) -> NDArray[np.intp]:
        """The DOF of the vertex values of T (``Parts.vertices``)."""
        return self.parts.vertices(self.space)

    @property
    def loses_heat(self) -> bool:
        """True if heat can leave: some boundary is fixed, clamped, convective or radiating."""
        return bool(self.fixed or self.clamped or self.convective or self.radiating)

    @property
    def description(self) -> str:
        """One line saying what was assembled, for tables."""
        return (
            f"heat: H1 order {self.order} on {self.regions}, T = 0 on "
            + ", ".join((["outer where it touches a solid"] if self.clamped else []) + self.fixed or ["nothing"])
            + (f", convective {self.convective}" if self.convective else "")
            + (f", radiating {self.radiating}" if self.radiating else "")
            + self.parts.describe()
            + f", quadrature order {self.quadrature_order}"
        )


def forms(
    mesh: Mesh,
    materials: Mapping[str, Material],
    order: int = 2,
    fixed: Sequence[str] | None = None,
    convective: Mapping[str, float] | None = None,
    bloch: BlochCondition | None = None,
    quadrature_order: int | None = None,
    state: ThermalState | None = None,
    tangent: bool = True,
    radiating: Mapping[str, float] | None = None,
    interfaces: Mapping[str, float] | None = None,
) -> ThermalProblem:
    """Assemble the heat equation on a mesh.

    Parameters
    ----------
    mesh : ngsolve.Mesh
        An NGSolve mesh with lengths in µm.
    materials : dict of str to Material
        ``{region: Material}`` for every region; heat flows in those with thermal constants.
    order : int, default 2
        Element order.
    fixed : sequence of str, optional
        Boundaries with T = 0 on all their faces. Default: the faces of "outer" that belong to a solid.
    convective : dict of str to float or CoefficientFunction, optional
        ``{boundary: h in W/(m² K)}`` for a convective loss to the bath, with -k ∂T/∂n = h T on those faces.
    bloch : BlochCondition, optional
        A BlochCondition with phases 1, for a periodic cell.
    quadrature_order : int, optional
        Integration order. Default: 2·order.
    state : ThermalState, optional
        A ThermalState (physics/thermal/curves.py): the constants at its local temperature, for the materials that
        follow a curve. Default: the constants at the bath temperature.
    tangent : bool, default True
        With a `state`, add the k'(T) δT grad ΔT term of the linearized conduction (Newton's step and the small
        signal around a heated state; K is then not symmetric). False: K with k(T) only.
    radiating : dict of str to float, optional
        ``{boundary: emissivity}`` for a radiative loss to surroundings at the bath temperature, linearized: K gets
        h_rad = 4εσT³ on those faces, at the bath, or at the local temperature with a `state`.
    interfaces : dict of str to float, optional
        ``{boundary: G in W/(m² K)}``: an interface conductance on named faces between two thermal regions, across
        which T jumps (``parts.Parts``).

    Returns
    -------
    ThermalProblem
        The assembled K and C, with their space and the indices of the unknowns.

    Raises
    ------
    ValueError
        If a region of the mesh has no material, or a material is given for a region that is not in the mesh; if no
        region has thermal constants; if `fixed`, `convective` or `radiating` names a boundary that is not in the
        mesh; if a boundary is both fixed and convective or radiating; if a radiating face does not bound exactly
        one thermal region, or its material has no bath temperature; or if an interface is also fixed, convective or
        radiating, or is not a face between two thermal regions that it separates (``parts.Parts``).
    """
    check_materials_cover_mesh(mesh, materials)
    regions = thermal_regions(materials)
    if not regions:
        raise ValueError(
            "No region has thermal constants, so no heat can flow. Give the solid's material a thermal set, e.g. "
            "Silicon(T=30, casimir_length=...), or Silicon() at room temperature (it has them by default)."
        )
    clamped = fixed is None
    fixed = [] if fixed is None else list(fixed)
    convective = dict(convective or {})
    interfaces = dict(interfaces or {})
    check_boundaries_exist(
        mesh, list(fixed) + list(convective) + list(radiating or {}) + list(interfaces), "thermal condition"
    )
    for name, losing in (("convective", convective), ("radiating", radiating or {})):
        if set(fixed) & set(losing):
            raise ValueError(f"The boundaries {sorted(set(fixed) & set(losing))} are both fixed and {name}.")
    for name, other in (("fixed", fixed), ("convective", convective), ("radiating", radiating or {})):
        if set(interfaces) & set(other):
            raise ValueError(f"The boundaries {sorted(set(interfaces) & set(other))} are both interfaces and {name}.")
    parts = Parts(mesh, regions, interfaces)
    radiating = {
        boundary: (float(emissivity), bath_temperature(mesh, materials, regions, boundary))
        for boundary, emissivity in (radiating or {}).items()
    }

    apply_pml(mesh, None)  # heat knows no PML: a stretched region would change K and C
    space = parts.space(order, fixed, bloch)
    T_all, v_all = space.TnT()
    quadrature_order = quadrature_order or 2 * order
    rule = quadrature_rule(quadrature_order)
    k_form, c_form = BilinearForm(space), BilinearForm(space)
    for region in regions:
        material = materials[region]
        T, v = parts.on(T_all, region), parts.on(v_all, region)
        within = dx(definedon=mesh.Materials(region), intrules=rule)
        k = material.thermal.conductivity if state is None else state.conductivity(region)
        rho_cp = material.volumetric_heat_capacity if state is None else state.heat_capacity(region)
        k_form += k * 1e-6 * grad(T) * grad(v) * within
        c_form += rho_cp * 1e-18 * T * v * within
        if tangent and state is not None and state.follows(region):
            dk = state.curves[region].dk(state.absolute(region))
            k_form += dk * 1e-6 * T * grad(state.on(region)) * grad(v) * within
    for T, v in zip(parts.each(T_all), parts.each(v_all)):  # each part's T is 0 on the outside faces of the others
        for boundary, h in convective.items():
            k_form += h * 1e-12 * T * v * ds(definedon=mesh.Boundaries(boundary))
        for boundary, (emissivity, bath) in radiating.items():
            local = bath if state is None else bath + state.rise
            k_form += radiative_coefficient(emissivity, local) * 1e-12 * T * v * ds(definedon=mesh.Boundaries(boundary))
    if interfaces:
        k_form += parts.coupling(T_all, v_all)
        # C gets the coupling's pattern, weighted 0: K - sC of shifted_matrix adds the two entry by entry
        c_form += parts.coupling(T_all, v_all, weight=Parameter(0.0))
    with TaskManager():
        k_form.Assemble()
        c_form.Assemble()
    free = free_dof_indices(space)
    if clamped:
        free = np.setdiff1d(free, clamp_dofs(mesh, space, materials, regions, parts))
    return ThermalProblem(
        space, k_form, c_form, regions, fixed, convective, radiating, order, quadrature_order, free, clamped, parts
    )


def bath_temperature(mesh: Mesh, materials: Mapping[str, Material], regions: Iterable[str], boundary: str) -> float:
    """The bath temperature at a boundary: that of the thermal region its faces bound, for a radiating face.

    Parameters
    ----------
    mesh : ngsolve.Mesh
        The mesh.
    materials : dict of str to Material
        The material of each region, as ``{region: Material}``.
    regions : iterable of str
        The thermal regions.
    boundary : str
        The name of the boundary.

    Returns
    -------
    float
        The bath temperature T₀ in K (``ThermalConstants.temperature``).

    Raises
    ------
    ValueError
        If a face of the boundary bounds no thermal region or two, or the regions it bounds have different bath
        temperatures, or none.
    """
    names, regions = list(mesh.GetMaterials()), set(regions)
    sides = set()
    for index in range(mesh.ngmesh.GetNFaceDescriptors()):
        face = mesh.ngmesh.FaceDescriptor(index + 1)
        if face.bcname != boundary:
            continue
        thermal = [names[d - 1] for d in (face.domin, face.domout) if d > 0 and names[d - 1] in regions]
        if len(thermal) != 1:
            raise ValueError(
                f"The radiating boundary {boundary!r} has a face between {len(thermal)} thermal regions "
                f"({thermal}): a radiating face bounds one, with vacuum or a region without thermal constants outside."
            )
        sides.add(thermal[0])
    temperatures = {region: materials[region].thermal.temperature for region in sorted(sides)}
    if None in temperatures.values():
        missing = [region for region, value in temperatures.items() if value is None]
        raise ValueError(
            f"The radiating boundary {boundary!r} bounds {missing}, whose thermal constants have no temperature: give "
            "the bath temperature as ThermalConstants(..., temperature=T0), or use a material with a curve (Silicon)."
        )
    if len(set(temperatures.values())) != 1:
        raise ValueError(
            f"The radiating boundary {boundary!r} bounds regions at different bath temperatures: {temperatures}."
        )
    return float(next(iter(temperatures.values())))


def clamp_dofs(
    mesh: Mesh,
    space: FESpace,
    materials: Mapping[str, Material],
    regions: Iterable[str],
    parts: Parts | None = None,
) -> NDArray[np.integer]:
    """The DOF on the faces of "outer" that belong to a solid thermal region.

    NGSolve's Dirichlet conditions go by boundary name only, and "outer" also bounds the air.

    Parameters
    ----------
    mesh : ngsolve.Mesh
        The mesh.
    space : ngsolve.FESpace
        The space of T (``Parts.space``).
    materials : dict of str to Material
        The material of each region, as ``{region: Material}``.
    regions : iterable of str
        The thermal regions.
    parts : Parts, optional
        The parts of the thermal regions; with interfaces, only the DOF of the part of the solid each face bounds.

    Returns
    -------
    ndarray of int
        The numbers of those DOF, sorted.
    """
    names = list(mesh.GetMaterials())
    solid = {r for r in regions if materials[r].is_solid}
    single = parts is None or parts.single
    dofs = set()
    for element in mesh.Elements(BND):
        if element.mat != "outer":
            continue
        face = mesh.ngmesh.FaceDescriptor(element.index + 1)
        for d in (face.domin, face.domout):
            if not (d > 0 and names[d - 1] in solid):
                continue
            if single:
                dofs.update(n for n in space.GetDofNrs(element) if n >= 0)
            else:
                i = parts.part(names[d - 1])
                start = space.Range(i).start
                dofs.update(start + n for n in space.components[i].GetDofNrs(element) if n >= 0)
    return np.array(sorted(dofs), dtype=int)
