r"""Heat sources: where the absorbed power goes, normalized to 1 W absorbed by the full structure.

>>> source = thermal.absorption(model, optical_modes[0])       # q̂ ∝ ε|E|² in the solids (both papers' assumption)
>>> source = thermal.absorption(model, [cos_mode, sin_mode])   # a travelling whispering-gallery wave in a wedge
>>> source = thermal.uniform(model, ["si"])                    # uniform in a region, for tests
>>> source = thermal.surface_absorption(model, mode, faces)    # ε|E|² on chosen faces (sidewall absorption)

The shape q̂ (1/µm³ on the regions, 1/µm² on the faces) integrates to 1 over the full structure, so over the model,
one of ``model.mass_factor`` mirror images, to 1 / mass_factor. A thermal response to it is per watt absorbed.

Photothermal forces are per photon: the power per photon is ħω₀ κ_abs, and κ_abs only scales the result (it is
never known from a simulation). So nothing here takes κ_abs; physics/optomechanics/photothermal.py multiplies.

Whispering-gallery modes in a wedge of angle π/m (``disk.pedestal_wedge``):

* a standing wave cos(mφ) heats as (A + B)/2 + (A - B)/2 cos(2mφ), with A(r, z) and B(r, z) its cos² and sin²
  parts; the travelling wave of the experiment heats as A + B, axisymmetric;
* the cos(2mφ) part has no overlap with an axisymmetric mechanical mode, so the force on the breathing mode is the
  same for the standing and the travelling wave;
* R_th and the thermo-optic shift are not the same (they weight T by the same ``ε|E|²``): for those pass both
  standing waves, cos and sin, the two optical classes of the wedge's mirror planes. Their sum is the travelling
  wave.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np
from ngsolve import BND, CF, Conj, LinearForm, TaskManager, ds, dx

from ...solve.eigen.modes import integrate
from ..problem import pml_set, quadrature_rule

if TYPE_CHECKING:
    from collections.abc import Collection, Iterable, Mapping, Sequence

    from ngsolve import CoefficientFunction
    from numpy.typing import NDArray

    from ...model import Model
    from ...results import Mode, ModeSet
    from .forms import ThermalProblem


class HeatSource:
    """The shape of the absorbed power, for 1 W absorbed by the full structure.

    With ``normalize=False`` it is a power density as given, in W/m³: then a response is in kelvin, not per watt
    (thermoelastic damping uses it).

    ``density()`` gives q̂ on the regions (1/µm³); ``load(problem)`` the vector ∫ q̂ v of a ThermalProblem.

    Parameters
    ----------
    model : Model
        The Model.
    volume : dict of str to ngsolve.CoefficientFunction, optional
        ``{region: coefficient function}`` of the absorbed power density, in any scale.
    surface : dict of str to ngsolve.CoefficientFunction, optional
        ``{boundary: coefficient function}`` of an absorbed power per area, in any scale (with `volume`, in the
        same scale: their integrals share the watt).
    label : str, default ""
        What it is, for tables.
    order : int, default 6
        The integration order of the densities, for the normalization and for the load.
    normalize : bool, default True
        Scale the densities to 1 W absorbed by the full structure. False: `volume` is a power density in W/m³ as
        given, complex if need be.

    Attributes
    ----------
    scale : float
        What the given densities are multiplied by: 1 / (mass_factor x their integral over the model), or, with
        ``normalize=False``, 1e-18 (W/m³ -> W/µm³).

    Raises
    ------
    ValueError
        If neither a volume nor a surface part is given, or if the densities integrate to nothing (the source
        absorbs nothing).
    NotImplementedError
        If `normalize` is False and a surface part is given: an unnormalized source is a volume source.
    """

    def __init__(
        self,
        model: Model,
        volume: Mapping[str, CoefficientFunction] | None = None,
        surface: Mapping[str, CoefficientFunction] | None = None,
        label: str = "",
        order: int = 6,
        normalize: bool = True,
    ) -> None:
        self.model, self.label, self.order = model, label, order
        self.volume, self.surface = dict(volume or {}), dict(surface or {})
        if not self.volume and not self.surface:
            raise ValueError("A heat source needs a volume or a surface part.")
        if not normalize:  # the density is a power density in W/m³, complex if need be
            if self.surface:
                raise NotImplementedError("An unnormalized source is a volume source.")
            self.scale = 1e-18  # W/m³ -> W/µm³
            return
        mesh = model.mesh
        with pml_set(mesh, None):
            total = 0.0
            for region, density in self.volume.items():
                total += float(np.real(integrate(density, mesh, order=order, definedon=mesh.Materials(region))))
            for boundary, density in self.surface.items():
                where = mesh.Boundaries(boundary)
                total += float(np.real(integrate(density, mesh, order=order, VOL_or_BND=BND, definedon=where)))
            if not total > 0:
                raise ValueError(f"The heat source {label!r} absorbs nothing: its density integrates to {total}.")
            self.scale = 1.0 / (model.mass_factor * total)  # the model is one of mass_factor images

    def density(self) -> CoefficientFunction:
        """The shape q̂ in 1/µm³ on the regions of the volume part, 0 elsewhere.

        Returns
        -------
        ngsolve.CoefficientFunction
            The scaled density of each region of the volume part.
        """
        return self.model.mesh.MaterialCF({r: self.scale * cf for r, cf in self.volume.items()}, default=0)

    def load(self, problem: ThermalProblem) -> NDArray[np.complexfloating]:
        """The load ∫ q̂ v dV (+ the surface part) of a ThermalProblem, on all its DOF: watts per watt absorbed.

        Parameters
        ----------
        problem : ThermalProblem
            The assembled heat equation whose space the load is for.

        Returns
        -------
        ndarray of complex
            The load vector, one value per DOF of the problem's space.

        Raises
        ------
        ValueError
            If a surface source lies on an interface (``ThermalProblem.interfaces``): which side would take its heat?
        """
        mesh, parts = self.model.mesh, problem.parts
        on_interface = sorted(set(self.surface) & set(parts.interfaces))
        if on_interface:
            raise ValueError(
                f"The surface source on {on_interface} lies on an interface, where T has two sides: put it in a thin "
                "layer of the region that absorbs, or on a face that is not an interface."
            )
        v_all = problem.space.TestFunction()
        form = LinearForm(problem.space)
        rule = quadrature_rule(self.order)
        for region, density in self.volume.items():
            if not parts.single and region not in parts.regions:
                continue  # no T there: v is 0, as on a region outside the single H1 space
            v = parts.on(v_all, region)
            form += self.scale * density * v * dx(definedon=mesh.Materials(region), intrules=rule)
        for boundary, density in self.surface.items():
            for v in parts.each(v_all):  # each part's v is 0 on the outside faces of the others
                form += self.scale * density * v * ds(definedon=mesh.Boundaries(boundary), bonus_intorder=self.order)
        with TaskManager():
            form.Assemble()
        return form.vec.FV().NumPy().copy()

    def __repr__(self) -> str:
        parts = list(self.volume) + [f"face {b}" for b in self.surface]
        return f"<HeatSource {self.label!r} on {parts}>"


def uniform(model: Model, regions: Sequence[str]) -> HeatSource:
    """A uniform power density in the given regions.

    Parameters
    ----------
    model : Model
        The meshed structure.
    regions : sequence of str
        The regions that absorb.

    Returns
    -------
    HeatSource
        The source, normalized to 1 W absorbed by the full structure.
    """
    return HeatSource(model, volume={r: CF(1.0) for r in regions}, label=f"uniform in {list(regions)}")


def from_density(
    model: Model, density: CoefficientFunction, regions: Iterable[str], label: str = "given"
) -> HeatSource:
    """A power density given as one coefficient function (any scale) in the given regions.

    Parameters
    ----------
    model : Model
        The meshed structure.
    density : ngsolve.CoefficientFunction
        The absorbed power density, in any scale.
    regions : iterable of str
        The regions that absorb.
    label : str, default "given"
        What it is, for tables.

    Returns
    -------
    HeatSource
        The source, normalized to 1 W absorbed by the full structure.
    """
    return HeatSource(model, volume={r: density for r in regions}, label=label)


def _energy(model: Model, mode: Mode) -> tuple[CoefficientFunction, float]:
    """(ε|E|² as a coefficient function, its integral over the model outside the PML) of an optical mode."""
    E = mode.field
    eps = model.mesh.MaterialCF({r: m.permittivity for r, m in model.for_mode(mode).materials.items()}, default=1)
    density = eps * (E * Conj(E)).real
    outside = model.mesh.Materials("|".join(model.regions("solid", "air")))
    with pml_set(model.mesh, None):
        return density, float(np.real(integrate(density, model.mesh, order=2 * E.space.globalorder, definedon=outside)))


def optical_energy(model: Model, mode: Mode) -> float:
    """The integral ∫ (ε + ½ ω ∂ε/∂ω) ``|E|²`` of an optical mode over the model outside the PML, in the field's units.

    What the absorbed power and the thermo-optic shift are normalized by: half the energy of the mode, over ε₀. The
    second part is that of dispersive materials (``Material.dispersion``), as in g0.

    Parameters
    ----------
    model : Model
        The meshed structure.
    mode : Mode
        An optical mode of the model.

    Returns
    -------
    float
        The integral, in the units of the field.
    """
    total = _energy(model, mode)[1]
    materials = model.for_mode(mode).materials
    dispersive = {r: materials[r].dispersion for r in model.regions("solid", "air")}
    dispersive = {r: complex(value).real for r, value in dispersive.items() if value}
    if dispersive:
        E = mode.field
        where = model.mesh.Materials("|".join(dispersive))
        with pml_set(model.mesh, None):
            density = model.mesh.MaterialCF(dispersive, default=0) * (E * Conj(E)).real
            total += 0.5 * float(
                np.real(integrate(density, model.mesh, order=2 * E.space.globalorder, definedon=where))
            )
    return total


def energy_density(model: Model, mode: Mode) -> CoefficientFunction:
    """The energy density ``ε|E|²`` of an optical mode, normalized to an integral of 1.

    Parameters
    ----------
    model : Model
        The meshed structure.
    mode : Mode
        An optical mode of the model.

    Returns
    -------
    ngsolve.CoefficientFunction
        A coefficient function in 1/µm³: ``ε|E|²``, scaled so that ∫ ``ε|E|²`` over the model outside the PML
        is 1.
    """
    density, total = _energy(model, mode)
    return density / total


def _modes(modes: Mode | list[Mode] | tuple[Mode, ...] | ModeSet) -> list[Mode]:
    return list(modes) if isinstance(modes, (list, tuple)) or hasattr(modes, "modes") else [modes]


def absorption(
    model: Model, modes: Mode | list[Mode] | tuple[Mode, ...] | ModeSet, regions: Iterable[str] | None = None
) -> HeatSource:
    """Volume absorption q̂ ∝ ``ε|E|²`` of an optical mode in the solids outside the PML.

    The assumption of Primo et al. 2021 and Jansen et al. 2026.

    Parameters
    ----------
    model : Model
        The meshed structure.
    modes : Mode, list of Mode, or ModeSet
        A Mode, or several (a list or a ModeSet) whose energy densities are added, each normalized to the same
        energy (two standing waves: a travelling wave, module docstring).
    regions : iterable of str, optional
        The regions that absorb. Default: the solids outside the PML, ``model.regions("solid")``.

    Returns
    -------
    HeatSource
        The source, normalized to 1 W absorbed by the full structure.
    """
    modes = _modes(modes)
    total = sum((energy_density(model, m) for m in modes), CF(0.0))
    regions = list(regions) if regions is not None else model.regions("solid")
    return HeatSource(model, volume={r: total for r in regions}, label=f"absorption of {len(modes)} optical mode(s)")


def surface_absorption(
    model: Model, modes: Mode | list[Mode] | tuple[Mode, ...] | ModeSet, boundaries: Sequence[str]
) -> HeatSource:
    """Absorption ``ε|E|²`` at chosen faces, per area (sidewall or surface-state absorption).

    ε is that of the solid the face belongs to, E its value at the face (on a face between a solid and vacuum: the
    solid's side matters for the normal part, so give outside faces, or faces whose E is tangential).

    Parameters
    ----------
    model : Model
        The meshed structure.
    modes : Mode, list of Mode, or ModeSet
        The optical mode, or several whose absorption is added, as for `absorption`.
    boundaries : sequence of str
        Names of faces of the mesh on the solids' surface.

    Returns
    -------
    HeatSource
        The source, normalized to 1 W absorbed by the full structure.
    """
    total = CF(0.0)
    for mode in _modes(modes):
        eps = face_permittivity(model.for_mode(mode), boundaries)
        intensity = (mode.field * Conj(mode.field)).real
        total = total + eps * intensity / optical_energy(model, mode)
    return HeatSource(model, surface={b: total for b in boundaries}, label=f"surface absorption on {list(boundaries)}")


def face_permittivity(model: Model, boundaries: Collection[str]) -> CoefficientFunction:
    """The permittivity ε on the given faces, as a boundary coefficient function.

    That of the region with the largest ε among the regions each face touches (the solid, for a face between a
    solid and vacuum).

    Parameters
    ----------
    model : Model
        The meshed structure.
    boundaries : collection of str
        Names of faces of the mesh.

    Returns
    -------
    ngsolve.CoefficientFunction
        The value ε on the faces named, 0 on every other face.

    Raises
    ------
    ValueError
        If the faces of one name touch solids of different ε, or if the mesh has no faces of a name given.
    """
    mesh = model.mesh
    regions = list(mesh.GetMaterials())
    names = list(mesh.GetBoundaries())
    values = {}
    for index, name in enumerate(names):
        if name not in boundaries:
            continue
        face = mesh.ngmesh.FaceDescriptor(index + 1)
        touching = [regions[d - 1] for d in (face.domin, face.domout) if d > 0]
        eps = max(model.materials[r].permittivity for r in touching)
        if values.get(name, eps) != eps:
            raise ValueError(f"The faces {name!r} touch solids of different ε: split them into named faces per solid.")
        values[name] = eps
    missing = sorted(set(boundaries) - set(values))
    if missing:
        raise ValueError(f"The mesh has no faces {missing}; its faces are {sorted(set(names))}.")
    return mesh.BoundaryCF(values, default=0)
