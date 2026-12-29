r"""A particle in a plane wave: the scattered field, the cross sections and the absorbed power density.

The scattered-field form. The background field E_b solves Maxwell's equations without
the particle: a plane wave in a homogeneous medium, or a plane wave at normal incidence on a flat interface z = z₀
(incident and reflected on one side, transmitted on the other: Fresnel). With the particle, E = E_b + E_s, and the
scattered field E_s, outgoing into the PML, solves

.. math::

    \nabla \times \nabla \times E_s - k^2 \varepsilon E_s = k^2 (\varepsilon - \varepsilon_b) E_b,

which is the field of the current J = -iωε₀ (ε - ε_b) E_b in the background (``driven.sources``, with
10⁻⁶ i k Z₀ J = k² (ε - ε_b) E_b in µm⁻²). J lives only where the model's ε differs from the background's: in the
particle. Every region that reaches the PML must therefore be background, and the PML regions are left out of the
source.

From the total field, with a lossless background (real ε_b):

* absorbed: P_abs = ½ ω ε₀ ∫ Im ε ``|E|²`` dV;
* extinguished (the work of the background field on the particle's currents, which is what it absorbs and
  scatters): P_ext = ½ ω ε₀ Im ∫ (ε - ε_b) E · E_b* dV;
* scattered: P_sca = P_ext - P_abs;

each over the model outside the PML, times its mirror images. A cross section is the power over the intensity of the
incident wave in the medium it comes from, I₀ = ½ n ``|E₀|²`` / Z₀. The absorbed power density q = ½ ω ε₀ Im ε ``|E|²``
heats: `heat_source` hands it to ``thermal`` (``thermal.from_density``).

The time dependence is exp(-iωt), as for every driven source. ε is each material's one value at every frequency of the
solve, or with ``driven.solve(..., dispersive=True)`` that at each frequency, of the model and of the background.

Mirror planes: a plane wave whose direction lies in a mirror plane, polarized along its normal or within it, is odd
(PEC) or even (PMC) about it; `PlaneWave.symmetry_class` gives the class, and ``driven.solve`` takes it when no
symmetry is given. A particle on the axis of a wave along z, polarized along x, in a model cut by x = 0 and y = 0, is
in the class ``{"x": "pec", "y": "pmc"}``.

The name: ``driven.plane_wave`` is the function `plane_wave` below. This module has the same name, and the function
hides it as an attribute of ``driven`` (``import phofo_sim.solve.driven.plane_wave as m`` gives the function too).
What the module holds is in ``driven`` itself (``driven.PlaneWave``, ``driven.cross_sections``, ...); a name that
is not, such as ``UNIT_TOLERANCE``, comes with ``from phofo_sim.solve.driven.plane_wave import UNIT_TOLERANCE``.
"""

from __future__ import annotations

from dataclasses import dataclass, field, replace
from typing import TYPE_CHECKING

import numpy as np
from ngsolve import CF, Conj, IfPos, Integrate, exp, x, y, z

from ... import units
from ...physics.problem import pml_set
from .scattered import (
    POWER_BONUS_ORDER,
    SOURCE_BONUS_ORDER,  # noqa: F401  (importable from here, as before)
    loss_density,
    model_permittivity,
    outside_pml,
    pml_regions,
    source_vector,
    wavenumber,
)

if TYPE_CHECKING:
    from collections.abc import Sequence

    from ngsolve import CoefficientFunction
    from numpy.typing import ArrayLike, NDArray

    from ...materials import Material, OpticalData
    from ...model import Model
    from ...physics.problem import EigenProblem
    from ...physics.thermal.sources import HeatSource
    from ...typehints import SymmetryClass
    from .solve import Response

UNIT_TOLERANCE = 1e-9  # how far from perpendicular a direction and a polarization may be, or from a mirror plane
BACKGROUND_TOLERANCE = 1e-12  # relative: how far the ε of a PML region may be from the background's (round-off)
INTERFACE_TOLERANCE = 1e-6  # of the model's height: how far past the interface a PML region's vertices may lie
_CORNERS = {20: 4, 21: 4, 22: 5, 23: 6, 24: 6, 25: 8}  # netgen's element types: how many of their nodes are corners


def _permittivity(medium: Material | complex, what: str) -> complex:
    """The relative permittivity of a medium of the background, or the number given.

    Parameters
    ----------
    medium : Material or complex
        The medium, or its permittivity.
    what : {"background", "substrate"}
        Which medium it is, for the message.

    Returns
    -------
    complex
        The permittivity: real and above 0.

    Raises
    ------
    ValueError
        If the permittivity has an imaginary part, or its real part is not above 0.
    """
    value = complex(getattr(medium, "permittivity", medium))
    if value.imag != 0 and what == "substrate":
        raise ValueError(
            f"The substrate must be lossless (real ε, here {value:g}): the wave transmitted into it would decay, and "
            "the background field here is that of a transparent substrate. Where its absorption does not matter "
            "over the depth of the model, give the real part (complex(ε).real); or take a wavelength at which it "
            "is transparent (silicon: from 1.1 µm)."
        )
    if value.imag != 0:
        raise ValueError(
            f"The background must be lossless (real ε, here {value:g}): the cross sections of a particle in an "
            "absorbing medium are not defined by the power it takes from the wave."
        )
    if not value.real > 0:
        raise ValueError(
            f"The {what} must have a permittivity above 0 (here {value.real:g}): no plane wave travels in a medium "
            "with Re ε ≤ 0, and the intensity of the incident wave would be 0. A metal is a particle or a film "
            "inside the model, not its background."
        )
    return value


@dataclass
class PlaneWave:
    """A plane wave falling on the model: the source of a driven optical solve.

    Make one with the function ``driven.plane_wave``, which normalizes the vectors and checks the media; the class
    itself checks nothing.

    Parameters
    ----------
    direction : ndarray of float, shape (3,)
        The unit vector it travels along.
    polarization : ndarray of complex, shape (3,)
        The unit vector of its electric field, perpendicular to `direction`.
    amplitude : float
        ``|E₀|`` of the incident wave, in V/m.
    above : complex
        The background's permittivity: everywhere, or above the interface.
    below : complex or None
        Below the interface; None for a homogeneous background.
    interface : float
        The height z₀ of the interface, in µm.
    description : str
        One line, for tables.
    optical_data : tuple of (OpticalData or None), default (None, None)
        The ε against the frequency of the media `above` and `below` (``Material.optical_data``); None for one that is the
        same at every frequency. For `at`.

    Attributes
    ----------
    physics : str
        "optics".
    regions : None
        The source is integrated over every region outside the PML (it is 0 where the model is background).
    """

    direction: np.ndarray
    polarization: np.ndarray
    amplitude: float
    above: complex
    below: complex | None
    interface: float
    description: str
    optical_data: tuple[OpticalData | None, OpticalData | None] = (None, None)
    physics: str = field(default="optics", init=False)
    regions: None = field(default=None, init=False)

    def at(self, frequency_hz: complex) -> PlaneWave:
        """The wave with its background at the ε of its optical data at a frequency.

        Parameters
        ----------
        frequency_hz : complex
            The frequency, in Hz.

        Returns
        -------
        PlaneWave
            The same wave; this same object if no medium of the background has optical data.

        Raises
        ------
        ValueError
            If the frequency is outside the data of a medium, or (a real one) if a medium absorbs there.
        """
        if not any(self.optical_data):
            return self
        media = []
        for value, data, what in zip((self.above, self.below), self.optical_data, ("background", "substrate")):
            if data is not None:
                value = data.at(frequency_hz)[0]
                if complex(frequency_hz).imag == 0:  # continued to a complex frequency, ε is complex without loss
                    value = _permittivity(value, what)
            media.append(value)
        return replace(self, above=media[0], below=media[1])

    @property
    def layered(self) -> bool:
        """Whether the background has an interface."""
        return self.below is not None

    @property
    def incidence_permittivity(self) -> complex:
        """The permittivity of the medium the wave comes from."""
        if not self.layered:
            return self.above
        return self.above if self.direction[2] < 0 else self.below

    def factor(self, frequency_hz: complex) -> complex:
        """What ∫ J · v is multiplied by: 10⁻⁶ i k Z₀, as for a current density (``Source.factor``).

        Parameters
        ----------
        frequency_hz : complex
            The frequency, in Hz.

        Returns
        -------
        complex
            The factor, with k in µm⁻¹.
        """
        return 1e-6j * wavenumber(frequency_hz) * units.VACUUM_IMPEDANCE

    def intensity(self) -> float:
        """The intensity of the incident wave, ½ n ``|E₀|²`` / Z₀, in the medium it comes from.

        Returns
        -------
        float
            I₀ in W/m².
        """
        return 0.5 * np.sqrt(self.incidence_permittivity).real * self.amplitude**2 / units.VACUUM_IMPEDANCE

    def background_permittivity(self) -> CoefficientFunction:
        """The background's permittivity ε_b as a coefficient function of position (µm).

        Returns
        -------
        ngsolve.CoefficientFunction
            The one value, or the value above and below the interface.
        """
        if not self.layered:
            return CF(self.above)
        return IfPos(z - self.interface, CF(self.above), CF(self.below))

    def incident(self, frequency_hz: complex) -> CoefficientFunction:
        """The background field E_b, in V/m, as a coefficient function of position (µm).

        The incident wave alone in a homogeneous medium; on a substrate the whole field without the particle: the
        incident and the reflected wave on the side it comes from, the transmitted wave beyond.

        Homogeneous: E₀ p exp(i n k d·r). On an interface, at normal incidence from the side the wave comes from,
        with r = (n₁ - n₂) / (n₁ + n₂) and t = 2 n₁ / (n₁ + n₂): E₀ p (exp(i n₁ k s) + r exp(-i n₁ k s)) there and
        E₀ p t exp(i n₂ k s) beyond, s the distance travelled past the interface (negative before it).

        Parameters
        ----------
        frequency_hz : complex
            The frequency, in Hz.

        Returns
        -------
        ngsolve.CoefficientFunction
            E_b, a 3-vector.
        """
        k = wavenumber(frequency_hz)
        amplitude = self.amplitude * self.polarization
        if not self.layered:
            n = np.sqrt(self.above)
            d = self.direction
            phase = exp(1j * n * k * (d[0] * x + d[1] * y + d[2] * z))
            return CF(tuple(complex(a) * phase for a in amplitude))
        sign = 1.0 if self.direction[2] > 0 else -1.0  # +1: up, from below
        n1 = np.sqrt(self.below if sign > 0 else self.above)  # the side the wave comes from
        n2 = np.sqrt(self.above if sign > 0 else self.below)
        r, t = (n1 - n2) / (n1 + n2), 2 * n1 / (n1 + n2)
        s = sign * (z - self.interface)  # distance travelled past the interface
        before = exp(1j * n1 * k * s) + r * exp(-1j * n1 * k * s)
        beyond = t * exp(1j * n2 * k * s)
        profile = IfPos(s, beyond, before)
        return CF(tuple(complex(a) * profile for a in amplitude))

    def density(self, model: Model, frequency_hz: complex) -> CoefficientFunction:
        """The current J = -iωε₀ (ε - ε_b) E_b that drives E_s, in A/m².

        Parameters
        ----------
        model : Model
            The meshed structure: its permittivity.
        frequency_hz : complex
            The frequency, in Hz.

        Returns
        -------
        ngsolve.CoefficientFunction
            J, a 3-vector: 0 where the model is background.
        """
        omega = 2 * np.pi * frequency_hz
        contrast = model_permittivity(model) - self.background_permittivity()
        return -1j * omega * units.VACUUM_PERMITTIVITY * contrast * self.incident(frequency_hz)

    def vector(
        self, model: Model, problem: EigenProblem, free: NDArray[np.integer], frequency_hz: complex
    ) -> np.ndarray:
        """The right-hand side ∫ J · v at one frequency, on the free DOF, without the factor.

        Parameters
        ----------
        model : Model
            The meshed structure.
        problem : EigenProblem
            Its assembled optical problem.
        free : ndarray of int
            The free DOF of its space.
        frequency_hz : complex
            The frequency, in Hz.

        Returns
        -------
        ndarray of complex
            The vector b on the free DOF.
        """
        return source_vector(model, problem.space, self.density(model, frequency_hz))[free]

    def symmetry_class(self, model: Model) -> SymmetryClass:
        """The symmetry class of the wave about each of the model's mirror planes.

        About a plane that contains its direction, the wave is odd (PEC) when polarized along the plane's normal and
        even (PMC) when polarized within the plane.

        Parameters
        ----------
        model : Model
            The meshed structure.

        Returns
        -------
        dict of str to str
            ``{mirror: "pec" or "pmc"}`` for each mirror plane of the model.

        Raises
        ------
        ValueError
            If the wave is not symmetric about one of the planes: its direction crosses it, or it is polarized at an
            angle to it.
        NotImplementedError
            If a mirror plane is oblique.
        """
        axes = {"x": 0, "y": 1, "z": 2}
        symmetry = {}
        for mirror in model.mirrors:
            if mirror not in axes:
                raise NotImplementedError(f"A plane wave in a model with the oblique mirror plane {mirror!r}.")
            a = axes[mirror]
            if abs(self.direction[a]) > UNIT_TOLERANCE:
                raise ValueError(
                    f"The wave crosses the mirror plane {mirror} = 0 (direction {_vector(self.direction)}): model the "
                    "structure without that mirror."
                )
            along = abs(self.polarization[a])
            within = np.linalg.norm(np.delete(self.polarization, a))
            if along > UNIT_TOLERANCE and within > UNIT_TOLERANCE:
                raise ValueError(
                    f"The polarization {_vector(self.polarization)} is neither along the normal of the mirror plane "
                    f"{mirror} = 0 nor within it: solve its two parts apart and add the fields."
                )
            symmetry[mirror] = "pec" if along > UNIT_TOLERANCE else "pmc"
        return symmetry

    def check(self, model: Model) -> None:
        """Raise if the model's PML is not the background: by its permittivity, or by the side it lies on.

        Every PML region must have the permittivity of the background, and on a substrate that of its own side of
        the interface. A region of the upper medium with a vertex below z₀, or one of the substrate with a vertex
        above it, means that `interface` is not the height at which the model's materials change, or that the PML
        is not split there. This is read from the vertices of the mesh, and only for the PML regions: what lies
        inside the PML may differ from the background anywhere (it is the particle), so an interface that the PML
        does not reach is not checked.

        Parameters
        ----------
        model : Model
            The meshed structure.

        Raises
        ------
        ValueError
            If the permittivity of a PML region is not that of the background (or one of its two layers), or if a
            PML region lies on the other side of the interface than its permittivity belongs to.
        """
        layers = [("above", self.above)] + ([("below", self.below)] if self.layered else [])
        split = self.layered and not _same(self.below, self.above)  # a substrate of the medium itself: no sides
        heights = _heights(model.mesh) if split else {}
        tolerance = INTERFACE_TOLERANCE * (
            max((high for _, high in heights.values()), default=0.0)
            - min((low for low, _ in heights.values()), default=0.0)
        )
        for region in pml_regions(model):
            eps = complex(model.materials[region].permittivity)
            sides = [side for side, value in layers if _same(eps, value)]
            if not sides:
                shown = ", ".join(_shown(value) for value in dict.fromkeys(value for _, value in layers))
                raise ValueError(
                    f"The PML region {region!r} has ε = {_shown(eps)}, not the background's ({shown}): "
                    "the particle must lie inside the PML, and the background must match the model outside it."
                )
            if region not in heights:
                continue
            low, high = heights[region]
            advice = (
                f"Give plane_wave the height of the substrate's surface in the model (interface=..., now "
                f"{self.interface:g} µm), and split the PML there, each part with the material of its side."
            )
            if sides == ["above"] and low < self.interface - tolerance:
                raise ValueError(
                    f"The PML region {region!r} has the ε of the medium above the interface ({eps.real:g}) and reaches "
                    f"down to z = {low:g} µm, below the interface at z = {self.interface:g} µm. {advice}"
                )
            if sides == ["below"] and high > self.interface + tolerance:
                raise ValueError(
                    f"The PML region {region!r} has the ε of the substrate ({eps.real:g}) and reaches up to z = "
                    f"{high:g} µm, above the interface at z = {self.interface:g} µm. {advice}"
                )


def _shown(permittivity: complex) -> str:
    """A permittivity for a message: without its imaginary part when that is 0."""
    value = complex(permittivity)
    return f"{value.real:g}" if value.imag == 0 else f"{value:g}"


def plane_wave(
    direction: ArrayLike = (0, 0, 1),
    polarization: ArrayLike = (1, 0, 0),
    background: Material | complex = 1.0,
    substrate: Material | complex | None = None,
    interface: float = 0.0,
    amplitude: float = 1.0,
) -> PlaneWave:
    """A plane wave falling on a particle: in a homogeneous medium, or at normal incidence on a substrate.

    Solve with ``driven.solve(model, wave, frequencies)``; the response's field is the scattered field E_s, and
    `cross_sections`, `total_field`, `absorbed_density` and `heat_source` take the response.

    Parameters
    ----------
    direction : array_like of float, shape (3,), default (0, 0, 1)
        Where it travels; normalized. On a substrate: (0, 0, -1) from above, (0, 0, 1) from below.
    polarization : array_like of complex, shape (3,), default (1, 0, 0)
        The direction of its electric field, perpendicular to `direction`; normalized.
    background : Material or complex, default 1.0
        The medium (water, air): its permittivity, which must be real and above 0. With a substrate, the medium
        above it.
    substrate : Material or complex, optional
        The medium below the interface z = `interface`, real and above 0 too; none for a homogeneous background.
    interface : float, default 0.0
        The height of the substrate's surface, in µm.
    amplitude : float, default 1.0
        ``|E₀|`` of the incident wave, in V/m.

    Returns
    -------
    PlaneWave
        The source.

    Raises
    ------
    ValueError
        If the direction or the polarization is zero, or they are not perpendicular; or if the background or the
        substrate is lossy, or has a real permittivity that is not above 0.
    NotImplementedError
        If a wave on a substrate is not at normal incidence.

    Examples
    --------
    >>> wave = driven.plane_wave((0, 0, -1), (1, 0, 0), background=Water(), substrate=Glass())
    >>> response = driven.solve(model, wave, frequencies)          # the class {"x": "pec", "y": "pmc"}
    >>> driven.cross_sections(response)["absorption"]              # µm², one value per frequency
    """
    d = np.asarray(direction, dtype=float)
    p = np.asarray(polarization, dtype=complex)
    if not np.linalg.norm(d) or not np.linalg.norm(p):
        raise ValueError("The direction and the polarization of a plane wave must not be zero.")
    d, p = d / np.linalg.norm(d), p / np.linalg.norm(p)
    if abs(np.dot(d, p)) > UNIT_TOLERANCE:
        raise ValueError(f"The polarization {_vector(p)} is not perpendicular to the direction {_vector(d)}.")
    above = _permittivity(background, "background")
    below = None if substrate is None else _permittivity(substrate, "substrate")
    if below is not None and np.linalg.norm(d[:2]) > UNIT_TOLERANCE:
        raise NotImplementedError("A plane wave on a substrate falls at normal incidence only: direction (0, 0, ±1).")
    where = "" if below is None else f" on ε = {below.real:g} below z = {interface:g} µm"
    description = (
        f"plane wave along {_vector(d)}, E along {_vector(p)}, |E₀| {amplitude:g} V/m, in ε = {above.real:g}{where}"
    )
    data = tuple(getattr(medium, "optical_data", None) for medium in (background, substrate))
    return PlaneWave(d, p, float(amplitude), above, below, float(interface), description, data)


def total_field(response: Response, i: int) -> CoefficientFunction:
    """The total field E = E_b + E_s at ``frequencies[i]`` (V/m), valid outside the PML.

    Parameters
    ----------
    response : Response
        A driven solve with a `PlaneWave` as its source.
    i : int
        The index of the frequency.

    Returns
    -------
    ngsolve.CoefficientFunction
        E, a 3-vector.
    """
    return response.field(i) + _wave(response, i).incident(response.frequencies[i])


def absorbed_density(response: Response, i: int) -> CoefficientFunction:
    """The absorbed power density q = ½ ω ε₀ Im ε ``|E|²`` at ``frequencies[i]``, in W/m³.

    Parameters
    ----------
    response : Response
        A driven solve with a `PlaneWave` as its source.
    i : int
        The index of the frequency.

    Returns
    -------
    ngsolve.CoefficientFunction
        The density q, as a coefficient function of position (µm); 0 in lossless regions.
    """
    omega = 2 * np.pi * response.frequencies[i].real
    return 0.5 * omega * units.VACUUM_PERMITTIVITY * loss_density(response.model_at(i), total_field(response, i))


def cross_sections(response: Response) -> dict[str, NDArray[np.floating]]:
    """The absorption, extinction and scattering cross sections at each frequency, for the full structure.

    Parameters
    ----------
    response : Response
        A driven solve with a `PlaneWave` as its source.

    Returns
    -------
    dict of str to ndarray of float
        ``"absorption"``, ``"extinction"``, ``"scattering"``, in µm², one value per frequency (module docstring).
    """
    _require_wave(response)
    model = response.model
    outside = outside_pml(model)
    order = 2 * response.order + POWER_BONUS_ORDER
    images = model.mass_factor * 1e-18  # µm³ -> m³, every mirror image
    absorption, extinction = (np.empty(len(response.frequencies)) for _ in range(2))
    with pml_set(model.mesh, None):
        for i, frequency in enumerate(response.frequencies):
            wave, at_frequency = _wave(response, i), response.model_at(i)
            contrast = model_permittivity(at_frequency) - wave.background_permittivity()
            E, E_b = total_field(response, i), wave.incident(frequency)
            omega = 2 * np.pi * frequency.real
            lost = Integrate(loss_density(at_frequency, E), model.mesh, order=order, definedon=outside)
            work = Integrate(contrast * (E * Conj(E_b)), model.mesh, order=order, definedon=outside)
            to_area = 1e12 / wave.intensity()  # W -> µm² at I₀
            absorption[i] = 0.5 * omega * units.VACUUM_PERMITTIVITY * float(np.real(lost)) * images * to_area
            extinction[i] = 0.5 * omega * units.VACUUM_PERMITTIVITY * complex(work).imag * images * to_area
    return {"absorption": absorption, "extinction": extinction, "scattering": extinction - absorption}


def heat_source(response: Response, i: int, regions: Sequence[str] | None = None) -> HeatSource:
    """The absorbed power density at ``frequencies[i]`` as a heat source (``thermal.from_density``), 1 W in all.

    Multiply by the power absorbed, σ_abs I₀ (`cross_sections`), for the heating of a given intensity.

    Parameters
    ----------
    response : Response
        A driven solve with a `PlaneWave` as its source.
    i : int
        The index of the frequency.
    regions : sequence of str, optional
        The regions that absorb. Default: those outside the PML whose ε has an imaginary part.

    Returns
    -------
    HeatSource
        The source, normalized to 1 W absorbed by the full structure.

    Raises
    ------
    ValueError
        If no region absorbs.
    """
    from ...physics.thermal.sources import from_density

    model = response.model
    if regions is None:
        pml, materials = set(pml_regions(model)), response.model_at(i).materials
        regions = [r for r in model.optical_regions() if r not in pml and complex(materials[r].permittivity).imag > 0]
    if not regions:
        raise ValueError("No region of the model absorbs (no ε with an imaginary part outside the PML).")
    f = response.frequencies[i].real
    return from_density(model, absorbed_density(response, i), regions, label=f"plane wave at {f / 1e12:.6g} THz")


def _wave(response: Response, i: int) -> PlaneWave:
    """The plane wave of a response, with its background as it was at ``frequencies[i]``."""
    _require_wave(response)
    return response.source.at(response.frequencies[i]) if response.dispersive else response.source


def _require_wave(response: Response) -> None:
    if not isinstance(response.source, PlaneWave):
        raise ValueError("This needs a driven solve with a plane wave as its source (driven.plane_wave).")


def _same(value: complex, background: complex) -> bool:
    """Whether a permittivity is the background's, to round-off."""
    return abs(value - background) <= BACKGROUND_TOLERANCE * abs(background)


def _heights(mesh) -> dict[str, tuple[float, float]]:
    """The lowest and the highest vertex (z in µm) of each region of the mesh, from the corners of its elements."""
    ngmesh = mesh.ngmesh
    elements = ngmesh.Elements3D().NumPy()
    z = np.array(ngmesh.Coordinates())[:, 2]
    names = list(mesh.GetMaterials())
    nodes, domains, kinds = (np.asarray(elements[key]) for key in ("nodes", "index", "type"))
    heights: dict[str, tuple[float, float]] = {}
    for kind in np.unique(kinds):
        if int(kind) not in _CORNERS:
            continue  # an element type that is not known here: its regions are not checked by it
        of_kind = kinds == kind
        corners = z[nodes[of_kind, : _CORNERS[int(kind)]] - 1]  # (elements, corners)
        low, high = corners.min(axis=1), corners.max(axis=1)
        for domain in np.unique(domains[of_kind]):
            here = domains[of_kind] == domain
            name = names[domain - 1]
            before = heights.get(name, (np.inf, -np.inf))
            heights[name] = (min(before[0], float(low[here].min())), max(before[1], float(high[here].max())))
    return heights


def _vector(values: ArrayLike) -> str:
    values = np.asarray(values)
    if np.iscomplexobj(values) and not np.any(values.imag):
        values = values.real
    return "(" + ", ".join(f"{v:g}" for v in values) + ")"
