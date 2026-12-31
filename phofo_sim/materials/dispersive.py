"""What the materials with a measured dispersion share: ε at a wavelength, a density, named thermal and elastic sets.

>>> water, gold = Water(wavelength=0.532), Gold(wavelength=0.532)     # ε from their dispersion at 532 nm
>>> gold = Gold(wavelength=0.532, thermal="baffou2011")               # the constants Baffou & Rigneault used
>>> Gold().summary()                                                  # every value with its source

Each takes its permittivity at the given wavelength from a dispersion with its source (`optical_data`), its density,
and its thermal constants as a named set. The default set (``"reference"``) is a handbook or measured value at room
temperature; the others are the values one paper used, named after it, so that a benchmark runs with the constants of
its paper. Where a paper gives only k, or only ρ c_p, its set takes the rest from the reference set and says so. Every
set holds at all temperatures (`ThermalConstants`) but fused silica's ``"powell1966"``, whose k follows NSRDS-8's
curve in T (`fused_silica_thermal`).

The density of the material itself (``material.density``) is the reference set's with every thermal set; ρ c_p of the
heat equation takes the density of the set chosen (``Material.volumetric_heat_capacity``), which a paper's set may
give differently (gold: 19300 for Hu & Hartland, 19320 the reference).

The comparisons of every value with the papers', and the disagreements between the papers, are in
phofo_sim/benchmarks/BENCHMARK_DATA.md, "Materials for heat in time and nanoparticles".


The solids among them (`DispersiveSolid`: gold, aluminium, silica, silicon nitride; and the crystals quartz and
sapphire) have their elastic constants too, so a region of one moves, is clamped, and is held at the bath on its
``outer`` faces in the heat equation. ``mechanics=None`` leaves the elastic constants out, as ``thermal=None`` does the
thermal ones: a substrate that only conducts heat, or a paper's model without mechanics.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from .base import (
    GIVEN,
    Constant,
    ElasticConstants,
    Material,
    ThermalConstants,
    elastic_set,
    isotropic_stiffness,
    thermal_set,
)
from .expansion import ROOM_TEMPERATURE, expansion_tensor
from .optical_data import Dispersion, OpticalData

if TYPE_CHECKING:
    from collections.abc import Callable, Mapping
    from typing import Any

    from numpy.typing import ArrayLike, NDArray


def named_sets(*sets: ThermalConstants | ElasticConstants) -> dict[str, Any]:
    """The thermal or the elastic sets of a material by their names.

    Parameters
    ----------
    *sets : ThermalConstants or ElasticConstants
        The sets, the reference first.

    Returns
    -------
    dict of str to ThermalConstants or ElasticConstants
        ``{name: set}``.
    """
    return {s.name: s for s in sets}


def paper_set(
    name: str,
    source: str,
    reference: ThermalConstants,
    conductivity: float | None = None,
    heat_capacity: float | None = None,
    density: float | None = None,
    volumetric: float | None = None,
) -> ThermalConstants:
    """The set of one paper: what it gives, the rest from the reference set (said in the source).

    A paper that gives ρ c_p only (`volumetric`) gets the reference density and c_p = ρ c_p / ρ: give either
    `volumetric`, or `heat_capacity` and `density`.

    Parameters
    ----------
    name : str
        The name of the set: the paper's first author and year.
    source : str
        The paper, and where in it the values stand.
    reference : ThermalConstants
        The reference set of the material.
    conductivity : float, optional
        The thermal conductivity k, in W/(m K).
    heat_capacity : float, optional
        The heat capacity c_p, in J/(kg K).
    density : float, optional
        The density ρ, in kg/m³.
    volumetric : float, optional
        The volumetric heat capacity ρ c_p, in J/(m³ K).

    Returns
    -------
    ThermalConstants
        The set.

    Raises
    ------
    ValueError
        If `volumetric` is given with a density or a heat capacity.
    """
    if volumetric is not None and (density is not None or heat_capacity is not None):
        raise ValueError(
            f"The set {name!r} has ρ c_p ({volumetric:g}) and a density or c_p of its own: give ρ c_p alone (c_p is "
            "then taken at the reference density), or c_p and ρ."
        )
    taken = []
    if conductivity is None:
        conductivity = reference.conductivity
        taken.append("k")
    if volumetric is not None:
        density = reference.density
        heat_capacity = volumetric / density
    if density is None:
        density = reference.density
        taken.append("ρ")
    if heat_capacity is None:
        heat_capacity = reference.heat_capacity
        taken.append("c_p")
    note = f"; {', '.join(taken)} from the reference set" if taken else ""
    if volumetric is not None:
        note += f"; ρ c_p = {volumetric / 1e6:g} MJ/(m³ K) as given, at the reference ρ"
    if reference.expansion is not None:
        note += "; α from the reference set"
    return ThermalConstants(
        conductivity, heat_capacity, reference.expansion, density=density, name=name, source=source + note
    )


KAYE_LABY = (
    "Kaye & Laby, Tables of Physical and Chemical Constants, §2.2.2 'Elasticities of metals and alloys', 20 °C "
    "(NPL; web.archive.org snapshot of kayelaby.npl.co.uk, 2016)"
)
"""The source of the metals' moduli: bulk polycrystals."""
NIST_DENSITY = "NIST XCOM Table 1 (physics.nist.gov/PhysRefData/XrayMassCoef/tab1.html)"
"""The source of the metals' densities."""


class DispersiveMaterial(Material):
    """A material whose light and heat are known: ε from a dispersion at one wavelength, a density, named thermal sets.

    A material is a subclass that names its `label`, its `dispersion` and its `thermal_sets` (and the `extra`
    constants of its summary), with the class docstring of its own: `Water`, `Glycerol`,
    `CalciumFluoride`. None of these is a solid to the mechanics; `DispersiveSolid` is.

    Parameters
    ----------
    wavelength : float, default 0.532
        The vacuum wavelength, in µm, within the range of the dispersion.
    thermal : str, ThermalConstants or None, default "reference"
        A set of `thermal_sets`, a ThermalConstants, or None.
    permittivity : complex, optional
        Give a number to replace the dispersion's.

    Raises
    ------
    ValueError
        If `wavelength` is outside the data (and no `permittivity` is given), or `thermal` is not a set's name.
    """

    label: str
    dispersion: Dispersion
    thermal_sets: Mapping[str, ThermalConstants]
    extra: tuple[Constant, ...] = ()
    is_metal: bool = False
    """Whether ``Material.dispersion`` = ω ∂ε/∂ω is taken from the data. In a metal it is larger than ε: ε + ½ ω ∂ε/∂ω,
    which weighs the field in the energy of a mode, is 9 for gold at 0.8 µm, where ε is -24. In a dielectric it adds a
    few percent to ε, and is left out."""

    def __init__(
        self,
        wavelength: float = 0.532,
        thermal: ThermalConstants | str | None = "reference",
        permittivity: complex | None = None,
    ) -> None:
        self._build(wavelength, thermal, permittivity)

    def _optical_data(self) -> OpticalData:
        """ε against the frequency, where no permittivity was given."""
        return type(self).dispersion

    def _slope(self, wavelength: float) -> complex:
        """ω ∂ε/∂ω of a metal from its data; 0 for other materials, and outside the data (with an ε that was given)."""
        data = type(self).dispersion
        return data.slope(wavelength) if self.is_metal and data.limits[0] <= wavelength <= data.limits[1] else 0.0

    def _build(
        self,
        wavelength: float,
        thermal: ThermalConstants | str | None,
        permittivity: complex | None,
        extra: tuple[Constant, ...] = (),
        permittivity_source: str = GIVEN,
        optical_data: OpticalData | None = None,
        **mechanics,
    ) -> None:
        """Set the material up: `extra` constants go before the class's own, `permittivity_source` with a given ε (and
        `optical_data` if that ε follows the frequency all the same), `mechanics` (stiffness, piezoelectric,
        dielectric, thermal_expansion, film_stress) to `Material`."""
        self.wavelength = wavelength
        constants = [Constant("wavelength", wavelength, "µm", "given")]
        given = permittivity is not None
        if not given:
            permittivity = self.dispersion.permittivity(wavelength)
            shown = permittivity if permittivity.imag else permittivity.real
            constants.append(Constant("permittivity", np.round(shown, 5), "", self.dispersion.source))
        else:
            shown = complex(permittivity) if complex(permittivity).imag else complex(permittivity).real
            constants.append(Constant("permittivity", np.round(shown, 5), "", permittivity_source))
        if optical_data is None and not given:
            optical_data = self._optical_data()
        reference = self.thermal_sets["reference"]
        slope = self._slope(wavelength)
        if slope:
            source = f"slope of the data: {type(self).dispersion.source}"
            constants.append(Constant("dispersion ω ∂ε/∂ω", np.round(slope, 3), "", source))
        constants.append(Constant("density", reference.density, "kg/m³", f"reference: {reference.source}"))
        constants += [*extra, *self.extra]
        Material.__init__(
            self,
            f"{self.label} ({wavelength:g} µm)",
            permittivity,
            density=reference.density,
            constants=constants,
            thermal=thermal_set(thermal, self.thermal_sets, self.label),
            dispersion=slope,
            optical_data=optical_data,
            **mechanics,
        )


CONDUCTOR = Constant("dielectric constant", 1.0, "", "inside a conductor there is no field: its value does not matter")
"""A metal's `DispersiveSolid.static_dielectric`."""


class DispersiveSolid(DispersiveMaterial):
    """An isotropic solid with its light and heat too: a `DispersiveMaterial` with named elastic sets.

    A subclass names its `elastic_sets` beside what `DispersiveMaterial` asks for, and gives its static dielectric
    constant and α(T) where they are known: `Gold`, `Aluminium`, `FusedSilica`, `SiliconNitride`.

    Parameters
    ----------
    wavelength : float, default 0.532
        The vacuum wavelength, in µm, within the range of the dispersion.
    thermal : str, ThermalConstants or None, default "reference"
        A set of `thermal_sets`, a ThermalConstants, or None: no heat flows in it.
    permittivity : complex, optional
        Give a number to replace the dispersion's.
    mechanics : str, ElasticConstants or None, default "reference"
        A set of `elastic_sets`, an ElasticConstants, or None: not a solid, its regions do not move. In the heat
        equation a solid's ``outer`` faces are held at the bath by default (``thermal.heat``'s ``fixed``).
    film_stress : float, array_like of 6 float, or callable, optional
        The stress of the film before release, in Pa (`Material`; `film_stress_voigt` for its forms).

    Raises
    ------
    ValueError
        As `DispersiveMaterial`; if `mechanics` is not a set's name; if a `film_stress` is given without mechanics.
    """

    elastic_sets: Mapping[str, ElasticConstants]
    static_dielectric: Constant | None = None
    """The relative permittivity at the mechanical frequency, for the electrostatics of piezoelectricity."""

    def __init__(
        self,
        wavelength: float = 0.532,
        thermal: ThermalConstants | str | None = "reference",
        permittivity: complex | None = None,
        mechanics: ElasticConstants | str | None = "reference",
        film_stress: ArrayLike | Callable[[Any], Any] | None = None,
    ) -> None:
        extra, tensors = self._solid(mechanics, film_stress)
        self._build(wavelength, thermal, permittivity, extra, **tensors)

    def _expansion(self) -> tuple[Callable | None, str]:
        """α(T) and its source; (None, "") where it is not known."""
        return None, ""

    def _solid(
        self, mechanics: ElasticConstants | str | None, film_stress: ArrayLike | Callable[[Any], Any] | None
    ) -> tuple[tuple[Constant, ...], dict[str, Any]]:
        """The constants of the summary and the arguments of `Material` that make it a solid."""
        elastic = elastic_set(mechanics, self.elastic_sets, self.label)
        if elastic is None and film_stress is not None:
            raise ValueError(f"A film stress needs elastic constants: give {self.label} its mechanics, not None.")
        constants, tensors = [], dict(film_stress=film_stress)
        if elastic is not None:
            constants += elastic.as_constants()
            tensors["stiffness"] = isotropic_stiffness(elastic.youngs_modulus, elastic.poisson_ratio)
        if self.static_dielectric is not None:
            constants.append(self.static_dielectric)
            tensors["dielectric"] = self.static_dielectric.value
        alpha, source = self._expansion()
        if alpha is not None:
            constants.append(expansion_constant(alpha, source))
            tensors["thermal_expansion"] = alpha
        return tuple(constants), tensors


def expansion_constant(alpha: Callable[[NDArray[np.floating]], ArrayLike], source: str) -> Constant:
    """α(T) as a row of the summary: its value at 293.15 K (xx, yy, zz where it depends on the direction).

    Parameters
    ----------
    alpha : callable
        α(T) in 1/K for an array of T in K.
    source : str
        Where it comes from.

    Returns
    -------
    Constant
        The row.
    """
    at_room = expansion_tensor(alpha, np.array([ROOM_TEMPERATURE]))[0]
    value = float(at_room[0]) if np.ptp(at_room[:3]) == 0 else tuple(float(a) for a in at_room[:3])
    return Constant("thermal expansion α(T), at 293 K", value, "1/K", source)


def crystal_has_mechanics(mechanics: str | None, material: str) -> bool:
    """Whether a crystal with one set of elastic constants is to have them: "reference" or None.

    Parameters
    ----------
    mechanics : {"reference"} or None
        What the user gave.
    material : str
        The name of the material, for the error message.

    Returns
    -------
    bool
        True for "reference", False for None.

    Raises
    ------
    ValueError
        For anything else.
    """
    if mechanics not in (None, "reference"):
        raise ValueError(
            f'mechanics of {material} must be "reference" or None, not {mechanics!r}: for a stiffness of your own, '
            "give it to Material."
        )
    return mechanics is not None
