"""What the materials with a measured dispersion share: ε at a wavelength, a density and named thermal sets.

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
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from .base import GIVEN, Constant, Material, ThermalConstants, thermal_set
from .optical_data import Dispersion

if TYPE_CHECKING:
    from collections.abc import Mapping


def named_sets(*sets: ThermalConstants) -> dict[str, ThermalConstants]:
    """The thermal sets of a material by their names.

    Parameters
    ----------
    *sets : ThermalConstants
        The sets, the reference first.

    Returns
    -------
    dict of str to ThermalConstants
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
    return ThermalConstants(conductivity, heat_capacity, density=density, name=name, source=source + note)


class DispersiveMaterial(Material):
    """A material of this module: ε from a dispersion at one wavelength, a density, named thermal sets.

    A material is a subclass that names its `label`, its `dispersion` and its `thermal_sets` (and the `extra`
    constants of its summary), with the class docstring of its own: `Water`, `FusedSilica`, ... `Gold` has an
    ``__init__`` of its own for its surface damping.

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

    def __init__(
        self,
        wavelength: float = 0.532,
        thermal: ThermalConstants | str | None = "reference",
        permittivity: complex | None = None,
    ) -> None:
        self._build(wavelength, thermal, permittivity)

    def _build(
        self,
        wavelength: float,
        thermal: ThermalConstants | str | None,
        permittivity: complex | None,
        extra: tuple[Constant, ...] = (),
        permittivity_source: str = GIVEN,
        **mechanics,
    ) -> None:
        """Set the material up: `extra` constants go before the class's own, `permittivity_source` with a given ε,
        `mechanics` (stiffness, piezoelectric, dielectric) to `Material`."""
        self.wavelength = wavelength
        constants = [Constant("wavelength", wavelength, "µm", "given")]
        if permittivity is None:
            permittivity = self.dispersion.permittivity(wavelength)
            shown = permittivity if permittivity.imag else permittivity.real
            constants.append(Constant("permittivity", np.round(shown, 5), "", self.dispersion.source))
        else:
            constants.append(Constant("permittivity", np.round(complex(permittivity), 5), "", permittivity_source))
        reference = self.thermal_sets["reference"]
        constants.append(Constant("density", reference.density, "kg/m³", f"reference: {reference.source}"))
        constants += [*extra, *self.extra]
        Material.__init__(
            self,
            f"{self.label} ({wavelength:g} µm)",
            permittivity,
            density=reference.density,
            constants=constants,
            thermal=thermal_set(thermal, self.thermal_sets, self.label),
            **mechanics,
        )
