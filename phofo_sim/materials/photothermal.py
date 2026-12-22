"""The materials of the photothermal cases: gold and aluminium, water and glycerol,
fused silica, crystalline quartz, sapphire, CaF₂ and silicon nitride.

>>> water, gold = Water(wavelength=0.532), Gold(wavelength=0.532)     # ε from their dispersion at 532 nm
>>> gold = Gold(wavelength=0.532, thermal="baffou2011")               # the constants Baffou & Rigneault used
>>> Gold().summary()                                                  # every value with its source

Each is built as `Silicon` is: its permittivity at the given wavelength from a dispersion with its source
(`optical_data`), its density, and its thermal constants as a named set. The default set (``"reference"``) is a
handbook or measured value at room temperature; the others are the values one paper used, named after it, so that a
benchmark runs with the constants of its paper (as `GaAs(thermal="primo2021")`). Where a paper gives only k, or
only ρ c_p, its set takes the rest from the reference set and says so. Every set holds at all temperatures
(`ThermalConstants`) but fused silica's ``"powell1966"``, whose k follows NSRDS-8's curve in T
(`fused_silica_thermal`).

The density of the material itself (``material.density``, and the "density" of its summary) is the reference set's
with every thermal set; ρ c_p of the heat equation takes the density of the set chosen
(``Material.volumetric_heat_capacity``), which a paper's set may give differently (gold: 19300 for Hu & Hartland,
19320 the reference).

None is a solid: no stiffness, so their regions carry no displacement (`Material.is_solid`). The comparisons of
every value with the papers', and the disagreements between the papers, are in
phofo_sim/benchmarks/BENCHMARK_DATA.md, "Materials for heat in time and nanoparticles".
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from .base import GIVEN, Constant, Material, ThermalConstants, thermal_set
from .optical_data import (
    ALUMINIUM,
    CALCIUM_FLUORIDE,
    FUSED_SILICA,
    GLYCEROL,
    GOLD,
    QUARTZ_ORDINARY,
    SAPPHIRE_ORDINARY,
    SILICON_NITRIDE,
    WATER,
    Dispersion,
)

if TYPE_CHECKING:
    from collections.abc import Mapping

    from numpy.typing import ArrayLike


def _sets(*sets: ThermalConstants) -> dict[str, ThermalConstants]:
    return {s.name: s for s in sets}


def _paper(
    name: str,
    source: str,
    reference: ThermalConstants,
    conductivity: float | None = None,
    heat_capacity: float | None = None,
    density: float | None = None,
    volumetric: float | None = None,
) -> ThermalConstants:
    """The set of one paper: what it gives, the rest from the reference set (said in the source).

    A paper that gives ρ c_p only (`volumetric`, J/(m³ K)) gets the reference density and c_p = ρ c_p / ρ: give
    either `volumetric`, or `heat_capacity` and `density`.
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


class _Medium(Material):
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


# --------------------------------------------------------------------------------------------------------- gold

_GOLD_REFERENCE = ThermalConstants(
    317.0,
    25.42 / 196.967e-3,  # J/(mol K) / kg/mol
    density=19320.0,
    name="reference",
    source="k: Ho, Powell & Liley, J. Phys. Chem. Ref. Data 1, 279 (1972), p. 340, 300 K (±2%); c_p: 25.42 J/(mol K) "
    "at 298.15 K (NBS Tech. Note 270, via WebElements), M = 196.967 g/mol; ρ: NIST X-Ray Mass Attenuation Coefficients (Hubbell & Seltzer, NIST SRD 126), Table 1",
)
GOLD_THERMAL_SETS = _sets(
    _GOLD_REFERENCE,
    _paper(
        "baffou2011",
        "Baffou & Rigneault, PRB 84, 035415 (2011), Table I",
        _GOLD_REFERENCE,
        conductivity=317.0,
        heat_capacity=129.0,
        density=19320.0,
    ),
    _paper(
        "hu2002",
        "Hu & Hartland, J. Phys. Chem. B 106, 7029 (2002)",
        _GOLD_REFERENCE,
        conductivity=317.0,
        heat_capacity=129.0,
        density=19300.0,
    ),
    _paper("ekici2008", "Ekici et al., J. Phys. D 41, 185501 (2008): k only", _GOLD_REFERENCE, conductivity=320.0),
    _paper(
        "setoura2013", "Setoura et al., ACS Nano 7, 7874 (2013), Table S1: k only", _GOLD_REFERENCE, conductivity=314.0
    ),
    _paper(
        "rouxel2020",
        "Rouxel et al., J. Phys. Chem. C 124, 15625 (2020)",
        _GOLD_REFERENCE,
        conductivity=317.0,
        volumetric=2.5e6,
    ),
    _paper(
        "panais2023",
        "Panais et al., J. Phys. Chem. Lett. 14, 5343 (2023)",
        _GOLD_REFERENCE,
        conductivity=317.0,
        volumetric=2.49e6,
    ),
)
"""Gold's thermal sets: the reference values, and those of each paper (BENCHMARK_DATA.md)."""

GOLD_ELECTRON_HEAT = 67.6  # J/(m³ K²): C_e = γ T_e. Lin, Zhigilei & Celli, PRB 77, 075133 (2008), §III B (AIP Handbook)
GOLD_ELECTRON_PHONON = 2.6e16  # W/(m³ K): Lin et al. 2008, G_Au.dat at T_e = 300 K (2.611e16); measured 2.2-4.0e16


# Surface damping of small gold spheres: Berciaud et al., Nano Lett. 5, 515 (2005), p. 5 of arXiv 0704.3814. With
# Johnson & Christy's bulk data, ħΩ_p = 9.0 eV, ħγ₀ ≈ 70 meV, v_F = 1.4 nm/fs, and γ(D) = γ₀ + 2 A v_F / D; A = 0.25
# fits their single spheres, D = 5-33 nm, in PVOH under silicone oil (n ≈ 1.5), by photothermal heterodyne absorption.
GOLD_PLASMA_ENERGY = 9.0  # eV, ħΩ_p
GOLD_BULK_DAMPING = 0.070  # eV, ħγ₀
GOLD_FERMI_VELOCITY = 1.4e6  # m/s
GOLD_SURFACE_DAMPING = 0.25  # A
_HBAR_EV_S = 6.582119569e-16  # eV s
_HC_EV_UM = 1.239841984  # eV µm


def gold_surface_damped(
    permittivity: complex, wavelength: float, radius: float, A: float = GOLD_SURFACE_DAMPING
) -> complex:
    r"""Gold's bulk ε with the electrons' extra scattering at the surface of a sphere of radius R (Kreibig).

    The Drude part of the bulk ε is replaced by one with the damping γ(R) = γ₀ + A v_F / R:

    .. math::

        \varepsilon(\omega, R) = \varepsilon_\mathrm{bulk}(\omega) + \frac{\Omega_p^2}{\omega^2 + i \omega \gamma_0}
            - \frac{\Omega_p^2}{\omega^2 + i \omega \gamma(R)},

    time dependence exp(-iωt), with Berciaud et al. 2005's constants for Johnson & Christy's gold (module constants).
    A depends on the surroundings and on the data it is fitted with: 0.25 for single spheres in a polymer
    (Berciaud 2005), 0.3 for single rods (Novo et al., PCCP 8, 3540 (2006), with L_eff = 4V/S), about 0.35 for colloids
    in water (Slyusarenko et al., arXiv 1504.01047), 3/4 for electrons in a hard-walled sphere (Kawabata & Kubo; as
    quoted by Shahbazyan, PRB 94, 235431 (2016)); chemical interface damping by ligands raises it. At R = 5 nm and
    A = 0.25, ħ A v_F / R = 46 meV, against ħγ₀ = 70 meV.

    Parameters
    ----------
    permittivity : complex
        The bulk ε at `wavelength`.
    wavelength : float
        The vacuum wavelength, in µm.
    radius : float
        The sphere's radius, in µm (for another shape, 3V/S).
    A : float, default 0.25
        The surface-scattering constant.

    Returns
    -------
    complex
        The permittivity ε(ω, R).
    """
    w = _HC_EV_UM / wavelength  # ħω in eV
    surface = _HBAR_EV_S * A * GOLD_FERMI_VELOCITY / (radius * 1e-6)  # ħ A v_F / R in eV
    wp2 = GOLD_PLASMA_ENERGY**2
    g0 = GOLD_BULK_DAMPING
    return complex(permittivity + wp2 / (w**2 + 1j * w * g0) - wp2 / (w**2 + 1j * w * (g0 + surface)))


class Gold(_Medium):
    """Gold: Johnson & Christy's ε at a wavelength, and its thermal constants at room temperature.

    For a sphere smaller than the electrons' mean free path (about 40 nm), give its `radius`: ε then has the extra
    damping at its surface (`gold_surface_damped`).

    Parameters
    ----------
    wavelength : float, default 0.532
        The vacuum wavelength, in µm (Johnson & Christy: 0.188-1.937 µm).
    thermal : str, ThermalConstants or None, default "reference"
        A set of ``GOLD_THERMAL_SETS`` (``"reference"``, ``"baffou2011"``, ...), a ThermalConstants, or None.
    permittivity : complex, optional
        Give a number to replace Johnson & Christy's (for a benchmark that used another ε).
    radius : float, optional
        The radius of a small sphere, in µm: adds the surface damping to the bulk ε (Johnson & Christy's, or the
        one given).
    surface_damping : float, default 0.25
        The constant A of that damping (Berciaud 2005; `gold_surface_damped` for others).

    Raises
    ------
    ValueError
        If `wavelength` is outside the data, `thermal` is not a set's name, or `radius` is not positive.
    """

    label, dispersion, thermal_sets = "Au", GOLD, GOLD_THERMAL_SETS
    extra = (
        Constant(
            "electron heat capacity γ (C_e = γ T_e)",
            GOLD_ELECTRON_HEAT,
            "J/(m³ K²)",
            "Lin, Zhigilei & Celli, PRB 77, 075133 (2008), §III B",
        ),
        Constant(
            "electron-phonon coupling g",
            GOLD_ELECTRON_PHONON,
            "W/(m³ K)",
            "Lin, Zhigilei & Celli, PRB 77, 075133 (2008), G_Au.dat at T_e = 300 K",
        ),
    )

    def __init__(
        self,
        wavelength: float = 0.532,
        thermal: ThermalConstants | str | None = "reference",
        permittivity: complex | None = None,
        radius: float | None = None,
        surface_damping: float = GOLD_SURFACE_DAMPING,
    ) -> None:
        extra, source = (), GIVEN
        if radius is not None:
            if not radius > 0:
                raise ValueError(f"The radius of a gold sphere must be positive, not {radius}.")
            given = permittivity is not None
            bulk = complex(permittivity) if given else GOLD.permittivity(wavelength)
            permittivity = gold_surface_damped(bulk, wavelength, radius, surface_damping)
            extra = (Constant("bulk permittivity", np.round(bulk, 5), "", GIVEN if given else GOLD.source),)
            source = (
                f"the bulk ε with the surface damping of a sphere of R = {radius * 1e3:g} nm, A = {surface_damping:g} "
                "(Berciaud et al., Nano Lett. 5, 515 (2005): ħΩ_p 9.0 eV, ħγ₀ 70 meV, v_F 1.4 nm/fs)"
            )
        self._build(wavelength, thermal, permittivity, extra, source)
        self.radius = radius


# ---------------------------------------------------------------------------------------------------- aluminium

_ALUMINIUM_REFERENCE = ThermalConstants(
    237.0,
    24.209 / 26.9815e-3,
    density=2699.0,
    name="reference",
    source="k: Ho, Powell & Liley, J. Phys. Chem. Ref. Data 1, 279 (1972), p. 305, 300 K; c_p: NIST-JANAF Al-001, "
    "24.209 J/(mol K) at 298.15 K; ρ: NIST X-Ray Mass Attenuation Coefficients (Hubbell & Seltzer, NIST SRD 126), Table 1",
)
ALUMINIUM_THERMAL_SETS = _sets(
    _ALUMINIUM_REFERENCE,
    _paper(
        "piller2020",
        "Piller et al., APL 117, 034101 (2020)",
        _ALUMINIUM_REFERENCE,
        conductivity=190.0,
        heat_capacity=1100.0,
        density=2700.0,
    ),
)
"""Aluminium's thermal sets."""


class Aluminium(_Medium):
    """Aluminium: Rakić's ε of evaporated films at a wavelength, and its thermal constants.

    Parameters
    ----------
    wavelength : float, default 0.532
        The vacuum wavelength, in µm (the rows of Rakić's table kept here: 0.310-1.771 µm).
    thermal : str, ThermalConstants or None, default "reference"
        A set of ``ALUMINIUM_THERMAL_SETS``, a ThermalConstants, or None.
    permittivity : complex, optional
        Give a number to replace Rakić's.
    """

    label, dispersion, thermal_sets = "Al", ALUMINIUM, ALUMINIUM_THERMAL_SETS


# ------------------------------------------------------------------------------------------------ the liquids

_WATER_REFERENCE = ThermalConstants(
    0.60627,
    4181.4,
    density=997.09,
    name="reference",
    source="NIST Chemistry WebBook (IAPWS), liquid water at 298.00 K and 0.101325 MPa",
)
WATER_THERMAL_SETS = _sets(
    _WATER_REFERENCE,
    _paper(
        "baffou2011",
        "Baffou & Rigneault, PRB 84, 035415 (2011), Table I",
        _WATER_REFERENCE,
        conductivity=0.60,
        heat_capacity=4187.0,
        density=1000.0,
    ),
    _paper(
        "hu2002",
        "Hu & Hartland, J. Phys. Chem. B 106, 7029 (2002)",
        _WATER_REFERENCE,
        conductivity=0.611,
        heat_capacity=4180.0,
        density=1000.0,
    ),
    _paper(
        "ekici2008",
        "Ekici et al., J. Phys. D 41, 185501 (2008)",
        _WATER_REFERENCE,
        conductivity=0.61,
        heat_capacity=4184.0,
        density=1000.0,
    ),
    _paper(
        "setoura2013", "Setoura et al., ACS Nano 7, 7874 (2013), Table S1: k only", _WATER_REFERENCE, conductivity=0.6
    ),
)
"""Water's thermal sets."""


class Water(_Medium):
    """Liquid water: Daimon & Masumura's index (20 °C) at a wavelength, and its constants at 298 K.

    Parameters
    ----------
    wavelength : float, default 0.532
        The vacuum wavelength, in µm (0.182-1.129 µm).
    thermal : str, ThermalConstants or None, default "reference"
        A set of ``WATER_THERMAL_SETS``, a ThermalConstants, or None.
    permittivity : complex, optional
        Give a number to replace Daimon & Masumura's.
    """

    label, dispersion, thermal_sets = "water", WATER, WATER_THERMAL_SETS


_GLYCEROL_REFERENCE = ThermalConstants(
    0.28311,
    218.9 / 92.0938e-3,
    density=1261.0,
    name="reference",
    source="k: Berger Bioucas, Koller & Fröba, Int. J. Thermophys. 45, 52 (2024), Table 1, 298.15 K; c_p: 218.9 J/(mol "
    "K) at 298.15 K (Bastos et al. 1988, NIST WebBook), M = 92.0938 g/mol; ρ: Engineering ToolBox, 25 °C",
)
GLYCEROL_THERMAL_SETS = _sets(
    _GLYCEROL_REFERENCE,
    _paper(
        "setoura2013",
        "Setoura et al., ACS Nano 7, 7874 (2013), Table S1: k only",
        _GLYCEROL_REFERENCE,
        conductivity=0.28,
    ),
)
"""Glycerol's thermal sets."""


class Glycerol(_Medium):
    """Glycerol: Gupta et al.'s index (0.40-0.71 µm) at a wavelength, and its constants at 298 K.

    Parameters
    ----------
    wavelength : float, default 0.532
        The vacuum wavelength, in µm.
    thermal : str, ThermalConstants or None, default "reference"
        A set of ``GLYCEROL_THERMAL_SETS``, a ThermalConstants, or None.
    permittivity : complex, optional
        Give a number to replace Gupta et al.'s.
    """

    label, dispersion, thermal_sets = "glycerol", GLYCEROL, GLYCEROL_THERMAL_SETS


# ------------------------------------------------------------------------------------------- the substrates

_SILICA_REFERENCE = ThermalConstants(
    1.38,
    772.0,
    density=2200.0,
    name="reference",
    source="Heraeus Suprasil data sheet: k 1.38 W/(m K) at 20 °C, mean c_p 772 J/(kg K) over 0-100 °C, ρ 2.20 g/cm³ "
    "(Corning HPFS 7980: 1.38, 770, 2.20)",
)
FUSED_SILICA_THERMAL_SETS = _sets(
    _SILICA_REFERENCE,
    _paper(
        "zograf2017", "Zograf et al., Nano Lett. 17, 2945 (2017), Methods: k only", _SILICA_REFERENCE, conductivity=0.8
    ),
    _paper(
        "setoura2013", "Setoura et al., ACS Nano 7, 7874 (2013), Table S1: k only", _SILICA_REFERENCE, conductivity=1.0
    ),
    _paper(
        "barella2021", "Barella et al., ACS Nano 15, 2458 (2021), p. 14: k only", _SILICA_REFERENCE, conductivity=1.0
    ),
    _paper("russo2026", "Russo et al., arXiv:2605.00587 (2026): k only", _SILICA_REFERENCE, conductivity=1.38),
    _paper(
        "panais2023",
        "Panais et al., J. Phys. Chem. Lett. 14, 5343 (2023)",
        _SILICA_REFERENCE,
        conductivity=1.4,
        volumetric=1.59e6,
    ),
)
"""Fused silica's thermal sets."""

# Powell, Ho & Liley, Thermal Conductivity of Selected Materials, NSRDS-NBS 8 (National Bureau of Standards, 1966),
# Table 14 (p. 72): the recommended k of high-purity clear fused quartz, in W/(cm K) (times 100 here); within 4%
# from 200 to 500 K, 8% at 50 and 900 K, 15% at 1400 K (p. 69). Measured on bulk specimens, its rise above about
# 700 K includes heat carried by radiation through the glass, which a source smaller than a micrometre does not see.
_POWELL_FUSED_T = np.array(
    [100.0, 150, 200, 250, 273, 300, 350, 400, 500, 600, 700, 800, 900, 1000, 1100, 1200, 1300, 1400]
)
_POWELL_FUSED_K = 100 * np.array(
    [0.0069, 0.0095, 0.0114, 0.0128, 0.0133, 0.0138, 0.0145, 0.0151, 0.0162, 0.0175, 0.0192, 0.0217, 0.0248,
     0.0287, 0.0336, 0.0400, 0.0482, 0.0620]
)  # fmt: skip


def fused_silica_thermal(T: float) -> ThermalConstants:
    """Fused silica at temperature T: k along NSRDS-8's fused quartz (the comments above), ρ and c_p held.

    The set ``"powell1966"`` of ``FusedSilica`` (at 300 K): k follows the local temperature in ``thermal.heat`` and
    ``thermal.transient``, interpolated linearly in the table; ρ and c_p are the reference set's at room
    temperature. Duh et al. 2020 (their ref. 43) took quartz's k(T) from this table: their Table 1's 1.29 W/(m K) is
    it at 255 K, and its 11.52 lies near 1700 K, beyond the table, where the curve is extrapolated.

    Parameters
    ----------
    T : float
        The temperature, in K (100-1400 K, the table).

    Returns
    -------
    ThermalConstants
        Fused silica at T, on the curve.
    """
    return ThermalConstants(
        float(np.interp(T, _POWELL_FUSED_T, _POWELL_FUSED_K)),
        _SILICA_REFERENCE.heat_capacity,
        density=_SILICA_REFERENCE.density,
        name="powell1966",
        source=f"at {T:g} K: k: Powell, Ho & Liley, NSRDS-NBS 8 (1966), Table 14, clear fused quartz (4% to 500 K, 8% "
        f"at 900 K); ρ, c_p: reference ({_SILICA_REFERENCE.source})",
        temperature=T,
        curve=fused_silica_thermal,
        limits=(float(_POWELL_FUSED_T[0]), float(_POWELL_FUSED_T[-1])),
    )


FUSED_SILICA_THERMAL_SETS["powell1966"] = fused_silica_thermal(300.0)


class FusedSilica(_Medium):
    """Fused silica (glass): Malitson's index at a wavelength, and its constants at room temperature.

    ``thermal="powell1966"`` gives k along NSRDS-8's curve in T instead (`fused_silica_thermal`).

    Parameters
    ----------
    wavelength : float, default 0.532
        The vacuum wavelength, in µm (0.21-6.7 µm).
    thermal : str, ThermalConstants or None, default "reference"
        A set of ``FUSED_SILICA_THERMAL_SETS``, a ThermalConstants, or None.
    permittivity : complex, optional
        Give a number to replace Malitson's.
    """

    label, dispersion, thermal_sets = "fused silica", FUSED_SILICA, FUSED_SILICA_THERMAL_SETS


_QUARTZ_REFERENCE = ThermalConstants(
    float(np.sqrt(11.7 * 6.5)),
    744.0,
    density=2649.0,
    name="reference",
    source="k: √(k∥ k⊥) of 11.7 and 6.5 W/(m K) along and across c at 293 K (Korth Kristalle); c_p: 744 J/(kg K), "
    "Korth (Crystran gives 710); ρ: Crystran",
)
QUARTZ_THERMAL_SETS = _sets(
    _QUARTZ_REFERENCE,
    _paper(
        "duh2020",
        "Duh et al., Nat. Commun. 11, 4101 (2020), Table 1: ρ and c_p",
        _QUARTZ_REFERENCE,
        heat_capacity=739.0,
        density=2648.0,
    ),
)
"""Crystalline quartz's thermal sets."""


class Quartz(_Medium):
    """Crystalline (α) quartz: Ghosh's ordinary index at a wavelength; isotropic √(k∥ k⊥) for its conductivity;
    Bechmann's stiffness, piezoelectric and dielectric constants, turned by `rotation`
    (`piezoelectric.quartz_mechanics`).

    For heat spreading from a source on a face cut across the c axis, a half-space of √(k∥ k⊥) has the same steady
    response as the crystal; the anisotropy of the index and of the conductivity is not modelled, and `rotation`
    turns only the mechanical and electrical constants (ST-X: ``rotation=rotated_y_cut(42.75)``).

    Parameters
    ----------
    wavelength : float, default 0.532
        The vacuum wavelength, in µm (0.198-2.05 µm).
    thermal : str, ThermalConstants or None, default "reference"
        A set of ``QUARTZ_THERMAL_SETS``, a ThermalConstants, or None.
    permittivity : complex, optional
        Give a number to replace Ghosh's.
    rotation : array_like of float, shape (3, 3), optional
        Crystal axes to simulation axes; default the crystal's.
    """

    label, dispersion, thermal_sets = "quartz", QUARTZ_ORDINARY, QUARTZ_THERMAL_SETS

    def __init__(
        self,
        wavelength: float = 0.532,
        thermal: ThermalConstants | str | None = "reference",
        permittivity: complex | None = None,
        rotation: ArrayLike | None = None,
    ) -> None:
        from .piezoelectric import quartz_mechanics

        tensors, constants = quartz_mechanics(rotation)
        self._build(wavelength, thermal, permittivity, extra=tuple(constants), **tensors)


_SAPPHIRE_REFERENCE = ThermalConstants(
    float(np.sqrt(35.1 * 33.0)),
    779.0,
    density=3980.0,
    name="reference",
    source="k: √(k∥ k⊥) of 35.1 and 33.0 W/(m K) along and across c at 300 K (Alkor and Korth data sheets; others "
    "give 23-42); c_p: Ditmars et al., J. Res. NBS 87, 159 (1982), SRM 720, 300 K; ρ: Alkor, NIST SCD Z00625",
)
SAPPHIRE_THERMAL_SETS = _sets(
    _SAPPHIRE_REFERENCE,
    _paper(
        "setoura2013",
        "Setoura et al., ACS Nano 7, 7874 (2013), Table S1: k only",
        _SAPPHIRE_REFERENCE,
        conductivity=42.0,
    ),
    _paper(
        "rouxel2020",
        "Rouxel et al., J. Phys. Chem. C 124, 15625 (2020)",
        _SAPPHIRE_REFERENCE,
        conductivity=25.0,
        volumetric=3.1e6,
    ),
    _paper(
        "panais2023",
        "Panais et al., J. Phys. Chem. Lett. 14, 5343 (2023): k only",
        _SAPPHIRE_REFERENCE,
        conductivity=25.0,
    ),
    _paper(
        "barella2021",
        'Barella et al., ACS Nano 15, 2458 (2021), p. 15 ("~20"): k only',
        _SAPPHIRE_REFERENCE,
        conductivity=20.0,
    ),
)
"""Sapphire's thermal sets."""


class Sapphire(_Medium):
    """Sapphire: Malitson & Dodge's ordinary index at a wavelength; isotropic √(k∥ k⊥) for its conductivity.

    Parameters
    ----------
    wavelength : float, default 0.532
        The vacuum wavelength, in µm (0.20-5.0 µm).
    thermal : str, ThermalConstants or None, default "reference"
        A set of ``SAPPHIRE_THERMAL_SETS``, a ThermalConstants, or None.
    permittivity : complex, optional
        Give a number to replace Malitson & Dodge's.
    """

    label, dispersion, thermal_sets = "sapphire", SAPPHIRE_ORDINARY, SAPPHIRE_THERMAL_SETS


_CAF2_REFERENCE = ThermalConstants(
    9.71,
    854.0,
    density=3180.0,
    name="reference",
    source="Crystran data sheet: k 9.71 W/(m K) (Ballard et al., Rev. Sci. Instrum. 21, 905 (1950)), c_p 854 J/(kg K), "
    "ρ 3.18 g/cm³",
)
CALCIUM_FLUORIDE_THERMAL_SETS = _sets(
    _CAF2_REFERENCE,
    _paper(
        "setoura2013", "Setoura et al., ACS Nano 7, 7874 (2013), Table S1: k only", _CAF2_REFERENCE, conductivity=9.72
    ),
)
"""CaF₂'s thermal sets."""


class CalciumFluoride(_Medium):
    """CaF₂: Malitson's index at a wavelength, and its constants at room temperature.

    Parameters
    ----------
    wavelength : float, default 0.532
        The vacuum wavelength, in µm (0.23-9.7 µm).
    thermal : str, ThermalConstants or None, default "reference"
        A set of ``CALCIUM_FLUORIDE_THERMAL_SETS``, a ThermalConstants, or None.
    permittivity : complex, optional
        Give a number to replace Malitson's.
    """

    label, dispersion, thermal_sets = "CaF₂", CALCIUM_FLUORIDE, CALCIUM_FLUORIDE_THERMAL_SETS


_NITRIDE_REFERENCE = ThermalConstants(
    3.0,
    800.0,
    density=3000.0,
    name="reference",
    source="Ftouni et al., PRB 92, 125439 (2015): LPCVD films 50-100 nm at 300 K, k 3 W/(m K) in plane (2.5 for 50 nm "
    "low-stress), c 0.8 J/(g K) (Table I), ρ 3 g/cm³ (§II)",
)
SILICON_NITRIDE_THERMAL_SETS = _sets(
    _NITRIDE_REFERENCE,
    _paper(
        "kanellopulos2025",
        "Kanellopulos et al., Microsyst. Nanoeng. 11, 28 (2025), Fig. 2",
        _NITRIDE_REFERENCE,
        conductivity=3.0,
        heat_capacity=700.0,
        density=3000.0,
    ),
    _paper(
        "piller2020",
        "Piller et al., APL 117, 034101 (2020)",
        _NITRIDE_REFERENCE,
        conductivity=3.0,
        heat_capacity=700.0,
        density=3000.0,
    ),
    _paper(
        "fiedler2025",
        "Fiedler et al., ACS Photonics 12, 5668 (2025), Table S1",
        _NITRIDE_REFERENCE,
        conductivity=32.0,
        heat_capacity=700.0,
        density=3440.0,
    ),
    _paper(
        "panais2023",
        "Panais et al., J. Phys. Chem. Lett. 14, 5343 (2023), and Nanoscale 16, 12071 (2024)",
        _NITRIDE_REFERENCE,
        conductivity=1.0,
        volumetric=2.13e6,
    ),
)
"""Silicon nitride's thermal sets: amorphous LPCVD films, not the bulk ceramic (k 42-122 W/(m K))."""

SILICON_NITRIDE_EMISSIVITY = 0.05
"""The thermal emissivity of 50 nm SiN: Piller et al., APL 117, 034101 (2020), Supplementary Information, measured
over 1.4-20 µm; it grows with the thickness."""


class SiliconNitride(_Medium):
    """Amorphous silicon nitride films: Luke et al.'s LPCVD index at a wavelength, and the films' thermal constants.

    No mechanics: for a stressed film give ``Isotropic("SiN", ...)`` its E, ν and film stress, with the thermal set
    of this class (``SILICON_NITRIDE_THERMAL_SETS``).

    Parameters
    ----------
    wavelength : float, default 0.532
        The vacuum wavelength, in µm (0.31-5.5 µm).
    thermal : str, ThermalConstants or None, default "reference"
        A set of ``SILICON_NITRIDE_THERMAL_SETS``, a ThermalConstants, or None.
    permittivity : complex, optional
        Give a number to replace Luke et al.'s.
    """

    label, dispersion, thermal_sets = "SiN", SILICON_NITRIDE, SILICON_NITRIDE_THERMAL_SETS
    extra = (
        Constant(
            "thermal emissivity (50 nm)", SILICON_NITRIDE_EMISSIVITY, "", "Piller et al., APL 117, 034101 (2020), SI"
        ),
    )
