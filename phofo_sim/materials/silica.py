"""Silica (amorphous SiO2): fused silica, and a thermal or deposited oxide film.

>>> glass = FusedSilica(wavelength=0.532)         # its index and thermal constants
>>> oxide = thermal_oxide()                       # E, ν, ρ of fused silica; α(T) of a glass quenched from 1300 K

Amorphous SiO2 expands little and not the same from one glass to another: TPRC's recommended values depend on the
glass's water content and on the temperature it was quenched from (its fictive temperature), and below 200 K the
measurements spread by 2e-5 to 6e-5 in ΔL/L (NBS Monograph 29: "variable from sample to sample"). Against
silicon's contraction that is small: a thermal oxide grown at 950 °C and cooled to 3 K contracts about 3.5e-3
less than the silicon under it, which the choice of glass changes by a few %.

The glasses (`silica_expansion`), from TPRC vol. 13, Touloukian, Kirby, Taylor & Lee, "Thermal Expansion:
Nonmetallic Solids" (1977), Fig. and Table No. 76R, ΔL/L₂₉₃ "accurate to within ±3%", their fits
(cubic in T, in %, shifted to 0 at 293 K) in two ranges:

* ``"type II, 1300 K"`` (default): flame-fused, quenched from 1300 K, 80-1250 K: the glass
  nearest a thermal oxide grown near 1223 K;
* ``"type II, 1900 K"``: the same glass quenched from 1900 K, 80-1250 K;
* ``"SRM 739"``: NBS's reference fused silica (type I, quenched from 1400 K; Hahn & Kirby 1972), 80-1000 K.

Below 80 K none has recommended values: each is continued with the shape of Gibbons, J. Phys. Chem. Solids 11, 246
(1959) (TPRC Data Table 76, curve 36: Amersil vitreous silica, 5-300 K), ΔL/L(T) − ΔL/L(80 K) added to the glass's
value at 80 K (+5.7e-5 from 80 to 5 K).

The elastic constants are those of fused silica, Corning HPFS 7980: E = 72.7 GPa, ν = 0.16, ρ = 2201 kg/m³
(Corning's data sheet, as SPI Supplies and UQG Optics reproduce it; Corning's 2025 brochure rounds E to 73 GPa). A
thermal oxide's E differs by a few % with how it was grown.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from .base import GIVEN, Constant, ElasticConstants, ThermalConstants
from .dispersive import DispersiveSolid, named_sets, paper_set
from .expansion import expansion_from_strain, sampled_strain, tprc_fit
from .optical_data import FUSED_SILICA

if TYPE_CHECKING:
    from collections.abc import Callable
    from typing import Any

    from numpy.typing import ArrayLike, NDArray

SILICA_DENSITY = 2201.0
"""kg/m³: Corning HPFS 7980 data sheet (Heraeus Suprasil: 2.20 g/cm³)."""
SILICA_ELASTIC_SETS = named_sets(
    ElasticConstants(72.7e9, 0.16, "reference", "Corning HPFS 7980 fused silica data sheet (E 72.7 GPa, ν 0.16)")
)
"""Silica's elastic sets (module docstring)."""
OXIDE_DIELECTRIC = 3.9
"""The static relative permittivity of a thermal oxide (`OXIDE_DIELECTRIC_SOURCE`)."""
OXIDE_DIELECTRIC_SOURCE = (
    "thermal SiO2, low frequency: Sze & Ng, Physics of Semiconductor Devices, 3rd ed. (2007), appendix on SiO2"
)
_SILICA_REFERENCE = ThermalConstants(
    1.38,
    772.0,
    density=SILICA_DENSITY,
    name="reference",
    source="Heraeus Suprasil data sheet: k 1.38 W/(m K) at 20 °C, mean c_p 772 J/(kg K) over 0-100 °C (Corning "
    "HPFS 7980: 1.38, 770); ρ: Corning, 2.201 g/cm³ (Heraeus 2.20)",
)
FUSED_SILICA_THERMAL_SETS = named_sets(
    _SILICA_REFERENCE,
    paper_set(
        "zograf2017", "Zograf et al., Nano Lett. 17, 2945 (2017), Methods: k only", _SILICA_REFERENCE, conductivity=0.8
    ),
    paper_set(
        "setoura2013", "Setoura et al., ACS Nano 7, 7874 (2013), Table S1: k only", _SILICA_REFERENCE, conductivity=1.0
    ),
    paper_set(
        "barella2021", "Barella et al., ACS Nano 15, 2458 (2021), p. 14: k only", _SILICA_REFERENCE, conductivity=1.0
    ),
    paper_set("russo2026", "Russo et al., arXiv:2605.00587 (2026): k only", _SILICA_REFERENCE, conductivity=1.38),
    paper_set(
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


# TPRC 76R: (low range, its fit), (high range, its fit), each a cubic in T in %.
_GLASSES = {
    "type II, 1300 K": (
        (80.0, 293.15, [0.011, -2.303e-4, 9.968e-7, -1.181e-9]),
        (293.15, 1250.0, [-0.022, 8.728e-5, -3.200e-8, 2.347e-12]),
    ),
    "type II, 1900 K": (
        (80.0, 293.15, [0.022, -2.712e-4, 9.456e-7, -9.313e-10]),
        (293.15, 1250.0, [-0.014, 4.028e-5, 2.733e-8, -1.541e-11]),
    ),
    "SRM 739": (
        (80.0, 293.15, [0.008, -1.479e-4, 5.458e-7, -4.773e-10]),
        (293.15, 1000.0, [-0.015, 3.968e-5, 4.666e-8, -3.446e-11]),
    ),
}
# Gibbons 1959 (TPRC Data Table 76, curve 36), ΔL/L₂₉₃ in %, 5-80 K: the shape below 80 K.
_GIBBONS = (
    [5.0, 10.0, 20.0, 30.0, 40.0, 50.0, 60.0, 70.0, 80.0],
    [0.00784, 0.00771, 0.00706, 0.00628, 0.00539, 0.00456, 0.00373, 0.00289, 0.00211],
)


def silica_expansion(glass: str = "type II, 1300 K") -> Callable[[NDArray[np.floating]], NDArray[np.floating]]:
    """α(T) of amorphous SiO2 in 1/K, 5 K up to the end of the glass's data (module docstring).

    Parameters
    ----------
    glass : {"type II, 1300 K", "type II, 1900 K", "SRM 739"}, default "type II, 1300 K"
        The glass of TPRC's recommended values.

    Returns
    -------
    callable
        α(T) for an array of T in K (``expansion_from_strain``).

    Raises
    ------
    ValueError
        For another glass.
    """
    if glass not in _GLASSES:
        raise ValueError(f"glass must be one of {sorted(_GLASSES)}, not {glass!r}.")
    fits = [(low, high, tprc_fit(coefficients)) for low, high, coefficients in _GLASSES[glass]]
    low, _, first = fits[0]
    gibbons_T, gibbons = np.array(_GIBBONS[0][:-1]), np.array(_GIBBONS[1])
    below = first(np.array([low]))[0] + (gibbons[:-1] - gibbons[-1]) / 100  # Gibbons' shape, joined at 80 K
    T, strain = sampled_strain((gibbons_T, below), fits)
    return expansion_from_strain(T, strain, f"SiO2 ({glass})")


class FusedSilica(DispersiveSolid):
    """Fused silica (glass): Malitson's index at a wavelength, its thermal and elastic constants, and α(T).

    ``thermal="powell1966"`` gives k along NSRDS-8's curve in T instead (`fused_silica_thermal`). No photoelastic
    constants: for g0 with a moving glass region, leave it out of ``photoelastic_regions``.

    **What the data are of.** Bulk glass at room temperature, all of it. For a thermal or deposited oxide film take
    `thermal_oxide`, whose E differs from this by a few % with how it was grown.

    Parameters
    ----------
    wavelength : float, default 0.532
        The vacuum wavelength, in µm (0.21-6.7 µm).
    thermal : str, ThermalConstants or None, default "reference"
        A set of ``FUSED_SILICA_THERMAL_SETS``, a ThermalConstants, or None.
    permittivity : complex, optional
        Give a number to replace Malitson's.
    mechanics : str, ElasticConstants or None, default "reference"
        A set of ``SILICA_ELASTIC_SETS``, an ElasticConstants, or None: not a solid.
    film_stress : float, array_like of 6 float, or callable, optional
        The stress of a film before release, in Pa (`film_stress_voigt` for its forms).
    glass : str, default "SRM 739"
        The glass whose expansion it takes (`silica_expansion`): NBS's reference fused silica.
    """

    label, dispersion, thermal_sets = "fused silica", FUSED_SILICA, FUSED_SILICA_THERMAL_SETS
    elastic_sets = SILICA_ELASTIC_SETS
    static_dielectric = Constant("dielectric constant", OXIDE_DIELECTRIC, "", OXIDE_DIELECTRIC_SOURCE)

    def __init__(
        self,
        wavelength: float = 0.532,
        thermal: ThermalConstants | str | None = "reference",
        permittivity: complex | None = None,
        mechanics: ElasticConstants | str | None = "reference",
        film_stress: ArrayLike | Callable[[Any], Any] | None = None,
        glass: str = "SRM 739",
    ) -> None:
        self.glass = glass
        super().__init__(wavelength, thermal, permittivity, mechanics, film_stress)

    def _expansion(self) -> tuple[Callable, str]:
        source = f"TPRC vol. 13 Table 76R ({self.glass}), below 80 K Gibbons 1959"
        return silica_expansion(self.glass), source


def thermal_oxide(
    glass: str = "type II, 1300 K", name: str = "SiO2", dielectric: float = OXIDE_DIELECTRIC
) -> FusedSilica:
    """Silicon dioxide as a film for the mechanics and the optics at 1550 nm: a thermal or deposited oxide.

    `FusedSilica` at 1550 nm without its thermal constants (no heat flows in it), with the α(T) of a glass quenched
    near a thermal oxide's growth temperature.

    **What the data are of.** Bulk fused silica, but for the dielectric constant. No value here was measured on a film:
    a thermal oxide's E differs by a few % with how it was grown, a deposited oxide's by more, and its film stress is
    not set (``film_stress``).

    Parameters
    ----------
    glass : str, default "type II, 1300 K"
        The glass whose expansion it takes (`silica_expansion`).
    name : str, default "SiO2"
        A label.
    dielectric : float, default 3.9
        The static relative permittivity, for the electrostatics of piezoelectricity (`OXIDE_DIELECTRIC`).

    Returns
    -------
    FusedSilica
        E, ν and ρ of fused silica, n = 1.444 (fused silica at 1550 nm), the dielectric constant and α(T).
    """
    oxide = FusedSilica(1.55, thermal=None, permittivity=1.444**2, glass=glass)
    oxide.name = f"{name} ({glass})"
    oxide.cite("permittivity", "n = 1.444: fused silica at 1550 nm")
    if dielectric != OXIDE_DIELECTRIC:
        oxide.dielectric = dielectric
        row = next(i for i, c in enumerate(oxide.constants) if c.name == "dielectric constant")
        oxide.constants[row] = Constant("dielectric constant", dielectric, "", GIVEN)
    return oxide
