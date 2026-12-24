"""Electrode metals as isotropic solids, for the electrodes of piezoelectric devices (thin films on a resonator).

>>> from phofo_sim.materials import electrode_metal
>>> nb = electrode_metal("Nb")                    # E, ν, ρ of polycrystalline niobium at room temperature
>>> electrode_metal("Al", temperature="4K")       # the moduli extrapolated to 0-4 K

The moduli are those of bulk polycrystals; thin films differ, and each entry says by how much they are known to.
For a thin electrode on a resonator the mass matters more than the stiffness, and the density is good to 1-2 %
(but MoRe's: the films are Mo-Re 50/50 or 60/40, by weight or by atom, often not said; Katahara's Mo-29 at.% Re is
about 44 % Re by weight). An electrode is a region of the metal whose faces are
named ``electrode<anything>`` (physics/piezo); its permittivity here is 1, which does not matter inside a conductor::

    =====  ======  =====  ======  =====================================================================
    metal  E GPa   ν      ρ       film uncertainty and source
    =====  ======  =====  ======  =====================================================================
    Nb     105     0.40   8570    sputtered ±15 % (oxygen stiffens, fine grains soften); Kaye & Laby
    Al     70      0.35   2699    evaporated 15-30 % softer (45-75 GPa); Kaye & Laby
    Au     78      0.44   19320   evaporated about 60 GPa; Kaye & Laby
    Ti     116     0.32   4540    ±30 %; Kaye & Laby
    MoRe   341     0.30   13141   Mo-29 at.% Re single crystal (Katahara 1981), Voigt-Reuss-Hill; no film data
    =====  ======  =====  ======  =====================================================================

Each but MoRe has α(T) for a cooldown (``mechanics.Cooldown``): TPRC's recommended values (`metal_expansion`):
ΔL/L from 293 to 4 K is -0.418 % for Al, -0.327 % Au, -0.147 % Nb, -0.153 % Ti (silicon: -0.022 %).

At 4 K: Nb 113 GPa (Simmons & Wang's 4.2 K constants, Voigt-Reuss-Hill; +7 % as Collin et al. find), Al 78 GPa
(Kamm & Alers, 0 K extrapolated), Au 85 GPa, Ti 131 GPa; ν and ρ as at room temperature.
"""

from __future__ import annotations

from typing import TYPE_CHECKING, NamedTuple

import numpy as np

from .base import Isotropic
from .expansion import expansion_from_strain, sampled_strain, tprc_fit

if TYPE_CHECKING:
    from collections.abc import Callable, Sequence
    from typing import Any

    from numpy.typing import ArrayLike, NDArray

KAYE_LABY = (
    "Kaye & Laby, Tables of Physical and Chemical Constants, §2.2.2 'Elasticities of metals and alloys', 20 °C "
    "(NPL; web.archive.org snapshot of kayelaby.npl.co.uk, 2016)"
)
NIST_DENSITY = "NIST XCOM Table 1 (physics.nist.gov/PhysRefData/XrayMassCoef/tab1.html)"


class ElectrodeMetal(NamedTuple):
    """The constants of one electrode metal (a tuple in this order, as `ELECTRODE_METALS` held them before)."""

    room: float
    """Young's modulus E at 20 °C, Pa."""
    cold: float
    """E at 0-4 K, Pa."""
    poisson_ratio: float
    """ν."""
    density: float
    """ρ, kg/m³."""
    source: str
    """Of the moduli."""
    density_source: str
    """Of the density."""


ELECTRODE_METALS = {
    "Nb": ElectrodeMetal(105e9, 113e9, 0.40, 8570.0, KAYE_LABY + "; 4 K: Simmons & Wang (1971) c_ij, Voigt-Reuss-Hill",
                         NIST_DENSITY),
    "Al": ElectrodeMetal(70e9, 78e9, 0.35, 2699.0,
                         KAYE_LABY + "; 4 K: Kamm & Alers, JAP 35, 327 (1964), Voigt-Reuss-Hill", NIST_DENSITY),
    "Au": ElectrodeMetal(78e9, 85e9, 0.44, 19320.0, KAYE_LABY + "; 4 K: Neighbours & Alers, PR 111, 707 (1958)",
                         NIST_DENSITY),
    "Ti": ElectrodeMetal(116e9, 131e9, 0.32, 4540.0, KAYE_LABY + "; 4 K: Fisher & Renken, PR 135, A482 (1964)",
                         NIST_DENSITY),
    "MoRe": ElectrodeMetal(
        341e9, 341e9, 0.30, 13141.0,
        "Katahara, Manghnani & Devnani, JAP 52 (1981), doi 10.1063/1.329159, Table I: Mo-29 at.% Re at 25 °C, "
        "c11 458.0, c12 203.4 (from C' 127.3), c44 133.4 GPa, Voigt-Reuss-Hill; 4 K not measured (room value)",
        "Katahara et al. 1981, Table I (from Knapton's x-ray density curve)",
    ),
}  # fmt: skip


def electrode_metal(
    name: str,
    temperature: str = "room",
    youngs_modulus: float | None = None,
    film_stress: ArrayLike | Callable[[Any], Any] | None = None,
) -> Isotropic:
    """An electrode metal as an isotropic solid (module docstring).

    Parameters
    ----------
    name : {"Nb", "Al", "Au", "Ti", "MoRe"}
        The metal.
    temperature : {"room", "4K"}, default "room"
        The moduli at 20 °C or at 0-4 K.
    youngs_modulus : float, optional
        E in Pa, to replace the table's (a film's, or a sensitivity check).
    film_stress : float, array_like of 6 float, or callable, optional
        The stress of the film before release, in Pa (`Material`; `film_stress_voigt` for its forms).

    Returns
    -------
    Isotropic
        With E, ν, ρ, a relative permittivity of 1 and α(T) where known.

    Raises
    ------
    ValueError
        For another metal or temperature.
    """
    if name not in ELECTRODE_METALS:
        raise ValueError(f"name must be one of {sorted(ELECTRODE_METALS)}, not {name!r}.")
    if temperature not in ("room", "4K"):
        raise ValueError(f'temperature must be "room" or "4K", not {temperature!r}.')
    metal = ELECTRODE_METALS[name]
    E = youngs_modulus if youngs_modulus is not None else (metal.room if temperature == "room" else metal.cold)
    given = "given" if youngs_modulus is not None else metal.source
    return Isotropic(
        f"{name} (electrode, {temperature})",
        permittivity=1.0,
        E=E,
        nu=metal.poisson_ratio,
        rho=metal.density,
        source=f"E: {given}; ρ: {metal.density_source}" + (f"; α(T): {_TPRC}" if name in _EXPANSION_DATA else ""),
        film_stress=film_stress,
        dielectric=1.0,
        thermal_expansion=metal_expansion(name),
    )


# Thermal expansion, for a cooldown (mechanics.Cooldown): the recommended values of TPRC, Touloukian, Kirby, Taylor &
# Desai, Thermophysical Properties of Matter vol. 12, "Thermal Expansion: Metallic Elements and Alloys" (1975), as
# ΔL/L₂₉₃ in %: their tables below 100 K, their fits ("represented approximately by") above, each fit shifted to
# 0 at 293 K (Al's high fit gives +0.0015 % there). ±3 % (Nb ±5 % above 1200 K). Al below 293 K: NBS Monograph 29
# (Corruccini & Gniewek 1961), Table 2.1, every 10-20 K (mainly Altman, Rubin & Johnston 1954): -0.415 % at 0-20 K,
# as NIST's fit for 6061-T6 (-0.41545 %); TPRC's table has -0.418 % at 5 K, its fit 5-300 K -0.4224 % (1 % off its
# own table, so not used). Bulk polycrystals: a thin film has the bulk's α to within its texture (TPRC gives no film
# data); its grain structure and its stress set by deposition are another matter (mechanics.Cooldown).
_TPRC = "TPRC vol. 12 (Touloukian et al. 1975), recommended values, ±3 %"


class TprcExpansion(NamedTuple):
    """ΔL/L₂₉₃ of a metal as TPRC gives it: a table (T in K, ΔL/L in %) below its fits, and the fits."""

    temperatures: Sequence[float]
    percent: ArrayLike
    fits: list[tuple[float, float, Callable[[ArrayLike], NDArray[np.floating]]]]
    """(lowest T, highest T, ΔL/L₂₉₃ as a fraction: `tprc_fit`) of each fit."""


_EXPANSION_DATA = {
    # Monograph 29 Table 2.1, 10-293 K, 10⁵ (L₂₉₃ - L_T) / L₂₉₃ as -ΔL/L in 1e-3 %; TPRC 1R's fit 300-900 K (in T - 300).
    "Al": TprcExpansion(
        [10, 20, 30, 40, 50, 60, 70, 80, 90, 100, 120, 140, 160, 180, 200, 220, 240, 260, 273, 280, 293.15],
        -1e-3
        * np.array(
            [415, 415, 414, 413, 410, 405, 399, 391, 381, 370, 343, 312, 277, 240, 201, 160, 118, 75, 45, 30, 0]
        ),
        [(295.0, 900.0, tprc_fit([0.018, 2.364e-3, 4.164e-7, 8.270e-10], 300.0))],
    ),
    # 19R: the table to 50 K, the fits 100-293 K (in T - 100) and 293-1300 K (in T - 293).
    "Au": TprcExpansion(
        [2.0, 5.0, 25.0, 50.0],
        [-0.327, -0.327, -0.325, -0.311],
        [
            (100.0, 293.15, tprc_fit([-0.260, 1.167e-3, 1.347e-6, -2.117e-9], 100.0)),
            (295.0, 1300.0, tprc_fit([0.0, 1.451e-3, 1.213e-7, 1.681e-10], 293.0)),
        ],
    ),
    # 35R: the table to 50 K, the fits 100-293 K and 293-2300 K (here to 1500 K).
    "Nb": TprcExpansion(
        [5.0, 25.0, 50.0],
        [-0.147, -0.147, -0.144],
        [
            (100.0, 293.15, tprc_fit([-0.125, 5.164e-4, 9.858e-7, -1.525e-9], 100.0)),
            (295.0, 1500.0, tprc_fit([0.0, 7.265e-4, 1.026e-7, -1.032e-11], 293.0)),
        ],
    ),
    # 57R, polycrystalline: the table to 100 K, the fit 150-1156 K (in T); α-Ti up to its transition.
    "Ti": TprcExpansion(
        [5.0, 25.0, 50.0, 100.0],
        [-0.153, -0.153, -0.151, -0.136],
        [(150.0, 1150.0, tprc_fit([-0.198, 5.072e-4, 6.500e-7, -2.203e-10]))],
    ),
}


def metal_expansion(name: str) -> Callable[[NDArray[np.floating]], NDArray[np.floating]] | None:
    """α(T) of an electrode metal in 1/K, for a cooldown: TPRC's recommended values (module comment above).

    Parameters
    ----------
    name : {"Al", "Au", "Nb", "Ti", "MoRe"}
        The metal.

    Returns
    -------
    callable or None
        α(T) for an array of T in K (``expansion_from_strain``); None for MoRe (no data).
    """
    if name not in _EXPANSION_DATA:
        return None
    data = _EXPANSION_DATA[name]
    T, strain = sampled_strain((data.temperatures, np.array(data.percent, dtype=float) / 100), data.fits)
    return expansion_from_strain(T, strain, name)
