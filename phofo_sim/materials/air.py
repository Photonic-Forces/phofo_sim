"""Air: its index, and its thermal constants at 1 atm against temperature."""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from .base import Constant, Material, ThermalConstants, thermal_set

if TYPE_CHECKING:
    pass

# Air's k along Lemmon & Jacobsen, Int. J. Thermophys. 25, 21 (2004): the dilute gas, Eq. 5 with η0 of Eq. 2 (the
# collision integral of Table II; σ = 0.360 nm, ε/k = 103.3 K, M = 28.9586 g/mol, Tc = 132.6312 K of Table I;
# N1-N3 and t2, t3 of Table IV), plus the first two residual terms of Eq. 6 (N4, N5 of Table IV) at the ideal-gas
# density of 1 atm, ρc = 10.4477 mol/dm³ (below 0.2% from 250 K up). 26.35 mW/(m K) at 300 K and zero density,
# their Table V's check value.
_LEMMON_OMEGA = (0.431, -0.4623, 0.08406, 0.005341, -0.00331)
_LEMMON_AIR = dict(sigma=0.360, epsilon=103.3, molar_mass=28.9586, critical_T=132.6312, critical_density=10.4477)
_LEMMON_DILUTE = (1.308, 1.405, -1.1, -1.036, -0.3)  # N1; N2, t2; N3, t3
_LEMMON_RESIDUAL = ((8.743, 0.1, 1), (14.76, 0.0, 2))  # (N, t, d) of i = 4, 5; l = 0
_LEMMON_LIMITS = (100.0, 2000.0)  # K: their fit's data reach about 1000 K for air; uncertainty 5% (their §5)


def air_conductivity(T: float) -> float:
    """Air's thermal conductivity at 1 atm along Lemmon & Jacobsen 2004 (the comments above), in W/(m K).

    Parameters
    ----------
    T : float
        The temperature, in K.

    Returns
    -------
    float
        The conductivity, in W/(m K): 0.0264 at 300 K, 0.0399 at 500 K, 0.0677 at 1000 K.
    """
    p = _LEMMON_AIR
    reduced = np.log(T / p["epsilon"])
    omega = np.exp(sum(b * reduced**i for i, b in enumerate(_LEMMON_OMEGA)))
    viscosity = 0.0266958 * np.sqrt(p["molar_mass"] * T) / (p["sigma"] ** 2 * omega)  # µPa s
    tau = p["critical_T"] / T
    n1, n2, t2, n3, t3 = _LEMMON_DILUTE
    dilute = n1 * viscosity + n2 * tau**t2 + n3 * tau**t3
    delta = 101325.0 / (8.314462618 * T) / 1e3 / p["critical_density"]
    residual = sum(n * tau**t * delta**d for n, t, d in _LEMMON_RESIDUAL)
    return float(dilute + residual) / 1e3


# Air's c_p as the ideal-gas mixture of N2, O2 and Ar, with the mole fractions 0.7812, 0.2096 and 0.0092 of
# Lemmon et al.'s dry air (J. Phys. Chem. Ref. Data 29, 331 (2000)), whose molar mass is Lemmon & Jacobsen's
# 28.9586 g/mol. Each gas's c_p is the Shomate equation of the NIST Chemistry WebBook (Chase, NIST-JANAF
# Thermochemical Tables, J. Phys. Chem. Ref. Data Monograph 9 (1998)): c_p = A + B t + C t² + D t³ + E / t² in
# J/(mol K), t = T / 1000 K, the coefficients (A, B, C, D, E) by range up to the temperature given. Ar's c_p is
# 20.786 J/(mol K) throughout. At 1 atm the real gas's c_p lies within about 0.2% of the ideal gas's from 250 K up.
_SHOMATE = {
    "N2": (
        (500.0, (28.98641, 1.853978, -9.647459, 16.63537, 0.000117)),
        (2000.0, (19.50583, 19.88705, -8.598535, 1.369784, 0.527601)),
    ),
    "O2": (
        (700.0, (31.32234, -20.23531, 57.86644, -36.50624, -0.007374)),
        (2000.0, (30.03235, 8.772972, -3.988133, 0.788313, -0.741599)),
    ),
}
_AIR_FRACTIONS = {"N2": 0.7812, "O2": 0.2096}
_ARGON_FRACTION, _ARGON_CP = 0.0092, 20.786
_AIR_MOLAR_MASS = 0.0289586  # kg/mol
_GAS_CONSTANT = 8.314462618  # J/(mol K)
_ATMOSPHERE = 101325.0  # Pa


def _shomate(ranges: tuple, T: float) -> float:
    """A gas's c_p at T, in J/(mol K), from its Shomate ranges."""
    for top, (a, b, c, d, e) in ranges:
        if T <= top:
            break
    t = T / 1000
    return a + b * t + c * t**2 + d * t**3 + e / t**2


def air_heat_capacity(T: float) -> float:
    """Air's specific heat at constant pressure, as the ideal-gas mixture of N2, O2 and Ar (the comments above).

    Parameters
    ----------
    T : float
        The temperature, in K (100-2000 K).

    Returns
    -------
    float
        c_p, in J/(kg K): 1005 at 300 K, 1030 at 500 K, 1141 at 1000 K.
    """
    molar = sum(x * _shomate(_SHOMATE[gas], T) for gas, x in _AIR_FRACTIONS.items()) + _ARGON_FRACTION * _ARGON_CP
    return float(molar / _AIR_MOLAR_MASS)


def air_density(T: float) -> float:
    """Air's density at 1 atm and temperature T as an ideal gas, in kg/m³ (1.204 at 293.15 K)."""
    return _ATMOSPHERE * _AIR_MOLAR_MASS / (_GAS_CONSTANT * T)


_T_AIR = 293.15
_AIR_SOURCES = (
    "k: Lemmon & Jacobsen, Int. J. Thermophys. 25, 21 (2004), Eqs. 2, 5, 6, Tables I, II, IV (5%); c_p: ideal-gas "
    "N2, O2 and Ar (Lemmon et al. 2000's dry air) along NIST-JANAF (Chase 1998, NIST WebBook Shomate fits); ρ: "
    "ideal gas at 1 atm"
)
AIR_THERMAL = ThermalConstants(
    air_conductivity(_T_AIR),
    air_heat_capacity(_T_AIR),
    density=air_density(_T_AIR),
    name="air_1atm_293K",
    source=f"air at 1 atm and 293.15 K: {_AIR_SOURCES}",
)


def air_thermal(T: float) -> ThermalConstants:
    """Air at 1 atm and temperature T: k along Lemmon & Jacobsen 2004, c_p along NIST-JANAF, ρ ideal gas.

    The set ``"lemmon2004"`` of ``Air`` (at 300 K): its k, c_p and ρ follow the local temperature in ``thermal.heat``
    and ``thermal.transient``. Duh et al. 2020 (their ref. 42) took air's k(T) from this paper: their Table 1's
    0.026-0.094 W/(m K) is this curve from 295 to 1548 K.

    Parameters
    ----------
    T : float
        The temperature, in K (100-2000 K).

    Returns
    -------
    ThermalConstants
        Air at T, on the curve.
    """
    return ThermalConstants(
        air_conductivity(T),
        air_heat_capacity(T),
        density=air_density(T),
        name="lemmon2004",
        source=f"at {T:g} K: {_AIR_SOURCES}",
        temperature=T,
        curve=air_thermal,
        limits=_LEMMON_LIMITS,
    )


AIR_THERMAL_SETS = {AIR_THERMAL.name: AIR_THERMAL, "lemmon2004": air_thermal(300.0)}
AIR_INDEX = 1.000268
"""Refractive index of air at 1550 nm and 101325 Pa, by Ciddor, Appl. Opt. 35, 1566 (1996): about 20 °C (dry air
there gives 1.000269, humid a little less); Ciddor's standard dry air at 15 °C and 450 ppm CO2 gives 1.000273."""
AIR_DIELECTRIC = 1.00059
AIR_DIELECTRIC_SOURCE = "dry air at 1 atm and 20 °C, low frequency (CRC Handbook of Chemistry and Physics)"


class Air(Material):
    """Air at atmospheric pressure, for a device that is simulated or measured in air (Ortiz et al. 2024).

    It has air's refractive index, and heat conduction through it. A device in a cryostat sits in ``Vacuum()``
    instead.

    Parameters
    ----------
    thermal : str, ThermalConstants or None, default "air_1atm_293K"
        ``"air_1atm_293K"`` (conducting air at 1 atm and 293.15 K: `air_thermal` there), ``"lemmon2004"`` (air at
        1 atm along its curve in T from 300 K: `air_thermal`), a ThermalConstants, or None (air that does not
        conduct heat).
    n : float, default 1.000268
        Refractive index. The default is that of Ciddor 1996 at 1550 nm and about 20 °C (`AIR_INDEX`); give 1.0
        for air that is vacuum to the light.

    Raises
    ------
    ValueError
        If `thermal` is none of these.
    """

    def __init__(self, thermal: ThermalConstants | str | None = "air_1atm_293K", n: float = AIR_INDEX) -> None:
        source = "Ciddor, Appl. Opt. 35, 1566 (1996): air at 1550 nm, about 20 °C" if n == AIR_INDEX else "given"
        super().__init__(
            "air",
            permittivity=n**2,
            constants=[
                Constant("refractive index n", n, "", source),
                Constant("dielectric constant (static)", AIR_DIELECTRIC, "", AIR_DIELECTRIC_SOURCE),
            ],
            thermal=thermal_set(thermal, AIR_THERMAL_SETS, "air"),
            dielectric=AIR_DIELECTRIC,
        )
