"""Crystalline silicon: refractive index (Frey 2006; Li 1980 above 300 K; Green 2008 below 1.1 µm, with its
absorption; Duh 2020's n(T) and k(T) at 561 nm), elastic constants (Hall 1967), density,
and the named photoelastic sets, and the thermal constants (Desai 1986, Middelmann 2015, Lyon 1977, Frey 2006,
Komma 2012, Li 1980, Casimir 1938),
each with its source. The checks of every coefficient are in phofo_sim/benchmarks/BENCHMARK_DATA.md,
section "Silicon material parameters"."""

from __future__ import annotations

from dataclasses import dataclass
from functools import partial
from typing import TYPE_CHECKING

import numpy as np

from ..messages import warn
from .base import GIVEN, Constant, Material, ThermalConstants
from .optical_data import SILICON_VISIBLE, OpticalData
from .tensors import cubic_voigt_matrix, proper_rotation, rotate_voigt, rotate_voigt_about_z

if TYPE_CHECKING:
    from collections.abc import Callable, Sequence
    from typing import Any

    from numpy.typing import ArrayLike, NDArray

# Refractive index: Frey et al., Proc. SPIE 6273, 62732J (2006), Table 5. A three-term Sellmeier model,
#     n²(λ, T) - 1 = Σ_i S_i(T) λ² / (λ² - λ_i(T)²),
# whose coefficients are 4th-order polynomials in T: S_i(T) = Σ_j S_ij T^j, λ_i(T) = Σ_j λ_ij T^j (λ in µm).
# Each row below is one coefficient, from the T⁰ term to the T⁴ term.
_FREY_S = np.array(
    [
        [10.4907, -2.08020e-04, 4.21694e-06, -5.82298e-09, 3.44688e-12],
        [-1346.61, 29.1664, -0.278724, 1.05939e-03, -1.35089e-06],
        [4.42827e07, -1.76213e06, -7.61575e04, 678.414, 103.243],
    ]
)
_FREY_LAMBDA = np.array(
    [
        [0.299713, -1.14234e-05, 1.67134e-07, -2.51049e-10, 2.32484e-14],
        [-3.51710e03, 42.3892, -0.357957, 1.17504e-03, -1.13212e-06],
        [1.71400e06, -1.44984e05, -6.90744e03, -39.3699, 23.5770],
    ]
)
_FREY_VALID_T = (20.0, 300.0)  # K: the range Frey measured
_FREY_VALID_WAVELENGTH = (1.1, 5.6)  # µm
# Refractive index above 300 K: Li, J. Phys. Chem. Ref. Data 9, 561 (1980), eq. (22), his fit to the measurements of
# silicon from 1.2 to 14 µm and 100 to 750 K,
#     n²(λ, T) = ε(T) + L(T) / λ² (A_0 + A_1 T + A_2 T²),    L(T) = exp(-3 ΔL(T) / L_293),
# with ε(T) a cubic in T and ΔL / L_293 the thermal expansion from 293 K (his cubic for 293-1600 K). The paper prints
# the constant of that cubic in percent (-0.071): as a fraction it is -0.071e-2, which makes ΔL zero at 293 K and
# gives his Table 1 (3.4799 at 1.5 µm and 293 K; 3.4953 with the constant as printed). He gives n to ±2e-3 and dn/dT
# to ±0.15e-4 1/K. The Frey fit cannot be continued instead: its λ_2 passes 1.55 µm at 319 K and at 601 K. Only the
# change of Li's fit with T is used, joined to the Frey fit at 300 K (silicon_refractive_index): at 1.55 µm and
# 300 K its n is 2.7e-3 below Frey's and its slope 3.5% above.
_LI_EPSILON = np.array([11.4445, 2.7739e-4, 1.7050e-6, -8.1347e-10])  # ε(T), from the T⁰ term to the T³ term
_LI_A = np.array([0.8948, 4.3977e-4, 7.3835e-8])  # A_0, A_1, A_2 (µm²)
_LI_EXPANSION = np.array([-0.071e-2, 1.887e-6, 1.934e-9, -4.544e-13])  # ΔL / L_293, from T⁰ to T³
_LI_VALID_T = 750.0  # K: the upper end of Li's fit
_LI_VALID_WAVELENGTH = 1.2  # µm: the lower end of Li's fit (its upper end, 14 µm, is beyond Frey's)
# Thermo-optic coefficient below 40 K: Komma, Schwarz, Hofmann, Heinert & Nawrodt, APL 101, 041905 (2012), 1550 nm,
# 5 to 300 K, given only as a plot. These are the eight points of the inset of their Fig. 4 (5 to 40 K, 1/K), read
# from the vector drawing of the figure in the PDF (7 December 2026): 1e-8 at 5 K as their text says (± 2e-8), and
# the same points in their Fig. 5 to 2%. At 40 K the point is the slope of the Frey fit to 0.2%; at 35 K it is 9%
# above that slope and at 30 K twice it: the slope of the fit is off near the lower end of its range (20 K), and
# negative between 20 and 28 K. Below 40 K both dn/dT and the index follow these points: the index is the fit's
# value at 40 K less the integral of dn/dT. That puts n at 20 K 7e-5 below the fit, inside the 1e-4 of Frey's
# absolute index. It also keeps the index away from a pole of the fit at 21.384 K, where λ_3(T) passes through
# zero: within 0.01 K of it the fit's n is off by up to 0.3 at 1.55 µm. From 40 K up the fit is smooth.
_KOMMA_T = np.array([5.0, 10.0, 15.0, 20.0, 25.0, 30.0, 35.0, 40.0])
_KOMMA_DN_DT = np.array([9.99e-9, 8.32e-8, 4.65e-7, 1.53e-6, 2.97e-6, 7.03e-6, 1.046e-5, 1.557e-5])


def silicon_refractive_index(wavelength: float = 1.55, T: float = 295.0) -> float:
    """Refractive index of silicon at a wavelength (µm) and temperature (K).

    From 40 K up, the fit of Frey et al. 2006. Below 40 K, the fit's value at 40 K less the integral of dn/dT as
    Komma et al., APL 101, 041905 (2012) measured it (`silicon_dn_dT`), so that the index and dn/dT agree: the slope
    of the fit itself is off near the lower end of its range (20 K). The index falls by 1.5e-4 from 40 to 20 K and
    by 6e-6 more below.

    Above 300 K, the fit's value at 300 K plus the rise of the fit of Li, J. Phys. Chem. Ref. Data 9, 561 (1980)
    (100-750 K, from 1.2 µm), multiplied by the ratio of the two fits' slopes at 300 K (0.966 at 1.55 µm) so that
    dn/dT is continuous there. The Frey fit has poles above 300 K (at 319 K for 1.55 µm). Above 750 K the index
    goes on with the slope at 750 K, and outside 1.1-5.6 µm the Frey fit is extrapolated, both with a warning.

    Parameters
    ----------
    wavelength : float, default 1.55
        The optical wavelength, in µm.
    T : float, default 295.0
        The temperature, in K.

    Returns
    -------
    float
        The refractive index n.

    Warns
    -----
    SimulationWarning
        If `T` is above 750 K, `wavelength` is outside 1.1-5.6 µm, or `T` is above 300 K with `wavelength` below
        1.2 µm: the value is extrapolated there.
    """
    hot = T > _FREY_VALID_T[1]
    beyond_li = T > _LI_VALID_T or (hot and wavelength < _LI_VALID_WAVELENGTH)
    if beyond_li or not _FREY_VALID_WAVELENGTH[0] <= wavelength <= _FREY_VALID_WAVELENGTH[1]:
        warn(
            f"Silicon refractive index at {wavelength} µm and {T} K is outside the range of its fits (Frey 2006: "
            f"to 300 K, 1.1-5.6 µm; above 300 K Li 1980: to 750 K, from 1.2 µm). The value is extrapolated and may "
            f"be off."
        )
    if hot:
        return _frey_index(wavelength, _FREY_VALID_T[1]) + _li_scale(wavelength) * _li_index_rise(wavelength, T)
    join = float(_KOMMA_T[-1])
    if T >= join:
        return _frey_index(wavelength, T)
    return _frey_index(wavelength, join) - _komma_scale(wavelength) * _komma_index_drop(T)


def _frey_slope(wavelength: float, T: float) -> float:
    """The slope dn/dT of the Frey 2006 fit at T, over ±0.5 K."""
    return _frey_index(wavelength, T + 0.5) - _frey_index(wavelength, T - 0.5)


def _komma_scale(wavelength: float) -> float:
    """What Komma's points (1550 nm) are multiplied by: the slope of the Frey fit at 40 K and this wavelength over
    Komma's point at 40 K, so that dn/dT is continuous there and has Frey's dependence on the wavelength."""
    return _frey_slope(wavelength, float(_KOMMA_T[-1])) / _KOMMA_DN_DT[-1]


def _komma_dn_dT(T: float) -> float:
    """Komma's dn/dT at 1550 nm below 40 K: log-log between the points, the value at 5 K below 5 K."""
    return float(np.exp(np.interp(np.log(max(T, _KOMMA_T[0])), np.log(_KOMMA_T), np.log(_KOMMA_DN_DT))))


def _komma_index_drop(T: float) -> float:
    """n(40 K) - n(T) at 1550 nm for T below 40 K: the integral of `_komma_dn_dT` from T to 40 K, exact for its
    power laws between the points."""
    drop = _KOMMA_DN_DT[0] * max(_KOMMA_T[0] - T, 0.0)
    T = max(T, _KOMMA_T[0])
    for t0, t1, d0, d1 in zip(_KOMMA_T[:-1], _KOMMA_T[1:], _KOMMA_DN_DT[:-1], _KOMMA_DN_DT[1:], strict=True):
        if T < t1:
            power = np.log(d1 / d0) / np.log(t1 / t0) + 1
            drop += d0 * t0 / power * ((t1 / t0) ** power - (max(T, t0) / t0) ** power)
    return float(drop)


def _li_index(wavelength: float, T: float) -> float:
    """The fit of Li 1980 for silicon itself (his eq. 22, with the expansion of 293-1600 K)."""
    powers_of_T = T ** np.arange(4)
    lattice = np.exp(-3 * (_LI_EXPANSION @ powers_of_T))  # L(T)
    return float(np.sqrt(_LI_EPSILON @ powers_of_T + lattice / wavelength**2 * (_LI_A @ powers_of_T[:3])))


def _li_slope(wavelength: float, T: float) -> float:
    """The slope dn/dT of Li's fit at T, over ±0.5 K as for the Frey fit."""
    return _li_index(wavelength, T + 0.5) - _li_index(wavelength, T - 0.5)


def _li_scale(wavelength: float) -> float:
    """What the changes of Li's fit above 300 K are multiplied by: the slope of the Frey fit at 300 K and this
    wavelength over that of Li's, so that dn/dT is continuous there (0.966 at 1.55 µm, 0.935 at 1.2 µm, 1.023 at
    5.6 µm; Li gives his dn/dT to ±0.15e-4 1/K, 8% of it at 300 K)."""
    return _frey_slope(wavelength, _FREY_VALID_T[1]) / _li_slope(wavelength, _FREY_VALID_T[1])


def _li_index_rise(wavelength: float, T: float) -> float:
    """n(T) - n(300 K) of Li's fit for T above 300 K; above 750 K, the end of the fit, with its slope at 750 K
    (the slope of the fit itself falls from 700 K on, which silicon's does not)."""
    rise = _li_index(wavelength, min(T, _LI_VALID_T)) - _li_index(wavelength, _FREY_VALID_T[1])
    return rise + _li_slope(wavelength, _LI_VALID_T) * max(T - _LI_VALID_T, 0.0)


def _frey_index(wavelength: float, T: float) -> float:
    """The Frey 2006 fit itself, held at its 20 K value below 20 K, without the warning outside its range."""
    T = max(T, _FREY_VALID_T[0])
    powers_of_T = T ** np.arange(5)
    strengths = _FREY_S @ powers_of_T  # S_1, S_2, S_3 at this temperature
    resonance_wavelengths = _FREY_LAMBDA @ powers_of_T  # λ_1, λ_2, λ_3 in µm
    lam2 = wavelength**2
    n_squared = 1 + np.sum(strengths * lam2 / (lam2 - resonance_wavelengths**2))
    return float(np.sqrt(n_squared))


# Elastic constants: Hall, Phys. Rev. 161, 756 (1967), pure silicon, 4.2-310 K. Each constant follows a Wachtman
# fit, c(T) = c0 - B T exp(-T0 / T), fitted to Hall's data (BENCHMARK_DATA.md: the fit reproduces Hall's tables to
# 0.02 GPa). C' = (C11 - C12) / 2 is fitted instead of C12, as Hall plots it; then C12 = C11 - 2 C'.
#                     c0 (GPa)  B (GPa/K)  T0 (K)
_HALL_WACHTMAN = {"C11": (167.54, 0.01670, 288.0), "C'": (51.31, 0.00670, 444.0), "C44": (80.24, 0.00700, 320.0)}
_HALL_VALID_T = (0.0, 310.0)


# n(T) and k(T) at 561 nm: Duh et al., Nat. Commun. 11, 4101 (2020), Methods, "Refractive index of silicon at
# elevated temperature", Eqs. 1-2: n(T) = a_n (T - 300) + n_n, k(T) = a_k exp(T / T_k), fitted to their ellipsometry
# (J. A. Woollam M-2000 DI with a heater) of a 150 nm crystalline silicon film on quartz, up to 700 K, and used by
# them from 300 to 1000 K; the forms are those of Hoyland & Sands, J. Appl. Phys. 99, 063516 (2006) (their ref. 41).
DUH_WAVELENGTH = 0.561  # µm
_DUH_A_N, _DUH_N_N, _DUH_A_K, _DUH_T_K = 2.88e-4, 3.98, 1.04e-2, 353.0  # 1/K, -, -, K
_DUH_MEASURED_T, _DUH_USED_T = 700.0, 1000.0  # K: the top of their ellipsometry, and of their use of the fits


def silicon_duh_index(T: float) -> complex:
    """The complex index n + ik of silicon at 561 nm and temperature T: Duh et al. 2020, Eqs. 1-2.

    n(T) = 2.88e-4 (T - 300) + 3.98 and k(T) = 1.04e-2 exp(T / 353 K), fitted to ellipsometry of a 150 nm
    crystalline film on quartz from 300 to 700 K, and used by Duh et al. to 1000 K. At 300 K it is 3.980 + 0.0243i,
    against Green 2008's 4.042 + 0.0256i for bulk silicon at 561 nm (`silicon_visible_permittivity`): the film's n
    is 1.5% lower. k grows by 3.1 times from 300 to 700 K: the absorption of a hot particle follows it, which is the
    photothermal feedback of their nanoblocks.

    Parameters
    ----------
    T : float
        The temperature, in K.

    Returns
    -------
    complex
        The index n + ik.

    Warns
    -----
    SimulationWarning
        If `T` is above 1000 K, or below 300 K: beyond where Duh et al. use the fits (they measured to 700 K).
    """
    if not 300.0 <= T <= _DUH_USED_T:
        warn(
            f"Duh 2020's n(T) and k(T) of silicon at {T} K: fitted from 300 to {_DUH_MEASURED_T:g} K and used by them "
            f"to {_DUH_USED_T:g} K. The value is extrapolated."
        )
    return complex(_DUH_A_N * (T - 300.0) + _DUH_N_N, _DUH_A_K * np.exp(T / _DUH_T_K))


def silicon_duh_permittivity(T: float) -> complex:
    """The permittivity (n + ik)² of silicon at 561 nm and temperature T, from Duh et al. 2020 (`silicon_duh_index`).

    Parameters
    ----------
    T : float
        The temperature, in K.

    Returns
    -------
    complex
        The relative permittivity.
    """
    return silicon_duh_index(T) ** 2


def silicon_visible_permittivity(wavelength: float, T: float = 300.0) -> complex:
    """The complex permittivity of crystalline silicon from 0.3 to 1.2 µm, with its absorption: Green 2008, 300 K.

    Green's self-consistent n and k of intrinsic silicon (Sol. Energ. Mat. Sol. Cells 92, 1305 (2008)), interpolated
    linearly in λ between his rows (every 10 nm; `optical_data.SILICON_VISIBLE`). At 1.1 µm his n is 3.5420 and
    Frey's fit 3.5449 at 300 K: `Silicon` takes Green below 1.1 µm and Frey from there. Aspnes & Studna 1983 (the
    other common table) give n 3.882 and k 0.0196 at 632.8 nm against Green's 3.874 and 0.0162: k differs by 20%,
    which is what σ_abs of a silicon particle off its resonances follows (BENCHMARK_DATA.md, "Materials for heat in
    time and nanoparticles").

    Parameters
    ----------
    wavelength : float
        The vacuum wavelength, in µm.
    T : float, default 300.0
        The temperature, in K: the table is at 300 K, and the value is used as it is from 280 to 320 K.

    Returns
    -------
    complex
        The permittivity ε = (n + ik)².

    Warns
    -----
    SimulationWarning
        If `T` is outside 280-320 K: the table is at 300 K.
    """
    if not 280.0 <= T <= 320.0:
        warn(
            f"Silicon's visible permittivity at {T} K: Green 2008's table is at 300 K and is used as it is. Give "
            "Silicon a permittivity of its own for another temperature (k rises steeply with T in the visible)."
        )
    return SILICON_VISIBLE.permittivity(wavelength)


@dataclass(frozen=True)
class SiliconOptics(OpticalData):
    """Silicon's ε against the frequency at one temperature, as `Silicon` takes it.

    Green's table below 1.1 µm, with its absorption, and the fits for n from there.

    Parameters
    ----------
    T : float
        The temperature, in K.
    name : str, default "silicon"
        For messages.
    limits : (float, float)
        The vacuum wavelengths it holds for, in µm.
    """

    T: float
    name: str = "silicon"
    limits: tuple[float, float] = (SILICON_VISIBLE.limits[0], _FREY_VALID_WAVELENGTH[1])

    def real_axis(self, wavelength: float) -> tuple[complex, complex]:
        """The ε and ω ∂ε/∂ω at a real wavelength.

        Parameters
        ----------
        wavelength : float
            The vacuum wavelength, in µm.

        Returns
        -------
        tuple of complex
            The ε and ω ∂ε/∂ω.

        Raises
        ------
        ValueError
            If the wavelength is outside `limits`.
        """
        low, high = self.limits
        if not low <= wavelength <= high:
            raise ValueError(f"Silicon's data run from {low:g} to {high:g} µm, and {wavelength:.4g} µm is outside.")
        if wavelength < _FREY_VALID_WAVELENGTH[0]:
            return silicon_visible_permittivity(wavelength, self.T), SILICON_VISIBLE.slope(wavelength)
        # a difference in ln λ, central but for the ends of the fit
        a, b = max(wavelength * (1 - 1e-4), _FREY_VALID_WAVELENGTH[0]), min(wavelength * (1 + 1e-4), high)
        n, n_a, n_b = (silicon_refractive_index(w, self.T) for w in (wavelength, a, b))
        return complex(n**2), complex(-(n_b**2 - n_a**2) / np.log(b / a))


def silicon_elastic_constants(T: float = 295.0) -> tuple[float, float, float]:
    """The elastic constants (C11, C12, C44) of pure silicon in Pa, from Hall 1967 (Wachtman fits, 0-310 K).

    These are the constants along the crystal axes. Above 310 K the fit is extrapolated, with a warning.

    Parameters
    ----------
    T : float, default 295.0
        The temperature, in K.

    Returns
    -------
    c11 : float
        C11, in Pa.
    c12 : float
        C12, in Pa.
    c44 : float
        C44, in Pa.

    Warns
    -----
    SimulationWarning
        If `T` is above 310 K: the fit is extrapolated there.
    """
    if T > _HALL_VALID_T[1]:
        warn(
            f"Silicon elastic constants at {T} K are outside the range of Hall 1967 (0-310 K). The Wachtman fit is "
            f"extrapolated; above room temperature it is only a rough guide."
        )

    def wachtman(c0, slope, T0):
        if T <= 0:
            return c0
        return c0 - slope * T * np.exp(-T0 / T)

    c11 = wachtman(*_HALL_WACHTMAN["C11"])
    c_prime = wachtman(*_HALL_WACHTMAN["C'"])
    c44 = wachtman(*_HALL_WACHTMAN["C44"])
    c12 = c11 - 2 * c_prime
    return c11 * 1e9, c12 * 1e9, c44 * 1e9


SILICON_DENSITY = 2329.0
"""Density of pure silicon in kg/m³ at 25 °C (Hall 1967: 2.3290 ± 0.0002 g/cm³)."""


@dataclass(frozen=True)
class PhotoelasticSet:
    """Photoelastic constants (p11, p12, p44) of a cubic crystal, with the conditions of their measurement.

    The photoelastic effect changes the inverse permittivity: Δ(1/ε) = p S, so Δε = -ε² p S. Measurements give
    Δε (Biegelsen reports q = -ε² p) at one wavelength, with the ε of that wavelength. Using p with a different ε
    rescales the effect by the ratio of the ε², so the ε of the measurement is recorded here too.

    Parameters
    ----------
    name : str
        The name of the set.
    p11 : float
        The photoelastic constant p11 (dimensionless).
    p12 : float
        The photoelastic constant p12 (dimensionless).
    p44 : float
        The photoelastic constant p44 (dimensionless).
    wavelength_um : float
        The wavelength of the measurement, in µm.
    permittivity_of_measurement : float
        The permittivity ε at that wavelength.
    source : str
        Where the values come from.
    """

    name: str
    p11: float
    p12: float
    p44: float
    wavelength_um: float
    permittivity_of_measurement: float
    source: str


PHOTOELASTIC_SETS = {
    s.name: s
    for s in [
        PhotoelasticSet(
            "biegelsen1974",
            -0.094,
            0.017,
            -0.051,
            3.39,
            11.758,
            "Biegelsen, PRL 32, 1196 (1974), Table I; the set used by Chan 2012",
        ),
        PhotoelasticSet(
            "biegelsen1975_1.15um",
            -0.101,
            0.0093,
            -0.051,
            1.152,
            12.468,
            "Biegelsen, PRB 12, 2427 (1975), Table I; p44 not measured there, taken from 1974",
        ),
        PhotoelasticSet(
            "biegelsen1975_1550",
            -0.098,
            0.013,
            -0.051,
            1.55,
            12.10,
            "Biegelsen 1975, Eq. 3 (dispersion fit) evaluated at 1550 nm; p44 from 1974",
        ),
        PhotoelasticSet(
            "1550_combined",
            -0.103,
            0.016,
            -0.050,
            1.55,
            12.10,
            "Dickmann et al., Sci. Rep. 13, 19455 (2023) for p11 - p12 and p44, with the hydrostatic part "
            "p11 + 2 p12 of Biegelsen's 1975 fit at 1550 nm",
        ),
    ]
}
"""The named photoelastic sets for silicon. See BENCHMARK_DATA.md, "Photoelastic constants: independent sources".

The default, "biegelsen1974", matches Chan 2012 and the group's earlier code. It is a placeholder until a sensitivity
run on the Chan 2012 cavity chooses the default.
"""


# ------------------------------------------------------------------------------------------- thermal constants
# Every thermal constant of silicon below comes from a measurement, as a function of temperature. silicon_thermal(T)
# collects them; BENCHMARK_DATA.md, "Silicon thermal constants", has the checks against the papers' tables.

SILICON_MOLAR_MASS = 28.0855e-3
"""kg/mol (standard atomic weight), to turn Desai's molar heat capacity into J/(kg K)."""

# Heat capacity: Desai, J. Phys. Chem. Ref. Data 15, 967 (1986), C_p in J/(mol K). Table 4, "Recommended
# low-temperature heat capacity of silicon", from 1 to 300 K, and above it the solid of Table 5, "Recommended
# high-temperature thermodynamic properties of silicon", every 50 K to 1000 K and every 100 K to the melting point
# (1687 K). The two tables have the same values at 298.15 and 300 K. Interpolated in log C_p against log T; between
# the 50 K steps above 300 K that is within 0.2% of the curve, and Desai gives the values to a few percent there.
_DESAI_T = np.array(
    [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 15, 20, 25, 30, 35, 40, 45, 50, 60, 70, 75, 80, 90, 100, 110, 120, 125, 130, 140]
    + [150, 160, 170, 175, 180, 190, 200, 210, 220, 225, 230, 240, 250, 260, 270, 273.15, 280, 290, 298.15, 300]
    + [350, 400, 450, 500, 550, 600, 650, 700, 750, 800, 850, 900, 950, 1000, 1100, 1200, 1300, 1400, 1500, 1600]
    + [1687]
)
_DESAI_CP = np.array(
    [7.740e-6, 6.192e-5, 2.092e-4, 4.937e-4, 9.665e-4, 0.001669, 0.002651, 0.003960, 0.005637, 0.007740, 0.03054]
    + [0.09456, 0.2385, 0.481, 0.810, 1.237, 1.710, 2.205, 3.230, 4.251, 4.765, 5.283, 6.293, 7.286, 8.285, 9.250]
    + [9.721, 10.186, 11.107, 11.955, 12.776, 13.556, 13.921, 14.286, 14.990, 15.642, 16.223, 16.761, 17.037]
    + [17.291, 17.778, 18.219, 18.625, 19.015, 19.133, 19.381, 19.738, 20.007, 20.066]
    + [21.324, 22.258, 23.000, 23.588, 24.047, 24.420, 24.748, 25.050, 25.334, 25.608, 25.865, 26.110, 26.344]
    + [26.569, 26.988, 27.360, 27.707, 28.045, 28.372, 28.674, 28.930]
)

# Thermal expansion, two measurements:
# Middelmann, Walkov, Bartl & Schödel, PRB 92, 174113 (2015), 7-293 K: Eq. (4) with the parameters of Table I
# (sample 2), three Einstein terms a_k (m/K), θ_k (K), and l0 (m); the fit gives their Table II to 1e-9 1/K.
# The fit is used from 18 K. Below, their uncertainty is larger than α (Table II, 1e-9 1/K: -2.0 ± 1.7 at 18.15 K,
# -0.1 ± 3.0 at 13.15 K, 0.0 ± 11.2 at 8.15 K; they write that the positive α reported there "cannot be validated"
# by their measurement), and three Einstein terms stay negative down to 0 K, where Lyon measured α > 0 below
# 17.8 K. There the default is Lyon's table and White's T³. The step at 18 K is 1.7e-9 1/K, their uncertainty.
_MIDDELMANN_A = np.array([-3.398e-08, 1.487e-07, 3.496e-08])
_MIDDELMANN_THETA = np.array([199.61, 612.00, 890.05])
_MIDDELMANN_L0 = 0.0348286997
_MIDDELMANN_USED_T = (18.0, 293.15)
# Lyon, Salinger, Swenson & White, J. Appl. Phys. 48, 865 (1977), Table II, the smoothed values of the present
# experiment (1e-8 1/K), 14-340 K, spaced so that α can be interpolated linearly; below 14 K their recommended
# α = 4.8e-13 T³ 1/K (White).
_LYON_T = np.array(
    [14, 16, 18, 20, 22, 24, 26, 28, 30, 35, 40, 45, 50, 55, 60, 65, 70, 72, 74, 76, 78, 80, 85, 90, 95, 100, 105]
    + [110, 115, 120, 130, 140, 150, 160, 170, 180, 190, 200, 210, 220, 230, 240, 250, 260, 270, 280, 283, 290]
    + [293.15, 300, 310, 320, 330, 340]
)
_LYON_ALPHA = 1e-8 * np.array(
    [0.133, 0.111, -0.014, -0.29, -0.76, -1.47, -2.44, -3.72, -5.29, -10.30, -16.39, -22.89, -29.27, -35.07]
    + [-39.99, -43.76, -46.24, -46.85, -47.25, -47.43, -47.40, -47.2, -45.7, -42.9, -39.0, -33.9, -27.9, -21.0]
    + [-13.8, -5.7, 11.9, 30.6, 49.7, 68.9, 87.7, 106.1, 123.8, 140.6, 156.5, 171.5, 185.5, 198.6, 210.8, 222.3]
    + [233.0, 243.2, 246.1, 252.7, 255.5, 261.6, 269.7, 277.2, 284.1, 290.9]
)

# Thermal conductivity of bulk silicon, W/(m K):
# From 50 K up, Glassbrenner & Slack, Phys. Rev. 134, A1058 (1964), Table I: smoothed values for high-purity single
# crystals, 50-1681 K, ±5% (a bar over the last digit, "rather uncertain", at 150 K), in W/(cm K) there, times 100
# here. They leave out the values below 50 K, where k depends on the size of the sample.
_GLASSBRENNER_T = np.array(
    [50, 60, 70, 80, 90, 100, 125, 150, 175, 200, 250, 300, 400, 500, 600, 700, 800, 900, 1000, 1100, 1200, 1300]
    + [1400, 1500, 1600, 1681]
)
_GLASSBRENNER_K = 100 * np.array(
    [26.0, 21.0, 17.0, 13.9, 11.4, 9.5, 6.0, 4.20, 3.25, 2.66, 1.95, 1.56, 1.05, 0.80, 0.64, 0.52, 0.43, 0.356, 0.310]
    + [0.280, 0.261, 0.248, 0.237, 0.227, 0.219, 0.216]
)
# Below 50 K, the "standard curve" for natural Si of Touloukian, Powell, Ho & Klemens, TPRC Data Series vol. 1
# (1970), as plotted (the + symbols) in Fig. 4 of Sparavigna, "Thermal Conductivity of the Crystalline Silicon",
# hal-01626126 (2017), from Ruf et al., Solid State Commun. 115, 243 (2000); digitized by C. Kersul (April 2025).
# Its last point (2649 at 50.22 K) is 2.4% above Glassbrenner & Slack there, so
# the curve is used to its point at 45.51 K and joined to their value at 50 K (_COLD_T): k is continuous at 50 K
# (it fell by 2.5% in a step there before 8 December 2026). Below 50 K a nanostructure's k is set by its size
# (casimir_length), and this curve only matters through Matthiessen's rule.
_TPRC_T = np.array(
    [3.01, 3.965, 5.022, 5.995, 7.017, 8.053, 9.063, 10.0, 11.03, 11.94, 12.92, 13.97, 15.12, 16.04, 18.05, 20.31]
    + [25.22, 30.1, 34.55, 40.44, 45.51, 50.22]
)
_TPRC_K = np.array(
    [100.0, 226.9, 431.1, 671.3, 978.1, 1304.0, 1701.0, 2031.0, 2371.0, 2769.0, 3162.0, 3532.0, 3775.0, 4125.0]
    + [4607.0, 4816.0, 5034.0, 4711.0, 4034.0, 3379.0, 3025.0, 2649.0]
)
# Below 3 K, the table TPRC printed of its curve: Ho, Powell & Liley, "Thermal Conductivity of the Elements", J.
# Phys. Chem. Ref. Data 1, 279 (1972), p. 394, high-purity Si, W/(cm K): 0.454 at 2 K and 0.0693 at 1 K, the lowest
# two entries above k(0) = 0, the one at 1 K marked "extrapolated". Below 300 K they call their values "merely
# typical". The digitized points above lie below this table: 28% at 3 K, 13% at 10 K, 2-4% from 18 K up (the table
# has 1.38 at 3 K, 23.3 at 10 K, 48.1 at 30 K). The two are joined as they are, so from 2 to 3.01 K the curve rises
# as T^1.9 where the table itself rises as T^2.7. The difference is not in the digitizing: the + symbols of
# Sparavigna's figure, measured again (7 December 2026), are the digitized points to the 5% they can be read to.
# They sit at the temperatures of this table (3, 4, 5, ... K) and are its values to 3% from 18 to 90 K, so the curve
# Ruf plotted is a table on the same grid with lower values below 18 K, probably the 1970 edition. Her figure
# stops at 0.7 W/(cm K), so it shows no point below 3 K.
_HO_T = np.array([1.0, 2.0])
_HO_K = 100 * np.array([0.0693, 0.454])
# The curve below 50 K: Ho's two entries, the digitized points below 50 K, and Glassbrenner & Slack's value at 50 K.
_COLD_T = np.concatenate([_HO_T, _TPRC_T[_TPRC_T < _GLASSBRENNER_T[0]], _GLASSBRENNER_T[:1]])
_COLD_K = np.concatenate([_HO_K, _TPRC_K[_TPRC_T < _GLASSBRENNER_T[0]], _GLASSBRENNER_K[:1]])
# The phonon speeds for Casimir's boundary limit: Hauer et al., PRA 99, 053803 (2019): c_l = 9148, c_t1 = 4679,
# c_t2 = 5857 m/s, averaged as <c⁻³>^(-1/3) (Debye).
_HAUER_SPEEDS = np.array([9148.0, 4679.0, 5857.0])
SILICON_PHONON_SPEED = float(np.mean(_HAUER_SPEEDS**-3.0) ** (-1 / 3))
"""The Debye average of Hauer 2019's three phonon speeds in silicon, m/s (5718 m/s)."""

EXPANSION_SOURCES = ("middelmann2015", "lyon1977")
# Above Lyon's table: Okada & Tokumaru, J. Appl. Phys. 56, 314 (1984), their empirical α from X-ray lattice
# parameters, 120-1500 K, the measured crystals within ±2e-7 1/K of it: α = (3.725 (1 - exp(-5.88e-3 (T - 124)))
# + 5.548e-4 T) 1e-6 1/K. It lies 4.1e-8 below Lyon at 340 K (1.4%, within its ±2e-7): that difference is added,
# so α is continuous there (1% at 1000 K).
_OKADA_FROM, _OKADA_TO = 340.0, 1500.0


def silicon_heat_capacity(T: float) -> float:
    """The heat capacity c_p of silicon in J/(kg K) at T (1-1687 K), from Desai 1986, Tables 4 and 5.

    Log-log interpolation of the tables: the low-temperature one to 300 K, the solid of the high-temperature one
    from there to the melting point (1687 K). Below 1 K the value at 1 K is kept and above 1687 K the solid's value
    there, both with a warning.

    Parameters
    ----------
    T : float
        The temperature, in K.

    Returns
    -------
    float
        The heat capacity per mass, in J/(kg K).

    Warns
    -----
    SimulationWarning
        If `T` is outside 1-1687 K.
    """
    if not _DESAI_T[0] <= T <= _DESAI_T[-1]:
        warn(
            f"Silicon heat capacity at {T} K is outside Desai's tables (1-1687 K, the solid): the value at the "
            "nearest end is used."
        )
    log_cp = np.interp(np.log(T), np.log(_DESAI_T), np.log(_DESAI_CP))  # held at the ends outside the tables
    return float(np.exp(log_cp) / SILICON_MOLAR_MASS)


def silicon_expansion(T: float, source: str = "middelmann2015") -> float:
    """The linear thermal expansion coefficient α of silicon in 1/K at T.

    Parameters
    ----------
    T : float
        The temperature, in K.
    source : {"middelmann2015", "lyon1977"}, default "middelmann2015"
        The measurement: ``"middelmann2015"`` (Middelmann et al. 2015, the fit of their Table I, used from 18 to
        293.15 K; above that Lyon 1977, as the two agree to 0.1% at room temperature, and below 18 K Lyon 1977
        too, as Middelmann's uncertainty is larger than α there) or ``"lyon1977"`` (Lyon et al. 1977, Table II,
        14-340 K, linear interpolation; below 14 K α = 4.8e-13 T³). The two differ by up to 5% between 25 and
        120 K: at 30 K Middelmann gives -5.58e-8 1/K, Lyon -5.29e-8. α is positive below 17.8 K, negative from
        there to 123 K and positive above. Above 340 K, for both: Okada & Tokumaru 1984 (to 1500 K), joined to
        Lyon at 340 K.

    Returns
    -------
    float
        The expansion coefficient α, in 1/K.

    Raises
    ------
    ValueError
        If `source` is not one of the two measurements.

    Warns
    -----
    SimulationWarning
        If `T` is above 1500 K, the measured range of Okada & Tokumaru 1984: the value is extrapolated there.
    """
    if source not in EXPANSION_SOURCES:
        raise ValueError(f"Unknown expansion source {source!r}: use one of {', '.join(EXPANSION_SOURCES)}.")
    if T > _OKADA_TO:
        warn(f"Silicon thermal expansion at {T} K is above the measured range (1500 K, Okada 1984): extrapolated.")
    if source == "middelmann2015" and _MIDDELMANN_USED_T[0] <= T <= _MIDDELMANN_USED_T[1]:
        x = _MIDDELMANN_THETA / T
        einstein = np.where(x < 700, x**2 * np.exp(-np.minimum(x, 700)) / np.expm1(-np.minimum(x, 700)) ** 2, 0.0)
        room = _MIDDELMANN_L0 + np.sum(_MIDDELMANN_A * _MIDDELMANN_THETA / np.expm1(_MIDDELMANN_THETA / 293.15))
        return float(np.sum(_MIDDELMANN_A * einstein) / room)
    if T < _LYON_T[0]:
        return 4.8e-13 * T**3
    if T > _OKADA_FROM:  # the linear extrapolation of Lyon's table gave 7.4e-6 at 1000 K, measured 4.3e-6
        return float(_okada_tokumaru(T) + _LYON_ALPHA[-1] - _okada_tokumaru(_OKADA_FROM))
    return float(np.interp(T, _LYON_T, _LYON_ALPHA))


def _okada_tokumaru(T: float) -> float:
    """α of silicon in 1/K from the empirical formula of Okada & Tokumaru 1984 (120-1500 K)."""
    return (3.725 * (1 - np.exp(-5.88e-3 * (T - 124))) + 5.548e-4 * T) * 1e-6


def silicon_dn_dT(T: float, wavelength: float = 1.55) -> float:
    """The thermo-optic coefficient dn/dT of silicon in 1/K.

    From 40 to 300 K, the slope of the Frey 2006 fit (over ±0.5 K). Above 300 K, the slope of the fit of Li, J.
    Phys. Chem. Ref. Data 9, 561 (1980), multiplied by the ratio of the two slopes at 300 K (0.966 at 1.55 µm) so
    that dn/dT is continuous there; above 750 K, the end of Li's fit, the value at 750 K is kept, with the warning
    of `silicon_refractive_index`. Below 40 K, the measurement of Komma et al., APL
    101, 041905 (2012) at 1550 nm: the points of their Fig. 4 at 5, 10, ... 40 K, interpolated in log dn/dT
    against log T, falling to 1e-8 1/K at 5 K. At 40 K Komma's point is the slope of the Frey fit to 0.2%; the
    points are scaled by the ratio of the two there, at the wavelength asked for, so that dn/dT is continuous and
    has Frey's dependence on the wavelength. Below 5 K the value at 5 K is kept: an upper bound, of the size of
    its uncertainty (2e-8 1/K). `silicon_refractive_index` is the integral of this below 40 K and above 300 K.

    Parameters
    ----------
    T : float
        The temperature, in K.
    wavelength : float, default 1.55
        The optical wavelength, in µm.

    Returns
    -------
    float
        The coefficient dn/dT, in 1/K.
    """
    silicon_refractive_index(wavelength, T)  # warns outside the range of the fits: at T itself, not at T + 0.5 K
    return _dn_dT(T, wavelength)


def _dn_dT(T: float, wavelength: float) -> float:
    """`silicon_dn_dT` without its warning."""
    if T > _FREY_VALID_T[1]:
        return _li_scale(wavelength) * _li_slope(wavelength, min(T, _LI_VALID_T))
    join = float(_KOMMA_T[-1])
    if T >= join:
        return _frey_slope(wavelength, T)
    return _komma_dn_dT(T) * _frey_slope(wavelength, join) / _KOMMA_DN_DT[-1]


def silicon_bulk_conductivity(T: float) -> float:
    """The thermal conductivity k of bulk silicon in W/(m K) at T, 1-1681 K.

    Log-log interpolation: Glassbrenner & Slack 1964 from 50 K up, the TPRC standard curve for natural Si below,
    and below 3 K the TPRC table of Ho, Powell & Liley 1972, whose value at 1 K is extrapolated (the tables, with
    their sources, are in silicon.py).

    Parameters
    ----------
    T : float
        The temperature, in K.

    Returns
    -------
    float
        The conductivity, in W/(m K).

    Raises
    ------
    ValueError
        If `T` is outside the range of the data, 1-1681 K.
    """
    if not _COLD_T[0] <= T <= _GLASSBRENNER_T[-1]:
        raise ValueError(f"No bulk conductivity of silicon at {T} K: the data cover {_COLD_T[0]:g}-1681 K.")
    table_t, table_k = (_GLASSBRENNER_T, _GLASSBRENNER_K) if T >= 50 else (_COLD_T, _COLD_K)
    return float(np.exp(np.interp(np.log(T), np.log(table_t), np.log(table_k))))


def casimir_length(width: float, thickness: float) -> float:
    """Casimir's boundary-limited phonon mean free path in a beam of rectangular cross section, 1.12 √(w d).

    From Casimir, Physica 5, 495 (1938).

    Parameters
    ----------
    width : float
        The width w of the beam, in µm.
    thickness : float
        The thickness d of the beam, in µm.

    Returns
    -------
    float
        The mean free path, in the units of `width` and `thickness` (µm).
    """
    return 1.12 * float(np.sqrt(width * thickness))


def silicon_conductivity(T: float, casimir_length: float | None = None, density: float = SILICON_DENSITY) -> float:
    """The thermal conductivity k of silicon in W/(m K) at T, in bulk or with boundary scattering.

    Bulk (`silicon_bulk_conductivity`) when `casimir_length` is None; else bulk and boundary scattering combined by
    Matthiessen's rule, 1/k = 1/k_bulk + 1/k_B, with k_B = C_v v Λ / 3 (C_v = ρ c_p from Desai, v =
    ``SILICON_PHONON_SPEED``, Λ = `casimir_length` in µm), as Hauer et al. 2019 and SI §6 of Jansen, Kersul &
    Verhagen 2026 estimate it.

    Parameters
    ----------
    T : float
        The temperature, in K.
    casimir_length : float, optional
        The boundary-limited phonon mean free path Λ of the structure, in µm.
    density : float, default 2329.0
        The density ρ in kg/m³, for C_v.

    Returns
    -------
    float
        The conductivity, in W/(m K).

    Notes
    -----
    The boundary term is gray: all of the heat capacity moves at the speed of sound over one length. That holds
    where silicon's heat capacity follows Debye's T³, below about 10 K. Above, k_B is an upper bound, and so is the
    k of a nanostructure: at 30 K Desai's c_p is 2.3 times the T³ of his table at 1 K, the rest in phonons slower
    than sound, and near room temperature the rule takes too little off the bulk value. At 295 K the bulk k is
    that of one mean free path of 3 k / (C_v v) = 50 nm in this picture, so a beam of 335 x 220 nm (Λ = 304 nm)
    keeps 86% of it. Ju & Goodson, Appl. Phys. Lett. 74, 3005 (1999), find the phonons that carry the heat at room
    temperature to have a mean free path near 300 nm (43 nm without dispersion), and k lower by up to 50% in
    films of order 100 nm. BENCHMARK_DATA.md, "Silicon thermal constants", has the numbers.
    """
    bulk = silicon_bulk_conductivity(T)
    if casimir_length is None:
        return bulk
    boundary = density * silicon_heat_capacity(T) * SILICON_PHONON_SPEED * casimir_length * 1e-6 / 3
    return 1 / (1 / bulk + 1 / boundary)


# ------------------------------------------------------------------- the thermal constants at many temperatures
# `ThermalCurve` (physics/thermal/curves.py) samples a curve at 801 temperatures each time a solution leaves the range
# it sampled, which a transient does again and again: one call of silicon_thermal each took 90 µs, most of a stepped
# run on Silicon(T=30) (11 of 13 s). _SiliconCurve.table works out the same values for all of them in one pass of
# numpy; each function below is its scalar namesake above for an array of T.


def _frey_indices(wavelength: float, T: NDArray[np.floating]) -> NDArray[np.floating]:
    """`_frey_index` at many T."""
    powers_of_T = np.maximum(T, _FREY_VALID_T[0]) ** np.arange(5)[:, None]
    strengths, resonance_wavelengths = _FREY_S @ powers_of_T, _FREY_LAMBDA @ powers_of_T
    lam2 = wavelength**2
    return np.sqrt(1 + np.sum(strengths * lam2 / (lam2 - resonance_wavelengths**2), axis=0))


def _li_indices(wavelength: float, T: NDArray[np.floating]) -> NDArray[np.floating]:
    """`_li_index` at many T."""
    powers_of_T = T ** np.arange(4)[:, None]
    lattice = np.exp(-3 * (_LI_EXPANSION @ powers_of_T))
    return np.sqrt(_LI_EPSILON @ powers_of_T + lattice / wavelength**2 * (_LI_A @ powers_of_T[:3]))


def _dn_dTs(T: NDArray[np.floating], wavelength: float) -> NDArray[np.floating]:
    """`_dn_dT` at many T."""
    hot, cold = T > _FREY_VALID_T[1], T < _KOMMA_T[-1]
    dn, frey = np.empty_like(T), ~hot & ~cold  # not the Frey fit above 300 K: its poles (319 K at 1.55 µm)
    dn[frey] = _frey_indices(wavelength, T[frey] + 0.5) - _frey_indices(wavelength, T[frey] - 0.5)
    if np.any(hot):
        warm = np.minimum(T[hot], _LI_VALID_T)
        dn[hot] = _li_scale(wavelength) * (_li_indices(wavelength, warm + 0.5) - _li_indices(wavelength, warm - 0.5))
    if np.any(cold):
        komma = np.exp(np.interp(np.log(np.maximum(T[cold], _KOMMA_T[0])), np.log(_KOMMA_T), np.log(_KOMMA_DN_DT)))
        dn[cold] = komma * _frey_slope(wavelength, float(_KOMMA_T[-1])) / _KOMMA_DN_DT[-1]
    return dn


def silicon_expansions(T: ArrayLike, source: str = "middelmann2015") -> NDArray[np.floating]:
    """`silicon_expansion` at many T in K, in 1/K: the same values, without its warning above 1500 K.

    Parameters
    ----------
    T : array_like of float
        The temperatures, in K.
    source : {"middelmann2015", "lyon1977"}, default "middelmann2015"
        The measurement below 340 K (`silicon_expansion`).

    Returns
    -------
    ndarray of float
        α at each temperature.
    """
    T = np.array(T, dtype=float, ndmin=1)
    alpha = np.interp(T, _LYON_T, _LYON_ALPHA)
    below, above = T < _LYON_T[0], T > _OKADA_FROM
    alpha[below] = 4.8e-13 * T[below] ** 3
    alpha[above] = _okada_tokumaru(T[above]) + _LYON_ALPHA[-1] - _okada_tokumaru(_OKADA_FROM)
    if source == "middelmann2015":
        middelmann = (_MIDDELMANN_USED_T[0] <= T) & (T <= _MIDDELMANN_USED_T[1])
        x = np.minimum(_MIDDELMANN_THETA[:, None] / T[middelmann], 700)
        einstein = np.where(x < 700, x**2 * np.exp(-x) / np.expm1(-x) ** 2, 0.0)
        room = _MIDDELMANN_L0 + np.sum(_MIDDELMANN_A * _MIDDELMANN_THETA / np.expm1(_MIDDELMANN_THETA / 293.15))
        alpha[middelmann] = np.sum(_MIDDELMANN_A[:, None] * einstein, axis=0) / room
    return alpha


@dataclass(frozen=True)
class _SiliconCurve:
    """The curve of `silicon_thermal`: the same call at another temperature, and at many at once (`table`)."""

    wavelength: float
    casimir_length: float | None
    expansion: str
    density: float
    thermo_optic: str

    def __call__(self, T: float) -> ThermalConstants:
        return silicon_thermal(T, self.wavelength, self.casimir_length, self.expansion, self.density, self.thermo_optic)

    def table(self, temperatures: ArrayLike) -> tuple[NDArray[np.floating], ...]:
        """k, c_p, α, dn/dT and the density (NaN: the material's) at many temperatures, as the calls give them.

        The values where a call would warn or raise (beyond 750 K for dn/dT and 1500 K for α, outside the
        conductivity's data, and every T at a wavelength outside Frey's fit) come from the calls themselves, with
        their warnings; the rest from one pass of numpy, the same to round-off (tests/test_materials.py).
        """
        T = np.array(temperatures, dtype=float, ndmin=1)
        loud = (T < _COLD_T[0]) | (T > _GLASSBRENNER_T[-1]) | (T > _OKADA_TO)
        if self.thermo_optic == "frey2006":  # as silicon_refractive_index warns; below 1.1 µm silicon_thermal does
            wavelength = self.wavelength
            outside = not _FREY_VALID_WAVELENGTH[0] <= wavelength <= _FREY_VALID_WAVELENGTH[1]
            loud |= outside | (T > _LI_VALID_T) | ((T > _FREY_VALID_T[1]) & (wavelength < _LI_VALID_WAVELENGTH))
        quiet = T[~loud]
        cp = np.exp(np.interp(np.log(quiet), np.log(_DESAI_T), np.log(_DESAI_CP))) / SILICON_MOLAR_MASS
        warm, log_T = quiet >= _GLASSBRENNER_T[0], np.log(quiet)
        k = np.exp(np.interp(log_T, np.log(_COLD_T), np.log(_COLD_K)))
        k[warm] = np.exp(np.interp(log_T[warm], np.log(_GLASSBRENNER_T), np.log(_GLASSBRENNER_K)))
        if self.casimir_length is not None:
            boundary = self.density * cp * SILICON_PHONON_SPEED * self.casimir_length * 1e-6 / 3
            k = 1 / (1 / k + 1 / boundary)
        dn = np.full_like(quiet, _DUH_A_N) if self.thermo_optic == "duh2020" else _dn_dTs(quiet, self.wavelength)
        columns = np.full((5, T.size), np.nan)  # the last, the density: the material's
        columns[:4, ~loud] = k, cp, silicon_expansions(quiet, self.expansion), dn
        for i in np.flatnonzero(loud):
            s = self(float(T[i]))
            columns[:, i] = s.conductivity, s.heat_capacity, s.expansion, s.dn_dT, np.nan
        return tuple(columns)


def silicon_thermal(
    T: float = 295.0,
    wavelength: float = 1.55,
    casimir_length: float | None = None,
    expansion: str = "middelmann2015",
    density: float | None = None,
    thermo_optic: str = "frey2006",
) -> ThermalConstants:
    """The thermal constants of silicon at T, from the measurements.

    They are k (`silicon_conductivity`), c_p (Desai 1986), α (`silicon_expansion`) and dn/dT (`silicon_dn_dT`).

    The result carries its curve (``ThermalConstants.curve``): the same call at another temperature, so that
    ``thermal.heat`` follows the measurements where the structure heats up, with the range of the conductivity
    data (1-1681 K, `silicon_bulk_conductivity`) as the curve's ``limits``.

    Parameters
    ----------
    T : float, default 295.0
        The temperature, in K.
    wavelength : float, default 1.55
        The optical wavelength for dn/dT, in µm.
    casimir_length : float, optional
        The boundary-limited phonon mean free path of a nanostructure, in µm: if given, k has its boundary limit.
    expansion : {"middelmann2015", "lyon1977"}, default "middelmann2015"
        The measurement of α (`silicon_expansion`).
    density : float, optional
        The density in kg/m³. It enters only k_B; default Hall's 2329.
    thermo_optic : {"frey2006", "duh2020"}, default "frey2006"
        Where dn/dT comes from: `silicon_dn_dT` (Frey 2006, Komma 2012, Li 1980: 1.1-5.6 µm), or Duh et al. 2020's
        slope at 561 nm, 2.88e-4 1/K at every T (`silicon_duh_index`; `wavelength` is then not used for it). Below
        1.1 µm ``"frey2006"`` is Frey's fit beyond its range: the value is kept, its source says "extrapolated".

    Returns
    -------
    ThermalConstants
        The constants at `T`, with the measurements they come from as their source.

    Raises
    ------
    ValueError
        If `thermo_optic` is neither of these.

    Warns
    -----
    SimulationWarning
        If `wavelength` is below 1.1 µm with ``"frey2006"``: dn/dT is extrapolated from Frey's 1.1-5.6 µm fit. And
        as `silicon_dn_dT` warns from 1.1 µm up.
    """
    if thermo_optic not in ("frey2006", "duh2020"):
        raise ValueError(f"Unknown thermo_optic {thermo_optic!r} for silicon: 'frey2006' or 'duh2020'.")
    density = SILICON_DENSITY if density is None else density
    where = "bulk" if casimir_length is None else f"Casimir length {casimir_length:.4g} µm"
    k_source = "Glassbrenner & Slack 1964" if T >= 50 else "the TPRC standard curve (Touloukian 1970)"
    if T < _TPRC_T[0]:
        k_source = "the TPRC table of Ho, Powell & Liley 1972"
    if casimir_length is not None:
        k_source += " with Casimir boundary scattering (Hauer 2019 speeds)"
    middelmann = expansion == "middelmann2015" and _MIDDELMANN_USED_T[0] <= T <= _MIDDELMANN_USED_T[1]
    alpha_source = "Middelmann 2015" if middelmann else "Lyon 1977"
    dn_source = "Frey 2006" if T >= _KOMMA_T[-1] else "Komma 2012"
    if T > _FREY_VALID_T[1]:
        dn_source = "Li 1980 joined to Frey 2006"
    if thermo_optic == "duh2020":
        dn_dT, dn_source = _DUH_A_N, "Duh 2020, Eq. 1"
        wavelength = DUH_WAVELENGTH
    elif wavelength < _FREY_VALID_WAVELENGTH[0]:
        # The index there is Green's table (`Silicon`), not these fits: what is extrapolated is dn/dT alone, so the
        # warning of `silicon_refractive_index` (through `silicon_dn_dT`) would name the wrong quantity.
        warn(
            f"Silicon's dn/dT at {wavelength:g} µm is extrapolated from Frey 2006's fit (1.1-5.6 µm): no measurement "
            "of dn/dT below 1.1 µm is built in but Duh 2020's at 561 nm (Silicon(wavelength=0.561, "
            "optics='duh2020')). The value may be off; it matters only for a thermo-optic shift."
        )
        dn_dT, dn_source = _dn_dT(T, wavelength), "extrapolated from Frey 2006's 1.1-5.6 µm fit"
    else:
        dn_dT = silicon_dn_dT(T, wavelength)
    curve = _SiliconCurve(wavelength, casimir_length, expansion, density, thermo_optic)
    return ThermalConstants(
        silicon_conductivity(T, casimir_length, density),
        silicon_heat_capacity(T),
        silicon_expansion(T, expansion),
        dn_dT,
        name=f"Si at {T:g} K ({where})",
        source=f"k: {k_source}; c_p: Desai 1986; α: {alpha_source}; dn/dT: {dn_source} at {wavelength:g} µm",
        temperature=T,
        curve=curve,
        limits=(float(_COLD_T[0]), float(_GLASSBRENNER_T[-1])),
    )


SILICON_DIELECTRIC = 11.7
"""Silicon's static relative permittivity at room temperature: the electrostatics of piezoelectricity around a
silicon device (not piezoelectric itself; centrosymmetric). About 11.5 near 4 K; the room-temperature value is used at
every temperature."""
IOFFE_SILICON = "Ioffe NSM archive, Si basic parameters (300 K); not checked against a primary source"


class Silicon(Material):
    """Crystalline silicon, with constants that depend on temperature and wavelength.

    Benchmarks should use the constants their paper used, not the temperature of the experiment: most papers
    simulate with room-temperature constants and measure in a cryostat.

    Parameters
    ----------
    T : float, default 295.0
        Temperature in kelvin (the default is room temperature).
    wavelength : float, default 1.55
        Optical wavelength in µm. Below 1.1 µm (the end of Frey's fit) ε is complex, from Green 2008 at 300 K
        (`silicon_visible_permittivity`); the dn/dT of the thermal constants is then Frey's fit extrapolated, with
        a warning (`silicon_thermal`).
    orientation : float, default 0.0
        Angle in degrees between the crystal [100] axis and the x axis of the simulation, as a rotation about z
        (the slab normal). 0: [100] along x. 45: [110] along x.
    photoelastic : str, default "biegelsen1974"
        Name of a set in ``PHOTOELASTIC_SETS`` (the default is Chan 2012's set).
    stiffness : {"hall1967"} or (float, float, float), default "hall1967"
        ``"hall1967"`` (temperature-dependent), or (C11, C12, C44) in Pa to use a paper's own values, for example
        ``(166e9, 64e9, 80e9)`` as in Chan 2012 and most of the group's models.
    permittivity : float or complex, optional
        Give a number to override the Frey 2006 value (for a benchmark that used another ε).
    density : float, optional
        Density in kg/m³. Default: 2329 (Hall 1967).
    film_stress : float, array_like of 6 float, or callable, optional
        The stress of the device layer before release, in Pa, tensile positive (`Material`; `film_stress_voigt`
        for its forms), e.g. -39e6 for a compressive SOI layer.
    thermal : str, ThermalConstants or None, default "auto"
        ``"auto"``: `silicon_thermal` at `T` from 250 K up, or at any `T` when `casimir_length` is given; below
        250 K without it None (no heat flow), since there a nanostructure's conductivity is set by its size. Or a
        ThermalConstants, or None. From 250 K up without `casimir_length` k is the bulk value, which is too high
        for a layer a few hundred nm thick, and with it k is still an upper bound (`silicon_conductivity`, Notes).
    casimir_length : float, optional
        The boundary-limited phonon mean free path of the structure in µm (``casimir_length(w, d)`` for a beam),
        for the conductivity of a cold nanostructure (`silicon_conductivity`).
    expansion : {"middelmann2015", "lyon1977"}, default "middelmann2015"
        The measurement of α (`silicon_expansion`).
    optics : {"auto", "duh2020"}, default "auto"
        ``"auto"``: ε from Frey 2006 from 1.1 µm up, Green 2008 below. ``"duh2020"``: at 561 nm only, ε(T) from Duh
        et al. 2020's fits (`silicon_duh_permittivity`), and their dn/dT in the thermal constants
        (``silicon_thermal(thermo_optic="duh2020")``). The fits start at 300 K: below it, as at the default `T` of
        295 K, the value is extrapolated, with a warning; give ``T=300`` or higher.
    rotation : array_like of float, shape (3, 3), optional
        Crystal axes to simulation axes (column j is crystal axis j), for a crystal turned otherwise than about z
        (a [110] along z): turns the stiffness and p. Instead of `orientation`, which must be 0 then.

    Raises
    ------
    ValueError
        If `thermal` is a name other than ``"auto"``; if `stiffness` is a name other than ``"hall1967"``; if
        `photoelastic` is not the name of a set in ``PHOTOELASTIC_SETS``; if `optics` is ``"duh2020"`` at a
        wavelength other than 561 nm, or another name; or if both `orientation` and `rotation` are given.

    Warns
    -----
    SimulationWarning
        If `T` is below 250 K: the photoelastic constants are room-temperature values. If `wavelength` is below
        1.1 µm: dn/dT is extrapolated (unless `thermal` is given or None), and outside 280-320 K Green's table is
        used as it is. If `optics` is ``"duh2020"`` with `T` outside 300-1000 K.
    """

    def __init__(
        self,
        T: float = 295.0,
        wavelength: float = 1.55,
        orientation: float = 0.0,
        photoelastic: str = "biegelsen1974",
        stiffness: str | Sequence[float] = "hall1967",
        permittivity: float | complex | None = None,
        density: float | None = None,
        film_stress: ArrayLike | Callable[[Any], Any] | None = None,
        thermal: ThermalConstants | str | None = "auto",
        casimir_length: float | None = None,
        expansion: str = "middelmann2015",
        optics: str = "auto",
        rotation: ArrayLike | None = None,
    ) -> None:
        if rotation is not None and orientation != 0:
            raise ValueError("Give the crystal's orientation (about z) or its rotation, not both.")
        if optics not in ("auto", "duh2020"):
            raise ValueError(f"Unknown optics {optics!r} for silicon: 'auto' or 'duh2020'.")
        if optics == "duh2020" and abs(wavelength - DUH_WAVELENGTH) > 1e-6:
            raise ValueError(
                f"Duh 2020's n(T) and k(T) are at {DUH_WAVELENGTH} µm only, not {wavelength} µm: give "
                f"Silicon(wavelength={DUH_WAVELENGTH}, optics='duh2020')."
            )
        thermo_optic = "duh2020" if optics == "duh2020" else "frey2006"
        if isinstance(thermal, str):
            if thermal != "auto":
                raise ValueError(
                    f"Unknown thermal {thermal!r} for silicon: 'auto', None or a ThermalConstants. The constants come "
                    f"from the measurements at T (silicon_thermal); a cold nanostructure needs casimir_length, e.g. "
                    f"Silicon(T=30, casimir_length=casimir_length(0.335, 0.220))."
                )
            if T >= 250 or casimir_length is not None:
                thermal = silicon_thermal(T, wavelength, casimir_length, expansion, density, thermo_optic)
            else:
                thermal = None
        self.temperature = T
        self.wavelength = wavelength
        self.orientation = orientation
        R = None if rotation is None else proper_rotation(rotation)
        constants = [
            Constant("temperature", T, "K", "given"),
            Constant("wavelength", wavelength, "µm", "given"),
            Constant("orientation of [100] from x", orientation, "degrees", "given")
            if R is None
            else Constant("rotation (crystal axes as columns)", str(np.round(R, 4).tolist()), "", "given"),
        ]

        # optics
        optical_data = SiliconOptics(T) if permittivity is None and optics == "auto" else None
        if permittivity is None and optics == "duh2020":
            permittivity = silicon_duh_permittivity(T)
            constants.append(
                Constant(
                    "permittivity",
                    complex(round(permittivity.real, 4), round(permittivity.imag, 5)),
                    "",
                    "Duh et al., Nat. Commun. 11, 4101 (2020), Eqs. 1-2 at T "
                    "(ellipsometry of a 150 nm film, 300-700 K)",
                )
            )
        elif permittivity is None and wavelength < _FREY_VALID_WAVELENGTH[0]:
            permittivity = silicon_visible_permittivity(wavelength, T)
            constants.append(
                Constant(
                    "permittivity",
                    complex(round(permittivity.real, 4), round(permittivity.imag, 5)),
                    "",
                    f"{SILICON_VISIBLE.source}: n and k interpolated in λ",
                )
            )
        elif permittivity is None:
            n = silicon_refractive_index(wavelength, T)
            permittivity = n**2
            constants.append(
                Constant(
                    "refractive index n",
                    round(n, 5),
                    "",
                    "Frey et al. 2006 (Sellmeier fit); below 40 K less the integral of dn/dT of Komma et al. 2012, "
                    "above 300 K plus the rise of the fit of Li 1980",
                )
            )
        else:
            constants.append(Constant("permittivity", permittivity, "", GIVEN))

        # mechanics
        if isinstance(stiffness, str):
            if stiffness != "hall1967":
                raise ValueError(f"Unknown stiffness model {stiffness!r}: use 'hall1967' or (C11, C12, C44) in Pa.")
            c11, c12, c44 = silicon_elastic_constants(T)
            stiffness_source = "Hall 1967, pure Si, Wachtman fit in T"
        else:
            c11, c12, c44 = stiffness
            stiffness_source = GIVEN
        constants.append(Constant("(C11, C12, C44)", (c11 / 1e9, c12 / 1e9, c44 / 1e9), "GPa", stiffness_source))
        density_source = "Hall 1967, 25 °C" if density is None else GIVEN
        density = SILICON_DENSITY if density is None else density
        constants.append(Constant("density", density, "kg/m³", density_source))

        # photoelasticity
        if photoelastic not in PHOTOELASTIC_SETS:
            raise ValueError(
                f"Unknown photoelastic set {photoelastic!r}. Choose one of: {', '.join(PHOTOELASTIC_SETS)}"
            )
        pe = PHOTOELASTIC_SETS[photoelastic]
        self.photoelastic_set = pe
        constants.append(Constant("(p11, p12, p44)", (pe.p11, pe.p12, pe.p44), "", f"{pe.name}: {pe.source}"))
        if T < 250:
            warn(
                f"Silicon at {T} K: the photoelastic constants are room-temperature values. Dickmann et al. 2023 "
                f"measured the shear parts (p11 - p12, p44) about 45% larger at 5 K; the hydrostatic part has no "
                f"low-temperature data. g_PE from these constants is likely too small for a cold device."
            )

        def turned(voigt: NDArray[np.floating]) -> NDArray[np.floating]:
            return rotate_voigt_about_z(voigt, orientation) if R is None else rotate_voigt(voigt, R)

        frame = f"[100] at {orientation:g}° from x" if R is None else "turned"
        super().__init__(
            name=f"Si ({T:g} K, {wavelength:g} µm, {frame})",
            permittivity=permittivity,
            density=density,
            stiffness=turned(cubic_voigt_matrix(c11, c12, c44)),
            photoelastic=turned(cubic_voigt_matrix(pe.p11, pe.p12, pe.p44)),
            constants=[*constants, Constant("dielectric constant (static)", SILICON_DIELECTRIC, "", IOFFE_SILICON)],
            film_stress=film_stress,
            thermal=thermal,
            dielectric=SILICON_DIELECTRIC,
            thermal_expansion=partial(silicon_expansions, source=expansion),
            optical_data=optical_data,
        )
