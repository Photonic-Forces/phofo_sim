"""Thermal expansion: α(T) from tables of the length against temperature, and as a tensor.

What the materials share for ``Material.thermal_expansion``: TPRC's fits (`tprc_fit`), a table of tabulated points and
fits (`sampled_strain`), its derivative α(T) (`expansion_from_strain`), and any α(T) as six tensor components
(`expansion_tensor`).
"""

from __future__ import annotations

from typing import TYPE_CHECKING, NamedTuple

import numpy as np

if TYPE_CHECKING:
    from collections.abc import Callable, Sequence

    from numpy.typing import ArrayLike, NDArray

TPRC_STEP = 5.0
"""K between the samples of a TPRC fit that `sampled_strain` takes (the fits are smooth cubics)."""
ROOM_TEMPERATURE = 293.15
"""K: TPRC's ΔL/L are relative to the length at 293 K; each fit is shifted to 0 there."""


def tprc_fit(coefficients: Sequence[float], origin: float = 0.0) -> Callable[[ArrayLike], NDArray[np.floating]]:
    """ΔL/L₂₉₃ (a fraction) of one of TPRC's fits in %, a cubic in T - `origin`, shifted to 0 at 293.15 K.

    Parameters
    ----------
    coefficients : sequence of float
        The polynomial's coefficients in %, from the constant term up.
    origin : float, default 0.0
        The temperature the polynomial is written about, in K.

    Returns
    -------
    callable
        T (K, array_like) -> ΔL/L₂₉₃.
    """
    polynomial = np.polynomial.Polynomial(coefficients)
    return lambda T: (polynomial(np.asarray(T, dtype=float) - origin) - polynomial(ROOM_TEMPERATURE - origin)) / 100


def expansion_tensor(
    alpha: Callable[[NDArray[np.floating]], ArrayLike], T: NDArray[np.floating]
) -> NDArray[np.floating]:
    """α(T) as tensor components (xx, yy, zz, yz, xz, xy) at each T: an isotropic α on the diagonal.

    Parameters
    ----------
    alpha : callable
        α(T) in 1/K: an array of the shape of `T` (isotropic), or of shape (len(T), 6).
    T : ndarray of float
        The temperatures, in K.

    Returns
    -------
    ndarray of float, shape (len(T), 6)
        The tensor components.

    Raises
    ------
    ValueError
        If α(T) has another shape.
    """
    values = np.asarray(alpha(T), dtype=float)
    if values.shape == T.shape:
        return values[:, None] * np.array([1, 1, 1, 0, 0, 0.0])
    if values.shape == (T.size, 6):
        return values
    raise ValueError(f"α(T) must give one value or six at each temperature, not an array of shape {values.shape}.")


def sampled_strain(
    points: tuple[ArrayLike, ArrayLike],
    fits: Sequence[tuple[float, float, Callable[[ArrayLike], NDArray[np.floating]]]],
) -> tuple[NDArray[np.floating], NDArray[np.floating]]:
    """A table of ΔL/L₂₉₃ against T for `expansion_from_strain`: tabulated points, then fits sampled every 5 K.

    Parameters
    ----------
    points : (array_like, array_like)
        Temperatures (K) and ΔL/L₂₉₃ (fractions) given as a table, below the first fit.
    fits : sequence of (float, float, callable)
        (lowest T, highest T, ΔL/L₂₉₃ of T) of each fit, in rising order (`tprc_fit`).

    Returns
    -------
    T : ndarray of float
        The temperatures, rising, each once (the first of equal temperatures is kept).
    strain : ndarray of float
        ΔL/L₂₉₃ at each.
    """
    temperatures, strain = [np.array(points[0], dtype=float)], [np.array(points[1], dtype=float)]
    for low, high, curve in fits:
        T = np.arange(low, high + 1e-9, TPRC_STEP)
        temperatures.append(T)
        strain.append(curve(T))
    T, first = np.unique(np.concatenate(temperatures), return_index=True)
    return T, np.concatenate(strain)[first]


def expansion_from_strain(
    temperatures: ArrayLike, strain: ArrayLike, name: str = "the material"
) -> Callable[[NDArray[np.floating]], NDArray[np.floating]]:
    """α(T) from a table of the thermal strain ΔL/L₂₉₃ against T: the derivative of ln(1 + ΔL/L₂₉₃).

    For ``Material.thermal_expansion``, from data given as the strain itself (TPRC's recommended values, NBS
    Monograph 29), which is what a cooldown integrates: the integral of this α between two temperatures of the table
    gives back the difference of its strains. Between the points, a monotone cubic (PCHIP) of ln(1 + ΔL/L).

    Parameters
    ----------
    temperatures : array_like of float
        The temperatures of the table, in K, increasing.
    strain : array_like of float
        (L(T) − L(293 K)) / L(293 K) at each, dimensionless.
    name : str, default "the material"
        For the warning.

    Returns
    -------
    callable
        α(T) in 1/K for an array of T in K: 0 below the table (a solid stops contracting near 0 K), the value at its
        end above it, with a warning.
    """
    from scipy.interpolate import PchipInterpolator

    from ..messages import warn

    T = np.asarray(temperatures, dtype=float)
    slope = PchipInterpolator(T, np.log1p(np.asarray(strain, dtype=float))).derivative()
    low, high = T[0], T[-1]

    def alpha(at: ArrayLike) -> NDArray[np.floating]:
        at = np.asarray(at, dtype=float)
        if np.any(at > high * (1 + 1e-9)):
            warn(f"The thermal expansion of {name} is known to {high:g} K; above, its value there is used.")
        values = slope(np.clip(at, low, high))
        return np.where(at < low, 0.0, values)

    return alpha


TPRC_METALS = "TPRC vol. 12 (Touloukian et al. 1975), recommended values, ±3 %"
"""The source of the metals' α(T): Touloukian, Kirby, Taylor & Desai, Thermophysical Properties of Matter vol. 12,
"Thermal Expansion: Metallic Elements and Alloys" (1975). As ΔL/L₂₉₃ in %: their tables below 100 K, their fits
("represented approximately by") above, each fit shifted to 0 at 293 K. Bulk polycrystals: a thin film has the bulk's α
to within its texture (TPRC gives no film data); its grain structure and its stress set by deposition are another matter
(mechanics.Cooldown)."""


class TprcExpansion(NamedTuple):
    """ΔL/L₂₉₃ of a metal as TPRC gives it: a table (T in K, ΔL/L in %) below its fits, and the fits."""

    temperatures: Sequence[float]
    percent: ArrayLike
    fits: list[tuple[float, float, Callable[[ArrayLike], NDArray[np.floating]]]]
    """(lowest T, highest T, ΔL/L₂₉₃ as a fraction: `tprc_fit`) of each fit."""

    def alpha(self, name: str) -> Callable[[NDArray[np.floating]], NDArray[np.floating]]:
        """α(T) of the metal.

        Parameters
        ----------
        name : str
            The metal, for the warning above the data.

        Returns
        -------
        callable
            α(T) in 1/K for an array of T in K (`expansion_from_strain`).
        """
        return expansion_from_strain(
            *sampled_strain((self.temperatures, np.array(self.percent, dtype=float) / 100), self.fits), name
        )
