"""Units used everywhere in phofo_sim, the physical constants, and the conversions between frequencies and
eigenvalues.

The conventions, at every public function:

* **lengths in micrometres (µm)**. Meshes, geometry parameters and wavelengths are all in µm.
* **frequencies in hertz (Hz)**, as ordinary frequencies f, not angular frequencies ω = 2πf.
  A loss shows up as an imaginary part: f = f' + i f'' with f'' > 0, and Q = f' / (2 f'').
* material constants in SI units (Pa, kg/m³).
* the axes are named "x", "y", "z" (``AXES``), in that order: index 0, 1, 2 of every vector.

Why this matters: the solvers work with µm, but quantities such as g0, forces and masses need metres.
Mixing the two gives factors of 1000 that are easy to miss. So the conversions live here, in one place.

The eigenvalue λ that the finite-element solvers compute is not a frequency. Its meaning depends on the physics:

* optics: λ = k² = (2π f / c)², in µm⁻²
* mechanics: λ = ω² / 10¹² = (2π f)² / 10¹², which is what the elastic equations give when lengths are in µm
  and the material constants are in SI units.

Use the functions below to go between λ and f; do not write the factors by hand.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

if TYPE_CHECKING:
    from numpy.typing import ArrayLike, NDArray

    from .typehints import Physics

AXES = ("x", "y", "z")
"""The names of the coordinate axes, in the order of the components of a vector."""


def other_axes(axis: str | int) -> list[int]:
    """The indices of the two axes other than `axis`: ``[1, 2]`` for ``"x"``.

    They span a cut plane normal to the axis, and lie across a beam along it.

    Parameters
    ----------
    axis : str or int
        The name of the axis, or its index.

    Returns
    -------
    list of int
        The two indices, in increasing order.
    """
    index = AXES.index(axis) if isinstance(axis, str) else axis
    return [i for i in range(3) if i != index]


# ----------------------------------------------------------------------------------------- physical constants
# The exact SI definitions (2019 redefinition) or CODATA 2018 values. Every module takes them from here, so
# there is only one copy of each.

SPEED_OF_LIGHT = 299_792_458.0
"""Speed of light in vacuum, c, in m/s (exact)."""

PLANCK = 6.626_070_15e-34
"""Planck constant, h, in J s (exact)."""

HBAR = PLANCK / (2 * 3.141_592_653_589_793)
"""Reduced Planck constant, h / 2π, in J s (1.054571817...e-34)."""

BOLTZMANN = 1.380_649e-23
"""Boltzmann constant, k_B, in J/K (exact)."""

VACUUM_PERMEABILITY = 1.256_637_062_12e-6
"""Magnetic constant μ0, in N/A² (CODATA 2018; no longer exactly 4π × 10⁻⁷)."""

VACUUM_IMPEDANCE = VACUUM_PERMEABILITY * SPEED_OF_LIGHT
"""Impedance of free space Z0 = μ0 c, in Ω (376.730...)."""

VACUUM_PERMITTIVITY = 1 / (VACUUM_IMPEDANCE * SPEED_OF_LIGHT)
"""Electric constant ε0 = 1 / (Z0 c), in F/m (8.854...e-12)."""

# --------------------------------------------------------------------------------------------- conversions

METRES_PER_MICROMETRE = 1e-6
"""Multiply a length in µm by this to get metres."""

# c in µm/s: the speed of light in the length unit of the solvers.
_SPEED_OF_LIGHT_UM_PER_S = SPEED_OF_LIGHT / METRES_PER_MICROMETRE


def wavelength_um(frequency_hz: ArrayLike) -> np.floating | NDArray[np.floating]:
    """Vacuum wavelength in µm of an optical frequency in Hz (194 THz -> 1.545 µm).

    Parameters
    ----------
    frequency_hz : array_like of float
        The frequency, or frequencies, in Hz.

    Returns
    -------
    float or ndarray of float
        The wavelength in µm.
    """
    return _SPEED_OF_LIGHT_UM_PER_S / np.asarray(frequency_hz)


def optical_eigenvalue(frequency_hz: ArrayLike) -> np.number | NDArray[np.number]:
    """The optical eigenvalue k² (µm⁻²) that belongs to a frequency in Hz.

    Parameters
    ----------
    frequency_hz : array_like of complex
        The frequency, or frequencies, in Hz.

    Returns
    -------
    float, complex or ndarray
        The eigenvalue k², in µm⁻²; complex for a complex frequency.
    """
    return (2 * np.pi * np.asarray(frequency_hz) / _SPEED_OF_LIGHT_UM_PER_S) ** 2


def optical_frequency(eigenvalue: ArrayLike) -> np.complexfloating | NDArray[np.complexfloating]:
    """The frequency in Hz of an optical eigenvalue k² (µm⁻²). Complex eigenvalues give complex frequencies.

    The square root has two signs; we return the one with a positive real part, the physical one.

    Parameters
    ----------
    eigenvalue : array_like of complex
        The eigenvalue k², or eigenvalues, in µm⁻².

    Returns
    -------
    complex or ndarray of complex
        The frequency in Hz.
    """
    wavenumber = _positive_root(eigenvalue)  # k in µm⁻¹
    return wavenumber * _SPEED_OF_LIGHT_UM_PER_S / (2 * np.pi)


def mechanical_eigenvalue(frequency_hz: ArrayLike) -> np.number | NDArray[np.number]:
    """The mechanical eigenvalue ω² / 10¹² that belongs to a frequency in Hz.

    Parameters
    ----------
    frequency_hz : array_like of complex
        The frequency, or frequencies, in Hz.

    Returns
    -------
    float, complex or ndarray
        The eigenvalue ω² / 10¹²; complex for a complex frequency.
    """
    return (2 * np.pi * np.asarray(frequency_hz)) ** 2 / 1e12


def mechanical_frequency(eigenvalue: ArrayLike) -> np.complexfloating | NDArray[np.complexfloating]:
    """The frequency in Hz of a mechanical eigenvalue ω² / 10¹². Complex eigenvalues give complex frequencies.

    Parameters
    ----------
    eigenvalue : array_like of complex
        The eigenvalue ω² / 10¹², or eigenvalues.

    Returns
    -------
    complex or ndarray of complex
        The frequency in Hz, with a positive real part.
    """
    angular_frequency = _positive_root(np.asarray(eigenvalue) * 1e12)
    return angular_frequency / (2 * np.pi)


FREQUENCY_UNITS = {"THz": 1e12, "GHz": 1e9, "MHz": 1e6}
"""Hz per unit, for tables and plots: optical frequencies in THz, mechanical ones in GHz or MHz."""


def frequency_unit(frequencies_hz: ArrayLike, physics: Physics) -> str:
    """The unit of a table or plot of frequencies.

    Parameters
    ----------
    frequencies_hz : array_like of complex
        The frequencies shown, in Hz.
    physics : {"optics", "mechanics"}
        The physics they are of.

    Returns
    -------
    str
        A key of `FREQUENCY_UNITS`: THz for optics; for mechanics GHz, or MHz if every frequency is below 1 GHz (the
        flexural modes of a zipper).
    """
    if physics == "optics":
        return "THz"
    f = np.abs(np.real(np.asarray(frequencies_hz, dtype=complex)))
    return "MHz" if f.size and f.max() < 1e9 else "GHz"


_TEXT_UNITS = {**FREQUENCY_UNITS, "kHz": 1e3, "Hz": 1.0}  # format_frequency's: a rate or a shift may be small


def format_frequency(frequency_hz: float, unit: str | None = None) -> str:
    """A frequency, rate or shift as short text, e.g. "194 THz", "5.1 GHz", "12.5 kHz" or "-3.2 MHz".

    Parameters
    ----------
    frequency_hz : float
        The frequency, in Hz; negative too.
    unit : str, optional
        A key of `FREQUENCY_UNITS`, or "kHz" or "Hz". Default: the largest unit not above the size of the
        frequency, Hz below 1 kHz (and for 0).

    Returns
    -------
    str
        The number, to four digits, with its unit.
    """
    unit = unit or next((u for u, scale in _TEXT_UNITS.items() if abs(frequency_hz) >= scale), "Hz")
    return f"{frequency_hz / _TEXT_UNITS[unit]:.4g} {unit}"


def quality_factor(frequency_hz: ArrayLike) -> NDArray[np.floating]:
    """Quality factor ``Q = Re f / (2 |Im f|)`` of complex frequencies.

    Parameters
    ----------
    frequency_hz : array_like of complex
        The complex frequency, or frequencies, in Hz.

    Returns
    -------
    ndarray of float
        The quality factor Q of each frequency; inf for a lossless (real) frequency.
    """
    f = np.asarray(frequency_hz, dtype=complex)
    with np.errstate(divide="ignore"):
        return np.where(f.imag != 0, np.abs(f.real / (2 * f.imag)), np.inf)


def _positive_root(value: ArrayLike) -> NDArray[np.complexfloating]:
    """Square root with a positive real part, for real or complex input."""
    root = np.sqrt(np.asarray(value, dtype=complex))
    return np.where(root.real < 0, -root, root)
