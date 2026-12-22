"""Exact reference: a doubly clamped Euler-Bernoulli beam under tension, a string with bending stiffness.

>>> f = stressed_beam.frequency(1, stress=830e6, length=35.0, thickness=0.1, modulus=160e9, density=2800.0)
>>> d = stressed_beam.dilution(1, stress=830e6, length=35.0, thickness=0.1, modulus=160e9, density=2800.0)

What the flexural modes of a stressed string or ribbon are compared with (tests/test_prestress.py, test_film.py,
and the prestress and film validation scripts). The frequency is a root of the beam's characteristic equation. The
usual closed form for the dilution, 1 / (2λ + π² n² λ²), is the limit for small λ = (h / L) √(E / 12σ) and is 8% off
at λ = 0.05, so the dilution is taken from the exact beam too: D_Q = 1 / (1 − d ln ω² / d ln σ), which follows from
ω² = (W_tension + W_bending) / K and W_tension = σ ∂(ω² K)/∂σ.
"""

from __future__ import annotations

import numpy as np
from scipy.optimize import brentq


def frequency(n: int, stress: float, length: float, thickness: float, modulus: float, density: float) -> float:
    """Frequency (Hz) of mode n (1, 2, ...) of the beam under a tensile stress (Pa).

    Parameters
    ----------
    n : int
        The number of the mode: 1, 2, ...
    stress : float
        The tensile stress, in Pa.
    length : float
        The length of the beam, in µm.
    thickness : float
        Its thickness along the motion, in µm.
    modulus : float
        Young's modulus, in Pa.
    density : float
        The density, in kg/m³.

    Returns
    -------
    float
        The frequency in Hz: the n-th root of the beam's characteristic equation.
    """
    length, thickness = length * 1e-6, thickness * 1e-6
    bending = modulus * thickness**2 / 12  # bending stiffness per cross-section area

    def characteristic(omega):  # zero at a mode; divided by cosh(k2 L), which overflows
        root = np.sqrt(stress**2 + 4 * bending * density * omega**2)
        k1, k2 = np.sqrt((root - stress) / (2 * bending)), np.sqrt((root + stress) / (2 * bending))
        a, b = k1 * length, k2 * length
        return 2 * k1 * k2 * (1 / np.cosh(b) - np.cos(a)) + (k2**2 - k1**2) * np.sin(a) * np.tanh(b)

    of_a_string = np.pi / length * np.sqrt(stress / density)
    grid = np.linspace(0.5 * of_a_string, (n + 2) * 3 * of_a_string, 4000)
    values = characteristic(grid)
    crossings = np.flatnonzero(values[:-1] * values[1:] < 0)
    return brentq(characteristic, grid[crossings[n - 1]], grid[crossings[n - 1] + 1]) / (2 * np.pi)


def dilution(
    n: int, stress: float, length: float, thickness: float, modulus: float, density: float, step: float = 1e-4
) -> float:
    """D_Q of mode n of that beam: 1 / (1 − d ln ω² / d ln σ), by a central difference of relative size `step`.

    Parameters
    ----------
    n : int
        The number of the mode: 1, 2, ...
    stress : float
        The tensile stress, in Pa.
    length : float
        The length of the beam, in µm.
    thickness : float
        Its thickness along the motion, in µm.
    modulus : float
        Young's modulus, in Pa.
    density : float
        The density, in kg/m³.
    step : float, default 1e-4
        The relative size of the step in the stress.

    Returns
    -------
    float
        The dilution factor D_Q.
    """
    beam = dict(length=length, thickness=thickness, modulus=modulus, density=density)
    up, down = frequency(n, stress * (1 + step), **beam), frequency(n, stress * (1 - step), **beam)
    return 1 / (1 - 2 * np.log(up / down) / np.log((1 + step) / (1 - step)))
