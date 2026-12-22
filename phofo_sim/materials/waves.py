"""Wavelengths in a material: of light, and of the slowest sound wave. The mesh needs them for its points per
wavelength (phofo_sim/mesh); the fastest sound wave is the one a PML attenuates least."""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from ..units import wavelength_um
from .base import EPSILON_0
from .tensors import piezoelectric_to_tensor, voigt_to_tensor

if TYPE_CHECKING:
    from numpy.typing import ArrayLike, NDArray

    from ..typehints import Physics
    from .base import Material


def optical_wavelength(material: Material, frequency: float) -> float:
    """Wavelength (µm) of light of the given frequency (Hz) inside a material.

    Parameters
    ----------
    material : Material
        The material; the real part of its permittivity gives the refractive index. In a metal (Re ε ≤ 0) the
        field varies on λ / √|ε| instead (its skin depth is that over 2π), which is what is returned.
    frequency : float
        The optical frequency, in Hz.

    Returns
    -------
    float
        The vacuum wavelength over the refractive index √(Re ε), in µm; over √|ε| in a metal.
    """
    eps = complex(material.permittivity)
    index = np.sqrt(eps.real) if eps.real > 0 else np.sqrt(abs(eps))
    return wavelength_um(frequency) / index


def christoffel_matrix(material: Material, wavevector: ArrayLike) -> NDArray[np.floating]:
    """The Christoffel matrix Γ_ik = C_ijkl q_j q_l of a solid for a wavevector q.

    A plane wave u = U exp(i q·r) in the solid obeys ρ ω² U = Γ U (from ρ ω² u = -div σ), so the eigenvalues of
    Γ / ρ are ω² of the three waves with that wavevector, and their eigenvectors the polarizations. With q in 1/m
    and C in Pa, ω is in rad/s; with a unit vector for q, the eigenvalues of Γ / ρ are the squared sound speeds.

    Parameters
    ----------
    material : Material
        A solid: a material with a stiffness (Pa).
    wavevector : array_like of float, shape (3,) or (N, 3)
        The wavevector q: 3 numbers, or one wavevector per row.

    Returns
    -------
    ndarray of float, shape (3, 3) or (N, 3, 3)
        The matrix Γ, in the unit of the stiffness times that of q squared: one for each row of `wavevector`.
    """
    q = np.atleast_2d(wavevector)  # one wavevector per row
    matrices = np.einsum("ijkl,dj,dl->dik", voigt_to_tensor(material.stiffness), q, q)
    return matrices if np.ndim(wavevector) == 2 else matrices[0]


def stiffened_christoffel_matrix(material: Material, direction: ArrayLike) -> NDArray[np.floating]:
    """The Christoffel matrix of a piezoelectric solid for a plane wave along `direction`, with the stiffening of
    its field: Γ + γ γᵀ / (ε₀ n · ε_r · n), with Γ_ik = C_ijkl n_j n_l and γ_i = e_jil n_j n_l.

    A bulk plane wave carries the potential that keeps D · n = 0 (no free charge, the field along n); eliminating it
    adds γ γᵀ / (ε₀ n · ε_r · n) to Γ (Auld, Acoustic Fields and Waves in Solids, ch. 8). Without a piezoelectric
    matrix it is `christoffel_matrix` of the unit vector.

    Parameters
    ----------
    material : Material
        A solid, with ``piezoelectric`` and ``dielectric`` (or neither).
    direction : array_like of float, shape (3,)
        The direction of propagation (any length).

    Returns
    -------
    ndarray of float, shape (3, 3)
        The matrix in Pa: its eigenvalues over ρ are the squared sound speeds.

    Raises
    ------
    ValueError
        If the material is piezoelectric without a dielectric constant.
    """
    n = np.asarray(direction, dtype=float)
    n = n / np.linalg.norm(n)
    matrix = christoffel_matrix(material, n)
    if material.piezoelectric is None:
        return matrix
    if material.dielectric is None:
        raise ValueError(
            f"{material.name} is piezoelectric but has no dielectric constant: give Material(dielectric=...)."
        )
    gamma = np.einsum("jil,j,l->i", piezoelectric_to_tensor(material.piezoelectric), n, n)
    return matrix + np.outer(gamma, gamma) / (EPSILON_0 * n @ material.dielectric @ n)


def slowest_sound_speed(material: Material, directions: int = 400) -> float:
    """The slowest bulk sound speed (m/s) of a solid, over all directions of propagation.

    It is the square root of the smallest eigenvalue of the Christoffel matrix over ρ, and decides how fine the
    mechanics mesh must be.

    Parameters
    ----------
    material : Material
        A solid: a material with a stiffness (Pa) and a density (kg/m³).
    directions : int, default 400
        The number of directions of propagation tried, spread evenly over the sphere.

    Returns
    -------
    float
        The sound speed, in m/s.
    """
    return float(_sound_speeds(material, directions).min())


def fastest_sound_speed(material: Material, directions: int = 400) -> float:
    """The fastest bulk sound speed (m/s) of a solid, over all directions of propagation: a longitudinal wave.

    It is the square root of the largest eigenvalue of the Christoffel matrix over ρ. A PML attenuates this wave
    the least over its thickness (`mesh.measurements.pml_attenuation`).

    Parameters
    ----------
    material : Material
        A solid: a material with a stiffness (Pa) and a density (kg/m³).
    directions : int, default 400
        The number of directions of propagation tried, spread evenly over the sphere.

    Returns
    -------
    float
        The sound speed, in m/s.
    """
    return float(_sound_speeds(material, directions).max())


def _sound_speeds(material: Material, directions: int) -> NDArray[np.floating]:
    """The three bulk sound speeds (m/s) of a solid in each of `directions` directions, spread evenly over the
    sphere (a Fibonacci lattice): shape (directions, 3)."""
    i = np.arange(directions) + 0.5
    polar = np.arccos(1 - 2 * i / directions)
    azimuth = np.pi * (1 + 5**0.5) * i
    n = np.stack([np.sin(polar) * np.cos(azimuth), np.sin(polar) * np.sin(azimuth), np.cos(polar)], axis=1)
    return np.sqrt(np.linalg.eigvalsh(christoffel_matrix(material, n) / material.density))


def mechanical_wavelength(material: Material, frequency: float) -> float:
    """Wavelength (µm) of the slowest sound wave of the given frequency (Hz) in a solid.

    Parameters
    ----------
    material : Material
        A solid: a material with a stiffness (Pa) and a density (kg/m³).
    frequency : float
        The mechanical frequency, in Hz.

    Returns
    -------
    float
        The slowest sound speed (`slowest_sound_speed`) over the frequency, in µm.
    """
    return slowest_sound_speed(material) / frequency * 1e6


def wavelength(physics: Physics, material: Material, frequency: float) -> float:
    """Wavelength (µm) in a material at the given frequency (Hz), for one physics.

    Parameters
    ----------
    physics : {"optics", "mechanics"}
        Light (`optical_wavelength`) for ``"optics"``; else the slowest sound wave (`mechanical_wavelength`).
    material : Material
        The material: for mechanics a solid.
    frequency : float
        The frequency, in Hz.

    Returns
    -------
    float
        The wavelength, in µm.
    """
    if physics == "optics":
        return optical_wavelength(material, frequency)
    return mechanical_wavelength(material, frequency)
