r"""The sources of a driven problem: currents for the optics, forces for the mechanics.

The time dependence is exp(-iωt), the convention of the PML (an outgoing wave exp(ikr) decays in it).

Optics, with E in V/m and the current density J in A/m² (SI: curl curl E - (ω/c)² ε E = iωμ0 J):

.. math::

    \int (\nabla \times E) \cdot (\nabla \times v) \, dx - k^2 \int \varepsilon \, E \cdot v \, dx
        = 10^{-6} \, i k Z_0 \int J \cdot v \, dx

with k in µm⁻¹ and lengths in µm.

Mechanics, with u in µm and the force density f in N/m³ (SI: -div σ - ρω² u = f), divided by ρ_ref as the
eigenproblem is (physics/mechanics/forms.py):

.. math::

    \int \sigma(u) : S(v) \, / \rho_\mathrm{ref} \, dx - \lambda \int (\rho / \rho_\mathrm{ref}) \, u \cdot v \, dx
        = 10^{-6} \int (f / \rho_\mathrm{ref}) \cdot v \, dx

with λ = ω² / 10¹².

A Source keeps the density (J or f) as a coefficient function of position, and the factor that depends on the
frequency (10⁻⁶ i k Z0 for the optics, 1 for the mechanics) apart: the response to the density alone, (A - λM)⁻¹ b,
is a rational function of λ, which ``modal.aaa`` fits.

A source in a model cut by mirror planes is the source of the full structure: its part in the model is what is
integrated. The solve answers for the source that has this part in the model and the parity of the symmetry class
in each mirror image. Give a source that has that parity itself (a z current at the centre of an octant, with E_z
even about every plane: PMC on x = 0 and y = 0, PEC on z = 0), or the response is that of another source.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np
from ngsolve import CF, exp, x, y, z

from ... import units

if TYPE_CHECKING:
    from collections.abc import Sequence

    from ngsolve import CoefficientFunction
    from numpy.typing import ArrayLike

    from ...typehints import Physics


@dataclass
class Source:
    """What drives a driven problem (``driven.solve``).

    Make one with the functions of this module: `current_element`, `current_density`, `point_force` or
    `force_density`.

    Parameters
    ----------
    physics : {"optics", "mechanics"}
        The physics the source drives.
    density : ngsolve.CoefficientFunction or sequence of 3 components
        J in A/m² (optics) or f in N/m³ (mechanics), a 3-vector coefficient function of (x, y, z) in µm. Three
        components given apart are made one coefficient function.
    regions : str or sequence of str, optional
        The regions it lies in: one name, or several. Default: wherever the field is.
    description : str, default ""
        One line, for tables.
    """

    physics: Physics
    density: CoefficientFunction
    regions: tuple[str, ...] | str | None = None
    description: str = ""

    def __post_init__(self) -> None:
        if not hasattr(self.density, "dim"):  # three components given: as one coefficient function
            self.density = CF(self.density)
        if self.regions is not None:  # one name, or several
            self.regions = (self.regions,) if isinstance(self.regions, str) else tuple(self.regions)

    def factor(self, frequency_hz: complex) -> complex:
        """What the right-hand side ∫ density · v is multiplied by at one frequency (see the module docstring).

        Parameters
        ----------
        frequency_hz : complex
            The frequency, in Hz.

        Returns
        -------
        complex
            10⁻⁶ i k Z0 for the optics, with k in µm⁻¹; 10⁻⁶ for the mechanics.
        """
        if self.physics == "optics":
            k = 2 * np.pi * frequency_hz / (units.SPEED_OF_LIGHT / units.METRES_PER_MICROMETRE)  # µm⁻¹
            return 1e-6j * k * units.VACUUM_IMPEDANCE
        return 1e-6


def gaussian(position: ArrayLike, width: float) -> CoefficientFunction:
    """A Gaussian of unit integral, centred on `position`.

    ``exp(-|r - r0|² / 2w²) / ((2π)^(3/2) w³)``, in µm⁻³.

    Parameters
    ----------
    position : array_like of float, shape (3,)
        The centre r0, in µm.
    width : float
        The width w, in µm.

    Returns
    -------
    ngsolve.CoefficientFunction
        The Gaussian, as a coefficient function of (x, y, z) in µm.
    """
    x0, y0, z0 = (float(c) for c in position)
    w = float(width)
    return exp(-((x - x0) ** 2 + (y - y0) ** 2 + (z - z0) ** 2) / (2 * w**2)) / ((2 * np.pi) ** 1.5 * w**3)


def current_element(
    position: ArrayLike, moment: ArrayLike, width: float, regions: str | Sequence[str] | None = None
) -> Source:
    """A short current element (a dipole antenna) at a point, spread as a Gaussian.

    J = I·l g(r), with g the Gaussian of `gaussian`. The width keeps the field finite, as a point source would not
    be; give it a few elements across (a tenth of the wavelength in the material, or less).

    It radiates ``P = Z0 k² |I·l|² / (12π) · exp(-k² w²)`` in free space (the Gaussian's form factor at
    ``|q| = k``).

    Parameters
    ----------
    position : array_like of float, shape (3,)
        Where the element is, in µm.
    moment : array_like of complex, shape (3,)
        The current moment I·l, in A·m.
    width : float
        The width of the Gaussian, in µm.
    regions : str or sequence of str, optional
        The regions the current lies in. Default: wherever the field is.

    Returns
    -------
    Source
        The optical source.
    """
    return _at_a_point("optics", position, moment, width, regions, "current element", "A·m")


def current_density(
    density: CoefficientFunction | Sequence[CoefficientFunction | complex],
    regions: str | Sequence[str] | None = None,
    description: str = "current density",
) -> Source:
    """A current density J, given as a coefficient function of position.

    Parameters
    ----------
    density : ngsolve.CoefficientFunction or sequence of 3 components
        The current density J in A/m², a 3-vector coefficient function of position (µm).
    regions : str or sequence of str, optional
        The regions the current lies in. Default: wherever the field is.
    description : str, default "current density"
        One line, for tables.

    Returns
    -------
    Source
        The optical source.
    """
    return Source("optics", density, regions, description)


def point_force(
    position: ArrayLike, force: ArrayLike, width: float, regions: str | Sequence[str] | None = None
) -> Source:
    """A force at a point, spread as a Gaussian.

    f = F g(r), with g the Gaussian of `gaussian`.

    Parameters
    ----------
    position : array_like of float, shape (3,)
        Where the force acts, in µm.
    force : array_like of complex, shape (3,)
        The force F, in N.
    width : float
        The width of the Gaussian, in µm.
    regions : str or sequence of str, optional
        The regions the force lies in. Default: wherever the field is.

    Returns
    -------
    Source
        The mechanical source.
    """
    return _at_a_point("mechanics", position, force, width, regions, "force", "N")


def force_density(
    density: CoefficientFunction | Sequence[CoefficientFunction | complex],
    regions: str | Sequence[str] | None = None,
    description: str = "force density",
) -> Source:
    """A force density f, given as a coefficient function of position.

    Parameters
    ----------
    density : ngsolve.CoefficientFunction or sequence of 3 components
        The force density f in N/m³, a 3-vector coefficient function of position (µm).
    regions : str or sequence of str, optional
        The regions the force lies in. Default: wherever the field is.
    description : str, default "force density"
        One line, for tables.

    Returns
    -------
    Source
        The mechanical source.
    """
    return Source("mechanics", density, regions, description)


def _at_a_point(
    physics: Physics,
    position: ArrayLike,
    vector: ArrayLike,
    width: float,
    regions: str | Sequence[str] | None,
    name: str,
    unit: str,
) -> Source:
    """The Source of a 3-vector (a current moment or a force) at a point: the vector times the Gaussian."""
    vector = np.asarray(vector, dtype=complex)
    g = gaussian(position, width) * 1e18  # δ in m⁻³
    density = CF(tuple(complex(c) * g for c in vector))
    return Source(
        physics, density, regions, f"{name} {_vector(vector)} {unit} at {_vector(position)} µm, width {width:g} µm"
    )


def _vector(values: ArrayLike) -> str:
    values = np.asarray(values)
    if np.iscomplexobj(values) and not np.any(values.imag):
        values = values.real
    return "(" + ", ".join(f"{v:g}" for v in values) + ")"
