"""A Drude metal: ε(ω) from its plasma frequency and damping, exact at a complex frequency too.

>>> metal = Drude(9.5, plasma_frequency=2.176e15, damping=1.7e13, wavelength=0.8)     # gold in the infrared
>>> modes = optics.solve(model, near=375e12, dispersive=True)                         # ε at each mode's own frequency

For tests against exact answers, and for a metal whose ε was fitted to this model. In the visible, where the bound
electrons of gold absorb too, such a fit has Lorentz terms as well, which are taken at a complex frequency as exactly:

>>> gold = Drude(6, 2.096e15, 9.893e12, wavelength=0.66, lorentz=[(1.5, 7.277e14, 2.120e14)])    # Lalanne et al. 2019
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Any

import numpy as np

from ..units import SPEED_OF_LIGHT
from .base import GIVEN, Constant, Material
from .optical_data import DrudeModel

if TYPE_CHECKING:
    from collections.abc import Sequence


class Drude(Material):
    r"""A metal with the Drude model's ε, at one wavelength or following the frequency.

    .. math::

        \varepsilon(f) = \varepsilon_\infty - \frac{f_p^2}{f^2 + i f \gamma / 2\pi}
            + \sum_j \frac{\Delta\varepsilon_j f_j^2}{f_j^2 - f^2 - i f \gamma_j / 2\pi}

    Parameters
    ----------
    eps_inf : float
        The part of the bound electrons, ε∞ (1 for free electrons only), beside that of `lorentz`.
    plasma_frequency : float
        The plasma frequency: f_p = ω_p / 2π, in Hz (ħω_p of 1 eV is 2.418e14 Hz).
    damping : float
        The collision rate, γ / 2π, in Hz.
    wavelength : float, default 0.532
        The vacuum wavelength `permittivity` is taken at, in µm.
    name : str, default "Drude metal"
        A label.
    lorentz : sequence of (float, float, float), default ()
        The Lorentz terms of the bound electrons, each (Δε, f_j, γ_j / 2π): its part of ε at zero frequency, and its
        resonance and damping in Hz. Of a term written A ω_j² / (ω_j² - ω² - iωγ_j), A is Δε.
    **properties
        For `Material`: ``density``, ``stiffness``, ``thermal``, ...

    Raises
    ------
    ValueError
        If the plasma frequency is not positive, or the damping is negative; or so for a Lorentz term.
    """

    def __init__(
        self,
        eps_inf: float,
        plasma_frequency: float,
        damping: float,
        wavelength: float = 0.532,
        name: str = "Drude metal",
        lorentz: Sequence[tuple[float, float, float]] = (),
        **properties: Any,
    ) -> None:
        if not plasma_frequency > 0 or damping < 0:
            raise ValueError(
                f"A Drude metal needs a positive plasma frequency and a damping of 0 or more, not {plasma_frequency:g} "
                f"and {damping:g} Hz."
            )
        data = DrudeModel(float(eps_inf), float(plasma_frequency), float(damping), name, lorentz=tuple(lorentz))
        model = "Drude-Lorentz model" if data.lorentz else "Drude model"
        permittivity, dispersion = data.at(SPEED_OF_LIGHT / wavelength * 1e6)
        self.wavelength = wavelength
        constants = [
            Constant("wavelength", wavelength, "µm", "given"),
            Constant("ε∞", eps_inf, "", GIVEN),
            Constant("plasma frequency ω_p/2π", plasma_frequency, "Hz", GIVEN),
            Constant("damping γ/2π", damping, "Hz", GIVEN),
            Constant("permittivity", np.round(permittivity, 5), "", model),
            Constant("dispersion ω ∂ε/∂ω", np.round(dispersion, 3), "", model),
        ]
        for number, (strength, resonance, width) in enumerate(data.lorentz, 1):
            constants += [
                Constant(f"Lorentz term {number}: Δε", strength, "", GIVEN),
                Constant(f"Lorentz term {number}: resonance", resonance, "Hz", GIVEN),
                Constant(f"Lorentz term {number}: damping γ/2π", width, "Hz", GIVEN),
            ]
        super().__init__(
            name,
            permittivity,
            constants=[*constants, *properties.pop("constants", ())],
            dispersion=dispersion,
            optical_data=data,
            **properties,
        )
