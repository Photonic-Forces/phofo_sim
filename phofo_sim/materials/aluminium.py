"""Aluminium: Rakić's ε and its thermal constants.

BENCHMARK_DATA.md, "Materials for heat in time and nanoparticles", compares the values with the papers'.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

from .base import ThermalConstants
from .dispersive import DispersiveMaterial, named_sets, paper_set
from .optical_data import ALUMINIUM

if TYPE_CHECKING:
    pass

_ALUMINIUM_REFERENCE = ThermalConstants(
    237.0,
    24.209 / 26.9815e-3,
    density=2699.0,
    name="reference",
    source="k: Ho, Powell & Liley, J. Phys. Chem. Ref. Data 1, 279 (1972), p. 305, 300 K; c_p: NIST-JANAF Al-001, "
    "24.209 J/(mol K) at 298.15 K; ρ: NIST X-Ray Mass Attenuation Coefficients (Hubbell & Seltzer, NIST SRD 126), Table 1",
)
ALUMINIUM_THERMAL_SETS = named_sets(
    _ALUMINIUM_REFERENCE,
    paper_set(
        "piller2020",
        "Piller et al., APL 117, 034101 (2020)",
        _ALUMINIUM_REFERENCE,
        conductivity=190.0,
        heat_capacity=1100.0,
        density=2700.0,
    ),
)
"""Aluminium's thermal sets."""


class Aluminium(DispersiveMaterial):
    """Aluminium: Rakić's ε of evaporated films at a wavelength, and its thermal constants.

    Parameters
    ----------
    wavelength : float, default 0.532
        The vacuum wavelength, in µm (the rows of Rakić's table kept here: 0.310-1.771 µm).
    thermal : str, ThermalConstants or None, default "reference"
        A set of ``ALUMINIUM_THERMAL_SETS``, a ThermalConstants, or None.
    permittivity : complex, optional
        Give a number to replace Rakić's.
    """

    label, dispersion, thermal_sets = "Al", ALUMINIUM, ALUMINIUM_THERMAL_SETS
