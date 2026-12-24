"""Liquid water.

BENCHMARK_DATA.md, "Materials for heat in time and nanoparticles", compares the values with the papers'.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

from .base import ThermalConstants
from .dispersive import DispersiveMaterial, named_sets, paper_set
from .optical_data import WATER

if TYPE_CHECKING:
    pass

_WATER_REFERENCE = ThermalConstants(
    0.60627,
    4181.4,
    density=997.09,
    name="reference",
    source="NIST Chemistry WebBook (IAPWS), liquid water at 298.00 K and 0.101325 MPa",
)
WATER_THERMAL_SETS = named_sets(
    _WATER_REFERENCE,
    paper_set(
        "baffou2011",
        "Baffou & Rigneault, PRB 84, 035415 (2011), Table I",
        _WATER_REFERENCE,
        conductivity=0.60,
        heat_capacity=4187.0,
        density=1000.0,
    ),
    paper_set(
        "hu2002",
        "Hu & Hartland, J. Phys. Chem. B 106, 7029 (2002)",
        _WATER_REFERENCE,
        conductivity=0.611,
        heat_capacity=4180.0,
        density=1000.0,
    ),
    paper_set(
        "ekici2008",
        "Ekici et al., J. Phys. D 41, 185501 (2008)",
        _WATER_REFERENCE,
        conductivity=0.61,
        heat_capacity=4184.0,
        density=1000.0,
    ),
    paper_set(
        "setoura2013", "Setoura et al., ACS Nano 7, 7874 (2013), Table S1: k only", _WATER_REFERENCE, conductivity=0.6
    ),
)
"""Water's thermal sets."""


class Water(DispersiveMaterial):
    """Liquid water: Daimon & Masumura's index (20 °C) at a wavelength, and its constants at 298 K.

    Parameters
    ----------
    wavelength : float, default 0.532
        The vacuum wavelength, in µm (0.182-1.129 µm).
    thermal : str, ThermalConstants or None, default "reference"
        A set of ``WATER_THERMAL_SETS``, a ThermalConstants, or None.
    permittivity : complex, optional
        Give a number to replace Daimon & Masumura's.
    """

    label, dispersion, thermal_sets = "water", WATER, WATER_THERMAL_SETS
