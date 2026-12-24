"""Calcium fluoride, CaF₂.

BENCHMARK_DATA.md, "Materials for heat in time and nanoparticles", compares the values with the papers'.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

from .base import ThermalConstants
from .dispersive import DispersiveMaterial, named_sets, paper_set
from .optical_data import CALCIUM_FLUORIDE

if TYPE_CHECKING:
    pass

_CAF2_REFERENCE = ThermalConstants(
    9.71,
    854.0,
    density=3180.0,
    name="reference",
    source="Crystran data sheet: k 9.71 W/(m K) (Ballard et al., Rev. Sci. Instrum. 21, 905 (1950)), c_p 854 J/(kg K), "
    "ρ 3.18 g/cm³",
)
CALCIUM_FLUORIDE_THERMAL_SETS = named_sets(
    _CAF2_REFERENCE,
    paper_set(
        "setoura2013", "Setoura et al., ACS Nano 7, 7874 (2013), Table S1: k only", _CAF2_REFERENCE, conductivity=9.72
    ),
)
"""CaF₂'s thermal sets."""


class CalciumFluoride(DispersiveMaterial):
    """CaF₂: Malitson's index at a wavelength, and its constants at room temperature.

    Parameters
    ----------
    wavelength : float, default 0.532
        The vacuum wavelength, in µm (0.23-9.7 µm).
    thermal : str, ThermalConstants or None, default "reference"
        A set of ``CALCIUM_FLUORIDE_THERMAL_SETS``, a ThermalConstants, or None.
    permittivity : complex, optional
        Give a number to replace Malitson's.
    """

    label, dispersion, thermal_sets = "CaF₂", CALCIUM_FLUORIDE, CALCIUM_FLUORIDE_THERMAL_SETS
