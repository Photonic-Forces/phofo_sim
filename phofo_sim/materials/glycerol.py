"""Liquid glycerol.

BENCHMARK_DATA.md, "Materials for heat in time and nanoparticles", compares the values with the papers'.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

from .base import ThermalConstants
from .dispersive import DispersiveMaterial, named_sets, paper_set
from .optical_data import GLYCEROL

if TYPE_CHECKING:
    pass

_GLYCEROL_REFERENCE = ThermalConstants(
    0.28311,
    218.9 / 92.0938e-3,
    density=1261.0,
    name="reference",
    source="k: Berger Bioucas, Koller & Fröba, Int. J. Thermophys. 45, 52 (2024), Table 1, 298.15 K; c_p: 218.9 J/(mol "
    "K) at 298.15 K (Bastos et al. 1988, NIST WebBook), M = 92.0938 g/mol; ρ: Engineering ToolBox, 25 °C",
)
GLYCEROL_THERMAL_SETS = named_sets(
    _GLYCEROL_REFERENCE,
    paper_set(
        "setoura2013",
        "Setoura et al., ACS Nano 7, 7874 (2013), Table S1: k only",
        _GLYCEROL_REFERENCE,
        conductivity=0.28,
    ),
)
"""Glycerol's thermal sets."""


class Glycerol(DispersiveMaterial):
    """Glycerol: Gupta et al.'s index (0.40-0.71 µm) at a wavelength, and its constants at 298 K.

    Parameters
    ----------
    wavelength : float, default 0.532
        The vacuum wavelength, in µm.
    thermal : str, ThermalConstants or None, default "reference"
        A set of ``GLYCEROL_THERMAL_SETS``, a ThermalConstants, or None.
    permittivity : complex, optional
        Give a number to replace Gupta et al.'s.
    """

    label, dispersion, thermal_sets = "glycerol", GLYCEROL, GLYCEROL_THERMAL_SETS
