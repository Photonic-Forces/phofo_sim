"""Amorphous silicon nitride films (LPCVD).

BENCHMARK_DATA.md, "Materials for heat in time and nanoparticles", compares the values with the papers'.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

from .base import Constant, ThermalConstants
from .dispersive import DispersiveMaterial, named_sets, paper_set
from .optical_data import SILICON_NITRIDE

if TYPE_CHECKING:
    pass

_NITRIDE_REFERENCE = ThermalConstants(
    3.0,
    800.0,
    density=3000.0,
    name="reference",
    source="Ftouni et al., PRB 92, 125439 (2015): LPCVD films 50-100 nm at 300 K, k 3 W/(m K) in plane (2.5 for 50 nm "
    "low-stress), c 0.8 J/(g K) (Table I), ρ 3 g/cm³ (§II)",
)
SILICON_NITRIDE_THERMAL_SETS = named_sets(
    _NITRIDE_REFERENCE,
    paper_set(
        "kanellopulos2025",
        "Kanellopulos et al., Microsyst. Nanoeng. 11, 28 (2025), Fig. 2",
        _NITRIDE_REFERENCE,
        conductivity=3.0,
        heat_capacity=700.0,
        density=3000.0,
    ),
    paper_set(
        "piller2020",
        "Piller et al., APL 117, 034101 (2020)",
        _NITRIDE_REFERENCE,
        conductivity=3.0,
        heat_capacity=700.0,
        density=3000.0,
    ),
    paper_set(
        "fiedler2025",
        "Fiedler et al., ACS Photonics 12, 5668 (2025), Table S1",
        _NITRIDE_REFERENCE,
        conductivity=32.0,
        heat_capacity=700.0,
        density=3440.0,
    ),
    paper_set(
        "panais2023",
        "Panais et al., J. Phys. Chem. Lett. 14, 5343 (2023), and Nanoscale 16, 12071 (2024)",
        _NITRIDE_REFERENCE,
        conductivity=1.0,
        volumetric=2.13e6,
    ),
)
"""Silicon nitride's thermal sets: amorphous LPCVD films, not the bulk ceramic (k 42-122 W/(m K))."""
SILICON_NITRIDE_EMISSIVITY = 0.05
"""The thermal emissivity of 50 nm SiN: Piller et al., APL 117, 034101 (2020), Supplementary Information, measured
over 1.4-20 µm; it grows with the thickness."""


class SiliconNitride(DispersiveMaterial):
    """Amorphous silicon nitride films: Luke et al.'s LPCVD index at a wavelength, and the films' thermal constants.

    No mechanics: for a stressed film give ``Isotropic("SiN", ...)`` its E, ν and film stress, with the thermal set
    of this class (``SILICON_NITRIDE_THERMAL_SETS``).

    Parameters
    ----------
    wavelength : float, default 0.532
        The vacuum wavelength, in µm (0.31-5.5 µm).
    thermal : str, ThermalConstants or None, default "reference"
        A set of ``SILICON_NITRIDE_THERMAL_SETS``, a ThermalConstants, or None.
    permittivity : complex, optional
        Give a number to replace Luke et al.'s.
    """

    label, dispersion, thermal_sets = "SiN", SILICON_NITRIDE, SILICON_NITRIDE_THERMAL_SETS
    extra = (
        Constant(
            "thermal emissivity (50 nm)", SILICON_NITRIDE_EMISSIVITY, "", "Piller et al., APL 117, 034101 (2020), SI"
        ),
    )
