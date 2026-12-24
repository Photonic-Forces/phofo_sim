"""Amorphous silicon nitride films (LPCVD): light, heat and elasticity.

>>> nitride = SiliconNitride(wavelength=1.55, film_stress=1.1e9)                # a high-stress film
>>> softer = SiliconNitride(mechanics="vlassak1992")                            # another film's E and ν
>>> own = SiliconNitride(mechanics=ElasticConstants(240e9, 0.25), expansion=2.3e-6)

Every constant here is a film's, and no two films agree: the gas ratio, the deposition temperature, the stress and the
thickness all change them. E of silicon nitride films is reported from 86 to 373 GPa (Edwards et al. 2004, Table 2).
Take the defaults for a first estimate, and give your own film's values where a result depends on them.

BENCHMARK_DATA.md, "Materials for heat in time and nanoparticles", compares the values with the papers'.
"""

from __future__ import annotations

from dataclasses import replace
from typing import TYPE_CHECKING

from .base import GIVEN, Constant, ElasticConstants, ThermalConstants, thermal_set
from .dispersive import DispersiveSolid, named_sets, paper_set
from .optical_data import SILICON_NITRIDE

if TYPE_CHECKING:
    from collections.abc import Callable
    from typing import Any

    from numpy.typing import ArrayLike

SILICON_NITRIDE_EXPANSION = 1.36e-6
"""α near 295 K, in 1/K: the mean of 1.45, 1.28, 1.06, 1.51, 1.29 and 1.55e-6 of six LPCVD films stressed by 174 to 834
MPa, Kanellopulos et al., Nano Lett. (2024), doi 10.1021/acs.nanolett.4c02902, Table 1. They took it from the frequency
of strings on silicon warmed by 0 to 10 K, with 2.6e-6/K for silicon, and give no uncertainty; they see no trend with the
stress. Good near room temperature only, so it is not an α(T): a cooldown refuses it (`Material.thermal_expansion`).
Eichenfield et al. 2009 take 3.3e-6."""
SILICON_NITRIDE_ELASTIC_SETS = named_sets(
    ElasticConstants(
        255e9,
        0.23,
        "reference",
        "Edwards, Coles & Sharpe, Exp. Mech. 44, 49 (2004), doi 10.1007/BF02427976, Table 4: low-stress LPCVD film "
        "(MCNC), 0.5 µm thick, tensile tests: 255 ± 5 GPa (21 tests), 0.23 ± 0.02 (18), standard deviations",
    ),
    ElasticConstants(
        222e9,
        0.28,
        "vlassak1992",
        "Vlassak & Nix, J. Mater. Res. 7, 3242 (1992), doi 10.1557/JMR.1992.3242: LPCVD film (785 °C, dichlorosilane "
        "to ammonia 5.2:1), 290 nm thick, stressed by 120-150 MPa, bulge test: 222 ± 3 GPa, 0.28 ± 0.05",
    ),
)
"""Silicon nitride's elastic sets, each one laboratory's low-stress films at room temperature."""
_NITRIDE_REFERENCE = ThermalConstants(
    3.0,
    800.0,
    SILICON_NITRIDE_EXPANSION,
    density=3000.0,
    name="reference",
    source="Ftouni et al., PRB 92, 125439 (2015): LPCVD films 50-100 nm at 300 K, k 3 W/(m K) in plane (2.5 for 50 nm "
    "low-stress), c 0.8 J/(g K) (Table I), ρ 3 g/cm³ (§II); α: Kanellopulos et al., Nano Lett. (2024), Table 1, mean of "
    "six films",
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


class SiliconNitride(DispersiveSolid):
    """Amorphous silicon nitride films: Luke et al.'s LPCVD index at a wavelength, the films' thermal and elastic
    constants.

    **What the data are of.** Each value comes from the films of one or a few laboratories, at room temperature:

    * the index: a film 340 nm thick (Luke et al. 2015);
    * k, c_p and ρ: LPCVD films 50-100 nm thick, k in the plane (2.5 instead of 3 W/(m K) for a 50 nm low-stress film);
    * E and ν: low-stress LPCVD films, neither thin nor highly stressed: 255 ± 5 GPa and 0.23 ± 0.02 for one 0.5 µm
      thick, with 114-130 MPa in it (Edwards et al. 2004), and 222 ± 3 GPa and 0.28 ± 0.05 for one 290 nm thick, with
      120-150 MPa (``"vlassak1992"``). A stoichiometric film with about 1 GPa of stress, as in strings and membranes, is
      another film: papers on those often take 250 GPa and 0.23;
    * α: six LPCVD strings stressed by 174-834 MPa, 1.06 to 1.55e-6/K, warmed by 10 K at most
      (`SILICON_NITRIDE_EXPANSION`). It holds near room temperature; a cooldown refuses it;
    * the density is 3000 kg/m³; stoichiometric films are often taken as 3100-3200, which lowers a string's
      frequencies by 2-3 %.

    PECVD and sputtered films, and the bulk ceramic, are other materials: use `Isotropic` for them.

    Parameters
    ----------
    wavelength : float, default 0.532
        The vacuum wavelength, in µm (0.31-5.5 µm).
    thermal : str, ThermalConstants or None, default "reference"
        A set of ``SILICON_NITRIDE_THERMAL_SETS``, a ThermalConstants, or None.
    permittivity : complex, optional
        Give a number to replace Luke et al.'s.
    mechanics : str, ElasticConstants or None, default "reference"
        A set of ``SILICON_NITRIDE_ELASTIC_SETS`` ("reference", "vlassak1992"), an ElasticConstants, or None: not a
        solid.
    film_stress : float, array_like of 6 float, or callable, optional
        The stress of the film before release, in Pa (`film_stress_voigt` for its forms). None: no stress is set, though
        LPCVD films have from 0.1 to above 1 GPa.
    expansion : float, optional
        α in 1/K, to replace that of the thermal set.

    Raises
    ------
    ValueError
        As `DispersiveSolid`; if `expansion` is given with ``thermal=None``.
    """

    label, dispersion, thermal_sets = "SiN", SILICON_NITRIDE, SILICON_NITRIDE_THERMAL_SETS
    elastic_sets = SILICON_NITRIDE_ELASTIC_SETS
    extra = (
        Constant(
            "thermal emissivity (50 nm)", SILICON_NITRIDE_EMISSIVITY, "", "Piller et al., APL 117, 034101 (2020), SI"
        ),
    )

    def __init__(
        self,
        wavelength: float = 0.532,
        thermal: ThermalConstants | str | None = "reference",
        permittivity: complex | None = None,
        mechanics: ElasticConstants | str | None = "reference",
        film_stress: ArrayLike | Callable[[Any], Any] | None = None,
        expansion: float | None = None,
    ) -> None:
        if expansion is not None:
            thermal = thermal_set(thermal, self.thermal_sets, self.label)
            if thermal is None:
                raise ValueError("The expansion of silicon nitride is part of its thermal set: give one, not None.")
            thermal = replace(thermal, expansion=expansion, source=f"{thermal.source}; α {GIVEN} instead")
        super().__init__(wavelength, thermal, permittivity, mechanics, film_stress)
