"""Aluminium: Rakić's ε, and its thermal and elastic constants.

BENCHMARK_DATA.md, "Materials for heat in time and nanoparticles", compares the values with the papers'.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from .base import ElasticConstants, ThermalConstants
from .dispersive import CONDUCTOR, KAYE_LABY, DispersiveSolid, named_sets, paper_set
from .expansion import TPRC_METALS, TprcExpansion, tprc_fit
from .optical_data import ALUMINIUM

if TYPE_CHECKING:
    from collections.abc import Callable

ALUMINIUM_DENSITY = 2699.0
"""kg/m³, NIST XCOM Table 1."""
ALUMINIUM_ELASTIC_SETS = named_sets(
    ElasticConstants(70e9, 0.35, "reference", KAYE_LABY),
    ElasticConstants(78e9, 0.35, "4K", "Kamm & Alers, JAP 35, 327 (1964), Voigt-Reuss-Hill"),
)
"""Aluminium's elastic sets: bulk polycrystals at 20 °C and at 0-4 K (ν as at room temperature)."""
# Below 293 K: NBS Monograph 29 (Corruccini & Gniewek 1961), Table 2.1, 10-293 K, 10⁵ (L₂₉₃ - L_T) / L₂₉₃ as -ΔL/L in
# 1e-3 % (mainly Altman, Rubin & Johnston 1954): -0.415 % at 0-20 K, as NIST's fit for 6061-T6 (-0.41545 %); TPRC's
# table has -0.418 % at 5 K, its fit 5-300 K -0.4224 % (1 % off its own table, so not used). Above: TPRC 1R's fit
# 300-900 K (in T - 300), which gives +0.0015 % at 293 K.
ALUMINIUM_EXPANSION = TprcExpansion(
    [10, 20, 30, 40, 50, 60, 70, 80, 90, 100, 120, 140, 160, 180, 200, 220, 240, 260, 273, 280, 293.15],
    -1e-3
    * np.array([415, 415, 414, 413, 410, 405, 399, 391, 381, 370, 343, 312, 277, 240, 201, 160, 118, 75, 45, 30, 0]),
    [(295.0, 900.0, tprc_fit([0.018, 2.364e-3, 4.164e-7, 8.270e-10], 300.0))],
)
"""Aluminium's ΔL/L₂₉₃ (NBS Monograph 29; above 293 K `expansion.TPRC_METALS`)."""
_ALUMINIUM_REFERENCE = ThermalConstants(
    237.0,
    24.209 / 26.9815e-3,
    density=ALUMINIUM_DENSITY,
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


class Aluminium(DispersiveSolid):
    """Aluminium: Rakić's ε at a wavelength, its thermal and elastic constants, and α(T).

    **What the data are of.** ε is of evaporated films. The thermal and elastic constants and α(T) are of the bulk
    metal: evaporated films are 15-30 % softer (E 45-75 GPa) and conduct heat less well the thinner they are. For a film
    give its own `ElasticConstants` and `ThermalConstants` where you know them.

    Parameters
    ----------
    wavelength : float, default 0.532
        The vacuum wavelength, in µm (the rows of Rakić's table kept here: 0.310-1.771 µm).
    thermal : str, ThermalConstants or None, default "reference"
        A set of ``ALUMINIUM_THERMAL_SETS``, a ThermalConstants, or None.
    permittivity : complex, optional
        Give a number to replace Rakić's.
    mechanics : str, ElasticConstants or None, default "reference"
        A set of ``ALUMINIUM_ELASTIC_SETS`` ("reference" at 20 °C, or "4K"), an ElasticConstants, or None: not a solid.
    film_stress : float, array_like of 6 float, or callable, optional
        The stress of the film before release, in Pa (`film_stress_voigt` for its forms).
    """

    label, dispersion, thermal_sets = "Al", ALUMINIUM, ALUMINIUM_THERMAL_SETS
    elastic_sets, static_dielectric = ALUMINIUM_ELASTIC_SETS, CONDUCTOR
    is_metal = True

    def _expansion(self) -> tuple[Callable, str]:
        return ALUMINIUM_EXPANSION.alpha("Al"), f"below 293 K NBS Monograph 29, Table 2.1; above, {TPRC_METALS}"
