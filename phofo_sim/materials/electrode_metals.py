"""Electrode metals as isotropic solids, for the electrodes of piezoelectric devices (thin films on a resonator).

An electrode here has no light and no heat: ε = 1, and no thermal constants. For gold or aluminium that light or heat
reaches take `Gold` or `Aluminium`: the same E, ν, ρ and α(T), which are kept there. Nb, Ti and MoRe have no optical or
thermal data in the package.

>>> from phofo_sim.materials import electrode_metal
>>> nb = electrode_metal("Nb")                    # E, ν, ρ of polycrystalline niobium at room temperature
>>> electrode_metal("Al", temperature="4K")       # the moduli extrapolated to 0-4 K

The moduli are those of bulk polycrystals; thin films differ, and each entry says by how much they are known to. No
value here was measured on a film: give `electrode_metal` the film's own E (``youngs_modulus``) and stress
(``film_stress``) where they matter. For a thin electrode on a resonator the mass matters more than the stiffness, and
the density is good to 1-2 % (but MoRe's: the films are Mo-Re 50/50 or 60/40, by weight or by atom, often not said;
Katahara's Mo-29 at.% Re is about 44 % Re by weight). An electrode is a region of the metal whose faces are named
``electrode<anything>`` (physics/piezo); its permittivity here is 1, which does not matter inside a conductor::

    =====  ======  =====  ======  =====================================================================
    metal  E GPa   ν      ρ       film uncertainty and source
    =====  ======  =====  ======  =====================================================================
    Nb     105     0.40   8570    sputtered ±15 % (oxygen stiffens, fine grains soften); Kaye & Laby
    Al     70      0.35   2699    evaporated 15-30 % softer (45-75 GPa); Kaye & Laby
    Au     78      0.44   19320   evaporated about 60 GPa; Kaye & Laby
    Ti     116     0.32   4540    ±30 %; Kaye & Laby
    MoRe   341     0.30   13141   Mo-29 at.% Re single crystal (Katahara 1981), Voigt-Reuss-Hill; no film data
    =====  ======  =====  ======  =====================================================================

Each but MoRe has α(T) for a cooldown (``mechanics.Cooldown``): TPRC's recommended values (`metal_expansion`):
ΔL/L from 293 to 4 K is -0.418 % for Al, -0.327 % Au, -0.147 % Nb, -0.153 % Ti (silicon: -0.022 %).

At 4 K: Nb 113 GPa (Simmons & Wang's 4.2 K constants, Voigt-Reuss-Hill; +7 % as Collin et al. find), Al 78 GPa
(Kamm & Alers, 0 K extrapolated), Au 85 GPa, Ti 131 GPa; ν and ρ as at room temperature.
"""

from __future__ import annotations

from typing import TYPE_CHECKING, NamedTuple

import numpy as np

from .aluminium import ALUMINIUM_DENSITY, ALUMINIUM_ELASTIC_SETS, ALUMINIUM_EXPANSION
from .base import ElasticConstants, Isotropic
from .dispersive import KAYE_LABY, NIST_DENSITY
from .expansion import TPRC_METALS, TprcExpansion, tprc_fit
from .gold import GOLD_DENSITY, GOLD_ELASTIC_SETS, GOLD_EXPANSION

if TYPE_CHECKING:
    from collections.abc import Callable, Mapping
    from typing import Any

    from numpy.typing import ArrayLike, NDArray


class ElectrodeMetal(NamedTuple):
    """The constants of one electrode metal (a tuple in this order, as `ELECTRODE_METALS` held them before)."""

    room: float
    """Young's modulus E at 20 °C, Pa."""
    cold: float
    """E at 0-4 K, Pa."""
    poisson_ratio: float
    """ν."""
    density: float
    """ρ, kg/m³."""
    source: str
    """Of the moduli."""
    density_source: str
    """Of the density."""


def _of(sets: Mapping[str, ElasticConstants], density: float) -> ElectrodeMetal:
    """The row of a metal that has a file of its own."""
    room, cold = sets["reference"], sets["4K"]
    return ElectrodeMetal(
        room.youngs_modulus, cold.youngs_modulus, room.poisson_ratio, density, f"{room.source}; 4 K: {cold.source}",
        NIST_DENSITY,
    )  # fmt: skip


ELECTRODE_METALS = {
    "Nb": ElectrodeMetal(105e9, 113e9, 0.40, 8570.0, KAYE_LABY + "; 4 K: Simmons & Wang (1971) c_ij, Voigt-Reuss-Hill",
                         NIST_DENSITY),
    "Al": _of(ALUMINIUM_ELASTIC_SETS, ALUMINIUM_DENSITY),
    "Au": _of(GOLD_ELASTIC_SETS, GOLD_DENSITY),
    "Ti": ElectrodeMetal(116e9, 131e9, 0.32, 4540.0, KAYE_LABY + "; 4 K: Fisher & Renken, PR 135, A482 (1964)",
                         NIST_DENSITY),
    "MoRe": ElectrodeMetal(
        341e9, 341e9, 0.30, 13141.0,
        "Katahara, Manghnani & Devnani, JAP 52 (1981), doi 10.1063/1.329159, Table I: Mo-29 at.% Re at 25 °C, "
        "c11 458.0, c12 203.4 (from C' 127.3), c44 133.4 GPa, Voigt-Reuss-Hill; 4 K not measured (room value)",
        "Katahara et al. 1981, Table I (from Knapton's x-ray density curve)",
    ),
}  # fmt: skip


def electrode_metal(
    name: str,
    temperature: str = "room",
    youngs_modulus: float | None = None,
    film_stress: ArrayLike | Callable[[Any], Any] | None = None,
) -> Isotropic:
    """An electrode metal as an isotropic solid (module docstring).

    Parameters
    ----------
    name : {"Nb", "Al", "Au", "Ti", "MoRe"}
        The metal.
    temperature : {"room", "4K"}, default "room"
        The moduli at 20 °C or at 0-4 K.
    youngs_modulus : float, optional
        E in Pa, to replace the table's (a film's, or a sensitivity check).
    film_stress : float, array_like of 6 float, or callable, optional
        The stress of the film before release, in Pa (`Material`; `film_stress_voigt` for its forms).

    Returns
    -------
    Isotropic
        With E, ν, ρ, a relative permittivity of 1 and α(T) where known.

    Raises
    ------
    ValueError
        For another metal or temperature.
    """
    if name not in ELECTRODE_METALS:
        raise ValueError(f"name must be one of {sorted(ELECTRODE_METALS)}, not {name!r}.")
    if temperature not in ("room", "4K"):
        raise ValueError(f'temperature must be "room" or "4K", not {temperature!r}.')
    metal = ELECTRODE_METALS[name]
    E = youngs_modulus if youngs_modulus is not None else (metal.room if temperature == "room" else metal.cold)
    given = "given" if youngs_modulus is not None else metal.source
    return Isotropic(
        f"{name} (electrode, {temperature})",
        permittivity=1.0,
        E=E,
        nu=metal.poisson_ratio,
        rho=metal.density,
        source=f"E: {given}; ρ: {metal.density_source}" + (f"; α(T): {TPRC_METALS}" if name in _EXPANSION_DATA else ""),
        film_stress=film_stress,
        dielectric=1.0,
        thermal_expansion=metal_expansion(name),
    )


# Thermal expansion, for a cooldown (mechanics.Cooldown): the recommended values of TPRC (`expansion.TPRC_METALS`),
# ±3 % (Nb ±5 % above 1200 K). Al and Au: their own files.
_EXPANSION_DATA = {
    "Al": ALUMINIUM_EXPANSION,
    "Au": GOLD_EXPANSION,
    # 35R: the table to 50 K, the fits 100-293 K and 293-2300 K (here to 1500 K).
    "Nb": TprcExpansion(
        [5.0, 25.0, 50.0],
        [-0.147, -0.147, -0.144],
        [
            (100.0, 293.15, tprc_fit([-0.125, 5.164e-4, 9.858e-7, -1.525e-9], 100.0)),
            (295.0, 1500.0, tprc_fit([0.0, 7.265e-4, 1.026e-7, -1.032e-11], 293.0)),
        ],
    ),
    # 57R, polycrystalline: the table to 100 K, the fit 150-1156 K (in T); α-Ti up to its transition.
    "Ti": TprcExpansion(
        [5.0, 25.0, 50.0, 100.0],
        [-0.153, -0.153, -0.151, -0.136],
        [(150.0, 1150.0, tprc_fit([-0.198, 5.072e-4, 6.500e-7, -2.203e-10]))],
    ),
}


def metal_expansion(name: str) -> Callable[[NDArray[np.floating]], NDArray[np.floating]] | None:
    """α(T) of an electrode metal in 1/K, for a cooldown: TPRC's recommended values (module comment above).

    Parameters
    ----------
    name : {"Al", "Au", "Nb", "Ti", "MoRe"}
        The metal.

    Returns
    -------
    callable or None
        α(T) for an array of T in K (``expansion_from_strain``); None for MoRe (no data).
    """
    if name not in _EXPANSION_DATA:
        return None
    return _EXPANSION_DATA[name].alpha(name)
