"""Oxides: silicon dioxide as a solid film (a thermal or deposited oxide), sapphire as a substrate.

>>> from phofo_sim.materials import thermal_oxide
>>> oxide = thermal_oxide()                       # E, ν, ρ of fused silica; α(T) of a glass quenched from 1300 K
>>> substrate = sapphire_crystal()                # Wachtman's elastic constants, c along z

Amorphous SiO2 expands little and not the same from one glass to another: TPRC's recommended values depend on the
glass's water content and on the temperature it was quenched from (its fictive temperature), and below 200 K the
measurements spread by 2e-5 to 6e-5 in ΔL/L (NBS Monograph 29: "variable from sample to sample"). Against
silicon's contraction that is small: a thermal oxide grown at 950 °C and cooled to 3 K contracts about 3.5e-3
less than the silicon under it, which the choice of glass changes by a few %.

The glasses (`silica_expansion`), from TPRC vol. 13, Touloukian, Kirby, Taylor & Lee, "Thermal Expansion:
Nonmetallic Solids" (1977), Fig. and Table No. 76R, ΔL/L₂₉₃ "accurate to within ±3%", their fits
(cubic in T, in %, shifted to 0 at 293 K) in two ranges:

* ``"type II, 1300 K"`` (default): flame-fused, quenched from 1300 K, 80-1250 K: the glass
  nearest a thermal oxide grown near 1223 K;
* ``"type II, 1900 K"``: the same glass quenched from 1900 K, 80-1250 K;
* ``"SRM 739"``: NBS's reference fused silica (type I, quenched from 1400 K; Hahn & Kirby 1972), 80-1000 K.

Below 80 K none has recommended values: each is continued with the shape of Gibbons, J. Phys. Chem. Solids 11, 246
(1959) (TPRC Data Table 76, curve 36: Amersil vitreous silica, 5-300 K), ΔL/L(T) − ΔL/L(80 K) added to the glass's
value at 80 K (+5.7e-5 from 80 to 5 K).

The elastic constants are those of fused silica, Corning HPFS 7980: E = 72.7 GPa, ν = 0.16, ρ = 2201 kg/m³
(Corning's data sheet, as SPI Supplies and UQG Optics reproduce it; Corning's 2025 brochure rounds E to 73 GPa). A
thermal oxide's E differs by a few % with how it was grown.

For a cooldown sapphire is a substrate, not a region (`sapphire_expansion`: White & Roberts 1983, α along and across
c), for ``mechanics.Cooldown(substrate="sapphire")``: aluminium on sapphire contracts 3.6e-3 more from 293 K to mK.
As a region that moves (a substrate under a piezoelectric film) it is `sapphire_crystal`.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from .base import Constant, Isotropic, Material, expansion_from_strain, given_or, sampled_strain, tprc_fit
from .tensors import proper_rotation, rotate_voigt, trigonal_voigt_matrix, uniaxial_matrix

if TYPE_CHECKING:
    from collections.abc import Callable

    from numpy.typing import ArrayLike, NDArray

OXIDE_ELASTIC = (72.7e9, 0.16, 2201.0)
"""E (Pa), ν and ρ (kg/m³) of fused silica, Corning HPFS 7980 (module docstring)."""
_ELASTIC_SOURCE = "Corning HPFS 7980 fused silica data sheet (E 72.7 GPa, ν 0.16, ρ 2.201 g/cm³)"
OXIDE_DIELECTRIC = 3.9
"""The static relative permittivity of a thermal oxide (`OXIDE_DIELECTRIC_SOURCE`)."""
OXIDE_DIELECTRIC_SOURCE = (
    "thermal SiO2, low frequency: Sze & Ng, Physics of Semiconductor Devices, 3rd ed. (2007), appendix on SiO2"
)

# TPRC 76R: (low range, its fit), (high range, its fit), each a cubic in T in %.
_GLASSES = {
    "type II, 1300 K": (
        (80.0, 293.15, [0.011, -2.303e-4, 9.968e-7, -1.181e-9]),
        (293.15, 1250.0, [-0.022, 8.728e-5, -3.200e-8, 2.347e-12]),
    ),
    "type II, 1900 K": (
        (80.0, 293.15, [0.022, -2.712e-4, 9.456e-7, -9.313e-10]),
        (293.15, 1250.0, [-0.014, 4.028e-5, 2.733e-8, -1.541e-11]),
    ),
    "SRM 739": (
        (80.0, 293.15, [0.008, -1.479e-4, 5.458e-7, -4.773e-10]),
        (293.15, 1000.0, [-0.015, 3.968e-5, 4.666e-8, -3.446e-11]),
    ),
}
# Gibbons 1959 (TPRC Data Table 76, curve 36), ΔL/L₂₉₃ in %, 5-80 K: the shape below 80 K.
_GIBBONS = (
    [5.0, 10.0, 20.0, 30.0, 40.0, 50.0, 60.0, 70.0, 80.0],
    [0.00784, 0.00771, 0.00706, 0.00628, 0.00539, 0.00456, 0.00373, 0.00289, 0.00211],
)


def silica_expansion(glass: str = "type II, 1300 K") -> Callable[[NDArray[np.floating]], NDArray[np.floating]]:
    """α(T) of amorphous SiO2 in 1/K, 5 K up to the end of the glass's data (module docstring).

    Parameters
    ----------
    glass : {"type II, 1300 K", "type II, 1900 K", "SRM 739"}, default "type II, 1300 K"
        The glass of TPRC's recommended values.

    Returns
    -------
    callable
        α(T) for an array of T in K (``expansion_from_strain``).

    Raises
    ------
    ValueError
        For another glass.
    """
    if glass not in _GLASSES:
        raise ValueError(f"glass must be one of {sorted(_GLASSES)}, not {glass!r}.")
    fits = [(low, high, tprc_fit(coefficients)) for low, high, coefficients in _GLASSES[glass]]
    low, _, first = fits[0]
    gibbons_T, gibbons = np.array(_GIBBONS[0][:-1]), np.array(_GIBBONS[1])
    below = first(np.array([low]))[0] + (gibbons[:-1] - gibbons[-1]) / 100  # Gibbons' shape, joined at 80 K
    T, strain = sampled_strain((gibbons_T, below), fits)
    return expansion_from_strain(T, strain, f"SiO2 ({glass})")


def thermal_oxide(
    glass: str = "type II, 1300 K", name: str = "SiO2", dielectric: float = OXIDE_DIELECTRIC
) -> Isotropic:
    """Silicon dioxide as an isotropic solid with α(T): a thermal or deposited oxide film (module docstring).

    Parameters
    ----------
    glass : str, default "type II, 1300 K"
        The glass whose expansion it takes (`silica_expansion`).
    name : str, default "SiO2"
        A label.
    dielectric : float, default 3.9
        The static relative permittivity, for the electrostatics of piezoelectricity (`OXIDE_DIELECTRIC`).

    Returns
    -------
    Isotropic
        E, ν and ρ of fused silica, n = 1.444 (fused silica at 1550 nm), the dielectric constant and α(T).
    """
    E, nu, rho = OXIDE_ELASTIC
    material = Isotropic(
        f"{name} ({glass})", n=1.444, E=E, nu=nu, rho=rho, thermal_expansion=silica_expansion(glass),
        dielectric=dielectric,
        source=f"{_ELASTIC_SOURCE}; α(T): TPRC vol. 13 Table 76R ({glass}), below 80 K Gibbons 1959",
    )  # fmt: skip
    return material.cite("dielectric constant", given_or(dielectric, OXIDE_DIELECTRIC, OXIDE_DIELECTRIC_SOURCE))


# Sapphire (α-Al2O3, single crystal): White & Roberts, High Temp.-High Press. 15, 321 (1983), their recommended
# values from nine studies and their own below 300 K, as the NIST Structural Ceramics Database gives them (record
# Z00627), in 1e-6/K along c and in the ab plane. The record's caution calls them the mean coefficient from 293 K;
# they are the instantaneous α (dL/L dT): 0.006e-6/K at 20 K is the T³ of a solid at low temperature, and as a mean
# from 293 K it would leave sapphire 2e-9 shorter at 20 K than at 293 K, against 6e-4 measured (Burghartz & Schulz,
# J. Nucl. Mater. 212, 1065 (1994), NIST SCD Z00625: mean coefficients of 3.3 and 2.7e-6/K from about 72 K).
_SAPPHIRE_T = [20, 30, 40, 50, 60, 70, 80, 90, 100, 120, 140, 160, 180, 200, 250, 293, 300, 350, 400, 450, 500, 550,
               600, 650, 700, 800, 900, 1000]  # fmt: skip
_SAPPHIRE_C = [0.006, 0.022, 0.054, 0.120, 0.22, 0.35, 0.52, 0.73, 0.98, 1.52, 2.14, 2.72, 3.30, 3.84, 5.01, 5.80,
               5.90, 6.50, 7.08, 7.57, 7.94, 8.30, 8.55, 8.79, 8.97, 9.29, 9.54, 9.70]  # fmt: skip
_SAPPHIRE_AB = [0.003, 0.013, 0.039, 0.08, 0.16, 0.26, 0.40, 0.57, 0.73, 1.15, 1.64, 2.15, 2.70, 3.21, 4.27, 5.06,
                5.15, 5.77, 6.36, 6.81, 7.19, 7.50, 7.72, 7.93, 8.10, 8.36, 8.65, 8.83]  # fmt: skip
SAPPHIRE_CUTS = {"c-plane": "z", "a-plane": "x"}
"""The wafers `sapphire_expansion` knows, and the model's axis along their c axis (the wafer normal z for c-plane)."""


def sapphire_expansion(cut: str = "c-plane") -> Callable[[NDArray[np.floating]], NDArray[np.floating]]:
    """α(T) of single-crystal sapphire as tensor components, for a cooldown on a sapphire wafer.

    White & Roberts 1983 (the comment above): along c and across it, 20-1000 K; below 20 K as T³. ΔL/L from 293
    to 4 K: -7.2e-4 along c, -6.0e-4 across (silicon: -2.2e-4).

    Parameters
    ----------
    cut : {"c-plane", "a-plane"}, default "c-plane"
        The wafer: c along the model's z (normal to the wafer; the plane isotropic), or along x (in the plane).

    Returns
    -------
    callable
        α(T) in 1/K for an array of T in K, shape (len(T), 6): xx, yy, zz, yz, xz, xy. Above 1000 K, the value at
        1000 K, with a warning.

    Raises
    ------
    ValueError
        For another cut.
    """
    from scipy.interpolate import PchipInterpolator

    from ..messages import warn

    if cut not in SAPPHIRE_CUTS:
        raise ValueError(f"cut must be one of {sorted(SAPPHIRE_CUTS)}, not {cut!r}.")
    T = np.array(_SAPPHIRE_T, dtype=float)
    along, across = (PchipInterpolator(T, 1e-6 * np.array(values)) for values in (_SAPPHIRE_C, _SAPPHIRE_AB))
    axis = "xyz".index(SAPPHIRE_CUTS[cut])

    def alpha(at: ArrayLike) -> NDArray[np.floating]:
        at = np.atleast_1d(np.asarray(at, dtype=float))
        if np.any(at > 1000.0 * (1 + 1e-9)):
            warn("The thermal expansion of sapphire is known to 1000 K; above, its value there is used.")
        clipped = np.clip(at, T[0], T[-1])
        cold = np.where(at < T[0], (at / T[0]) ** 3, 1.0)
        values = np.zeros((at.size, 6))
        values[:, :3] = (across(clipped) * cold)[:, None]
        values[:, axis] = along(clipped) * cold
        return values

    return alpha


# Sapphire as an elastic crystal (class -3m, trigonal), in the IEEE axes as `trigonal_voigt_matrix` takes them.
SAPPHIRE_STIFFNESS = (496.8e9, 163.6e9, 110.9e9, -23.5e9, 498.1e9, 147.4e9)
"""c11, c12, c13, c14, c33, c44 in Pa: Wachtman, Tefft, Lam & Stinchfield, J. Res. NBS 64A, 213 (1960), Table 7."""
SAPPHIRE_DENSITY = 3986.0
"""kg/m³, as Wachtman et al. 1960."""
SAPPHIRE_DIELECTRIC = (9.34, 11.58)
"""ε11, ε33 clamped (Auld, Acoustic Fields and Waves in Solids 1 (1973), App. 2)."""
SAPPHIRE_INDEX = 1.746
"""The ordinary refractive index near 1550 nm, for a region that also carries light."""
SAPPHIRE_ELASTIC_SOURCE = "Wachtman et al., J. Res. NBS 64A, 213 (1960), Table 7 (c); Auld 1973, App. 2 (ε)"


def sapphire_crystal(rotation: ArrayLike | None = None, n: float = SAPPHIRE_INDEX) -> Material:
    """Single-crystal sapphire as an elastic solid with its static dielectric constant, c along z by default.

    The substrate of a piezoelectric film (LiNbO3 on sapphire, an HBAR's AlN on sapphire). For its thermal
    expansion in a cooldown see `sapphire_expansion`; for the photothermal cases, ``photothermal.Sapphire``.

    Parameters
    ----------
    rotation : array_like of float, shape (3, 3), optional
        Crystal axes to simulation axes (column j is crystal axis j); default the crystal's (c-plane, a along x).
        ``rotation_about("z", θ + 90)`` puts the a axis along (-sin θ, cos θ, 0).
    n : float, default 1.746
        The refractive index the optics uses.

    Returns
    -------
    Material
        Stiffness, density, dielectric constant (ε11, ε33) and permittivity n².
    """
    R = proper_rotation(rotation)
    return Material(
        "sapphire (c-plane)" if np.allclose(R[:, 2], (0.0, 0.0, 1.0)) else "sapphire",
        permittivity=n**2,
        density=SAPPHIRE_DENSITY,
        stiffness=rotate_voigt(trigonal_voigt_matrix(*SAPPHIRE_STIFFNESS), R),
        dielectric=uniaxial_matrix(*SAPPHIRE_DIELECTRIC, R),
        constants=[
            Constant("(C11, C12, C13, C14, C33, C44)", tuple(v / 1e9 for v in SAPPHIRE_STIFFNESS), "GPa",
                     SAPPHIRE_ELASTIC_SOURCE),
            Constant("density", SAPPHIRE_DENSITY, "kg/m³", SAPPHIRE_ELASTIC_SOURCE),
            Constant("dielectric constant (ε11, ε33)", SAPPHIRE_DIELECTRIC, "", SAPPHIRE_ELASTIC_SOURCE),
        ],
    )  # fmt: skip
