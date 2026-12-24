"""Sapphire (single-crystal α-Al2O3): its light and heat, as an elastic crystal, and its expansion.

>>> sapphire = Sapphire(wavelength=0.532)                    # c along z
>>> a_plane = Sapphire(rotation=crystal_z_at(0))             # another cut: c in the plane, along x
>>> substrate = sapphire_crystal()                           # near 1550 nm, no heat: under a piezoelectric film

As the substrate of a cooldown it is not a region but a name, ``mechanics.Cooldown(substrate="sapphire")``, which takes
`sapphire_expansion`: aluminium on sapphire contracts 3.6e-3 more from 293 K to mK.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from .base import Constant, ThermalConstants
from .dispersive import DispersiveMaterial, crystal_has_mechanics, expansion_constant, named_sets, paper_set
from .optical_data import SAPPHIRE_ORDINARY
from .tensors import proper_rotation, rotate_voigt, trigonal_voigt_matrix, uniaxial_matrix

if TYPE_CHECKING:
    from collections.abc import Callable

    from numpy.typing import ArrayLike, NDArray

# Sapphire as an elastic crystal (class -3m, trigonal), in the IEEE axes as `trigonal_voigt_matrix` takes them.
SAPPHIRE_STIFFNESS = (496.8e9, 163.6e9, 110.9e9, -23.5e9, 498.1e9, 147.4e9)
"""c11, c12, c13, c14, c33, c44 in Pa: Wachtman, Tefft, Lam & Stinchfield, J. Res. NBS 64A, 213 (1960), Table 7."""
SAPPHIRE_DENSITY = 3986.0
"""kg/m³, as Wachtman et al. 1960, with their stiffness (Alkor and NIST SCD Z00625: 3980)."""
SAPPHIRE_DIELECTRIC = (9.34, 11.58)
"""ε11, ε33 clamped (Auld, Acoustic Fields and Waves in Solids 1 (1973), App. 2)."""
SAPPHIRE_INDEX = 1.746
"""The ordinary refractive index near 1550 nm, for a region that also carries light."""
SAPPHIRE_ELASTIC_SOURCE = "Wachtman et al., J. Res. NBS 64A, 213 (1960), Table 7 (c); Auld 1973, App. 2 (ε)"
_SAPPHIRE_REFERENCE = ThermalConstants(
    float(np.sqrt(35.1 * 33.0)),
    779.0,
    density=SAPPHIRE_DENSITY,
    name="reference",
    source="k: √(k∥ k⊥) of 35.1 and 33.0 W/(m K) along and across c at 300 K (Alkor and Korth data sheets; others "
    "give 23-42); c_p: Ditmars et al., J. Res. NBS 87, 159 (1982), SRM 720, 300 K; ρ: Wachtman et al. 1960 (Alkor: 3980)",
)
SAPPHIRE_THERMAL_SETS = named_sets(
    _SAPPHIRE_REFERENCE,
    paper_set(
        "setoura2013",
        "Setoura et al., ACS Nano 7, 7874 (2013), Table S1: k only",
        _SAPPHIRE_REFERENCE,
        conductivity=42.0,
    ),
    paper_set(
        "rouxel2020",
        "Rouxel et al., J. Phys. Chem. C 124, 15625 (2020)",
        _SAPPHIRE_REFERENCE,
        conductivity=25.0,
        volumetric=3.1e6,
    ),
    paper_set(
        "panais2023",
        "Panais et al., J. Phys. Chem. Lett. 14, 5343 (2023): k only",
        _SAPPHIRE_REFERENCE,
        conductivity=25.0,
    ),
    paper_set(
        "barella2021",
        'Barella et al., ACS Nano 15, 2458 (2021), p. 15 ("~20"): k only',
        _SAPPHIRE_REFERENCE,
        conductivity=20.0,
    ),
)
"""Sapphire's thermal sets."""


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


def sapphire_expansion(
    cut: str = "c-plane", rotation: ArrayLike | None = None
) -> Callable[[NDArray[np.floating]], NDArray[np.floating]]:
    """α(T) of single-crystal sapphire as tensor components, for a cooldown on a sapphire wafer.

    White & Roberts 1983 (the comment above): along c and across it, 20-1000 K; below 20 K as T³. ΔL/L from 293
    to 4 K: -7.2e-4 along c, -6.0e-4 across (silicon: -2.2e-4).

    Parameters
    ----------
    cut : {"c-plane", "a-plane"}, default "c-plane"
        The wafer: c along the model's z (normal to the wafer; the plane isotropic), or along x (in the plane).
    rotation : array_like of float, shape (3, 3), optional
        Crystal axes to simulation axes, for any other cut (`Sapphire`); `cut` is then not used.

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
    if rotation is None:
        c = np.eye(3)["xyz".index(SAPPHIRE_CUTS[cut])]
    else:
        c = np.round(proper_rotation(rotation)[:, 2], 12)  # an axis turned onto another is that axis, not 1e-17 off
    c_part = np.outer(c, c)[(0, 1, 2, 1, 0, 0), (0, 1, 2, 2, 2, 1)]
    ab_part = np.array([1, 1, 1, 0, 0, 0.0]) - c_part

    def alpha(at: ArrayLike) -> NDArray[np.floating]:
        at = np.atleast_1d(np.asarray(at, dtype=float))
        if np.any(at > 1000.0 * (1 + 1e-9)):
            warn("The thermal expansion of sapphire is known to 1000 K; above, its value there is used.")
        clipped = np.clip(at, T[0], T[-1])
        cold = np.where(at < T[0], (at / T[0]) ** 3, 1.0)
        return np.outer(across(clipped) * cold, ab_part) + np.outer(along(clipped) * cold, c_part)

    return alpha


class Sapphire(DispersiveMaterial):
    """Sapphire: Malitson & Dodge's ordinary index at a wavelength; isotropic √(k∥ k⊥) for its conductivity;
    Wachtman's stiffness, the static dielectric constants and White & Roberts' α(T), turned by `rotation`.

    Single crystals at room temperature, all of it. The anisotropy of the index and of the conductivity is not modelled:
    `rotation` turns only the stiffness, the dielectric constant and the expansion. No photoelastic constants: for g0
    with a moving sapphire region, leave it out of ``photoelastic_regions``.

    Parameters
    ----------
    wavelength : float, default 0.532
        The vacuum wavelength, in µm (0.20-5.0 µm).
    thermal : str, ThermalConstants or None, default "reference"
        A set of ``SAPPHIRE_THERMAL_SETS``, a ThermalConstants, or None.
    permittivity : complex, optional
        Give a number to replace Malitson & Dodge's.
    rotation : array_like of float, shape (3, 3), optional
        Crystal axes to simulation axes (column j is crystal axis j); default the crystal's (c-plane, a along x).
        ``rotation_about("z", θ + 90)`` puts the a axis along (-sin θ, cos θ, 0).
    mechanics : {"reference"} or None, default "reference"
        None leaves out the stiffness: not a solid.
    """

    label, dispersion, thermal_sets = "sapphire", SAPPHIRE_ORDINARY, SAPPHIRE_THERMAL_SETS

    def __init__(
        self,
        wavelength: float = 0.532,
        thermal: ThermalConstants | str | None = "reference",
        permittivity: complex | None = None,
        rotation: ArrayLike | None = None,
        mechanics: str | None = "reference",
    ) -> None:
        R = proper_rotation(rotation)
        alpha = sapphire_expansion(rotation=R)
        tensors = dict(dielectric=uniaxial_matrix(*SAPPHIRE_DIELECTRIC, R), thermal_expansion=alpha)
        constants = [
            Constant("dielectric constant (ε11, ε33)", SAPPHIRE_DIELECTRIC, "", SAPPHIRE_ELASTIC_SOURCE),
            expansion_constant(alpha, "White & Roberts, High Temp.-High Press. 15, 321 (1983), NIST SCD Z00627"),
        ]
        if crystal_has_mechanics(mechanics, self.label):
            tensors["stiffness"] = rotate_voigt(trigonal_voigt_matrix(*SAPPHIRE_STIFFNESS), R)
            shown = tuple(v / 1e9 for v in SAPPHIRE_STIFFNESS)
            constants.insert(0, Constant("(C11, C12, C13, C14, C33, C44)", shown, "GPa", SAPPHIRE_ELASTIC_SOURCE))
        self._build(wavelength, thermal, permittivity, tuple(constants), **tensors)


def sapphire_crystal(rotation: ArrayLike | None = None, n: float = SAPPHIRE_INDEX) -> Sapphire:
    """`Sapphire` near 1550 nm without its thermal constants (no heat flows in it), c along z by default.

    The substrate of a piezoelectric film (LiNbO3 on sapphire, an HBAR's AlN on sapphire).

    Parameters
    ----------
    rotation : array_like of float, shape (3, 3), optional
        Crystal axes to simulation axes (`Sapphire`).
    n : float, default 1.746
        The refractive index the optics uses.

    Returns
    -------
    Sapphire
        Stiffness, density, dielectric constant (ε11, ε33), α(T) and permittivity n².
    """
    sapphire = Sapphire(1.55, thermal=None, permittivity=n**2, rotation=rotation)
    sapphire.name = (
        "sapphire (c-plane)" if np.allclose(proper_rotation(rotation)[:, 2], (0.0, 0.0, 1.0)) else "sapphire"
    )
    return sapphire
