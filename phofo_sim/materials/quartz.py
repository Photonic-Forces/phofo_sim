"""Crystalline (α) quartz: light, heat, elasticity and piezoelectricity.

>>> quartz = Quartz(wavelength=0.532)
>>> st_x = Quartz(rotation=rotated_y_cut(42.75))      # the ST-X cut

BENCHMARK_DATA.md, "Materials for heat in time and nanoparticles", compares the values with the papers'.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from .base import EPSILON_0, Constant, ThermalConstants
from .dispersive import DispersiveMaterial, crystal_has_mechanics, named_sets, paper_set
from .optical_data import QUARTZ_ORDINARY
from .tensors import proper_rotation, rotate_piezoelectric, rotate_voigt, trigonal_voigt_matrix, uniaxial_matrix

if TYPE_CHECKING:
    from numpy.typing import ArrayLike, NDArray

QUARTZ_DENSITY = 2648.0
"""kg/m³: 2648.22 at 25 °C (IEEE UFFC, "The Constants of Alpha Quartz"); Crystran gives 2649."""
_QUARTZ_REFERENCE = ThermalConstants(
    float(np.sqrt(11.7 * 6.5)),
    744.0,
    density=QUARTZ_DENSITY,
    name="reference",
    source="k: √(k∥ k⊥) of 11.7 and 6.5 W/(m K) along and across c at 293 K (Korth Kristalle); c_p: 744 J/(kg K), "
    "Korth (Crystran gives 710); ρ: IEEE UFFC, 25 °C",
)
QUARTZ_THERMAL_SETS = named_sets(
    _QUARTZ_REFERENCE,
    paper_set(
        "duh2020",
        "Duh et al., Nat. Commun. 11, 4101 (2020), Table 1: ρ and c_p",
        _QUARTZ_REFERENCE,
        heat_capacity=739.0,
        density=2648.0,
    ),
)
"""Crystalline quartz's thermal sets."""
QUARTZ_STIFFNESS = (86.74e9, 6.99e9, 11.91e9, -17.91e9, 107.2e9, 57.94e9)  # c11, c12, c13, c14, c33, c44
QUARTZ_PIEZOELECTRIC = (0.171, -0.0406)  # e11, e14
QUARTZ_DIELECTRIC = (39.21e-12 / EPSILON_0, 41.03e-12 / EPSILON_0)  # ε11, ε33: 4.43, 4.63
BECHMANN = (
    "Bechmann, Phys. Rev. 110, 1060 (1958), doi 10.1103/PhysRev.110.1060, as Royer & Valier-Brasier, Elastic Waves in "
    "Solids 1 (Wiley 2022), Tables 1.6 and 1.8 (c to 0.1 GPa there; c, ε to four digits as Auld, Acoustic Fields and "
    "Waves in Solids 1 (1973), App. 2, gives c; Auld has e14 = -0.0436)"
)


def quartz_piezoelectric(e11: float, e14: float) -> NDArray[np.floating]:
    """The 3 x 6 piezoelectric matrix of class 32 (quartz): rows (e11, -e11, 0, e14, 0, 0), (0, 0, 0, 0, -e14, -e11),
    and zero.

    Parameters
    ----------
    e11, e14 : float
        C/m².

    Returns
    -------
    ndarray of float, shape (3, 6)
        e.
    """
    e = np.zeros((3, 6))
    e[0, 0], e[0, 1], e[0, 3] = e11, -e11, e14
    e[1, 4], e[1, 5] = -e14, -e11
    return e


def quartz_mechanics(rotation: ArrayLike | None = None) -> tuple[dict, list[Constant]]:
    """Right-handed α-quartz (class 32) in the IEEE axes, turned by `rotation`: the stiffness, e and ε^S that
    `Quartz` takes (``Quartz(rotation=rotated_y_cut(42.75))`` for ST-X), and their constants.

    Parameters
    ----------
    rotation : array_like of float, shape (3, 3), optional
        Crystal axes to simulation axes; default the crystal's.

    Returns
    -------
    dict
        ``stiffness``, ``piezoelectric`` and ``dielectric`` for `Material`.
    list of Constant
        Their values and source.
    """
    R = proper_rotation(rotation)
    constants = [
        Constant("(C11, C12, C13, C14, C33, C44)", tuple(c / 1e9 for c in QUARTZ_STIFFNESS), "GPa", BECHMANN),
        Constant("piezoelectric (e11, e14)", QUARTZ_PIEZOELECTRIC, "C/m²", BECHMANN),
        Constant("dielectric constant (ε11, ε33)", tuple(round(d, 3) for d in QUARTZ_DIELECTRIC), "", BECHMANN),
    ]
    tensors = dict(
        stiffness=rotate_voigt(trigonal_voigt_matrix(*QUARTZ_STIFFNESS), R),
        piezoelectric=rotate_piezoelectric(quartz_piezoelectric(*QUARTZ_PIEZOELECTRIC), R),
        dielectric=uniaxial_matrix(*QUARTZ_DIELECTRIC, R),
    )
    return tensors, constants


class Quartz(DispersiveMaterial):
    """Crystalline (α) quartz: Ghosh's ordinary index at a wavelength; isotropic √(k∥ k⊥) for its conductivity;
    Bechmann's stiffness, piezoelectric and dielectric constants, turned by `rotation`
    (`quartz_mechanics`).

    For heat spreading from a source on a face cut across the c axis, a half-space of √(k∥ k⊥) has the same steady
    response as the crystal; the anisotropy of the index and of the conductivity is not modelled, the thermal
    expansion is not given (heating a quartz region for its stress raises: give the set an ``expansion``), and `rotation`
    turns only the mechanical and electrical constants (ST-X: ``rotation=rotated_y_cut(42.75)``).

    Parameters
    ----------
    wavelength : float, default 0.532
        The vacuum wavelength, in µm (0.198-2.05 µm).
    thermal : str, ThermalConstants or None, default "reference"
        A set of ``QUARTZ_THERMAL_SETS``, a ThermalConstants, or None.
    permittivity : complex, optional
        Give a number to replace Ghosh's.
    rotation : array_like of float, shape (3, 3), optional
        Crystal axes to simulation axes; default the crystal's.
    mechanics : {"reference"} or None, default "reference"
        None leaves out the stiffness and the piezoelectric matrix: not a solid.
    """

    label, dispersion, thermal_sets = "quartz", QUARTZ_ORDINARY, QUARTZ_THERMAL_SETS

    def __init__(
        self,
        wavelength: float = 0.532,
        thermal: ThermalConstants | str | None = "reference",
        permittivity: complex | None = None,
        rotation: ArrayLike | None = None,
        mechanics: str | None = "reference",
    ) -> None:
        tensors, constants = quartz_mechanics(rotation)
        if not crystal_has_mechanics(mechanics, self.label):
            tensors = {"dielectric": tensors["dielectric"]}
            constants = constants[-1:]
        self._build(wavelength, thermal, permittivity, extra=tuple(constants), **tensors)
