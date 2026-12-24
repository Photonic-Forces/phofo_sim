"""Lead zirconate titanate (PZT) ceramics, for the classic piezoelectric checks."""

from __future__ import annotations

from typing import TYPE_CHECKING

from .base import EPSILON_0, Constant, Material
from .tensors import (
    hexagonal_piezoelectric,
    hexagonal_voigt_matrix,
    proper_rotation,
    rotate_piezoelectric,
    rotate_voigt,
    uniaxial_matrix,
)

if TYPE_CHECKING:
    from numpy.typing import ArrayLike

PZT_GRADES = {
    # c^E (c11, c12, c13, c33, c44) in Pa, e (e15, e31, e33) in C/m², ε^S (ε11, ε33) relative, ρ in kg/m³
    "PZT-4": dict(
        stiffness=(139e9, 78e9, 74e9, 115e9, 25.6e9),
        piezoelectric=(12.7, -5.2, 15.1),
        dielectric=(650e-11 / EPSILON_0, 560e-11 / EPSILON_0),
        density=7500.0,
        source="Jaffe & Berlincourt, Proc. IEEE 53, 1372 (1965), as Royer & Valier-Brasier, Elastic Waves in Solids 1 "
        "(Wiley 2022), Tables 1.6 and 1.8 (c66 30.5 GPa = (c11 - c12) / 2)",
    ),
    "PZT-5H": dict(
        stiffness=(126e9, 79.5e9, 84.1e9, 117e9, 23.0e9),
        piezoelectric=(17.0, -6.5, 23.3),
        dielectric=(1700.0, 1470.0),
        density=7500.0,
        source="Berlincourt, Curran & Jaffe 1964, as Auld, Acoustic Fields and Waves in Solids 1 (1973), App. 2 "
        "(A.1, A.5, B.3, C.2)",
    ),
}


class PZT(Material):
    """A poled lead zirconate titanate ceramic (∞mm, the pattern of 6mm), poled along the crystal z turned by
    `rotation` (``cut``, `rotation_about`): z along the simulation's z by default.

    Parameters
    ----------
    grade : {"PZT-4", "PZT-5H"}, default "PZT-4"
        The constants (`PZT_GRADES`).
    rotation : array_like of float, shape (3, 3), optional
        Poling axes to simulation axes.
    """

    def __init__(self, grade: str = "PZT-4", rotation: ArrayLike | None = None) -> None:
        if grade not in PZT_GRADES:
            raise ValueError(f"grade must be one of {sorted(PZT_GRADES)}, not {grade!r}.")
        data = PZT_GRADES[grade]
        R = proper_rotation(rotation)
        eps = data["dielectric"]
        constants = [
            Constant("density", data["density"], "kg/m³", data["source"]),
            Constant("(C11, C12, C13, C33, C44)", tuple(c / 1e9 for c in data["stiffness"]), "GPa", data["source"]),
            Constant("piezoelectric (e15, e31, e33)", data["piezoelectric"], "C/m²", data["source"]),
            Constant("dielectric constant (ε11, ε33), clamped", tuple(round(d, 1) for d in eps), "", data["source"]),
        ]
        super().__init__(
            name=grade,
            permittivity=6.0,  # a placeholder: no optics in a ceramic
            density=data["density"],
            stiffness=rotate_voigt(hexagonal_voigt_matrix(*data["stiffness"]), R),
            constants=constants,
            piezoelectric=rotate_piezoelectric(hexagonal_piezoelectric(*data["piezoelectric"]), R),
            dielectric=uniaxial_matrix(*eps, R),
        )
