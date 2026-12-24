"""Gallium phosphide: a cubic piezoelectric crystal.

>>> gap = GaP()          # [100] along x, as GaAs

Room temperature. Each constant carries its source (``material.summary()``); the values and how they were checked are in
BENCHMARK_DATA.md, "Piezoelectric and electro-optic constants".

The equations of piezoelectricity do not change when e and the potential both change sign, but e, r and the
photoelastic p meet in g0, so their signs must come from one axis convention. GaP's e14 and r41 are both negative with
Ga at the origin and P at +(a/4)(1, 1, 1) (Nelson & Turner 1968, who say so).
"""

from __future__ import annotations

from typing import TYPE_CHECKING

from .base import Constant, Material, given_or
from .tensors import cubic_voigt_matrix, rotate_voigt, rotation_about, zincblende_tensors

if TYPE_CHECKING:
    from collections.abc import Sequence


IOFFE = "Ioffe NSM archive"
GAP_CUBIC = (140.5e9, 62.0e9, 70.3e9)
GAP_DENSITY = 4138.0
GAP_E14 = -0.10
GAP_DIELECTRIC = 11.1
GAP_R41 = -0.97e-12
GAP_PHOTOELASTIC = (-0.23, -0.13, -0.10)
GAP_INDEX = 3.05
GAP_SOURCES = {
    "stiffness": f"{IOFFE}, after Yogurtcu et al. 1981",
    "density": IOFFE,
    "e14": f"{IOFFE}; Stockill et al., Nat. Commun. 13, 6583 (2022) simulate with it. Sign with Ga at the origin "
    "(Nelson & Turner 1968: e, r and p all negative in their convention)",
    "dielectric": f"{IOFFE}: static, 300 K",
    "r41": "Nelson & Turner, J. Appl. Phys. 39, 3337 (1968), doi 10.1063/1.1656779: clamped, 632.8 nm (10% "
    "dispersion from 0.56 to 3.39 µm)",
    "photoelastic": "Mytsyk et al., Appl. Opt. 54, 8546 (2015), 632.8 nm, as Schneider et al., Optica 6, 577 (2019) "
    "quote them (they extrapolate p12 - p11 = 0.10 and p44 = -0.08 to 1550 nm)",
    "n": "Bond, J. Appl. Phys. 36, 1674 (1965), 1550 nm, as Schneider et al. 2019 quote it",
}


class GaP(Material):
    """Gallium phosphide at room temperature (module docstring), cubic, [100] at `orientation` from x.

    Parameters
    ----------
    orientation : float, default 0.0
        Degrees between the crystal [100] axis and x.
    n : float, default 3.05
        Refractive index at 1550 nm.
    photoelastic : (float, float, float), default (-0.23, -0.13, -0.10)
        (p11, p12, p44).
    piezoelectric : float or None, default -0.10
        e14 in C/m²; None or 0 for a GaP without piezoelectricity.
    electro_optic : float or None, default -0.97e-12
        r41 in m/V; None or 0 for none.
    """

    def __init__(
        self,
        orientation: float = 0.0,
        n: float = GAP_INDEX,
        photoelastic: Sequence[float] = GAP_PHOTOELASTIC,
        piezoelectric: float | None = GAP_E14,
        electro_optic: float | None = GAP_R41,
    ) -> None:
        R = rotation_about("z", orientation)
        constants = [
            Constant("refractive index n", n, "", given_or(n, GAP_INDEX, GAP_SOURCES["n"])),
            Constant("density", GAP_DENSITY, "kg/m³", GAP_SOURCES["density"]),
            Constant("(C11, C12, C44)", tuple(c / 1e9 for c in GAP_CUBIC), "GPa", GAP_SOURCES["stiffness"]),
            Constant(
                "(p11, p12, p44)",
                tuple(photoelastic),
                "",
                given_or(photoelastic, GAP_PHOTOELASTIC, GAP_SOURCES["photoelastic"]),
            ),
            Constant("dielectric constant (static)", GAP_DIELECTRIC, "", GAP_SOURCES["dielectric"]),
            Constant("orientation of [100] from x", orientation, "degrees", "given"),
        ]
        e_matrix, r_matrix = zincblende_tensors(piezoelectric, electro_optic, R)
        if e_matrix is not None:
            source = given_or(piezoelectric, GAP_E14, GAP_SOURCES["e14"])
            constants.append(Constant("piezoelectric e14", piezoelectric, "C/m²", source))
        if r_matrix is not None:
            source = given_or(electro_optic, GAP_R41, GAP_SOURCES["r41"])
            constants.append(Constant("electro-optic r41", electro_optic, "m/V", source))
        super().__init__(
            name=f"GaP ([100] at {orientation:g}° from x)",
            permittivity=n**2,
            density=GAP_DENSITY,
            stiffness=rotate_voigt(cubic_voigt_matrix(*GAP_CUBIC), R),
            photoelastic=rotate_voigt(cubic_voigt_matrix(*photoelastic), R),
            constants=constants,
            piezoelectric=e_matrix,
            dielectric=GAP_DIELECTRIC,
            electro_optic=r_matrix,
        )
