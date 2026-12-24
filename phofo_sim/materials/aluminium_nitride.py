"""Aluminium nitride: a hexagonal piezoelectric crystal, as a film with c along z.

>>> aln = AluminiumNitride()          # c along z: a sputtered or epitaxial film

Room temperature. Each constant carries its source (``material.summary()``); the values and how they were checked are in
BENCHMARK_DATA.md, "Piezoelectric and electro-optic constants".

* The optics of phofo_sim is isotropic: one refractive index per region. AlN is birefringent; give the index of the
  polarization the light has (`n`), the ordinary one by default.
* No source fixes the sign of r33 against e33 (it depends on the film's polarity, Al- or N-face): no electro-optic
  matrix by default.
* The elastic constants were fitted to surface waves on films, the index is of bulk crystals. The e33 of a sputtered
  film falls with the misalignment of its grains, and its stress is not set here: for a film that was measured, give
  `Material` its own tensors.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from .base import GIVEN, Constant, Material, refractive_index
from .tensors import (
    hexagonal_piezoelectric,
    hexagonal_voigt_matrix,
    proper_rotation,
    rotate_electro_optic,
    rotate_piezoelectric,
    rotate_voigt,
    uniaxial_matrix,
)

if TYPE_CHECKING:
    from collections.abc import Sequence

    from numpy.typing import ArrayLike

ALN_STIFFNESS = (345e9, 125e9, 120e9, 395e9, 118e9)  # c11, c12, c13, c33, c44; c66 = (c11 - c12) / 2 = 110
ALN_PIEZOELECTRIC = (-0.48, -0.58, 1.55)  # e15, e31, e33
ALN_DIELECTRIC = (9.04, 10.73)  # ε11, ε33 clamped: 8.0e-11 and 9.5e-11 F/m
ALN_DENSITY = 3260.0
ALN_INDEX = (2.120, 2.160)  # ordinary, extraordinary at 1550 nm
TSUBOUCHI = (
    "Tsubouchi & Mikoshiba, IEEE Trans. Sonics Ultrason. 32, 634 (1985), doi 10.1109/T-SU.1985.31647, pp. 636-637 "
    "(elastic constants fitted to surface-wave data; their Table II's c11 = 395 GPa is a mislabel of c33)"
)
ALN_INDEX_SOURCE = "Pastrňák & Roskovcová, phys. stat. sol. 14, K5 (1966), Sellmeier at 1550 nm (refractiveindex.info)"
RAHMAN = "Rahman et al., Opt. Mater. Express 16, 1343 (2026), doi 10.1364/OME.590419, Table 1, about 1550 nm"


class AluminiumNitride(Material):
    """Aluminium nitride, wurtzite (6mm), c along z by default (module docstring).

    Parameters
    ----------
    rotation : array_like of float, shape (3, 3), optional
        Crystal axes to simulation axes (`cut`); default c along z.
    n : float or {"ordinary", "extraordinary"}, default "ordinary"
        The refractive index at 1550 nm the optics uses.
    electro_optic : (float, float), optional
        (r13, r33) in m/V, in the convention of the piezoelectric matrix (+c along +z where e33 > 0). Default none:
        the sign of r33 against e33 is not known (module docstring); Rahman et al. 2026 measure +1.04 and -1.52 pm/V
        on an annealed single-crystal film of unknown polarity.
    photoelastic : array_like of float, shape (6, 6), optional
        No published set was found; give one for g0.
    """

    def __init__(
        self,
        rotation: ArrayLike | None = None,
        n: float | str = "ordinary",
        electro_optic: Sequence[float] | None = None,
        photoelastic: ArrayLike | None = None,
    ) -> None:
        R = proper_rotation(rotation)
        index = refractive_index(n, ALN_INDEX)
        constants = [
            Constant("refractive index n", index, "", ALN_INDEX_SOURCE if isinstance(n, str) else GIVEN),
            Constant("density", ALN_DENSITY, "kg/m³", f"{TSUBOUCHI}, their ref. 16"),
            Constant("(C11, C12, C13, C33, C44)", tuple(c / 1e9 for c in ALN_STIFFNESS), "GPa", TSUBOUCHI),
            Constant("piezoelectric (e15, e31, e33)", ALN_PIEZOELECTRIC, "C/m²", TSUBOUCHI),
            Constant("dielectric constant (ε11, ε33), clamped", ALN_DIELECTRIC, "", TSUBOUCHI),
        ]
        r_matrix = None
        if electro_optic is not None:
            r13, r33 = electro_optic
            r_matrix = np.zeros((6, 3))
            r_matrix[0, 2] = r_matrix[1, 2] = r13
            r_matrix[2, 2] = r33
            r_matrix = rotate_electro_optic(r_matrix, R)
            constants.append(Constant("electro-optic (r13, r33)", tuple(electro_optic), "m/V", GIVEN))
        if photoelastic is not None:
            constants.append(Constant("photoelastic p", "a 6 x 6 matrix", "", GIVEN))
        super().__init__(
            name="AlN",
            permittivity=index**2,
            density=ALN_DENSITY,
            stiffness=rotate_voigt(hexagonal_voigt_matrix(*ALN_STIFFNESS), R),
            photoelastic=None if photoelastic is None else rotate_voigt(photoelastic, R),
            constants=constants,
            piezoelectric=rotate_piezoelectric(hexagonal_piezoelectric(*ALN_PIEZOELECTRIC), R),
            dielectric=uniaxial_matrix(*ALN_DIELECTRIC, R),
            electro_optic=r_matrix,
        )
