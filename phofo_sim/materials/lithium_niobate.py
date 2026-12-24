"""Lithium niobate: a trigonal piezoelectric and electro-optic crystal, in any cut.

>>> ln = LithiumNiobate(rotation=cut("x", 30))        # X-cut film, turned 30° in its plane
>>> saw = LithiumNiobate(rotation=rotated_y_cut(128))  # 128° Y-X, the surface-wave cut

Room temperature. Each constant carries its source (``material.summary()``); the values and how they were checked are in
BENCHMARK_DATA.md, "Piezoelectric and electro-optic constants".

* The optics of phofo_sim is isotropic: one refractive index per region. LiNbO3 is birefringent; give the index of the
  polarization the light has (`n`), the ordinary one by default.
* c14, e22, r22, p14 and p41 change sign together under a turn of 180° about z; all come here from sets with c14 > 0.
* The photoelastic constants of thin films can be far from bulk (30 to 70% of bulk, Sarabalis et al., APL Photonics 5,
  086104 (2020)); the bulk values are the default.
"""

from __future__ import annotations

from typing import TYPE_CHECKING, NamedTuple

import numpy as np

from .base import EPSILON_0, GIVEN, Constant, Material, refractive_index
from .tensors import (
    proper_rotation,
    rotate_electro_optic,
    rotate_piezoelectric,
    rotate_voigt,
    trigonal_piezoelectric,
    trigonal_voigt_matrix,
    uniaxial_matrix,
)

if TYPE_CHECKING:
    from numpy.typing import ArrayLike, NDArray

LN_STIFFNESS = (198.4e9, 54.72e9, 65.13e9, 7.88e9, 227.9e9, 59.65e9)  # c11, c12, c13, c14, c33, c44
LN_PIEZOELECTRIC = (3.69, 2.42, 0.30, 1.77)  # e15, e22, e31, e33
LN_DIELECTRIC = (45.6, 26.3)  # ε11, ε33 clamped (404e-12 and 233e-12 F/m)
LN_DENSITY = 4636.0
LN_ELECTRO_OPTIC = (9e-12, 3e-12, 31e-12, 28e-12)  # r13, r22, r33, r51, clamped, 633 nm
LN_PHOTOELASTIC = dict(p11=-0.023, p12=0.076, p13=0.147, p14=0.057, p31=0.157, p33=0.141, p41=0.051, p44=0.126)
LN_INDEX = (2.2112, 2.1381)  # ordinary, extraordinary at 1550 nm, 24.5 °C
# Warner, Onoe & Coquin, JASA 42, 1223 (1967), as Royer & Valier-Brasier, Elastic Waves in Solids 1 (2022), Tables 1.6
# and 1.8, list them; c66 = (c11 - c12) / 2 = 75 GPa. The surface-wave tables (3488 m/s on YZ) are computed in this set.
LN_WARNER = dict(
    stiffness=(203e9, 53e9, 75e9, 9e9, 245e9, 60e9),
    piezoelectric=(3.7, 2.5, 0.2, 1.3),
    dielectric=(38.9e-11 / EPSILON_0, 25.7e-11 / EPSILON_0),  # 38.9 and 25.7 × 10⁻¹¹ F/m
    density=4700.0,
)
# Andrushchak et al., J. Appl. Phys. 106, 073510 (2009), Table II, pure LiNbO3 (sample 1), from sound speeds; ε
# measured at constant strain, ρ measured. Their d15 66.6 and d22 20.1 pC/N follow from this set.
LN_ANDRUSHCHAK = dict(
    stiffness=(199.2e9, 54.7e9, 70e9, 7.9e9, 240e9, 59.9e9),
    piezoelectric=(3.67, 2.38, 0.34, 1.6),
    dielectric=(44.0, 27.9),
    density=4628.0,
)
ANDRUSHCHAK = "Andrushchak et al., J. Appl. Phys. 106, 073510 (2009), doi 10.1063/1.3238507, Table II (sample 1)"
WARNER = (
    "Warner, Onoe & Coquin, JASA 42, 1223 (1967), doi 10.1121/1.1910709, as Royer & Valier-Brasier, Elastic Waves in "
    "Solids 1 (Wiley 2022), Tables 1.6 and 1.8 (and Ogi et al. 2002, Table III)"
)
KOVACS = (
    "Kovacs et al., IEEE Ultrason. Symp. 1990, 435, doi 10.1109/ULTSYM.1990.171403, as Ogi et al., J. Appl. Phys. "
    "92, 2451 (2002), Table III list them (c66 = (c11 - c12) / 2 = 71.84 GPa)"
)
OGI = "Ogi et al., J. Appl. Phys. 92, 2451 (2002), doi 10.1063/1.1497702 (measured)"
CRYSTAL_TECHNOLOGY = "Crystal Technology data sheet DC-12 (1999): clamped r at 633 nm; Sellmeier at 1550 nm, 24.5 °C"
KRUPYCH = (
    "Krupych et al., Appl. Opt. 53, B1 (2014), 633 nm, as Mys et al., arXiv:1508.01075 quote them (c14 > 0, the "
    "mirror plane normal to x)"
)


class ElasticSet(NamedTuple):
    """One set of LiNbO3's elastic, piezoelectric and dielectric constants and density (`LN_SETS`)."""

    stiffness: tuple[float, ...]
    """c11, c12, c13, c14, c33, c44 in Pa."""
    piezoelectric: tuple[float, ...]
    """e15, e22, e31, e33 in C/m²."""
    dielectric: tuple[float, float]
    """ε11, ε33, clamped."""
    density: float
    """kg/m³."""
    source: str
    """Of the constants."""
    density_source: str
    """Of the density."""
    label: str
    """Added to the material's name."""


LN_SETS = {
    "kovacs": ElasticSet(LN_STIFFNESS, LN_PIEZOELECTRIC, LN_DIELECTRIC, LN_DENSITY, KOVACS, OGI, ""),
    "warner": ElasticSet(**LN_WARNER, source=WARNER, density_source=WARNER, label=" (Warner)"),
    "andrushchak": ElasticSet(**LN_ANDRUSHCHAK, source=ANDRUSHCHAK, density_source=ANDRUSHCHAK, label=" (Andrushchak)"),
}
"""The sets `LithiumNiobate` takes by name."""


def trigonal_photoelastic(p: dict[str, float]) -> NDArray[np.floating]:
    """The 6 x 6 photoelastic matrix of class 3m in the IEEE axes, p66 = (p11 - p12) / 2.

    Rows: (p11, p12, p13, p14, 0, 0), (p12, p11, p13, -p14, 0, 0), (p31, p31, p33, 0, 0, 0),
    (p41, -p41, 0, p44, 0, 0), (0, 0, 0, 0, p44, p41), (0, 0, 0, 0, p14, p66).

    Parameters
    ----------
    p : dict of str to float
        p11, p12, p13, p14, p31, p33, p41, p44.

    Returns
    -------
    ndarray of float, shape (6, 6)
        The matrix.
    """
    m = np.zeros((6, 6))
    m[0, :4] = p["p11"], p["p12"], p["p13"], p["p14"]
    m[1, :4] = p["p12"], p["p11"], p["p13"], -p["p14"]
    m[2, :3] = p["p31"], p["p31"], p["p33"]
    m[3, [0, 1, 3]] = p["p41"], -p["p41"], p["p44"]
    m[4, 4], m[4, 5] = p["p44"], p["p41"]
    m[5, 4], m[5, 5] = p["p14"], (p["p11"] - p["p12"]) / 2
    return m


def trigonal_electro_optic(r13: float, r22: float, r33: float, r51: float) -> NDArray[np.floating]:
    """The 6 x 3 electro-optic matrix of class 3m in the IEEE axes: the transpose of `trigonal_piezoelectric`'s
    pattern, r_xx,y = -r22, r_yy,y = r22, r_xy,x = -r22, r_xx,z = r_yy,z = r13, r_zz,z = r33, r_yz,y = r_xz,x = r51.

    Parameters
    ----------
    r13, r22, r33, r51 : float
        The constants, m/V.

    Returns
    -------
    ndarray of float, shape (6, 3)
        r_Ik.
    """
    return trigonal_piezoelectric(r51, r22, r13, r33).T


class LithiumNiobate(Material):
    """Congruent lithium niobate (3m), crystal axes as the IEEE standard's, turned by `rotation` (module docstring).

    Parameters
    ----------
    rotation : array_like of float, shape (3, 3), optional
        Crystal axes to simulation axes (`cut`); default the crystal's (Z-cut).
    n : float or {"ordinary", "extraordinary"}, default "ordinary"
        The refractive index at 1550 nm the optics uses.
    electro_optic : bool, default True
        The clamped r at 633 nm (no set at 1550 nm was found; r33 falls by about 10% to 1550 nm).
    photoelastic : bool or array_like, default True
        Bulk p at 633 nm (True), none (False), or a 6 x 6 matrix in the crystal axes (a thin film's).
    constants : {"kovacs", "warner", "andrushchak"}, default "kovacs"
        The elastic, piezoelectric and dielectric set, and the density: Kovacs et al. 1990 with Ogi's measured
        density, Warner et al. 1967 (4700 kg/m³), the set of the classic surface-wave tables, or Andrushchak et al.
        2009 (from sound speeds, with their measured density).
    """

    def __init__(
        self,
        rotation: ArrayLike | None = None,
        n: float | str = "ordinary",
        electro_optic: bool = True,
        photoelastic: bool | ArrayLike = True,
        constants: str = "kovacs",
    ) -> None:
        if constants not in LN_SETS:
            raise ValueError(f"constants must be one of {', '.join(map(repr, LN_SETS))}, not {constants!r}.")
        chosen = LN_SETS[constants]
        R = proper_rotation(rotation)
        index = refractive_index(n, LN_INDEX)
        listed = [
            Constant("refractive index n", index, "", CRYSTAL_TECHNOLOGY if isinstance(n, str) else GIVEN),
            Constant("density", chosen.density, "kg/m³", chosen.density_source),
            Constant("(C11, C12, C13, C14, C33, C44)", tuple(c / 1e9 for c in chosen.stiffness), "GPa", chosen.source),
            Constant("piezoelectric (e15, e22, e31, e33)", chosen.piezoelectric, "C/m²", chosen.source),
            Constant(
                "dielectric constant (ε11, ε33), clamped",
                tuple(round(d, 2) for d in chosen.dielectric),
                "",
                chosen.source,
            ),
        ]
        r_matrix = None
        if electro_optic:
            r_matrix = rotate_electro_optic(trigonal_electro_optic(*LN_ELECTRO_OPTIC), R)
            listed.append(Constant("electro-optic (r13, r22, r33, r51)", LN_ELECTRO_OPTIC, "m/V", CRYSTAL_TECHNOLOGY))
        p_matrix = None
        if photoelastic is True:
            p_matrix = rotate_voigt(trigonal_photoelastic(LN_PHOTOELASTIC), R)
            listed.append(Constant("photoelastic (p11 ... p44)", tuple(LN_PHOTOELASTIC.values()), "", KRUPYCH))
        elif photoelastic is not False:
            p_matrix = rotate_voigt(photoelastic, R)
            listed.append(Constant("photoelastic p", "a 6 x 6 matrix", "", GIVEN))
        super().__init__(
            name="LiNbO3" + chosen.label,
            permittivity=index**2,
            density=chosen.density,
            stiffness=rotate_voigt(trigonal_voigt_matrix(*chosen.stiffness), R),
            photoelastic=p_matrix,
            constants=listed,
            piezoelectric=rotate_piezoelectric(trigonal_piezoelectric(*chosen.piezoelectric), R),
            dielectric=uniaxial_matrix(*chosen.dielectric, R),
            electro_optic=r_matrix,
        )
