"""Piezoelectric crystals beside GaAs: gallium phosphide, aluminium nitride, lithium niobate, quartz and PZT.

>>> gap = GaP()                                       # [100] along x, as GaAs
>>> aln = AluminiumNitride()                          # c along z: a sputtered or epitaxial film
>>> ln = LithiumNiobate(rotation=cut("x", 30))        # X-cut film, turned 30° in its plane
>>> saw = LithiumNiobate(rotation=rotated_y_cut(128))  # 128° Y-X, the surface-wave cut

Room temperature. Each constant carries its source (``material.summary()``); the values and how they were checked
are in BENCHMARK_DATA.md, "Piezoelectric and electro-optic constants". Three points hold for all of them:

* The optics of phofo_sim is isotropic: one refractive index per region. AlN and LiNbO3 are birefringent; give the
  index of the polarization the light has (`n`), the ordinary one by default.
* Sign conventions. The equations of piezoelectricity do not change when e and the potential both change sign, but
  e, r and the photoelastic p meet in g0, so their signs must come from one axis convention. GaP's e14 and r41 are
  both negative with Ga at the origin and P at +(a/4)(1, 1, 1) (Nelson & Turner 1968, who say so). For AlN no source
  fixes the sign of r33 against e33 (it depends on the film's polarity, Al- or N-face): no electro-optic matrix by
  default. LiNbO3's c14, e22, r22, p14 and p41 change sign together under a turn of 180° about z; all come here from
  sets with c14 > 0.
* The photoelastic constants of thin films can be far from bulk (LiNbO3: 30 to 70% of bulk, Sarabalis et al., APL
  Photonics 5, 086104 (2020)); the bulk values are the default.
"""

from __future__ import annotations

from typing import TYPE_CHECKING, NamedTuple

import numpy as np

from .base import EPSILON_0, GIVEN, Constant, Material, given_or
from .tensors import (
    cubic_voigt_matrix,
    hexagonal_piezoelectric,
    hexagonal_voigt_matrix,
    proper_rotation,
    rotate_electro_optic,
    rotate_piezoelectric,
    rotate_voigt,
    rotation_about,
    trigonal_piezoelectric,
    trigonal_voigt_matrix,
    uniaxial_matrix,
    zincblende_tensors,
)

if TYPE_CHECKING:
    from collections.abc import Sequence

    from numpy.typing import ArrayLike, NDArray

IOFFE = "Ioffe NSM archive"
EPSILON_0_SI = EPSILON_0
"""The vacuum permittivity, F/m (``base.EPSILON_0``; the name is kept for older code)."""


def refractive_index(n: float | str, indices: tuple[float, float]) -> float:
    """The refractive index of a uniaxial crystal the optics uses: a number, or the ordinary or extraordinary one.

    Parameters
    ----------
    n : float or {"ordinary", "extraordinary"}
        What was asked for.
    indices : (float, float)
        The crystal's ordinary and extraordinary indices.

    Returns
    -------
    float
        The index.

    Raises
    ------
    ValueError
        For another word.
    """
    if not isinstance(n, str):
        return n
    if n not in ("ordinary", "extraordinary"):
        raise ValueError(f"n must be a number, 'ordinary' or 'extraordinary', not {n!r}.")
    return indices[0] if n == "ordinary" else indices[1]


def cut(normal: str, angle: float = 0.0) -> NDArray[np.floating]:
    """The rotation of a crystal cut with its axis `normal` along the simulation's z, turned by `angle` about z.

    For a film in the xy-plane, as every slab of phofo_sim is. At angle 0:

    * ``"z"`` (Z-cut): the crystal axes are the simulation's;
    * ``"x"`` (X-cut): crystal x along z, crystal y along x, crystal z along y;
    * ``"y"`` (Y-cut): crystal y along z, crystal z along x, crystal x along y.

    Parameters
    ----------
    normal : {"x", "y", "z"}
        The crystal axis normal to the film.
    angle : float, default 0.0
        Degrees about the film's normal, turning the crystal (right-handed about +z).

    Returns
    -------
    ndarray of float, shape (3, 3)
        R: column j is crystal axis j in the simulation frame, for the `rotation` of the materials.

    Raises
    ------
    ValueError
        For another `normal`.
    """
    frames = {
        "z": np.eye(3),
        "x": np.array([[0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]]),
        "y": np.array([[0.0, 0.0, 1.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]),
    }
    if normal not in frames:
        raise ValueError(f"normal must be 'x', 'y' or 'z', not {normal!r}.")
    return rotation_about("z", angle) @ frames[normal]


def rotated_y_cut(angle: float) -> NDArray[np.floating]:
    """The rotation of a θ-rotated Y-cut with X propagation (128° Y-X LiNbO3, ST-X quartz): the film's normal z is
    the crystal's y turned by `angle` about the crystal's x, which lies along the simulation's x.

    Parameters
    ----------
    angle : float
        θ in degrees (right-handed about the crystal's x; 0 is the Y-cut, X propagating).

    Returns
    -------
    ndarray of float, shape (3, 3)
        R: column j is crystal axis j in the simulation frame.
    """
    normal = rotation_about("x", angle) @ np.array([0.0, 1.0, 0.0])
    x = np.array([1.0, 0.0, 0.0])
    return np.array([x, np.cross(normal, x), normal])  # rows: the simulation's axes in the crystal frame


def crystal_z_at(angle: float, normal: str = "x") -> NDArray[np.floating]:
    """The rotation of an X- or Y-cut film whose crystal Z lies in the film's plane at `angle` from the x axis.

    The beam or the propagation is usually along x: ``LithiumNiobate(rotation=crystal_z_at(30))`` is X-cut LiNbO3
    with Z at 30° from the beam. The same as `cut` turned so: ``cut("x", angle - 90)``, ``cut("y", angle)``.

    Parameters
    ----------
    angle : float
        Degrees from x to the crystal Z, right-handed about the film's normal z.
    normal : {"x", "y"}, default "x"
        The crystal axis normal to the film: X-cut or Y-cut.

    Returns
    -------
    ndarray of float, shape (3, 3)
        R: column j is crystal axis j in the simulation frame; its column 2 is (cos angle, sin angle, 0).

    Raises
    ------
    ValueError
        For another `normal`.
    """
    if normal not in ("x", "y"):
        raise ValueError(f'normal must be "x" or "y" (Z lies in the film), not {normal!r}.')
    return cut("x", angle - 90.0) if normal == "x" else cut("y", angle)


# ------------------------------------------------------------------------------------------------- GaP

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


# ------------------------------------------------------------------------------------------------- AlN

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


# ------------------------------------------------------------------------------------------------- LiNbO3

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


# ------------------------------------------------------------------------------------------------- quartz

QUARTZ_STIFFNESS = (86.74e9, 6.99e9, 11.91e9, -17.91e9, 107.2e9, 57.94e9)  # c11, c12, c13, c14, c33, c44
QUARTZ_PIEZOELECTRIC = (0.171, -0.0406)  # e11, e14
QUARTZ_DIELECTRIC = (39.21e-12 / EPSILON_0, 41.03e-12 / EPSILON_0)  # ε11, ε33: 4.43, 4.63
QUARTZ_DENSITY = 2648.0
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
    `photothermal.Quartz` takes (``Quartz(rotation=rotated_y_cut(42.75))`` for ST-X), and their constants.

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


# ------------------------------------------------------------------------------------------------- PZT ceramics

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
