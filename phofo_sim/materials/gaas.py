"""Gallium arsenide, as Balram et al. 2014 use it (Optica 1, 414): the second material of the benchmarks.

>>> gaas = GaAs()                       # isotropic stiffness, E = 85.9 GPa as in Balram 2014
>>> gaas = GaAs(stiffness="cubic")      # the cubic crystal, [100] along x (orientation turns it about z)

Room temperature, 1.55 µm. The constants and where each comes from (BENCHMARK_DATA.md, "Balram et al.")::

    photoelastic (p11, p12, p44) = (-0.165, -0.14, -0.072)    Balram 2014 (the values they simulate with)
    isotropic E = 85.9 GPa                                     Balram 2014: GaAs's Young's modulus along [100]
    Poisson's ratio 0.312                                      not in Balram 2014: C12 / (C11 + C12) of the cubic
                                                               constants below, the [100] value
    cubic (C11, C12, C44) = (118.8, 53.8, 59.4) GPa            literature room-temperature values (Blakemore 1982);
                                                               their E along [100] is 85.3 GPa, near Balram's 85.9
    density 5317 kg/m³                                         literature value (Blakemore 1982)
    n = 3.37                                                   literature value at 1.55 µm; Balram 2014 do not
                                                               give theirs
    thermal: k 55 W/(m K), c_p 330 J/(kg K), α 5.7e-6 1/K,     Primo et al. 2021 (GAAS_THERMAL_SETS)
             dn/dT 2.5e-4 1/K
    piezoelectric e14 = -0.16 C/m²                             Ioffe NSM archive; the sign from
                                                               Arlt & Quadflieg 1968, with Ga at the origin
                                                               and As at +(a/4)(1, 1, 1)
    dielectric constant 12.9 (static, 300 K)                   Ioffe NSM archive; the clamped and the free value
                                                               differ by 0.05 (e14² / c44 ε₀)
    electro-optic r41 = -1.50 pm/V (1.52 µm)                   Berseth et al., J. Appl. Phys. 71, 2821 (1992);
                                                               whether clamped or not is not stated. Its sign: the
                                                               same as e14's in every axis convention (BENCHMARK_DATA.md,
                                                               "Piezoelectric and electro-optic constants")

The piezoelectric and electro-optic tensors turn with `orientation` as the others do. The x and y planes of the
crystal ({100}) turn the sign of e and r (``tensors.piezoelectric_mirror_parity``); the {110} planes are mirrors of it.

``algaas_primo2021()`` is the Al0.7Ga0.3As pedestal of Primo et al. 2021: an Isotropic material with thermal
constants.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from .base import GIVEN, Constant, Isotropic, Material, ThermalConstants, given_or, isotropic_stiffness, thermal_set
from .tensors import (
    cubic_voigt_matrix,
    proper_rotation,
    rotate_voigt,
    rotate_voigt_about_z,
    rotation_about,
    zincblende_tensors,
)

if TYPE_CHECKING:
    from collections.abc import Callable, Sequence
    from typing import Any

    from numpy.typing import ArrayLike, NDArray

GAAS_DENSITY = 5317.0  # kg/m³
GAAS_CUBIC = (118.8e9, 53.8e9, 59.4e9)  # (C11, C12, C44) in Pa
BALRAM_E = 85.9e9  # Pa
BALRAM_PHOTOELASTIC = (-0.165, -0.14, -0.072)
GAAS_INDEX = 3.37  # at 1.55 µm, room temperature
GAAS_E14 = -0.16  # C/m²
GAAS_DIELECTRIC = 12.9
GAAS_R41 = -1.50e-12  # m/V at 1.52 µm
GAAS_E14_SOURCE = (
    "Ioffe NSM archive; sign: Arlt & Quadflieg, phys. stat. sol. 25, 323 (1968), "
    "doi 10.1002/pssb.19680250131, with Ga at the origin and As at +(a/4)(1, 1, 1)"
)
GAAS_DIELECTRIC_SOURCE = (
    "Ioffe NSM archive: static, 300 K (12.35 extrapolated to 0 K: Strzalkowski et al., APL 28, 350 (1976))"
)
GAAS_R41_SOURCE = (
    "Berseth et al., J. Appl. Phys. 71, 2821 (1992), 1.52 µm (clamped or not not stated; |r41^S| may be 1.7); "
    "the sign of e14's (BENCHMARK_DATA.md)"
)
GAAS_INDEX_SOURCE = "a room-temperature value at 1.55 µm, its source not recorded; Balram 2014 do not give theirs"

LITERATURE = "literature room-temperature value (Blakemore, J. Appl. Phys. 53, R123 (1982))"
BALRAM = "Balram et al., Optica 1, 414 (2014)"
PRIMO = "Primo et al., APL Photonics 6, 086101 (2021): the model of Fig. 2 (Zenodo 5076558)"

GAAS_THERMAL_SETS = {
    "primo2021": ThermalConstants(55.0, 330.0, 5.7e-6, 2.5e-4, name="primo2021", source=f"{PRIMO}, room temperature")
}
"""Named thermal sets for GaAs (BENCHMARK_DATA.md, "Photothermal forces")."""


def lame_to_young(lam: float, mu: float) -> tuple[float, float]:
    """Young's modulus and Poisson's ratio (E, nu) of an isotropic material from its Lamé constants.

    Parameters
    ----------
    lam : float
        The Lamé constant λ, in Pa.
    mu : float
        The Lamé constant µ, in Pa.

    Returns
    -------
    E : float
        Young's modulus µ (3 λ + 2 µ) / (λ + µ), in Pa.
    nu : float
        Poisson's ratio λ / (2 (λ + µ)).
    """
    return mu * (3 * lam + 2 * mu) / (lam + mu), lam / (2 * (lam + mu))


def algaas_primo2021() -> Isotropic:
    """The Al0.7Ga0.3As pedestal of Primo et al. 2021, with its thermal constants.

    Isotropic (Lamé 96.42 and 30.44 GPa), ρ = 4224 kg/m³, with k 28.12 W/(m K), c_p 414 J/(kg K), α 5.36e-6 1/K.
    It is under the disk, out of the light (n = 3.0 only so that the region has an index; the paper's value is
    not used).

    Returns
    -------
    Isotropic
        The material, named "Al0.7Ga0.3As (Primo 2021)".
    """
    E, nu = lame_to_young(96.42e9, 30.44e9)
    material = Isotropic(
        "Al0.7Ga0.3As (Primo 2021)",
        n=3.0,
        E=E,
        nu=nu,
        rho=4224.0,
        source=PRIMO,
        thermal=ThermalConstants(28.12, 414.0, 5.36e-6, 0.0, name="primo2021", source=PRIMO),
    )
    return material.cite("permittivity", "a placeholder, n = 3.0: the pedestal is out of the light; not Primo 2021's")


class GaAs(Material):
    """Gallium arsenide at room temperature and 1.55 µm (module docstring for the sources).

    Parameters
    ----------
    stiffness : {"isotropic", "cubic"} or (float, float, float), default "isotropic"
        ``"isotropic"`` (Balram 2014: E = 85.9 GPa, nu = 0.312), ``"cubic"`` (the crystal), or (C11, C12, C44) in
        Pa.
    orientation : float, default 0.0
        Degrees between the crystal [100] axis and x (cubic stiffness and the photoelastic tensor).
    n : float, default 3.37
        Change the refractive index.
    photoelastic : (float, float, float), default (-0.165, -0.14, -0.072)
        Change (p11, p12, p44).
    film_stress : float, array_like of 6 float, or callable, optional
        The stress of the film before release, in Pa (`Material`; `film_stress_voigt` for its forms).
    thermal : str, ThermalConstants or None, default "primo2021"
        A set in ``GAAS_THERMAL_SETS``, a ThermalConstants, or None (no heat flow).
    piezoelectric : float or None, default -0.16
        e14 in C/m²; None or 0 for a GaAs without piezoelectricity.
    electro_optic : float or None, default -1.50e-12
        r41 in m/V; None or 0 for none.
    dielectric : float, default 12.9
        The static relative permittivity.
    rotation : array_like of float, shape (3, 3), optional
        Crystal axes to simulation axes (column j is crystal axis j), for a crystal turned otherwise than about z
        (a [111] along x): turns the cubic stiffness, p, e and r. Instead of `orientation`, which must be 0 then.

    Raises
    ------
    ValueError
        If `thermal` is none of these, or both `orientation` and `rotation` are given.
    """

    def __init__(
        self,
        stiffness: str | Sequence[float] = "isotropic",
        orientation: float = 0.0,
        n: float = GAAS_INDEX,
        photoelastic: Sequence[float] = BALRAM_PHOTOELASTIC,
        film_stress: ArrayLike | Callable[[Any], Any] | None = None,
        thermal: ThermalConstants | str | None = "primo2021",
        piezoelectric: float | None = GAAS_E14,
        electro_optic: float | None = GAAS_R41,
        dielectric: float = GAAS_DIELECTRIC,
        rotation: ArrayLike | None = None,
    ) -> None:
        if rotation is not None and orientation != 0:
            raise ValueError("Give the crystal's orientation (about z) or its rotation, not both.")
        R = rotation_about("z", orientation) if rotation is None else proper_rotation(rotation)

        def turned(voigt: NDArray[np.floating]) -> NDArray[np.floating]:
            return rotate_voigt_about_z(voigt, orientation) if rotation is None else rotate_voigt(voigt, R)

        c11, c12, _ = GAAS_CUBIC
        frame = (
            Constant("orientation of [100] from x", orientation, "degrees", "given")
            if rotation is None
            else Constant("rotation (crystal axes as columns)", str(np.round(R, 4).tolist()), "", "given")
        )
        constants = [
            Constant("refractive index n", n, "", given_or(n, GAAS_INDEX, GAAS_INDEX_SOURCE)),
            Constant("density", GAAS_DENSITY, "kg/m³", LITERATURE),
            Constant("(p11, p12, p44)", tuple(photoelastic), "", BALRAM),
            frame,
            Constant(
                "dielectric constant (static)",
                dielectric,
                "",
                given_or(dielectric, GAAS_DIELECTRIC, GAAS_DIELECTRIC_SOURCE),
            ),
        ]
        e_matrix, r_matrix = zincblende_tensors(piezoelectric, electro_optic, R)
        if e_matrix is not None:
            source = given_or(piezoelectric, GAAS_E14, GAAS_E14_SOURCE)
            constants.append(Constant("piezoelectric e14", piezoelectric, "C/m²", source))
        if r_matrix is not None:
            source = given_or(electro_optic, GAAS_R41, GAAS_R41_SOURCE)
            constants.append(Constant("electro-optic r41", electro_optic, "m/V", source))
        if stiffness == "isotropic":
            nu = c12 / (c11 + c12)
            voigt = isotropic_stiffness(BALRAM_E, nu)
            constants += [
                Constant("Young's modulus E", BALRAM_E, "Pa", BALRAM),
                Constant("Poisson's ratio", round(nu, 4), "", "C12 / (C11 + C12) of the cubic constants: [100]"),
            ]
            label = "isotropic"
        else:
            cubic = GAAS_CUBIC if stiffness == "cubic" else tuple(stiffness)
            voigt = turned(cubic_voigt_matrix(*cubic))
            source = LITERATURE if stiffness == "cubic" else GIVEN
            constants.append(Constant("(C11, C12, C44)", tuple(c / 1e9 for c in cubic), "GPa", source))
            label = f"cubic, [100] at {orientation:g}° from x" if rotation is None else "cubic, turned"
        super().__init__(
            name=f"GaAs ({label})",
            permittivity=n**2,
            density=GAAS_DENSITY,
            stiffness=voigt,
            photoelastic=turned(cubic_voigt_matrix(*photoelastic)),
            constants=constants,
            film_stress=film_stress,
            thermal=thermal_set(thermal, GAAS_THERMAL_SETS, "GaAs"),
            piezoelectric=e_matrix,
            dielectric=dielectric,
            electro_optic=r_matrix,
        )
