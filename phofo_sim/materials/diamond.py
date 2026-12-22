"""Single-crystal diamond at room temperature, for the angle-etched optomechanical crystals (Burek 2016, Ortiz 2024).

>>> diamond = Diamond()                  # [110] along x, [001] along z, as Burek et al. 2016 orient their beams
>>> diamond = Diamond(orientation=0.0)   # [100] along x

The constants and where each comes from (BENCHMARK_DATA.md, "Diamond")::

    (C11, C12, C44) = (1079, 124, 578) GPa      McSkimin & Andreatch 1972, Table III (adiabatic, 25 °C)
    density 3512 kg/m³                          McSkimin & Andreatch 1972, Table II (25 °C)
    (p11, p12, p44) = (-0.249, 0.043, -0.172)   Grimsditch & Ramdas 1975: p44 = -0.172, p11 - p12 = -0.292 and
                                                p11 + 2 p12 = -0.164 as they use them; Burek 2016 round them to
                                                (-0.25, 0.043, -0.172)
    n = 2.3875                                  Ruf et al. 2000: the long-wavelength index at 300 K; near 1.5 µm
                                                the dispersion adds about 0.2% (Peter 1923)
    dn/dT = 7.6e-6 1/K                          Ruf et al. 2000: (1/n) dn/dT = 3.2e-6 1/K at 300 K
    k = 2100 W/(m K)                            Wei et al. 1993, Fig. 1: natural diamond at 300 K, read off
    c_p = 509 J/(kg K)                          Victor 1962, Table II: 1.462 cal/(g-atom K) at 298.15 K
    α = 1.02e-6 1/K                             Jacobson & Stoupin 2019, fit 1 (Table 1, Eq. 5) at 293 K

Diamond is cubic: its conductivity and expansion are isotropic.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

from .base import Constant, Material, ThermalConstants, given_or
from .tensors import cubic_voigt_matrix, rotate_voigt_about_z

if TYPE_CHECKING:
    from collections.abc import Sequence

DIAMOND_CUBIC = (1079e9, 124e9, 578e9)  # (C11, C12, C44) in Pa
DIAMOND_DENSITY = 3512.0  # kg/m³
DIAMOND_PHOTOELASTIC = (-0.249, 0.043, -0.172)
DIAMOND_INDEX = 2.3875
DIAMOND_TO_OVER_N = 3.2e-6  # (1/n) dn/dT in 1/K

MCSKIMIN = "McSkimin & Andreatch, J. Appl. Phys. 43, 2944 (1972), doi 10.1063/1.1661636"
GRIMSDITCH = "Grimsditch & Ramdas, Phys. Rev. B 11, 3139 (1975), doi 10.1103/PhysRevB.11.3139"
DIAMOND_DIELECTRIC = 5.7
IOFFE_DIAMOND = "Ioffe NSM archive, diamond basic parameters (300 K); not checked against a primary source"
RUF = "Ruf et al., Phys. Rev. B 62, 16578 (2000), doi 10.1103/PhysRevB.62.16578"
WEI = "Wei et al., Phys. Rev. Lett. 70, 3764 (1993), doi 10.1103/PhysRevLett.70.3764, Fig. 1 read off"
VICTOR = "Victor, J. Chem. Phys. 36, 1903 (1962), doi 10.1063/1.1701288"
JACOBSON = "Jacobson & Stoupin, Diam. Relat. Mater. 97, 107469 (2019), doi 10.1016/j.diamond.2019.107469"

DIAMOND_THERMAL = ThermalConstants(
    2100.0,
    509.3,
    1.02e-6,
    DIAMOND_TO_OVER_N * DIAMOND_INDEX,
    name="diamond, 300 K",
    source=f"k: {WEI}; c_p: {VICTOR}; α: {JACOBSON}; dn/dT: {RUF}",
)
"""Diamond's thermal constants at room temperature (module docstring)."""


class Diamond(Material):
    """Single-crystal diamond at room temperature (module docstring for the sources).

    Parameters
    ----------
    orientation : float, default 45.0
        Degrees between the crystal [100] axis and x, as a rotation about z ([001]): 45 puts [110] along x, as
        Burek et al. 2016 orient their beams.
    stiffness : (float, float, float), optional
        (C11, C12, C44) in Pa, to use a paper's own values, e.g. Burek 2016's (1076e9, 125e9, 578e9). Default:
        McSkimin & Andreatch 1972.
    n : float, default 2.3875
        The refractive index.
    photoelastic : (float, float, float), default (-0.249, 0.043, -0.172)
        (p11, p12, p44) in the crystal's axes.
    thermal : ThermalConstants or None, default DIAMOND_THERMAL
        The thermal constants, or None (no heat flow).
    """

    def __init__(
        self,
        orientation: float = 45.0,
        stiffness: Sequence[float] | None = None,
        n: float = DIAMOND_INDEX,
        photoelastic: Sequence[float] = DIAMOND_PHOTOELASTIC,
        thermal: ThermalConstants | None = DIAMOND_THERMAL,
    ) -> None:
        cubic = DIAMOND_CUBIC if stiffness is None else tuple(stiffness)
        constants = [
            Constant("refractive index n", n, "", given_or(n, DIAMOND_INDEX, RUF)),
            Constant("density", DIAMOND_DENSITY, "kg/m³", MCSKIMIN),
            Constant(
                "(C11, C12, C44)", tuple(c / 1e9 for c in cubic), "GPa", MCSKIMIN if stiffness is None else "given"
            ),
            Constant(
                "(p11, p12, p44)",
                tuple(photoelastic),
                "",
                given_or(photoelastic, DIAMOND_PHOTOELASTIC, GRIMSDITCH),
            ),
            Constant("orientation of [100] from x", orientation, "degrees", "given"),
        ]
        super().__init__(
            name=f"diamond ([100] at {orientation:g}° from x)",
            permittivity=n**2,
            density=DIAMOND_DENSITY,
            stiffness=rotate_voigt_about_z(cubic_voigt_matrix(*cubic), orientation),
            photoelastic=rotate_voigt_about_z(cubic_voigt_matrix(*photoelastic), orientation),
            constants=[*constants, Constant("dielectric constant (static)", DIAMOND_DIELECTRIC, "", IOFFE_DIAMOND)],
            thermal=thermal,
            dielectric=DIAMOND_DIELECTRIC,
        )
