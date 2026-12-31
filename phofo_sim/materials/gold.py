"""Gold: Johnson & Christy's ε, the damping of small spheres, and its thermal and elastic constants.

BENCHMARK_DATA.md, "Materials for heat in time and nanoparticles", compares the values with the papers'.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np

from ..units import SPEED_OF_LIGHT
from .base import GIVEN, Constant, ElasticConstants, ThermalConstants
from .dispersive import CONDUCTOR, KAYE_LABY, DispersiveSolid, named_sets, paper_set
from .expansion import TPRC_METALS, TprcExpansion, tprc_fit
from .optical_data import GOLD, OpticalData

if TYPE_CHECKING:
    from collections.abc import Callable
    from typing import Any

    from numpy.typing import ArrayLike

GOLD_DENSITY = 19320.0
"""kg/m³, NIST XCOM Table 1."""
GOLD_ELASTIC_SETS = named_sets(
    ElasticConstants(78e9, 0.44, "reference", KAYE_LABY),
    ElasticConstants(85e9, 0.44, "4K", "Neighbours & Alers, PR 111, 707 (1958)"),
)
"""Gold's elastic sets: bulk polycrystals at 20 °C and at 0-4 K (ν as at room temperature)."""
# TPRC 19R: the table to 50 K, the fits 100-293 K (in T - 100) and 293-1300 K (in T - 293).
GOLD_EXPANSION = TprcExpansion(
    [2.0, 5.0, 25.0, 50.0],
    [-0.327, -0.327, -0.325, -0.311],
    [
        (100.0, 293.15, tprc_fit([-0.260, 1.167e-3, 1.347e-6, -2.117e-9], 100.0)),
        (295.0, 1300.0, tprc_fit([0.0, 1.451e-3, 1.213e-7, 1.681e-10], 293.0)),
    ],
)
"""Gold's ΔL/L₂₉₃ (`expansion.TPRC_METALS`): -0.327 % from 293 to 4 K."""
_GOLD_REFERENCE = ThermalConstants(
    317.0,
    25.42 / 196.967e-3,  # J/(mol K) / kg/mol
    density=GOLD_DENSITY,
    name="reference",
    source="k: Ho, Powell & Liley, J. Phys. Chem. Ref. Data 1, 279 (1972), p. 340, 300 K (±2%); c_p: 25.42 J/(mol K) "
    "at 298.15 K (NBS Tech. Note 270, via WebElements), M = 196.967 g/mol; ρ: NIST X-Ray Mass Attenuation Coefficients (Hubbell & Seltzer, NIST SRD 126), Table 1",
)
GOLD_THERMAL_SETS = named_sets(
    _GOLD_REFERENCE,
    paper_set(
        "baffou2011",
        "Baffou & Rigneault, PRB 84, 035415 (2011), Table I",
        _GOLD_REFERENCE,
        conductivity=317.0,
        heat_capacity=129.0,
        density=19320.0,
    ),
    paper_set(
        "hu2002",
        "Hu & Hartland, J. Phys. Chem. B 106, 7029 (2002)",
        _GOLD_REFERENCE,
        conductivity=317.0,
        heat_capacity=129.0,
        density=19300.0,
    ),
    paper_set("ekici2008", "Ekici et al., J. Phys. D 41, 185501 (2008): k only", _GOLD_REFERENCE, conductivity=320.0),
    paper_set(
        "setoura2013", "Setoura et al., ACS Nano 7, 7874 (2013), Table S1: k only", _GOLD_REFERENCE, conductivity=314.0
    ),
    paper_set(
        "rouxel2020",
        "Rouxel et al., J. Phys. Chem. C 124, 15625 (2020)",
        _GOLD_REFERENCE,
        conductivity=317.0,
        volumetric=2.5e6,
    ),
    paper_set(
        "panais2023",
        "Panais et al., J. Phys. Chem. Lett. 14, 5343 (2023)",
        _GOLD_REFERENCE,
        conductivity=317.0,
        volumetric=2.49e6,
    ),
)
"""Gold's thermal sets: the reference values, and those of each paper (BENCHMARK_DATA.md)."""
GOLD_ELECTRON_HEAT = 67.6  # J/(m³ K²): C_e = γ T_e. Lin, Zhigilei & Celli, PRB 77, 075133 (2008), §III B (AIP Handbook)
GOLD_ELECTRON_PHONON = 2.6e16  # W/(m³ K): Lin et al. 2008, G_Au.dat at T_e = 300 K (2.611e16); measured 2.2-4.0e16
# Surface damping of small gold spheres: Berciaud et al., Nano Lett. 5, 515 (2005), p. 5 of arXiv 0704.3814. With
# Johnson & Christy's bulk data, ħΩ_p = 9.0 eV, ħγ₀ ≈ 70 meV, v_F = 1.4 nm/fs, and γ(D) = γ₀ + 2 A v_F / D; A = 0.25
# fits their single spheres, D = 5-33 nm, in PVOH under silicone oil (n ≈ 1.5), by photothermal heterodyne absorption.
GOLD_PLASMA_ENERGY = 9.0  # eV, ħΩ_p
GOLD_BULK_DAMPING = 0.070  # eV, ħγ₀
GOLD_FERMI_VELOCITY = 1.4e6  # m/s
GOLD_SURFACE_DAMPING = 0.25  # A
_HBAR_EV_S = 6.582119569e-16  # eV s
_HC_EV_UM = 1.239841984  # eV µm


def gold_surface_damped(
    permittivity: complex, wavelength: float, radius: float, A: float = GOLD_SURFACE_DAMPING
) -> complex:
    r"""Gold's bulk ε with the electrons' extra scattering at the surface of a sphere of radius R (Kreibig).

    The Drude part of the bulk ε is replaced by one with the damping γ(R) = γ₀ + A v_F / R:

    .. math::

        \varepsilon(\omega, R) = \varepsilon_\mathrm{bulk}(\omega) + \frac{\Omega_p^2}{\omega^2 + i \omega \gamma_0}
            - \frac{\Omega_p^2}{\omega^2 + i \omega \gamma(R)},

    time dependence exp(-iωt), with Berciaud et al. 2005's constants for Johnson & Christy's gold (module constants).
    A depends on the surroundings and on the data it is fitted with: 0.25 for single spheres in a polymer
    (Berciaud 2005), 0.3 for single rods (Novo et al., PCCP 8, 3540 (2006), with L_eff = 4V/S), about 0.35 for colloids
    in water (Slyusarenko et al., arXiv 1504.01047), 3/4 for electrons in a hard-walled sphere (Kawabata & Kubo; as
    quoted by Shahbazyan, PRB 94, 235431 (2016)); chemical interface damping by ligands raises it. At R = 5 nm and
    A = 0.25, ħ A v_F / R = 46 meV, against ħγ₀ = 70 meV.

    Parameters
    ----------
    permittivity : complex
        The bulk ε at `wavelength`.
    wavelength : float
        The vacuum wavelength, in µm.
    radius : float
        The sphere's radius, in µm (for another shape, 3V/S).
    A : float, default 0.25
        The surface-scattering constant.

    Returns
    -------
    complex
        The permittivity ε(ω, R).
    """
    w = _HC_EV_UM / wavelength  # ħω in eV
    surface = _HBAR_EV_S * A * GOLD_FERMI_VELOCITY / (radius * 1e-6)  # ħ A v_F / R in eV
    wp2 = GOLD_PLASMA_ENERGY**2
    g0 = GOLD_BULK_DAMPING
    return complex(permittivity + wp2 / (w**2 + 1j * w * g0) - wp2 / (w**2 + 1j * w * (g0 + surface)))


@dataclass(frozen=True)
class SurfaceDampedGold(OpticalData):
    """The ε against the frequency of a small gold sphere: a bulk ε with the damping at its surface (`gold_surface_damped`).

    Parameters
    ----------
    bulk : OpticalData
        The data of the bulk metal.
    radius : float
        The sphere's radius, in µm.
    surface_damping : float
        The constant A.
    """

    bulk: OpticalData
    radius: float
    surface_damping: float

    @property
    def name(self) -> str:
        """The bulk data's name, with the radius."""
        return f"{self.bulk.name}, a sphere of R = {self.radius * 1e3:g} nm"

    @property
    def limits(self) -> tuple[float, float]:
        """The range of the bulk data, in µm."""
        return self.bulk.limits

    def _added(self, wavelength: complex) -> complex:
        return gold_surface_damped(0.0, wavelength, self.radius, self.surface_damping)

    def real_axis(self, wavelength: float) -> tuple[complex, complex]:
        """The ε and ω ∂ε/∂ω at a real wavelength.

        Parameters
        ----------
        wavelength : float
            The vacuum wavelength, in µm.

        Returns
        -------
        tuple of complex
            The ε and ω ∂ε/∂ω.
        """
        return self.at(SPEED_OF_LIGHT / wavelength * 1e6)

    def at(self, frequency: complex) -> tuple[complex, complex]:
        """The ε and ω ∂ε/∂ω at a frequency; what the surface adds, a Drude formula, at the complex frequency itself.

        Parameters
        ----------
        frequency : complex
            The frequency, in Hz.

        Returns
        -------
        tuple of complex
            The ε and ω ∂ε/∂ω.
        """
        permittivity, slope = self.bulk.at(frequency)
        wavelength, step = SPEED_OF_LIGHT / frequency * 1e6, 1e-4  # a central difference in ln λ
        change = self._added(wavelength * (1 + step)) - self._added(wavelength * (1 - step))
        return permittivity + self._added(wavelength), slope - change / (2 * step)

    def record(self) -> dict[str, Any]:
        """As ``OpticalData.record``, with the record of the bulk data in it.

        Returns
        -------
        dict
            The record.
        """
        return {**super().record(), "bulk": self.bulk.record()}


class Gold(DispersiveSolid):
    """Gold: Johnson & Christy's ε at a wavelength, its thermal and elastic constants, and α(T).

    **What the data are of.** ε is of films evaporated in vacuum, at room temperature (Johnson & Christy 1972). The
    thermal and elastic constants and α(T) are of the bulk metal: E of evaporated films is about 60 GPa, not 78, and a
    film conducts heat less well the thinner it is. For a film give its own `ElasticConstants` and `ThermalConstants`
    where you know them.

    For a sphere smaller than the electrons' mean free path (about 40 nm), give its `radius`: ε then has the extra
    damping at its surface (`gold_surface_damped`).

    Parameters
    ----------
    wavelength : float, default 0.532
        The vacuum wavelength, in µm (Johnson & Christy: 0.188-1.937 µm).
    thermal : str, ThermalConstants or None, default "reference"
        A set of ``GOLD_THERMAL_SETS`` (``"reference"``, ``"baffou2011"``, ...), a ThermalConstants, or None.
    permittivity : complex, optional
        Give a number to replace Johnson & Christy's (for a benchmark that used another ε).
    radius : float, optional
        The radius of a small sphere, in µm: adds the surface damping to the bulk ε (Johnson & Christy's, or the
        one given).
    surface_damping : float, default 0.25
        The constant A of that damping (Berciaud 2005; `gold_surface_damped` for others).
    mechanics : str, ElasticConstants or None, default "reference"
        A set of ``GOLD_ELASTIC_SETS`` ("reference" at 20 °C, or "4K"), an ElasticConstants, or None: not a solid.
    film_stress : float, array_like of 6 float, or callable, optional
        The stress of the film before release, in Pa (`film_stress_voigt` for its forms).

    Raises
    ------
    ValueError
        If `wavelength` is outside the data, `thermal` is not a set's name, or `radius` is not positive.
    """

    label, dispersion, thermal_sets = "Au", GOLD, GOLD_THERMAL_SETS
    elastic_sets, static_dielectric = GOLD_ELASTIC_SETS, CONDUCTOR
    is_metal = True
    extra = (
        Constant(
            "electron heat capacity γ (C_e = γ T_e)",
            GOLD_ELECTRON_HEAT,
            "J/(m³ K²)",
            "Lin, Zhigilei & Celli, PRB 77, 075133 (2008), §III B",
        ),
        Constant(
            "electron-phonon coupling g",
            GOLD_ELECTRON_PHONON,
            "W/(m³ K)",
            "Lin, Zhigilei & Celli, PRB 77, 075133 (2008), G_Au.dat at T_e = 300 K",
        ),
    )

    def __init__(
        self,
        wavelength: float = 0.532,
        thermal: ThermalConstants | str | None = "reference",
        permittivity: complex | None = None,
        radius: float | None = None,
        surface_damping: float = GOLD_SURFACE_DAMPING,
        mechanics: ElasticConstants | str | None = "reference",
        film_stress: ArrayLike | Callable[[Any], Any] | None = None,
    ) -> None:
        extra, source, data = (), GIVEN, None
        self.radius, self._surface_damping = radius, surface_damping  # before _build: _slope needs them
        if radius is not None:
            if not radius > 0:
                raise ValueError(f"The radius of a gold sphere must be positive, not {radius}.")
            given = permittivity is not None
            bulk = complex(permittivity) if given else GOLD.permittivity(wavelength)
            permittivity = gold_surface_damped(bulk, wavelength, radius, surface_damping)
            extra = (Constant("bulk permittivity", np.round(bulk, 5), "", GIVEN if given else GOLD.source),)
            source = (
                f"the bulk ε with the surface damping of a sphere of R = {radius * 1e3:g} nm, A = {surface_damping:g} "
                "(Berciaud et al., Nano Lett. 5, 515 (2005): ħΩ_p 9.0 eV, ħγ₀ 70 meV, v_F 1.4 nm/fs)"
            )
            data = None if given else self._optical_data()
        constants, tensors = self._solid(mechanics, film_stress)
        self._build(wavelength, thermal, permittivity, extra + constants, source, data, **tensors)

    def _optical_data(self) -> OpticalData:
        return GOLD if self.radius is None else SurfaceDampedGold(GOLD, self.radius, self._surface_damping)

    def _slope(self, wavelength: float) -> complex:
        slope = super()._slope(wavelength)
        if not slope or self.radius is None:
            return slope
        return self._optical_data().at(SPEED_OF_LIGHT / wavelength * 1e6)[1]

    def _expansion(self) -> tuple[Callable, str]:
        return GOLD_EXPANSION.alpha("Au"), TPRC_METALS
