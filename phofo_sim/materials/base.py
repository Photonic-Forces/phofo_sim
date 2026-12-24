"""The material classes: Material (what the solvers see), Vacuum, Air and Isotropic, Constant (a value with its
source). Silicon is in silicon.py."""

from __future__ import annotations

from dataclasses import dataclass, field, replace
from typing import TYPE_CHECKING

import numpy as np
from scipy.constants import epsilon_0

from .tensors import cubic_voigt_matrix

if TYPE_CHECKING:
    from collections.abc import Callable, Iterable, Mapping, Sequence
    from typing import Any

    from numpy.typing import ArrayLike, NDArray

EPSILON_0 = epsilon_0
"""The vacuum permittivity in F/m (scipy's CODATA value): the one value of the package, for the electrostatics and for
dielectric constants tabulated in F/m."""

GIVEN = "given by the user"
"""The source of a constant that the user gave in place of the default."""


def given_or(value: object, default: object, source: str) -> str:
    """The source of a constant: `source` if `value` is the default, else `GIVEN`.

    Parameters
    ----------
    value : object
        The value used: a number or a sequence of numbers.
    default : object
        The default value, of the same form.
    source : str
        The default's source.

    Returns
    -------
    str
        `source` or ``"given by the user"``.
    """
    return source if tuple(np.atleast_1d(value)) == tuple(np.atleast_1d(default)) else GIVEN


@dataclass(frozen=True)
class Constant:
    """One material constant: its value, unit and source.

    Used for summaries and run records.

    Parameters
    ----------
    name : str
        What the constant is, e.g. ``"density"``.
    value : object
        The value: a number, a tuple of numbers, or a text.
    unit : str
        The unit of the value; empty for a constant without one.
    source : str
        Where the value comes from.
    """

    name: str
    value: object
    unit: str
    source: str


@dataclass(frozen=True)
class ThermalConstants:
    """The thermal constants of one material, isotropic.

    Cubic crystals such as Si and GaAs have isotropic conductivity and expansion. A material holds them as
    ``material.thermal``; None means no heat flows there.

    Each material module keeps them beside its other data: ``silicon_thermal(T)`` in silicon.py (from the
    measurements, as functions of T), the GaAs and AlGaAs sets in gaas.py, ``AIR_THERMAL`` here.

    Parameters
    ----------
    conductivity : float
        The thermal conductivity k, in W/(m K).
    heat_capacity : float
        The heat capacity c_p per mass, in J/(kg K); the heat equation uses ρ c_p.
    expansion : float, optional
        The linear thermal expansion coefficient α, in 1/K (the thermal strain is α T I); 0 for a material that does
        not expand. None (default): not given. What needs it then takes the material's α(T)
        (``Material.thermal_expansion``), and raises if there is none (`Material.heating_expansion`).
    dn_dT : float, default 0.0
        The thermo-optic coefficient, in 1/K (dε/dT = 2 n dn/dT).
    density : float, optional
        The density in kg/m³ for ρ c_p, for a material without a density of its own (air); else None.
    name : str, default "given"
        A label (shown by `Material.summary`).
    source : str, default "given by the user"
        Where the numbers come from (shown by `Material.summary`).
    temperature : float, optional
        The temperature these values are at (the bath), in K, when they lie on a curve; else None.
    curve : callable, optional
        A function T -> ThermalConstants: the same material at another temperature, or None. With a curve,
        ``thermal.heat`` follows it: k, ρ c_p, α and dn/dT at the local temperature of the solution
        (physics/thermal/curves.py). Without one the values hold at every temperature.
    limits : (float, float), optional
        The lowest and the highest temperature `curve` can be called at, in K: the range of the data behind it.
        ``thermal.heat`` samples the curve no further than these. None: the curve holds at any temperature.
    """

    conductivity: float
    heat_capacity: float
    expansion: float | None = None
    dn_dT: float = 0.0
    density: float | None = None
    name: str = "given"
    source: str = GIVEN
    temperature: float | None = None
    curve: Callable[[float], ThermalConstants] | None = field(default=None, repr=False, compare=False)
    limits: tuple[float, float] | None = field(default=None, compare=False)

    @property
    def follows_curve(self) -> bool:
        """True if the constants change with temperature along a curve (`curve` and `temperature` are set)."""
        return self.curve is not None and self.temperature is not None

    def at(self, T: float) -> ThermalConstants:
        """The constants at temperature T: from the curve, or these same values without one.

        Parameters
        ----------
        T : float
            The temperature, in K.

        Returns
        -------
        ThermalConstants
            What `curve` gives at `T`; this same object when there is no curve.
        """
        return self.curve(T) if self.curve is not None else self

    def sample(self, temperatures: ArrayLike) -> tuple[NDArray[np.floating], ...]:
        """The constants at many temperatures, as `at` gives them at each: what ``thermal.heat`` samples its curve at.

        A curve with a ``table`` method (silicon's, `silicon_thermal`) gives them all at once; any other is called at
        each temperature.

        Parameters
        ----------
        temperatures : array_like of float
            The temperatures, in K.

        Returns
        -------
        conductivity, heat_capacity, expansion, dn_dT : ndarray of float
            The conductivity k, heat capacity c_p, expansion α (NaN where it is not given) and dn/dT at each
            temperature.
        density : ndarray of float
            The density of each set, NaN where it has none of its own (the material's then).
        """
        table = getattr(self.curve, "table", None)
        if table is not None:
            return table(temperatures)
        sets = [self.at(float(T)) for T in np.array(temperatures, dtype=float, ndmin=1)]
        return tuple(
            np.array([getattr(s, name) for s in sets], dtype=float)
            for name in ("conductivity", "heat_capacity", "expansion", "dn_dT")
        ) + (np.array([np.nan if s.density is None else s.density for s in sets]),)

    def diffusivity(self, density: float | None = None) -> float:
        """The thermal diffusivity k / (ρ c_p) in m²/s, with the material's density unless this set has its own.

        Parameters
        ----------
        density : float, optional
            The density of the material, in kg/m³. Not used when this set has a density of its own.

        Returns
        -------
        float
            The diffusivity, in m²/s.

        Raises
        ------
        ValueError
            If this set has no density and none is given.
        """
        rho = self.density if self.density is not None else density
        if rho is None:
            raise ValueError(f"Thermal set {self.name!r} has no density: give one.")
        return self.conductivity / (rho * self.heat_capacity)

    def diffusion_length(self, omega: float, density: float | None = None) -> float:
        """The thermal diffusion length sqrt(2 D / Ω) in m at an angular frequency.

        Parameters
        ----------
        omega : float
            The angular frequency Ω, in rad/s.
        density : float, optional
            The density of the material, in kg/m³, for the diffusivity D (`diffusivity`).

        Returns
        -------
        float
            The diffusion length, in m.
        """
        return (2 * self.diffusivity(density) / omega) ** 0.5

    def as_constants(self) -> list[Constant]:
        """The values as Constant objects, for `Material.summary`.

        Returns
        -------
        list of Constant
            The conductivity, heat capacity, expansion and dn/dT, and the density if this set has its own, each
            with its unit and with the name and source of this set as its source; an expansion that is not given,
            or a dn/dT of 0 (the default, not a value of the source), says so.
        """
        source = f"{self.name}: {self.source}"
        unset = f"{self.name}: not set (0, the default)"
        expansion = (
            Constant("thermal expansion α", "not set", "", f"{self.name}: not given")
            if self.expansion is None
            else Constant("thermal expansion α", self.expansion, "1/K", source)
        )
        rows = [
            Constant("thermal conductivity", self.conductivity, "W/(m K)", source),
            Constant("heat capacity c_p", self.heat_capacity, "J/(kg K)", source),
            expansion,
            Constant("dn/dT", self.dn_dT, "1/K", source if self.dn_dT else unset),
        ]
        if self.density is not None:
            rows.append(Constant("density (thermal)", self.density, "kg/m³", source))
        return rows


def thermal_set(
    value: ThermalConstants | str | None, sets: Mapping[str, ThermalConstants], material: str
) -> ThermalConstants | None:
    """A ThermalConstants from what the user gave: None, a ThermalConstants, or the name of one of `sets`.

    Parameters
    ----------
    value : ThermalConstants, str or None
        What the user gave.
    sets : dict of str to ThermalConstants
        The named thermal sets of the material.
    material : str
        The name of the material, for the error message.

    Returns
    -------
    ThermalConstants or None
        The set of that name; `value` itself when it is a ThermalConstants or None.

    Raises
    ------
    ValueError
        If `value` is neither None, a ThermalConstants nor a name in `sets`.
    """
    if value is None or isinstance(value, ThermalConstants):
        return value
    if isinstance(value, str) and value in sets:
        return sets[value]
    raise ValueError(f"Unknown thermal set {value!r} for {material}. Choose one of: {', '.join(sets) or 'none'}.")


FILM_STRESS_CONSTANT = "film stress before release"


class Material:
    """A material, as the solvers see it.

    A region takes part in the mechanics if its material has a stiffness and a density (`is_solid`), and in the
    heat equation if it has thermal constants (`is_thermal`).

    Every argument is kept as an attribute of the same name, all in the frame of the simulation. Those that are
    kept in another form than they are given in are listed under Attributes.

    Parameters
    ----------
    name : str
        A label, for tables and messages.
    permittivity : float or complex
        Relative permittivity ε (dimensionless) at the material's optical wavelength.
    density : float, optional
        Mass density in kg/m³, or None for a region without mechanics (air).
    stiffness : array_like of float, shape (6, 6), optional
        6 x 6 elastic stiffness matrix C in Pa (Voigt notation), or None.
    photoelastic : array_like of float, shape (6, 6), optional
        6 x 6 photoelastic matrix p (dimensionless, Voigt notation), or None.
    constants : iterable of Constant, default ()
        Every value with its source, for `summary`.
    film_stress : float, array_like of 6 float, or callable, optional
        The stress of the film before it is released, in Pa, tensile positive, or None: a number (biaxial in the
        plane of the film), a Voigt 6-vector, or a function of z (µm) that returns either (`film_stress_voigt`
        has the forms). ``mechanics.release`` relaxes it on the released structure.
    thermal : ThermalConstants, optional
        The thermal constants (conductivity, heat capacity, expansion, dn/dT), or None: no heat flows in this
        region.
    dispersion : float or complex, default 0.0
        The dispersion ω ∂ε/∂ω at the material's optical frequency (dimensionless). The optical eigenproblem takes
        ε at one frequency, and does not use it, nor does the real g0; the denominator of the complex g0, the norm
        of a quasinormal mode in a dispersive material, does: ∫ (ε + (ω/2) ∂ε/∂ω) E·E. For a conductor,
        ε = ε_r + iσ/(ε₀ω): -iσ/(ε₀ω).
    photoelastic_frame : {"fixed", "cylindrical"}, default "fixed"
        The frame of `photoelastic`: that of the simulation, or the local frame (r̂, φ̂, ẑ) about the z axis,
        turning with the azimuth, as in an axisymmetric model (g0's ``permittivity_change``). For a wedge of a
        ring or disk modelled after one (Primo 2020's GaAs ring, whose p is cubic in (r, φ, z)).
    piezoelectric : array_like of float, shape (3, 6), optional
        The piezoelectric matrix e_iJ in C/m² (D_i = e_iJ S_J + ε_ij E_j, S_J the engineering strain), at
        constant field. None: not piezoelectric.
    dielectric : float or array_like of float, shape (3, 3), optional
        The relative permittivity at the mechanical frequency, of the clamped crystal (ε^S / ε₀): what the
        electrostatics of piezoelectricity uses, not the optical `permittivity`. None: not given (the
        electrostatics then takes the real part of `permittivity`, with a warning).
    electro_optic : array_like of float, shape (6, 3), optional
        The linear electro-optic matrix r_Ik in m/V at the optical wavelength, of the clamped crystal
        (Δ(1/ε)_I = r_Ik E_k): the electro-optic part of g0. None: no electro-optic effect.
    thermal_expansion : callable, optional
        α(T): the linear thermal expansion coefficient in 1/K as a function of the temperature in K (an array in,
        an array out), over the whole range a cooldown spans, for its stress (``mechanics.Cooldown``). Unlike
        ``thermal.expansion`` (α at one temperature, with the heat-flow constants) it needs no conductivity, and
        heat does not flow in the material for it. Heating uses it too where ``thermal.expansion`` is not given
        (`heating_expansion`). None: not known; a cooldown then refuses the material.

    Attributes
    ----------
    stiffness : ndarray of float, shape (6, 6), or None
        The stiffness matrix as an array.
    photoelastic : ndarray of float, shape (6, 6), or None
        The photoelastic matrix as an array.
    piezoelectric : ndarray of float, shape (3, 6), or None
        The piezoelectric matrix as an array.
    dielectric : ndarray of float, shape (3, 3), or None
        The relative permittivity at the mechanical frequency as a 3 x 3 array.
    electro_optic : ndarray of float, shape (6, 3), or None
        The electro-optic matrix as an array.
    film_stress : ndarray of float, shape (6,), callable, or None
        The film stress as `film_stress_voigt` gives it: a Voigt 6-vector, or a function of z (µm) that returns
        one.
    constants : list of Constant
        Every value with its source: the constants given, then those of `thermal`, then the film stress when one
        is given that the constants given do not hold. Made once, by the constructor: a tensor set later (as
        ``material.piezoelectric = ...``) is used by the solvers, but `summary` still shows the constants given.

    Raises
    ------
    TypeError
        If `thermal` is neither a ThermalConstants nor None.
    ValueError
        If `photoelastic_frame` is neither "fixed" nor "cylindrical".
    """

    def __init__(
        self,
        name: str,
        permittivity: float | complex,
        density: float | None = None,
        stiffness: ArrayLike | None = None,
        photoelastic: ArrayLike | None = None,
        constants: Iterable[Constant] = (),
        film_stress: ArrayLike | Callable[[Any], Any] | None = None,
        thermal: ThermalConstants | None = None,
        dispersion: float | complex = 0.0,
        photoelastic_frame: str = "fixed",
        piezoelectric: ArrayLike | None = None,
        dielectric: float | ArrayLike | None = None,
        electro_optic: ArrayLike | None = None,
        thermal_expansion: Callable[[NDArray[np.floating]], NDArray[np.floating]] | None = None,
    ) -> None:
        if photoelastic_frame not in ("fixed", "cylindrical"):
            raise ValueError(f"photoelastic_frame must be 'fixed' or 'cylindrical', not {photoelastic_frame!r}.")
        self.name = name
        self.permittivity = permittivity
        self.dispersion = dispersion
        self.photoelastic_frame = photoelastic_frame
        self.density = density
        self.stiffness = None if stiffness is None else np.array(stiffness, dtype=float)
        self.photoelastic = None if photoelastic is None else np.array(photoelastic, dtype=float)
        self.piezoelectric = piezoelectric  # the properties below turn each into its array, here and when set later
        self.dielectric = dielectric
        self.electro_optic = electro_optic
        self.constants = list(constants)
        if thermal is not None and not isinstance(thermal, ThermalConstants):
            raise TypeError(f"thermal must be a ThermalConstants or None, not {thermal!r}.")
        self.thermal = thermal
        if thermal is not None:
            self.constants += thermal.as_constants()
        self.thermal_expansion = thermal_expansion
        self.film_stress = film_stress_voigt(film_stress)
        if film_stress is not None and not any(c.name == FILM_STRESS_CONSTANT for c in self.constants):
            shown = "a function of z" if callable(film_stress) else film_stress
            self.constants.append(Constant(FILM_STRESS_CONSTANT, shown, "Pa", GIVEN))

    @property
    def piezoelectric(self) -> NDArray[np.floating] | None:
        """The piezoelectric matrix e (3 x 6, C/m²), or None. Set it to a 3 x 6 array_like (or 18 numbers); `constants`
        is not updated then."""
        return self._piezoelectric

    @piezoelectric.setter
    def piezoelectric(self, value: ArrayLike | None) -> None:
        self._piezoelectric = None if value is None else np.array(value, dtype=float).reshape(3, 6)

    @property
    def dielectric(self) -> NDArray[np.floating] | None:
        """The relative permittivity at the mechanical frequency as a 3 x 3 array, or None. Set it to a number, 3
        numbers or a 3 x 3 matrix, as the constructor takes it (`dielectric_matrix`)."""
        return self._dielectric

    @dielectric.setter
    def dielectric(self, value: float | ArrayLike | None) -> None:
        self._dielectric = None if value is None else dielectric_matrix(value)

    @property
    def electro_optic(self) -> NDArray[np.floating] | None:
        """The electro-optic matrix r (6 x 3, m/V), or None. Set it to a 6 x 3 array_like (or 18 numbers)."""
        return self._electro_optic

    @electro_optic.setter
    def electro_optic(self, value: ArrayLike | None) -> None:
        self._electro_optic = None if value is None else np.array(value, dtype=float).reshape(6, 3)

    @property
    def is_solid(self) -> bool:
        """True if the material has elastic constants, so that its region carries a displacement field."""
        return self.stiffness is not None and self.density is not None

    @property
    def is_piezoelectric(self) -> bool:
        """True if the material has a nonzero piezoelectric matrix."""
        return self.piezoelectric is not None and bool(np.any(self.piezoelectric))

    @property
    def is_thermal(self) -> bool:
        """True if heat flows in this material's regions: it has thermal constants and a density for ρ c_p."""
        return self.thermal is not None and (self.thermal.density is not None or self.density is not None)

    @property
    def volumetric_heat_capacity(self) -> float | None:
        """The volumetric heat capacity ρ c_p in J/(m³ K), or None for a region without heat flow."""
        if not self.is_thermal:
            return None
        rho = self.thermal.density if self.thermal.density is not None else self.density
        return rho * self.thermal.heat_capacity

    def heating_expansion(self) -> NDArray[np.floating]:
        """α at the bath temperature, for the strain of heating: the thermal set's, or else that of α(T).

        ``thermal.expansion`` where it is given (0 too); otherwise `thermal_expansion` at ``thermal.temperature``, or at
        293.15 K for a set that has no temperature.

        Returns
        -------
        ndarray of float, shape (6,)
            The tensor components xx, yy, zz, yz, xz, xy of α, in 1/K: the same three on the diagonal and no shear for an
            isotropic α.

        Raises
        ------
        ValueError
            If the material has neither: an expansion that is not known is not 0.
        """
        given = None if self.thermal is None else self.thermal.expansion
        if given is not None:
            return given * np.array([1, 1, 1, 0, 0, 0.0])
        if self.thermal_expansion is None:
            raise ValueError(
                f"The thermal expansion of {self.name} is not known, so neither is its strain when heated. Give it "
                "one: ThermalConstants(..., expansion=...) in 1/K (0 for none), or Material(thermal_expansion=...), a "
                "function of T in K."
            )
        temperature = None if self.thermal is None else self.thermal.temperature
        at = np.array([ROOM_TEMPERATURE if temperature is None else temperature], dtype=float)
        return expansion_tensor(self.thermal_expansion, at)[0]

    def summary(self) -> None:
        """Print every constant of this material with its value, unit and source."""
        print(f"{self.name}")
        width = max((len(c.name) for c in self.constants), default=10)
        for c in self.constants:
            print(f"  {c.name:<{width}}  {_format_value(c.value)} {c.unit}".rstrip() + f"   [{c.source}]")

    def cite(self, constant: str, source: str) -> Material:
        """Name the source of a value given to the constructor, in place of "given by the user".

        For a value a paper or a model states: ``Silicon(stiffness=(166e9, 64e9, 80e9)).cite("(C11, C12, C44)",
        "Chan et al., APL 101, 081115 (2012)")``.

        Parameters
        ----------
        constant : str
            The name of the constant as ``summary()`` prints it, or its start (``"permittivity"``).
        source : str
            Where the value comes from.

        Returns
        -------
        Material
            This material, for chaining.

        Raises
        ------
        ValueError
            If no constant has that name.
        """
        found = [i for i, c in enumerate(self.constants) if c.name.startswith(constant)]
        if not found:
            names = ", ".join(c.name for c in self.constants)
            raise ValueError(f"{self.name} has no constant {constant!r}; it has: {names}.")
        for i in found:
            self.constants[i] = replace(self.constants[i], source=source)
        return self

    def __repr__(self) -> str:
        return f"<Material {self.name}>"


# --------------------------------------------------------------------------------------------- air and isotropic


# Air's k along Lemmon & Jacobsen, Int. J. Thermophys. 25, 21 (2004): the dilute gas, Eq. 5 with η0 of Eq. 2 (the
# collision integral of Table II; σ = 0.360 nm, ε/k = 103.3 K, M = 28.9586 g/mol, Tc = 132.6312 K of Table I;
# N1-N3 and t2, t3 of Table IV), plus the first two residual terms of Eq. 6 (N4, N5 of Table IV) at the ideal-gas
# density of 1 atm, ρc = 10.4477 mol/dm³ (below 0.2% from 250 K up). 26.35 mW/(m K) at 300 K and zero density,
# their Table V's check value.
_LEMMON_OMEGA = (0.431, -0.4623, 0.08406, 0.005341, -0.00331)
_LEMMON_AIR = dict(sigma=0.360, epsilon=103.3, molar_mass=28.9586, critical_T=132.6312, critical_density=10.4477)
_LEMMON_DILUTE = (1.308, 1.405, -1.1, -1.036, -0.3)  # N1; N2, t2; N3, t3
_LEMMON_RESIDUAL = ((8.743, 0.1, 1), (14.76, 0.0, 2))  # (N, t, d) of i = 4, 5; l = 0
_LEMMON_LIMITS = (100.0, 2000.0)  # K: their fit's data reach about 1000 K for air; uncertainty 5% (their §5)


def air_conductivity(T: float) -> float:
    """Air's thermal conductivity at 1 atm along Lemmon & Jacobsen 2004 (the comments above), in W/(m K).

    Parameters
    ----------
    T : float
        The temperature, in K.

    Returns
    -------
    float
        The conductivity, in W/(m K): 0.0264 at 300 K, 0.0399 at 500 K, 0.0677 at 1000 K.
    """
    p = _LEMMON_AIR
    reduced = np.log(T / p["epsilon"])
    omega = np.exp(sum(b * reduced**i for i, b in enumerate(_LEMMON_OMEGA)))
    viscosity = 0.0266958 * np.sqrt(p["molar_mass"] * T) / (p["sigma"] ** 2 * omega)  # µPa s
    tau = p["critical_T"] / T
    n1, n2, t2, n3, t3 = _LEMMON_DILUTE
    dilute = n1 * viscosity + n2 * tau**t2 + n3 * tau**t3
    delta = 101325.0 / (8.314462618 * T) / 1e3 / p["critical_density"]
    residual = sum(n * tau**t * delta**d for n, t, d in _LEMMON_RESIDUAL)
    return float(dilute + residual) / 1e3


# Air's c_p as the ideal-gas mixture of N2, O2 and Ar, with the mole fractions 0.7812, 0.2096 and 0.0092 of
# Lemmon et al.'s dry air (J. Phys. Chem. Ref. Data 29, 331 (2000)), whose molar mass is Lemmon & Jacobsen's
# 28.9586 g/mol. Each gas's c_p is the Shomate equation of the NIST Chemistry WebBook (Chase, NIST-JANAF
# Thermochemical Tables, J. Phys. Chem. Ref. Data Monograph 9 (1998)): c_p = A + B t + C t² + D t³ + E / t² in
# J/(mol K), t = T / 1000 K, the coefficients (A, B, C, D, E) by range up to the temperature given. Ar's c_p is
# 20.786 J/(mol K) throughout. At 1 atm the real gas's c_p lies within about 0.2% of the ideal gas's from 250 K up.
_SHOMATE = {
    "N2": (
        (500.0, (28.98641, 1.853978, -9.647459, 16.63537, 0.000117)),
        (2000.0, (19.50583, 19.88705, -8.598535, 1.369784, 0.527601)),
    ),
    "O2": (
        (700.0, (31.32234, -20.23531, 57.86644, -36.50624, -0.007374)),
        (2000.0, (30.03235, 8.772972, -3.988133, 0.788313, -0.741599)),
    ),
}
_AIR_FRACTIONS = {"N2": 0.7812, "O2": 0.2096}
_ARGON_FRACTION, _ARGON_CP = 0.0092, 20.786
_AIR_MOLAR_MASS = 0.0289586  # kg/mol
_GAS_CONSTANT = 8.314462618  # J/(mol K)
_ATMOSPHERE = 101325.0  # Pa


def _shomate(ranges: tuple, T: float) -> float:
    """A gas's c_p at T, in J/(mol K), from its Shomate ranges."""
    for top, (a, b, c, d, e) in ranges:
        if T <= top:
            break
    t = T / 1000
    return a + b * t + c * t**2 + d * t**3 + e / t**2


def air_heat_capacity(T: float) -> float:
    """Air's specific heat at constant pressure, as the ideal-gas mixture of N2, O2 and Ar (the comments above).

    Parameters
    ----------
    T : float
        The temperature, in K (100-2000 K).

    Returns
    -------
    float
        c_p, in J/(kg K): 1005 at 300 K, 1030 at 500 K, 1141 at 1000 K.
    """
    molar = sum(x * _shomate(_SHOMATE[gas], T) for gas, x in _AIR_FRACTIONS.items()) + _ARGON_FRACTION * _ARGON_CP
    return float(molar / _AIR_MOLAR_MASS)


def air_density(T: float) -> float:
    """Air's density at 1 atm and temperature T as an ideal gas, in kg/m³ (1.204 at 293.15 K)."""
    return _ATMOSPHERE * _AIR_MOLAR_MASS / (_GAS_CONSTANT * T)


_T_AIR = 293.15
_AIR_SOURCES = (
    "k: Lemmon & Jacobsen, Int. J. Thermophys. 25, 21 (2004), Eqs. 2, 5, 6, Tables I, II, IV (5%); c_p: ideal-gas "
    "N2, O2 and Ar (Lemmon et al. 2000's dry air) along NIST-JANAF (Chase 1998, NIST WebBook Shomate fits); ρ: "
    "ideal gas at 1 atm"
)
AIR_THERMAL = ThermalConstants(
    air_conductivity(_T_AIR),
    air_heat_capacity(_T_AIR),
    density=air_density(_T_AIR),
    name="air_1atm_293K",
    source=f"air at 1 atm and 293.15 K: {_AIR_SOURCES}",
)


def air_thermal(T: float) -> ThermalConstants:
    """Air at 1 atm and temperature T: k along Lemmon & Jacobsen 2004, c_p along NIST-JANAF, ρ ideal gas.

    The set ``"lemmon2004"`` of ``Air`` (at 300 K): its k, c_p and ρ follow the local temperature in ``thermal.heat``
    and ``thermal.transient``. Duh et al. 2020 (their ref. 42) took air's k(T) from this paper: their Table 1's
    0.026-0.094 W/(m K) is this curve from 295 to 1548 K.

    Parameters
    ----------
    T : float
        The temperature, in K (100-2000 K).

    Returns
    -------
    ThermalConstants
        Air at T, on the curve.
    """
    return ThermalConstants(
        air_conductivity(T),
        air_heat_capacity(T),
        density=air_density(T),
        name="lemmon2004",
        source=f"at {T:g} K: {_AIR_SOURCES}",
        temperature=T,
        curve=air_thermal,
        limits=_LEMMON_LIMITS,
    )


AIR_THERMAL_SETS = {AIR_THERMAL.name: AIR_THERMAL, "lemmon2004": air_thermal(300.0)}
AIR_INDEX = 1.000268
"""Refractive index of air at 1550 nm and 101325 Pa, by Ciddor, Appl. Opt. 35, 1566 (1996): about 20 °C (dry air
there gives 1.000269, humid a little less); Ciddor's standard dry air at 15 °C and 450 ppm CO2 gives 1.000273."""


def dielectric_matrix(dielectric: float | ArrayLike) -> NDArray[np.floating]:
    """A relative permittivity as a 3 x 3 matrix: a number (isotropic), 3 numbers (the diagonal) or 3 x 3.

    Parameters
    ----------
    dielectric : float or array_like of float, shape (3,) or (3, 3)
        The relative permittivity.

    Returns
    -------
    ndarray of float, shape (3, 3)
        The matrix.

    Raises
    ------
    ValueError
        If it has another shape, or is not symmetric.
    """
    values = np.asarray(dielectric, dtype=float)
    if values.ndim == 0:
        return float(values) * np.eye(3)
    if values.shape == (3,):
        return np.diag(values)
    if values.shape != (3, 3) or not np.allclose(values, values.T):
        raise ValueError(
            f"Give the dielectric constant as a number, 3 numbers or a symmetric 3 x 3 matrix, not {values}."
        )
    return values.copy()


class Vacuum(Material):
    """Vacuum: ε = 1, no mechanics, no heat flow.

    What the geometry builders put around a device: the devices of the group are measured in a cryostat, and the
    papers that are benchmarks simulate them so.
    """

    def __init__(self) -> None:
        super().__init__(
            "vacuum",
            permittivity=1.0,
            constants=[Constant("permittivity", 1.0, "", "vacuum")],
            dielectric=1.0,
        )


AIR_DIELECTRIC = 1.00059
AIR_DIELECTRIC_SOURCE = "dry air at 1 atm and 20 °C, low frequency (CRC Handbook of Chemistry and Physics)"


class Air(Material):
    """Air at atmospheric pressure, for a device that is simulated or measured in air (Ortiz et al. 2024).

    It has air's refractive index, and heat conduction through it. A device in a cryostat sits in ``Vacuum()``
    instead.

    Parameters
    ----------
    thermal : str, ThermalConstants or None, default "air_1atm_293K"
        ``"air_1atm_293K"`` (conducting air at 1 atm and 293.15 K: `air_thermal` there), ``"lemmon2004"`` (air at
        1 atm along its curve in T from 300 K: `air_thermal`), a ThermalConstants, or None (air that does not
        conduct heat).
    n : float, default 1.000268
        Refractive index. The default is that of Ciddor 1996 at 1550 nm and about 20 °C (`AIR_INDEX`); give 1.0
        for air that is vacuum to the light.

    Raises
    ------
    ValueError
        If `thermal` is none of these.
    """

    def __init__(self, thermal: ThermalConstants | str | None = "air_1atm_293K", n: float = AIR_INDEX) -> None:
        source = "Ciddor, Appl. Opt. 35, 1566 (1996): air at 1550 nm, about 20 °C" if n == AIR_INDEX else "given"
        super().__init__(
            "air",
            permittivity=n**2,
            constants=[
                Constant("refractive index n", n, "", source),
                Constant("dielectric constant (static)", AIR_DIELECTRIC, "", AIR_DIELECTRIC_SOURCE),
            ],
            thermal=thermal_set(thermal, AIR_THERMAL_SETS, "air"),
            dielectric=AIR_DIELECTRIC,
        )


class Isotropic(Material):
    """An isotropic material, for benchmarks and simple tests.

    Give the optical part (`n` or `permittivity`), the mechanical part (`E`, `nu` and `rho`), or both.

    Parameters
    ----------
    name : str, default "isotropic"
        A label, for tables and messages.
    n : float, optional
        Refractive index (or give `permittivity` instead).
    E : float, optional
        Young's modulus in Pa.
    nu : float, optional
        Poisson's ratio.
    rho : float, optional
        Density in kg/m³.
    permittivity : float or complex, optional
        Relative permittivity, instead of `n`. Default: `n` squared, or 1 when `n` is not given either.
    source : str, default "given by the user"
        Where the numbers come from (shown by ``summary()``).
    film_stress : float, array_like of 6 float, or callable, optional
        The stress of the film before release, in Pa (`Material`; `film_stress_voigt` for its forms).
    thermal : ThermalConstants, optional
        The thermal constants, or None (no heat flow).
    photoelastic : (float, float), optional
        (p11, p12), the two photoelastic constants of an isotropic material: p44 = (p11 - p12) / 2 follows. None
        (the default): no photoelastic coupling, so g0 has its moving-boundary part only.
    dielectric : float, optional
        The relative permittivity at low frequency, for the electrostatics of piezoelectricity (`Material`).
    thermal_expansion : callable, optional
        α(T) in 1/K, for a cooldown (`Material`); its source goes in `source`.

    Raises
    ------
    ValueError
        If `photoelastic` does not have two values; if some but not all of `E`, `nu` and `rho` are given; or if
        `thermal` is neither a ThermalConstants nor None (an isotropic material has no named thermal sets).

    Examples
    --------
    The isotropic silicon of Safavi-Naeini & Painter 2010:

    >>> Isotropic("Si (isotropic)", n=3.4, E=170e9, nu=0.28, rho=2329, source="Safavi-Naeini 2010")

    The same with photoelastic constants (silicon's p11, p12 at 1550 nm; its p44 is not (p11 - p12) / 2, so this
    is an isotropic approximation):

    >>> Isotropic("Si (isotropic)", n=3.48, E=170e9, nu=0.28, rho=2329, photoelastic=(-0.094, 0.017))

    A high-stress silicon nitride film:

    >>> Isotropic("SiN", n=2.0, E=250e9, nu=0.23, rho=3100, film_stress=1.1e9)
    """

    def __init__(
        self,
        name: str = "isotropic",
        n: float | None = None,
        E: float | None = None,
        nu: float | None = None,
        rho: float | None = None,
        permittivity: float | complex | None = None,
        source: str = GIVEN,
        film_stress: ArrayLike | Callable[[Any], Any] | None = None,
        thermal: ThermalConstants | None = None,
        photoelastic: tuple[float, float] | None = None,
        dielectric: float | None = None,
        thermal_expansion: Callable[[NDArray[np.floating]], NDArray[np.floating]] | None = None,
    ) -> None:
        if permittivity is None:
            permittivity = 1.0 if n is None else n**2
        constants = [Constant("permittivity", permittivity, "", source)]
        pe_matrix = None
        if photoelastic is not None:
            if len(photoelastic) != 2:
                raise ValueError(
                    "Give the photoelastic constants of an isotropic material as (p11, p12): p44 = (p11 - p12) / 2 "
                    "follows from isotropy. For a cubic crystal, give Material a full matrix (cubic_voigt_matrix)."
                )
            p11, p12 = (float(p) for p in photoelastic)
            pe_matrix = cubic_voigt_matrix(p11, p12, (p11 - p12) / 2)
            constants.append(Constant("(p11, p12), p44 = (p11 - p12) / 2", (p11, p12), "", source))
        stiffness = None
        mechanical_inputs = (E, nu, rho)
        if any(v is not None for v in mechanical_inputs):
            if any(v is None for v in mechanical_inputs):
                raise ValueError("For mechanics, give all three of E (Pa), nu and rho (kg/m³).")
            stiffness = isotropic_stiffness(E, nu)
            constants += [
                Constant("Young's modulus E", E, "Pa", source),
                Constant("Poisson's ratio", nu, "", source),
                Constant("density", rho, "kg/m³", source),
            ]
        super().__init__(
            name,
            permittivity,
            density=rho,
            stiffness=stiffness,
            photoelastic=pe_matrix,
            constants=constants
            + ([Constant("dielectric constant", dielectric, "", source)] if dielectric is not None else []),
            film_stress=film_stress,
            thermal=thermal_set(thermal, {}, name),
            dielectric=dielectric,
            thermal_expansion=thermal_expansion,
        )


def film_stress_voigt(
    film_stress: ArrayLike | Callable[[Any], Any] | None,
) -> NDArray[np.floating] | Callable[[Any], tuple[Any, ...]] | None:
    """The stress of a film before release, as the solvers take it.

    Parameters
    ----------
    film_stress : float, array_like of 6 float, callable, or None
        The stress in Pa, tensile positive, as one of:

        - a number, ``1.1e9``: biaxial in the plane of the film, (σ, σ, 0, 0, 0, 0). The film lies in the
          xy-plane, as every slab of phofo_sim does;
        - a Voigt 6-vector, ``(1e9, 0.8e9, 0, 0, 0, 0)``, for a film whose stress differs between x and y;
        - a function of z (µm), ``lambda z: 1e9 + 2e9 * z``, for a stress that varies through the thickness,
          returning either of the two above. It is called with numbers and with NGSolve's coordinate z, so write
          it with plain arithmetic (no numpy functions, no ``if``);
        - None, for a film without stress.

    Returns
    -------
    ndarray of float, shape (6,), callable, or None
        None, a Voigt 6-vector in Pa (xx, yy, zz, yz, xz, xy; tensile positive), or a function of z that returns
        one.

    Raises
    ------
    ValueError
        If `film_stress` is a list, tuple or array that does not have six values.
    """
    if film_stress is None:
        return None
    if callable(film_stress):
        return lambda z: _voigt_stress(film_stress(z))
    return np.array(_voigt_stress(film_stress), dtype=float)


def _voigt_stress(value: Any) -> tuple[Any, ...]:
    """A biaxial in-plane stress (one value) or a Voigt stress (six values) as a tuple of six values; the values are
    numbers or NGSolve coefficient functions."""
    if not isinstance(value, (list, tuple, np.ndarray)):
        return (value, value, 0.0, 0.0, 0.0, 0.0)
    if len(value) != 6:
        raise ValueError(
            f"A film stress is one number (biaxial, in Pa) or a Voigt 6-vector (xx, yy, zz, yz, xz, xy), not "
            f"{len(value)} values."
        )
    return tuple(value)


def isotropic_stiffness(youngs_modulus: float, poisson_ratio: float) -> NDArray[np.floating]:
    """6 x 6 Voigt stiffness matrix (Pa) of an isotropic material.

    Parameters
    ----------
    youngs_modulus : float
        Young's modulus E, in Pa.
    poisson_ratio : float
        Poisson's ratio.

    Returns
    -------
    ndarray of float, shape (6, 6)
        The stiffness matrix, in Pa.
    """
    E, nu = youngs_modulus, poisson_ratio
    c11 = E * (1 - nu) / ((1 + nu) * (1 - 2 * nu))
    c12 = E * nu / ((1 + nu) * (1 - 2 * nu))
    c44 = E / (2 * (1 + nu))  # the shear modulus; equal to (c11 - c12) / 2, as isotropy requires
    return cubic_voigt_matrix(c11, c12, c44)


def _format_value(value: object) -> str:
    if isinstance(value, tuple):
        return "(" + ", ".join(f"{v:.6g}" for v in value) + ")"
    if isinstance(value, float):
        return f"{value:.6g}"
    return str(value)


TPRC_STEP = 5.0
"""K between the samples of a TPRC fit that `sampled_strain` takes (the fits are smooth cubics)."""
ROOM_TEMPERATURE = 293.15
"""K: TPRC's ΔL/L are relative to the length at 293 K; each fit is shifted to 0 there."""


def tprc_fit(coefficients: Sequence[float], origin: float = 0.0) -> Callable[[ArrayLike], NDArray[np.floating]]:
    """ΔL/L₂₉₃ (a fraction) of one of TPRC's fits in %, a cubic in T - `origin`, shifted to 0 at 293.15 K.

    Parameters
    ----------
    coefficients : sequence of float
        The polynomial's coefficients in %, from the constant term up.
    origin : float, default 0.0
        The temperature the polynomial is written about, in K.

    Returns
    -------
    callable
        T (K, array_like) -> ΔL/L₂₉₃.
    """
    polynomial = np.polynomial.Polynomial(coefficients)
    return lambda T: (polynomial(np.asarray(T, dtype=float) - origin) - polynomial(ROOM_TEMPERATURE - origin)) / 100


def expansion_tensor(
    alpha: Callable[[NDArray[np.floating]], ArrayLike], T: NDArray[np.floating]
) -> NDArray[np.floating]:
    """α(T) as tensor components (xx, yy, zz, yz, xz, xy) at each T: an isotropic α on the diagonal.

    Parameters
    ----------
    alpha : callable
        α(T) in 1/K: an array of the shape of `T` (isotropic), or of shape (len(T), 6).
    T : ndarray of float
        The temperatures, in K.

    Returns
    -------
    ndarray of float, shape (len(T), 6)
        The tensor components.

    Raises
    ------
    ValueError
        If α(T) has another shape.
    """
    values = np.asarray(alpha(T), dtype=float)
    if values.shape == T.shape:
        return values[:, None] * np.array([1, 1, 1, 0, 0, 0.0])
    if values.shape == (T.size, 6):
        return values
    raise ValueError(f"α(T) must give one value or six at each temperature, not an array of shape {values.shape}.")


def sampled_strain(
    points: tuple[ArrayLike, ArrayLike],
    fits: Sequence[tuple[float, float, Callable[[ArrayLike], NDArray[np.floating]]]],
) -> tuple[NDArray[np.floating], NDArray[np.floating]]:
    """A table of ΔL/L₂₉₃ against T for `expansion_from_strain`: tabulated points, then fits sampled every 5 K.

    Parameters
    ----------
    points : (array_like, array_like)
        Temperatures (K) and ΔL/L₂₉₃ (fractions) given as a table, below the first fit.
    fits : sequence of (float, float, callable)
        (lowest T, highest T, ΔL/L₂₉₃ of T) of each fit, in rising order (`tprc_fit`).

    Returns
    -------
    T : ndarray of float
        The temperatures, rising, each once (the first of equal temperatures is kept).
    strain : ndarray of float
        ΔL/L₂₉₃ at each.
    """
    temperatures, strain = [np.array(points[0], dtype=float)], [np.array(points[1], dtype=float)]
    for low, high, curve in fits:
        T = np.arange(low, high + 1e-9, TPRC_STEP)
        temperatures.append(T)
        strain.append(curve(T))
    T, first = np.unique(np.concatenate(temperatures), return_index=True)
    return T, np.concatenate(strain)[first]


def expansion_from_strain(
    temperatures: ArrayLike, strain: ArrayLike, name: str = "the material"
) -> Callable[[NDArray[np.floating]], NDArray[np.floating]]:
    """α(T) from a table of the thermal strain ΔL/L₂₉₃ against T: the derivative of ln(1 + ΔL/L₂₉₃).

    For ``Material.thermal_expansion``, from data given as the strain itself (TPRC's recommended values, NBS
    Monograph 29), which is what a cooldown integrates: the integral of this α between two temperatures of the table
    gives back the difference of its strains. Between the points, a monotone cubic (PCHIP) of ln(1 + ΔL/L).

    Parameters
    ----------
    temperatures : array_like of float
        The temperatures of the table, in K, increasing.
    strain : array_like of float
        (L(T) − L(293 K)) / L(293 K) at each, dimensionless.
    name : str, default "the material"
        For the warning.

    Returns
    -------
    callable
        α(T) in 1/K for an array of T in K: 0 below the table (a solid stops contracting near 0 K), the value at its
        end above it, with a warning.
    """
    from scipy.interpolate import PchipInterpolator

    from ..messages import warn

    T = np.asarray(temperatures, dtype=float)
    slope = PchipInterpolator(T, np.log1p(np.asarray(strain, dtype=float))).derivative()
    low, high = T[0], T[-1]

    def alpha(at: ArrayLike) -> NDArray[np.floating]:
        at = np.asarray(at, dtype=float)
        if np.any(at > high * (1 + 1e-9)):
            warn(f"The thermal expansion of {name} is known to {high:g} K; above, its value there is used.")
        values = slope(np.clip(at, low, high))
        return np.where(at < low, 0.0, values)

    return alpha
