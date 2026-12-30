r"""Optical constants in the visible and near infrared: the dispersion of each material, with its source and range.

The data are those of the refractiveindex.info database (public domain, CC0), read from its files on 11 December
2026, each with the paper it comes from. Two kinds:

* formulas, as the database writes them (λ in µm):

  - type 1 (Sellmeier): n² - 1 = C₁ + Σ Cᵢ λ² / (λ² - Cᵢ₊₁²);
  - type 2: n² - 1 = C₁ + Σ Cᵢ λ² / (λ² - Cᵢ₊₁);
  - type 5 (Cauchy): n = C₁ + Σ Cᵢ λ^Cᵢ₊₁;

* tables of (λ, n, k), linearly interpolated in λ between their rows.

Outside the range of its data a dispersion raises. A material's `permittivity` is ε = (n + ik)² at one wavelength
(the material's own), with the time dependence exp(-iωt): k > 0 absorbs.

Every material whose ε follows the frequency (``Material.optical_data``) holds an `OpticalData`: a `Dispersion` of this
file, a `DrudeModel`, or one that a material's own file makes (silicon, a small gold sphere). ``at(frequency)`` gives ε
and ω ∂ε/∂ω at a frequency in Hz, which may be complex, as that of a mode with loss. Data exist at real frequencies only.
There ε is continued to the complex frequency f = f' + i f'' to first order,

.. math::

    \varepsilon(f' + i f'') \approx \varepsilon(f') + i \frac{f''}{f'} \, \omega \frac{\partial \varepsilon}{\partial \omega}(f'),

whose error is of the order of (f''/f')² = 1/(2Q)². Taking ε(f') instead leaves out how a decaying field drives the
metal: the plasmon of a gold-like sphere of 50 nm then has a Q of 1.5, where the exact one is 10.9 and this gives 10.8.
A formula in ω, as the Drude model, is evaluated at the complex frequency itself.

The cross-checks against the papers' values are in phofo_sim/benchmarks/BENCHMARK_DATA.md, "Materials for heat in
time and nanoparticles".
"""

from __future__ import annotations

from dataclasses import asdict, dataclass
from typing import Any

import numpy as np

from ..units import SPEED_OF_LIGHT

KINDS = ("formula 1", "formula 2", "formula 5", "table")
"""The kinds of `Dispersion`: the database's formulas 1, 2 and 5, and a table (module docstring)."""


OPTICAL_DATA_KINDS: dict[str, type[OpticalData]] = {}
"""Every kind of `OpticalData` by its class name: a run folder keeps the data of a material as this name and its fields."""


class OpticalData:
    """The ε against the frequency: what a material's ``optical_data`` is. A subclass is a dataclass that gives `real_axis`.

    Attributes
    ----------
    name : str
        The material and the data set, for messages.
    limits : (float, float)
        The vacuum wavelengths it holds for, in µm.
    """

    name: str
    limits: tuple[float, float]

    def __init_subclass__(cls, **options: Any) -> None:
        super().__init_subclass__(**options)
        OPTICAL_DATA_KINDS[cls.__name__] = cls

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
        raise NotImplementedError

    def at(self, frequency: complex) -> tuple[complex, complex]:
        """The ε and ω ∂ε/∂ω at a frequency, continued to a complex one to first order (module docstring).

        Parameters
        ----------
        frequency : complex
            The frequency, in Hz; Im f < 0 for a field that decays in time.

        Returns
        -------
        tuple of complex
            The ε at that frequency, and ω ∂ε/∂ω at its real part.

        Raises
        ------
        ValueError
            If the real part of the frequency is not positive, or its wavelength is outside `limits`.
        """
        frequency = complex(frequency)
        if not frequency.real > 0:
            raise ValueError(f"{self.name}: no data at the frequency {frequency:.4g} Hz.")
        permittivity, slope = self.real_axis(SPEED_OF_LIGHT / frequency.real * 1e6)
        if frequency.imag:
            permittivity = permittivity + 1j * frequency.imag / frequency.real * slope
        return permittivity, slope

    def record(self) -> dict[str, Any]:
        """What a run folder keeps of the data, for `optical_data_from_record`.

        Returns
        -------
        dict
            The class name under ``"class"``, and the fields.
        """
        return {"class": type(self).__name__, **asdict(self)}


def optical_data_from_record(record: dict[str, Any] | None) -> OpticalData | None:
    """The optical data that `OpticalData.record` described.

    Parameters
    ----------
    record : dict or None
        The record.

    Returns
    -------
    OpticalData or None
        The data; None for None.
    """
    if record is None:
        return None
    values = {k: v for k, v in record.items() if k != "class"}
    for key, value in values.items():
        if isinstance(value, dict) and "class" in value:
            values[key] = optical_data_from_record(value)
        elif key == "limits" or (key == "data" and record.get("kind") != "table"):
            values[key] = tuple(value)
    return OPTICAL_DATA_KINDS[record["class"]](**values)


@dataclass(frozen=True)
class DrudeModel(OpticalData):
    r"""The Drude model of a metal, with Lorentz terms for its bound electrons if given; time dependence exp(-iωt).

    .. math::

        \varepsilon(f) = \varepsilon_\infty - \frac{f_p^2}{f^2 + i f \gamma}
            + \sum_j \frac{\Delta\varepsilon_j f_j^2}{f_j^2 - f^2 - i f \gamma_j}

    Exact at a complex frequency too.

    Parameters
    ----------
    eps_inf : float
        The part of the bound electrons, ε∞, beside that of `lorentz`.
    plasma_frequency : float
        The plasma frequency: f_p = ω_p / 2π, in Hz.
    damping : float
        The collision rate, γ / 2π, in Hz.
    name : str, default "Drude model"
        For messages.
    limits : (float, float), default (0, inf)
        The vacuum wavelengths it is used at, in µm.
    lorentz : tuple of (float, float, float), default ()
        The Lorentz terms, each (Δε, f_j, γ_j): its part of ε at zero frequency, its resonance ω_j / 2π and its damping
        γ_j / 2π, both in Hz.

    Raises
    ------
    ValueError
        If a Lorentz term is not three numbers, its resonance is not positive or its damping is negative.
    """

    eps_inf: float
    plasma_frequency: float
    damping: float
    name: str = "Drude model"
    limits: tuple[float, float] = (0.0, float("inf"))
    lorentz: tuple[tuple[float, float, float], ...] = ()

    def __post_init__(self) -> None:
        terms = tuple(tuple(float(value) for value in term) for term in self.lorentz)  # lists, from a run folder
        for term in terms:
            if len(term) != 3 or not term[1] > 0 or term[2] < 0:
                raise ValueError(
                    f"{self.name}: a Lorentz term is (Δε, resonance in Hz, damping in Hz), with a positive resonance and "
                    f"a damping of 0 or more, not {term}."
                )
        object.__setattr__(self, "lorentz", terms)

    def at(self, frequency: complex) -> tuple[complex, complex]:
        """The ε and ω ∂ε/∂ω at a frequency, real or complex.

        Parameters
        ----------
        frequency : complex
            The frequency, in Hz.

        Returns
        -------
        tuple of complex
            The ε and ω ∂ε/∂ω, both at that frequency.
        """
        f = complex(frequency)
        if not f.real > 0:
            raise ValueError(f"{self.name}: no ε at the frequency {f:.4g} Hz.")
        square = f * (f + 1j * self.damping)
        electrons = self.plasma_frequency**2 / square
        permittivity = self.eps_inf - electrons
        slope = electrons * f * (2 * f + 1j * self.damping) / square
        for strength, resonance, damping in self.lorentz:
            below = resonance**2 - f * (f + 1j * damping)
            permittivity += strength * resonance**2 / below
            slope += strength * resonance**2 * f * (2 * f + 1j * damping) / below**2
        return permittivity, slope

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


@dataclass(frozen=True, eq=False)
class Dispersion(OpticalData):
    """The index n and k of a material against the wavelength: a formula or a table, with its source and range.

    Two dispersions are equal only if they are the same object, and one can be a key of a dict: a table is an
    array, which has no value to compare or hash by.

    Parameters
    ----------
    name : str
        The material and the data set, for messages.
    source : str
        The paper the data come from (as refractiveindex.info cites it).
    kind : {"formula 1", "formula 2", "formula 5", "table"}
        A formula of the database (module docstring) or a table of (λ, n, k).
    data : tuple of float, or ndarray of shape (N, 3)
        The formula's coefficients C₁, C₂, ..., or the table's rows (λ in µm, n, k).
    limits : (float, float)
        The range of the data, in µm.

    Raises
    ------
    ValueError
        If `kind` is not one of these.
    """

    name: str
    source: str
    kind: str
    data: object
    limits: tuple[float, float]

    def __post_init__(self) -> None:
        if self.kind not in KINDS:
            raise ValueError(
                f"{self.name}: unknown kind of dispersion {self.kind!r}. Choose one of: {', '.join(KINDS)}."
            )

    def nk(self, wavelength: float) -> complex:
        """The complex index n + ik at a wavelength.

        Parameters
        ----------
        wavelength : float
            The vacuum wavelength, in µm.

        Returns
        -------
        complex
            The index n + ik (k = 0 for a formula).

        Raises
        ------
        ValueError
            If `wavelength` is outside the range of the data.
        """
        low, high = self.limits
        if not low <= wavelength <= high:
            raise ValueError(
                f"{self.name}: {wavelength:g} µm is outside the range of its data, {low:g}-{high:g} µm ({self.source})."
            )
        if self.kind == "table":
            table = np.asarray(self.data)
            n = np.interp(wavelength, table[:, 0], table[:, 1])
            k = np.interp(wavelength, table[:, 0], table[:, 2])
            return complex(n, k)
        c = self.data
        w2 = wavelength**2
        if self.kind == "formula 5":
            return complex(c[0] + sum(c[i] * wavelength ** c[i + 1] for i in range(1, len(c) - 1, 2)))
        square = self.kind == "formula 1"
        terms = sum(c[i] * w2 / (w2 - (c[i + 1] ** 2 if square else c[i + 1])) for i in range(1, len(c) - 1, 2))
        return complex(np.sqrt(1 + c[0] + terms))

    def permittivity(self, wavelength: float) -> complex:
        """The permittivity ε = (n + ik)² at a wavelength.

        Parameters
        ----------
        wavelength : float
            The vacuum wavelength, in µm.

        Returns
        -------
        complex
            The relative permittivity; real for a formula.
        """
        return self.nk(wavelength) ** 2

    def real_axis(self, wavelength: float) -> tuple[complex, complex]:
        """The ε and ω ∂ε/∂ω at a real wavelength: `permittivity` and `slope`.

        Parameters
        ----------
        wavelength : float
            The vacuum wavelength, in µm.

        Returns
        -------
        tuple of complex
            The ε and ω ∂ε/∂ω.
        """
        return self.permittivity(wavelength), self.slope(wavelength)

    def slope(self, wavelength: float) -> complex:
        """The dispersion ω ∂ε/∂ω = -λ ∂ε/∂λ at a wavelength (``Material.dispersion``).

        Of a formula it is the derivative. Of a table it is taken at the rows, by second-order differences of ε in ln λ,
        and is linear between them: the slope of the interpolated index itself jumps at every row. For gold it is
        within 13% of a Drude model's from 0.65 to 1.55 µm.

        Parameters
        ----------
        wavelength : float
            The vacuum wavelength, in µm.

        Returns
        -------
        complex
            The dispersion, dimensionless; real for a formula.

        Raises
        ------
        ValueError
            If `wavelength` is outside the range of the data.
        """
        self.nk(wavelength)  # raises outside the range
        if self.kind == "table":
            table = np.asarray(self.data)
            x = np.log(table[:, 0])
            slopes = -np.gradient((table[:, 1] + 1j * table[:, 2]) ** 2, x)
            return complex(np.interp(np.log(wavelength), x, slopes))
        low, high = max(wavelength * (1 - 1e-4), self.limits[0]), min(wavelength * (1 + 1e-4), self.limits[1])
        return -(self.permittivity(high) - self.permittivity(low)) / np.log(high / low)


_JOHNSON_CHRISTY_GOLD = np.array(
    [
        (0.1879, 1.28, 1.188),
        (0.1916, 1.32, 1.203),
        (0.1953, 1.34, 1.226),
        (0.1993, 1.33, 1.251),
        (0.2033, 1.33, 1.277),
        (0.2073, 1.3, 1.304),
        (0.2119, 1.3, 1.35),
        (0.2164, 1.3, 1.387),
        (0.2214, 1.3, 1.427),
        (0.2262, 1.31, 1.46),
        (0.2313, 1.3, 1.497),
        (0.2371, 1.32, 1.536),
        (0.2426, 1.32, 1.577),
        (0.249, 1.33, 1.631),
        (0.2551, 1.33, 1.688),
        (0.2616, 1.35, 1.749),
        (0.2689, 1.38, 1.803),
        (0.2761, 1.43, 1.847),
        (0.2844, 1.47, 1.869),
        (0.2924, 1.49, 1.878),
        (0.3009, 1.53, 1.889),
        (0.3107, 1.53, 1.893),
        (0.3204, 1.54, 1.898),
        (0.3315, 1.48, 1.883),
        (0.3425, 1.48, 1.871),
        (0.3542, 1.5, 1.866),
        (0.3679, 1.48, 1.895),
        (0.3815, 1.46, 1.933),
        (0.3974, 1.47, 1.952),
        (0.4133, 1.46, 1.958),
        (0.4305, 1.45, 1.948),
        (0.4509, 1.38, 1.914),
        (0.4714, 1.31, 1.849),
        (0.4959, 1.04, 1.833),
        (0.5209, 0.62, 2.081),
        (0.5486, 0.43, 2.455),
        (0.5821, 0.29, 2.863),
        (0.6168, 0.21, 3.272),
        (0.6595, 0.14, 3.697),
        (0.7045, 0.13, 4.103),
        (0.756, 0.14, 4.542),
        (0.8211, 0.16, 5.083),
        (0.892, 0.17, 5.663),
        (0.984, 0.22, 6.35),
        (1.088, 0.27, 7.15),
        (1.216, 0.35, 8.145),
        (1.393, 0.43, 9.519),
        (1.61, 0.56, 11.21),
        (1.937, 0.92, 13.78),
    ]
)

_GREEN_SILICON = np.array(
    [
        (0.3, 4.976, 4.234),
        (0.31, 5.121, 3.598),
        (0.32, 5.112, 3.303),
        (0.33, 5.195, 3.1),
        (0.34, 5.301, 2.977),
        (0.35, 5.494, 2.938),
        (0.36, 6.026, 2.966),
        (0.37, 6.891, 2.171),
        (0.38, 6.616, 0.946),
        (0.39, 6.039, 0.445),
        (0.4, 5.613, 0.296),
        (0.41, 5.33, 0.227),
        (0.42, 5.119, 0.176),
        (0.43, 4.949, 0.138),
        (0.44, 4.812, 0.107),
        (0.45, 4.691, 0.086302),
        (0.46, 4.587, 0.071381),
        (0.47, 4.497, 0.062086),
        (0.48, 4.419, 0.055004),
        (0.49, 4.35, 0.049131),
        (0.5, 4.294, 0.044165),
        (0.51, 4.241, 0.039367),
        (0.52, 4.193, 0.036415),
        (0.53, 4.151, 0.033108),
        (0.54, 4.112, 0.030295),
        (0.55, 4.077, 0.027968),
        (0.56, 4.045, 0.025758),
        (0.57, 4.015, 0.024131),
        (0.58, 3.988, 0.022524),
        (0.59, 3.963, 0.021081),
        (0.6, 3.94, 0.019934),
        (0.61, 3.918, 0.018446),
        (0.62, 3.898, 0.017367),
        (0.63, 3.879, 0.016444),
        (0.64, 3.861, 0.015432),
        (0.65, 3.844, 0.014431),
        (0.66, 3.828, 0.013498),
        (0.67, 3.813, 0.012743),
        (0.68, 3.798, 0.011905),
        (0.69, 3.784, 0.011201),
        (0.7, 3.772, 0.010528),
        (0.71, 3.759, 0.010057),
        (0.72, 3.748, 0.0096257),
        (0.73, 3.737, 0.0089461),
        (0.74, 3.727, 0.008362),
        (0.75, 3.717, 0.0078185),
        (0.76, 3.708, 0.007197),
        (0.77, 3.699, 0.0067402),
        (0.78, 3.691, 0.0063933),
        (0.79, 3.683, 0.005834),
        (0.8, 3.675, 0.0054113),
        (0.81, 3.668, 0.0049955),
        (0.82, 3.661, 0.0046134),
        (0.83, 3.654, 0.0042734),
        (0.84, 3.647, 0.0039439),
        (0.85, 3.641, 0.003612),
        (0.86, 3.635, 0.0032781),
        (0.87, 3.63, 0.0029839),
        (0.88, 3.624, 0.0026821),
        (0.89, 3.619, 0.0024293),
        (0.9, 3.614, 0.0021701),
        (0.91, 3.609, 0.0019625),
        (0.92, 3.604, 0.0017571),
        (0.93, 3.6, 0.0015467),
        (0.94, 3.595, 0.0013689),
        (0.95, 3.591, 0.0011793),
        (0.96, 3.587, 0.0010237),
        (0.97, 3.583, 0.00087225),
        (0.98, 3.579, 0.00074866),
        (0.99, 3.575, 0.00062238),
        (1.0, 3.572, 0.0005093),
        (1.01, 3.568, 0.00041071),
        (1.02, 3.565, 0.00032386),
        (1.03, 3.562, 0.00024753),
        (1.04, 3.559, 0.00018704),
        (1.05, 3.556, 0.0001362),
        (1.06, 3.553, 9.3631e-05),
        (1.07, 3.55, 6.8118e-05),
        (1.08, 3.547, 5.3285e-05),
        (1.09, 3.545, 4.0768e-05),
        (1.1, 3.542, 3.0637e-05),
        (1.11, 3.54, 2.3849e-05),
        (1.12, 3.537, 1.7825e-05),
        (1.13, 3.535, 1.3488e-05),
        (1.14, 3.532, 9.0718e-06),
        (1.15, 3.53, 6.223e-06),
        (1.16, 3.528, 3.877e-06),
        (1.17, 3.526, 2.0483e-06),
        (1.18, 3.524, 6.1036e-07),
        (1.19, 3.522, 3.4091e-07),
        (1.2, 3.52, 2.1008e-07),
    ]
)

_RAKIC_ALUMINIUM = np.array(
    [
        (0.30996, 0.28003, 3.7081),
        (0.32628, 0.31474, 3.9165),
        (0.36466, 0.39877, 4.3957),
        (0.41328, 0.52135, 5.0008),
        (0.4428, 0.6079, 5.3676),
        (0.47687, 0.7278, 5.7781),
        (0.5166, 0.8734, 6.2418),
        (0.56357, 1.0728, 6.7839),
        (0.61993, 1.366, 7.4052),
        (0.65225, 1.5724, 7.7354),
        (0.68881, 1.8301, 8.0601),
        (0.72932, 2.1606, 8.3565),
        (0.77491, 2.6154, 8.4914),
        (0.79478, 2.7675, 8.3866),
        (0.81569, 2.7668, 8.2573),
        (0.83774, 2.6945, 8.1878),
        (0.88561, 2.2802, 8.1134),
        (0.91166, 1.9739, 8.3058),
        (0.93928, 1.6784, 8.597),
        (0.96863, 1.4867, 9.0655),
        (0.99988, 1.4359, 9.4939),
        (1.0332, 1.3998, 9.8914),
        (1.1271, 1.3281, 10.969),
        (1.2399, 1.3157, 12.245),
        (1.3776, 1.3899, 13.784),
        (1.5498, 1.5782, 15.656),
        (1.7712, 1.9205, 17.991),
    ]
)


FUSED_SILICA = Dispersion(
    "fused silica (Malitson)",
    "I. H. Malitson, J. Opt. Soc. Am. 55, 1205 (1965); fused silica, 20 °C",
    "formula 1",
    (0.0, 0.6961663, 0.0684043, 0.4079426, 0.1162414, 0.8974794, 9.896161),
    (0.21, 6.7),
)
SAPPHIRE_ORDINARY = Dispersion(
    "sapphire, ordinary ray (Malitson & Dodge)",
    "I. H. Malitson & M. J. Dodge, J. Opt. Soc. Am. 62, 1405 (1972); synthetic sapphire, ordinary ray, 20 °C",
    "formula 1",
    (0.0, 1.4313493, 0.0726631, 0.65054713, 0.1193242, 5.3414021, 18.028251),
    (0.20, 5.0),
)
CALCIUM_FLUORIDE = Dispersion(
    "CaF₂ (Malitson)",
    "I. H. Malitson, Appl. Opt. 2, 1103 (1963); 24 °C",
    "formula 1",
    (0.0, 0.5675888, 0.050263605, 0.4710914, 0.1003909, 3.8484723, 34.649040),
    (0.23, 9.7),
)
QUARTZ_ORDINARY = Dispersion(
    "crystalline quartz, ordinary ray (Ghosh)",
    "G. Ghosh, Opt. Commun. 163, 95 (1999); ordinary ray, room temperature",
    "formula 2",
    (0.28604141, 1.07044083, 1.00585997e-2, 1.10202242, 100.0),
    (0.198, 2.0531),
)
WATER = Dispersion(
    "water (Daimon & Masumura)",
    "M. Daimon & A. Masumura, Appl. Opt. 46, 3811 (2007); distilled water, 20.0 °C",
    "formula 2",
    (
        0.0,
        5.684027565e-1,
        5.101829712e-3,
        1.726177391e-1,
        1.821153936e-2,
        2.086189578e-2,
        2.620722293e-2,
        1.130748688e-1,
        1.069792721e1,
    ),
    (0.182, 1.129),
)
GLYCEROL = Dispersion(
    "glycerol (Gupta)",
    "V. Gupta et al., Adv. Photonics Res. 2022, 2200152 (SI); room temperature",
    "formula 5",
    (1.46004, 3.94934611e-3, -2.0, -1.77343e-5, -4.0),
    (0.40, 0.71),
)
SILICON_NITRIDE = Dispersion(
    "Si₃N₄ (Luke)",
    "K. Luke et al., Opt. Lett. 40, 4823 (2015); 340 nm LPCVD Si₃N₄ on thermal oxide",
    "formula 1",
    (0.0, 3.0249, 0.1353406, 40314.0, 1239.842),
    (0.310, 5.504),
)
GOLD = Dispersion(
    "gold (Johnson & Christy)",
    "P. B. Johnson & R. W. Christy, Phys. Rev. B 6, 4370 (1972); room temperature",
    "table",
    _JOHNSON_CHRISTY_GOLD,
    (float(_JOHNSON_CHRISTY_GOLD[0, 0]), float(_JOHNSON_CHRISTY_GOLD[-1, 0])),
)
SILICON_VISIBLE = Dispersion(
    "silicon (Green)",
    "M. A. Green, Sol. Energ. Mat. Sol. Cells 92, 1305 (2008); intrinsic, 300 K",
    "table",
    _GREEN_SILICON,
    (float(_GREEN_SILICON[0, 0]), float(_GREEN_SILICON[-1, 0])),
)
ALUMINIUM = Dispersion(
    "aluminium (Rakić)",
    "A. D. Rakić, Appl. Opt. 34, 4755 (1995); evaporated films",
    "table",
    _RAKIC_ALUMINIUM,
    (float(_RAKIC_ALUMINIUM[0, 0]), float(_RAKIC_ALUMINIUM[-1, 0])),
)
