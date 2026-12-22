r"""The thermal conductivity of silicon as a sum over phonons, each with its own boundary scattering (experimental).

`materials.silicon_conductivity` takes the boundary off the bulk value with one gray term, k_B = C v Λ / 3: all of
the heat capacity at the speed of sound. That is right where the heat capacity follows Debye's T³, below about
10 K, and too little near room temperature (its Notes). Here each phonon has its own heat capacity, group velocity
and rate of scattering, and the boundary takes off what it does from each (Callaway 1959, Holland 1963)::

    k = 1/3 Σ_branches ∫ C(q) v(q)² τ(q) d³q / (2π)³,    τ⁻¹ = A ω⁴ + B ω² T exp(-C/T) + τ_boundary⁻¹

with, in a beam, τ_boundary⁻¹ = v / Λ_eff (Matthiessen, per phonon), and in a film of thickness d the exact
Fuchs-Sondheimer reduction of each phonon's mean free path instead. `conductivity` corrects the model M by the
measured bulk curve, f = k_bulk / M(bulk) (`silicon_bulk_conductivity`): a film's k is M(film) f, the share of the
measured value the boundary leaves; a beam's is M(beam) f^s, s the share of its resistance that is not the
boundary's, so that a cold beam is at Casimir's limit with the phonons' own speeds.

Lengths: what describes a structure is in µm, as in the rest of the package (`model_conductivity`, `conductivity`
and `accumulation`: `casimir_length`, `thickness`, `roughness`, `mean_free_path`); the physics underneath is in SI
(`Branch`, `Scattering`, `specularity`: wave numbers in 1/m, lengths in m, times in s).

What it is built from. The marks say how each source was used: **[read]** the paper itself was read (BENCHMARK_DATA.md,
"Silicon thermal conductivity of films and wires", says how); **[via]** taken from a paper marked [read], which cites
it, not read itself; **[memory]** from memory, not checked against the source.

- Dispersion. Pop, Dutton & Goodson, J. Appl. Phys. 96, 4998 (2004) **[read]**, Table I and Eq. (2), p. 5001:
  ω = ω0 + v_s q + c q² along (100), fitted to the neutron data of their Fig. 4, used isotropically, q up to
  2π/a, a = 5.431 Å. LA: v_s = 9.01e5 cm/s, c = -2.00e-3 cm²/s; TA (two branches): 5.23e5 cm/s, -2.26e-3 cm²/s;
  LO: ω0 = 9.88e13 rad/s, c = -1.60e-3 cm²/s; TO: ω0 = 10.20e13 rad/s, v_s = -2.57e5 cm/s, c = 1.11e-3 cm²/s. The
  TA and TO slopes are zero at the zone edge (p. 5001). The optical branches are in the heat capacity only: their
  group velocities are small and the scattering rates here are not meant for them.
- The wave vectors fill Debye's sphere, q ≤ q_D = (24π²)^(1/3) / a = 0.985 × 2π/a, so that there are as many
  modes as degrees of freedom (4/a³ primitive cells) [derived]; the sphere of radius 2π/a would hold 4.7% more.
  The density of states at small q is that of the slopes v_s, so the heat capacity tends to Debye's T³ of them.
- Isotope scattering, A = 1.32e-45 s³: Mingo, Phys. Rev. B 68, 113308 (2003), arXiv cond-mat/0308587v1 **[read]**,
  Eq. (13) and the text below it: "analytically determined from the isotope concentration, and it should not be
  adjusted", the value of Holland, Phys. Rev. 132, 2461 (1963) **[via]**.
- Umklapp, B ω² T exp(-C/T): the form of Mingo's Eq. (13) **[read]**, one form for all branches. B and C, and the
  size of the bulk samples (a boundary term v / L for the measured curve at low temperature), are fitted here to
  `silicon_bulk_conductivity` from 3 to 600 K (`fit_to_bulk`; `BULK_FIT`), not below: from 3 K down to 1 K the
  model falls to half the bulk curve (`bulk_misfit`; `conductivity`'s Notes). Mingo fitted B = 1.73e-19 s/K,
  C = 137.3 K with the dispersion of a Harrison potential; this dispersion is not his, so they are fitted again.
- Normal processes are left out, as by Mingo and in Asheghi's use of Holland's model.
- Films: the mean free path ℓ = v τ of each phonon, without the boundary, reduced by Fuchs-Sondheimer's
  F(d/ℓ, p) = 1 - 3(1-p)/(2δ) ∫₁^∞ (1/t³ - 1/t⁵) (1 - e^(-δt)) / (1 - p e^(-δt)) dt, δ = d/ℓ: Sondheimer,
  Adv. Phys. 1, 1 (1952) **[via]** Asheghi, Touzelbaev, Goodson, Leung & Wong, J. Heat Transfer 120, 30 (1998)
  **[read]**, Eqs. (3)-(5), who use it with Holland's model for SOI layers.
- Beams: Casimir's Λ = 1.12 √(w d) (`materials.casimir_length`; Casimir, Physica 5, 495 (1938)), as one rate
  v / Λ added to each phonon's. Mingo **[read]** does the same for wires with Λ = F l, F = 1.05-1.3 fitted
  ("very diffusive"). Per-phonon Matthiessen is not exact where ℓ is of the order of Λ; for a film it gives a
  different k than Fuchs-Sondheimer (`fuchs_sondheimer` is exact there).
- Rough surfaces: the share p of phonons of wavelength λ reflected specularly, p = exp(-16π³η²/λ²) for a surface
  of rms roughness η: Berman, Foster & Ziman, Proc. R. Soc. A 231, 130 (1955) **[via]** Asheghi 1998 **[read]**,
  Eq. (6), "very approximately". In a beam p lengthens Λ to Λ (1+p)/(1-p) **[memory]** (Berman, Foster & Ziman;
  Ziman, Electrons and Phonons (1960)). The default is η = 0, diffuse.

BENCHMARK_DATA.md, "Silicon thermal conductivity of films and wires", has the measured values it is compared with
(`phonon_conductivity_benchmark.run`).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from ..materials.silicon import silicon_bulk_conductivity
from ..units import BOLTZMANN, HBAR

LATTICE_CONSTANT = 5.431e-10  # m, Pop et al. 2004, p. 5001
Q_X = 2 * np.pi / LATTICE_CONSTANT  # the X point, the end of Pop's fit along (100)
Q_MAX = (24 * np.pi**2) ** (1 / 3) / LATTICE_CONSTANT  # Debye's sphere: 4/a³ wave vectors per branch
T_RANGE = (1.0, 600.0)  # K: the bulk curve from 1 K, the fit of the Umklapp rate to 600 K
FIT_RANGE = (3.0, 600.0)  # K: where B, C and L are fitted to the bulk curve (`fit_to_bulk`)
# `fuchs_sondheimer` takes the thin-film series below δ = THIN_FILM_DELTA (1 - p), where it is more accurate than the
# quadrature (to 1e-10 against 3e-9 for p = 0). No film of the benchmark reaches it: δ = d / ℓ ≥ 74 nm / 3 mm.
THIN_FILM_DELTA = 1e-5


@dataclass(frozen=True)
class Branch:
    """A phonon branch, ω(q) = ω0 + v_s q + c q², isotropic: Pop's fit for 0 ≤ q ≤ 2π/a, used up to `Q_MAX`.

    Parameters
    ----------
    name : str
        "LA", "TA", "LO" or "TO".
    count : int
        How many branches it stands for (2 for the transverse ones).
    omega0 : float
        ω at q = 0, in rad/s.
    v_s : float
        The linear coefficient, in m/s.
    c : float
        The quadratic coefficient, in m²/s.
    """

    name: str
    count: int
    omega0: float
    v_s: float
    c: float

    def omega(self, q: np.ndarray) -> np.ndarray:
        """The angular frequency at wave number `q` (1/m), in rad/s."""
        return self.omega0 + self.v_s * q + self.c * q**2

    def group_velocity(self, q: np.ndarray) -> np.ndarray:
        """The group velocity dω/dq at wave number `q` (1/m), in m/s."""
        return self.v_s + 2 * self.c * q


# Pop, Dutton & Goodson 2004, Table I (10^13 rad/s, 10^5 cm/s, 10^-3 cm²/s), in SI.
ACOUSTIC = (Branch("LA", 1, 0.0, 9.01e3, -2.00e-7), Branch("TA", 2, 0.0, 5.23e3, -2.26e-7))
OPTICAL = (Branch("LO", 1, 9.88e13, 0.0, -1.60e-7), Branch("TO", 2, 10.20e13, -2.57e3, 1.11e-7))


@dataclass(frozen=True)
class Scattering:
    """The bulk scattering rates: τ⁻¹ = A ω⁴ + B ω² T exp(-C/T), and v / L for the measured bulk samples.

    Parameters
    ----------
    isotope : float
        A, in s³.
    umklapp : float
        B, in s/K.
    umklapp_temperature : float
        C, in K.
    sample_length : float
        L, the boundary-limited mean free path of the samples of the bulk curve, in m.
    """

    isotope: float
    umklapp: float
    umklapp_temperature: float
    sample_length: float

    def intrinsic_rate(self, omega: np.ndarray, T: np.ndarray) -> np.ndarray:
        """τ⁻¹ of isotopes and Umklapp, in 1/s, for `omega` (rad/s) against `T` (K) as a column."""
        T = np.asarray(T, dtype=float)[:, None]
        return self.isotope * omega**4 + self.umklapp * omega**2 * T * np.exp(-self.umklapp_temperature / T)


MINGO_ISOTOPE = 1.32e-45  # s³, Mingo 2003, Eq. (13), Holland's value
# The fit of `fit_to_bulk`: B, C and L, A held at Mingo's value. Against silicon_bulk_conductivity at 60 temperatures
# from 3 to 600 K the model is within -19% (near 90 K) and +20% (near 34 K), rms of the log 9.6%. Below the fit it
# falls to 0.73 of the curve at 2.3 K, 0.63 at 2 K and 0.52 at 1 K (`bulk_misfit`). `conductivity` corrects it by the
# measured curve, so this misfit does not reach the result in full.
BULK_FIT = Scattering(isotope=MINGO_ISOTOPE, umklapp=1.2283e-19, umklapp_temperature=126.03, sample_length=3.054e-3)


def _modes(branches: tuple[Branch, ...], nodes: int = 400) -> dict[str, np.ndarray]:
    """The modes of `branches` on a grid in q up to `Q_MAX`, from 1e-6 Q_MAX (Gauss-Legendre in ln q).

    Returns
    -------
    dict
        "q" (1/m), "omega" (rad/s), "velocity" (m/s), "weight" (modes per m³ of each node: count × q² dq / (2π²)),
        and "branch" (the index into `branches`), each an array over all nodes of all branches.
    """
    x, w = np.polynomial.legendre.leggauss(nodes)
    low = np.log(1e-6)
    u = np.exp(low * (1 - x) / 2)  # ln u from ln 1e-6 to 0
    du = -low / 2 * w * u
    q, dq = Q_MAX * u, Q_MAX * du
    out = {"q": [], "omega": [], "velocity": [], "weight": [], "branch": []}
    for i, b in enumerate(branches):
        out["q"].append(q)
        out["omega"].append(b.omega(q))
        out["velocity"].append(b.group_velocity(q))
        out["weight"].append(b.count * q**2 * dq / (2 * np.pi**2))
        out["branch"].append(np.full(q.shape, i))
    return {key: np.concatenate(value) for key, value in out.items()}


_ACOUSTIC_MODES = _modes(ACOUSTIC)
_ALL_MODES = _modes(ACOUSTIC + OPTICAL)


def _mode_heat_capacity(omega: np.ndarray, T: np.ndarray) -> np.ndarray:
    """k_B x² eˣ / (eˣ - 1)², x = ħω / k_B T: the heat capacity of one mode in J/K, `T` as a column."""
    x = HBAR * omega / (BOLTZMANN * np.asarray(T, dtype=float)[:, None])
    half = np.minimum(x / 2, 700.0)  # sinh overflows past 710; the mode is frozen out long before
    return BOLTZMANN * (half / np.sinh(half)) ** 2


def heat_capacity(T: float | np.ndarray, optical: bool = True) -> np.ndarray:
    """The heat capacity per volume of this dispersion, in J/(m³ K).

    The free check of the dispersion: against Desai's c_p times the density (`silicon_heat_capacity`).

    Parameters
    ----------
    T : float or array
        The temperature, in K.
    optical : bool, default True
        With the optical branches; else the three acoustic ones only (those that carry the heat here).

    Returns
    -------
    numpy.ndarray
        C_v, one per temperature.
    """
    modes = _ALL_MODES if optical else _ACOUSTIC_MODES
    T = np.atleast_1d(np.asarray(T, dtype=float))
    return _mode_heat_capacity(modes["omega"], T) @ modes["weight"]


def specularity(q: np.ndarray, roughness: float) -> np.ndarray:
    """The share p of phonons of wave number `q` (1/m) reflected specularly by a surface of rms `roughness` (m).

    p = exp(-16π³η²/λ²) with λ = 2π/q: Asheghi et al. 1998, Eq. (6), from Berman, Foster & Ziman 1955.
    """
    return np.exp(-4 * np.pi * roughness**2 * q**2)


def fuchs_sondheimer(delta: np.ndarray, p: np.ndarray | float = 0.0, nodes: int = 96) -> np.ndarray:
    """The reduction F(δ, p) of a mean free path ℓ along a film of thickness d = δ ℓ (Sondheimer 1952).

    F = 1 - 3(1-p)/(2δ) ∫₁^∞ (1/t³ - 1/t⁵) (1 - e^(-δt)) / (1 - p e^(-δt)) dt (Asheghi et al. 1998, Eq. (5)),
    evaluated as ∫₀¹ (u - u³) (1 - e^(-δ/u)) / (1 - p e^(-δ/u)) du with u = 1/t, by Gauss-Legendre in ln u.

    The quadrature loses accuracy for a thin film, as 1 - 3(1-p)/(2δ) ∫ cancels (p = 0: 2e-7 of F at δ = 1e-6, 30%
    at δ = 1e-9). Below δ = `THIN_FILM_DELTA` (1-p) = 1e-5 (1-p) the thin-film series takes over (`_thin_film`),
    within 1.1e-10 of F there (p = 0 to 0.999, against an independent quadrature). At the switch the two differ by
    the quadrature's error: 3e-9 of F for p = 0 and 0.3, 2e-8 for p = 0.9, 3e-8 for p = 0.99, 4e-6 for p = 0.999.
    Above the switch F is the quadrature's, unchanged.

    Parameters
    ----------
    delta : array
        d / ℓ, > 0 (inf: F = 1).
    p : array or float, default 0
        The share of phonons reflected specularly, 0 to 1, broadcast against `delta`.
    nodes : int, default 96
        The quadrature nodes.

    Returns
    -------
    numpy.ndarray
        F, between 0 and 1, of the shape of `delta` and `p` broadcast.

    Raises
    ------
    ValueError
        If a `delta` is not positive, or a `p` is outside 0 to 1.
    """
    delta, p = np.broadcast_arrays(np.asarray(delta, dtype=float), np.asarray(p, dtype=float))
    if not np.all(delta > 0):
        raise ValueError(f"delta = d / ℓ must be positive, not {delta[~(delta > 0)].ravel()[0]}.")
    if not np.all((p >= 0) & (p <= 1)):
        raise ValueError(f"p, a share of the phonons, must be 0 to 1, not {p[~((p >= 0) & (p <= 1))].ravel()[0]}.")
    x, w = np.polynomial.legendre.leggauss(nodes)
    low = np.log(1e-12)
    u = np.exp(low * (1 - x) / 2)
    du = -low / 2 * w * u
    e = np.exp(-delta[..., None] / u)
    integral = np.sum((u - u**3) * (1 - e) / (1 - p[..., None] * e) * du, axis=-1)
    with np.errstate(divide="ignore", invalid="ignore"):
        F = 1 - 1.5 * (1 - p) / delta * integral
    F = np.array(np.clip(F, 0.0, 1.0))  # an array, also for one δ, to write the thin films into
    thin = delta < THIN_FILM_DELTA * (1 - p)
    if np.any(thin):
        F[thin] = _thin_film(delta[thin], p[thin])
    return np.where(p >= 1, 1.0, F)


def _thin_film(delta: np.ndarray, p: np.ndarray) -> np.ndarray:
    """Fuchs-Sondheimer's F for δ ≪ 1 - p: the series to second order in δ.

    F = (3δ/4) (1+p)/(1-p) [ln(1/δ) + 1 - γ - (1-p)³ S(p) / (1+p)] + (δ²/2) (1 + 4p + p²) / (1-p)², with
    S(p) = Σ_{m≥2} m² p^(m-1) ln m and γ Euler's constant [derived: F(δ, p) = (1-p)² Σ_{m≥1} m p^(m-1) F(mδ, 0), and
    for p = 0 the small-δ expansion of the exponential integrals E₃ - E₅; at p = 0 it is Sondheimer's
    (3δ/4)(ln(1/δ) + 0.4228)]. Its error is about (δ/(1-p))²/10 of F.

    Parameters
    ----------
    delta : array
        d / ℓ, small against 1 - p.
    p : array
        The share reflected specularly, below 1, of the shape of `delta`.

    Returns
    -------
    numpy.ndarray
        F.
    """
    r = 1 - p
    constant = 1 - np.euler_gamma - _specular_sum(p)
    return 0.75 * delta * (1 + p) / r * (np.log(1 / delta) + constant) + 0.5 * delta**2 * (1 + 4 * p + p * p) / r**2


def _specular_sum(p: np.ndarray, nodes: int = 200) -> np.ndarray:
    """(1-p)³ S(p) / (1+p), S(p) = Σ_{m≥2} m² p^(m-1) ln m, as an integral that converges for p near 1 too.

    With ln m = ∫₀^∞ (e^(-t) - e^(-mt)) dt / t and Σ m² x^(m-1) = (1+x)/(1-x)³ it is
    ∫₀^∞ e^(-t) [1 - (1-p)³ (1+x) / ((1+p)(1-x)³)] dt / t, x = p e^(-t), taken by Gauss-Legendre in ln t from
    1e-12 (1-p) (below, the integrand is under 3e-12) to 50 (e^(-50) = 2e-22); 0 for p = 0.
    """
    p = np.asarray(p, dtype=float)
    r = 1 - p
    x, w = np.polynomial.legendre.leggauss(nodes)
    low, high = np.log(1e-12 * r)[..., None], np.log(50.0)
    t = np.exp(low + (high - low) * (x + 1) / 2)
    one_less = r[..., None] - p[..., None] * np.expm1(-t)  # 1 - p e^(-t), without the cancellation for small t
    share = r[..., None] ** 3 * (2 - one_less) / ((1 + p[..., None]) * one_less**3)
    return np.sum(np.exp(-t) * (1 - share) * w, axis=-1) * (high - low[..., 0]) / 2


def _temperatures(T: float | np.ndarray) -> np.ndarray:
    """`T` as an array of at least one dimension, every value within `T_RANGE`."""
    T = np.atleast_1d(np.asarray(T, dtype=float))
    outside = ~((T >= T_RANGE[0]) & (T <= T_RANGE[1]))  # NaN too
    if np.any(outside):
        shown = ", ".join(f"{t:g}" for t in np.unique(T[outside])[:3])
        raise ValueError(f"The phonon model covers {T_RANGE[0]:g}-{T_RANGE[1]:g} K, not {shown} K.")
    return T


def _check_structure(casimir_length: float | None, thickness: float | None, roughness: float) -> None:
    """Refuse a beam and a film at once, a length that is not positive and a negative roughness (all in µm)."""
    if casimir_length is not None and thickness is not None:
        raise ValueError("A beam (casimir_length) or a film (thickness), not both.")
    for name, length in (("casimir_length", casimir_length), ("thickness", thickness)):
        if length is not None and not (np.isfinite(length) and length > 0):
            raise ValueError(f"{name} must be a positive length in µm, not {length}.")
    if not (np.isfinite(roughness) and roughness >= 0):
        raise ValueError(f"roughness must be 0 (diffuse) or a positive rms height in µm, not {roughness}.")


def model_conductivity(
    T: float | np.ndarray,
    casimir_length: float | None = None,
    thickness: float | None = None,
    roughness: float = 0.0,
    scattering: Scattering = BULK_FIT,
    intrinsic: bool = True,
) -> np.ndarray:
    """The conductivity of the model itself, in W/(m K): without the measured bulk curve.

    Every phonon has the boundary term of the samples of the bulk curve, v / L (L = 3 mm: it matters for bulk, and
    for a film or beam as thick as the samples, which tends to the model's bulk value). A beam adds
    v (1-p) / (Λ (1+p)); a film reduces each phonon's mean free path by `fuchs_sondheimer`.

    Parameters
    ----------
    T : float or array
        The temperature, in K, 1-600 K. An array of any shape.
    casimir_length : float, optional
        Λ of a beam, in µm (`materials.casimir_length`), positive.
    thickness : float, optional
        The thickness of a film, in µm, positive. Not with `casimir_length`.
    roughness : float, default 0
        The rms roughness η of the surfaces, in µm, 0 or more: 0 is diffuse.
    scattering : Scattering, default BULK_FIT
        The bulk rates.
    intrinsic : bool, default True
        With the isotope and Umklapp rates; False: the boundary alone (a beam's Casimir limit).

    Returns
    -------
    numpy.ndarray
        k, one per temperature, of the shape of `T` (one value: an array of one).

    Raises
    ------
    ValueError
        If a temperature is outside 1-600 K, a length is not positive, `roughness` is negative, or both
        `casimir_length` and `thickness` are given.
    """
    _check_structure(casimir_length, thickness, roughness)
    T = _temperatures(T)
    shape, T = T.shape, T.ravel()
    m = _ACOUSTIC_MODES
    omega, v = m["omega"], np.abs(m["velocity"])
    rate = scattering.intrinsic_rate(omega, T) if intrinsic else np.zeros((T.size, omega.size))
    rate = rate + v / scattering.sample_length
    p = specularity(m["q"], roughness * 1e-6) if roughness > 0 else np.zeros_like(omega)
    if casimir_length is not None:
        rate = rate + v * (1 - p) / ((1 + p) * casimir_length * 1e-6)
    tau = 1 / rate
    if thickness is not None:
        tau = tau * fuchs_sondheimer(thickness * 1e-6 / (v * tau), p[None, :])
    k = _mode_heat_capacity(omega, T) * v**2 * tau
    return (k @ m["weight"] / 3).reshape(shape)


def conductivity(
    T: float | np.ndarray,
    casimir_length: float | None = None,
    thickness: float | None = None,
    roughness: float = 0.0,
    scattering: Scattering = BULK_FIT,
) -> np.ndarray:
    """The thermal conductivity of silicon in a beam or a film, in W/(m K), 1-600 K.

    The model's value corrected by the measured bulk curve (`materials.silicon_bulk_conductivity`), f(T) =
    k_bulk(T) / M(T, bulk), M = `model_conductivity`:

    - a film: k = M(T, film) f(T), the share of the bulk value the model leaves;
    - a beam: k = M(T, beam) f(T)^s, s = 1 - M(T, beam) / M_B(T, beam) the share of the beam's resistance that is
      not its boundary's (M_B: the boundary alone). Cold, a beam is at its Casimir limit and the measured bulk
      curve, there set by the size of its samples, says nothing about it; warm, s → 1 and k → M f.

    A film is never at a boundary limit along it (the limit diverges as ln(ℓ/d)), so it takes all of f.

    Notes
    -----
    M is fitted to the bulk curve from 3 to 600 K (`FIT_RANGE`), where M / k_bulk is 0.81-1.20, so f = 0.83-1.23
    (`bulk_misfit`). Below 3 K M falls away from the curve: M / k_bulk is 0.97 at 3 K, 0.73 at 2.3 K, 0.63 at 2 K
    and 0.52 at 1 K, so f reaches 1.94, and a film takes that in full. A beam whose boundary-limited free path is
    short against the samples' L = 3 mm is at its Casimir limit there (s → 0), and f does not matter: µm beams with
    diffuse or rough surfaces. A beam whose free path is not short is not at that limit, and the sample term v / L
    takes the place of f: cold, its s is small as well, so a thick beam tends to M(bulk), not to the measured bulk
    value (a 1 m beam at 2 K: 0.63 of `conductivity(2.0)`; at 5 K 0.96). Below 3 K, trust a beam only while its
    boundary-limited k (`model_conductivity(..., intrinsic=False)`) is small against the samples' alone. That share
    is 5% for diffuse surfaces at Λ = 0.16 mm; with η = 1 nm at Λ = 5 µm at 1 K (43 µm at 2.9 K); with η = 0.2 nm,
    nearly specular, at Λ = 0.2 µm at 1 K (1.9 µm at 2.9 K).

    Parameters
    ----------
    T : float or array
        The temperature, in K, 1-600 K. An array of any shape.
    casimir_length : float, optional
        Λ = 1.12 √(w d) of a beam, in µm, positive.
    thickness : float, optional
        The thickness of a film (k along it), in µm, positive. Not with `casimir_length`. Neither: the bulk value.
    roughness : float, default 0
        The rms roughness η of the surfaces, in µm, 0 or more: 0 is diffuse (Asheghi et al. 1998 used 0.5-1 nm for
        SOI layers, where 1 nm was already diffuse down to 20 K).
    scattering : Scattering, default BULK_FIT
        The bulk rates.

    Returns
    -------
    numpy.ndarray
        k, one per temperature, of the shape of `T` (one value: an array of one).

    Raises
    ------
    ValueError
        If a temperature is outside 1-600 K, a length is not positive, `roughness` is negative, or both
        `casimir_length` and `thickness` are given.
    """
    _check_structure(casimir_length, thickness, roughness)
    T = _temperatures(T)
    shape, T = T.shape, T.ravel()
    bulk = np.array([silicon_bulk_conductivity(t) for t in T])
    if casimir_length is None and thickness is None:
        return bulk.reshape(shape)
    structure = model_conductivity(T, casimir_length, thickness, roughness, scattering)
    correction = bulk / model_conductivity(T, scattering=scattering)
    if thickness is not None:
        return (structure * correction).reshape(shape)
    boundary = model_conductivity(T, casimir_length, roughness=roughness, scattering=scattering, intrinsic=False)
    return (structure * correction ** (1 - structure / boundary)).reshape(shape)


def accumulation(T: float, mean_free_path: np.ndarray, scattering: Scattering = BULK_FIT) -> np.ndarray:
    """The share of the model's bulk k carried by phonons whose mean free path v τ is below `mean_free_path`.

    Parameters
    ----------
    T : float
        The temperature, in K, 1-600 K.
    mean_free_path : array
        In µm. An array of any shape.
    scattering : Scattering, default BULK_FIT
        The bulk rates.

    Returns
    -------
    numpy.ndarray
        Between 0 and 1, one per mean free path, of the shape of `mean_free_path` (one value: an array of one).

    Raises
    ------
    ValueError
        If `T` is not one temperature within 1-600 K.
    """
    T = _temperatures(T)
    if T.size != 1:
        raise ValueError(f"accumulation takes one temperature, not {T.size}.")
    lengths = np.atleast_1d(np.asarray(mean_free_path, dtype=float))
    m = _ACOUSTIC_MODES
    omega, v = m["omega"], np.abs(m["velocity"])
    tau = 1 / (scattering.intrinsic_rate(omega, T.ravel()) + v / scattering.sample_length)[0]
    k = _mode_heat_capacity(omega, T.ravel())[0] * v**2 * tau * m["weight"]
    mfp = v * tau * 1e6
    return (np.array([k[mfp < length].sum() for length in lengths.ravel()]) / k.sum()).reshape(lengths.shape)


def bulk_misfit(scattering: Scattering = BULK_FIT, temperatures: np.ndarray | None = None) -> np.ndarray:
    """The model's bulk value over the measured curve, M / k_bulk (`silicon_bulk_conductivity`).

    Parameters
    ----------
    scattering : Scattering, default BULK_FIT
        The bulk rates.
    temperatures : array, optional
        Where, in K, 1-600 K. Default: those of `fit_to_bulk`, 60 log-spaced over `FIT_RANGE`.

    Returns
    -------
    numpy.ndarray
        M / k_bulk, one per temperature: 1/f of `conductivity`.
    """
    T = _fit_temperatures(temperatures)
    return model_conductivity(T, scattering=scattering) / np.array([silicon_bulk_conductivity(t) for t in T])


def _fit_temperatures(temperatures: np.ndarray | None) -> np.ndarray:
    """`temperatures` as an array; None: 60 log-spaced over `FIT_RANGE`."""
    return np.geomspace(*FIT_RANGE, 60) if temperatures is None else np.asarray(temperatures, dtype=float)


def fit_to_bulk(
    temperatures: np.ndarray | None = None, isotope: float = MINGO_ISOTOPE
) -> tuple[Scattering, np.ndarray]:
    """Fit B, C and the samples' length L to `silicon_bulk_conductivity`, by least squares in log k.

    Parameters
    ----------
    temperatures : array, optional
        Where, in K, 1-600 K. Default: 60 temperatures, log-spaced from 3 to 600 K (`FIT_RANGE`).
    isotope : float, default 1.32e-45
        A, in s³, held.

    Returns
    -------
    Scattering
        The fitted rates.
    numpy.ndarray
        model / measured at `temperatures`.
    """
    from scipy.optimize import least_squares

    T = _fit_temperatures(temperatures)
    measured = np.log([silicon_bulk_conductivity(t) for t in T])

    def rates(x: np.ndarray) -> Scattering:
        return Scattering(isotope, 10 ** x[0], x[1], 10 ** x[2])

    def residual(x: np.ndarray) -> np.ndarray:
        return np.log(model_conductivity(T, scattering=rates(x))) - measured

    fit = least_squares(residual, x0=[np.log10(1.7e-19), 140.0, np.log10(5e-3)], x_scale=[0.1, 10.0, 0.1])
    return rates(fit.x), np.exp(residual(fit.x))
