r"""Benchmark: a gold sphere in water under light, from the plane wave to the temperature, after Baffou &
Rigneault, PRB 84, 035415 (2011), and Hu & Hartland, J. Phys. Chem. B 106, 7029 (2002).

Baffou & Rigneault's model, with every input in the paper: a gold sphere in water (Table I: gold k 317 W/(m K),
c 129 J/(kg K), ρ 19,320 kg/m³; water 0.60, 4,187, 1,000; ``Gold(thermal="baffou2011")``,
``Water(thermal="baffou2011")``), heated by a femtosecond pulse whose energy reaches the lattice as
p(t) = E₀ e^{-t/τ_e} / (V τ_e), τ_e = 1.7 ps (Eq. 43), E₀ = σ_abs I / f per pulse (Eq. 27; I = 0.1 mW/µm²,
f = 86 MHz), and under the same light kept on, T_cw = σ_abs I / (4π k_w R) at the surface (Eqs. 17, 19).

What is compared (``run``):

* **The chain, exact** (pass/fail): a sphere of R = 50 nm at 520 nm (Johnson & Christy's gold, Daimon & Masumura's
  water), in a plane wave (``driven.plane_wave``): σ_abs against the Mie series; its absorbed power as the heat
  source (``driven.heat_source``) on the same mesh, the water's constants given to the medium and the PML, a Robin
  condition h = k/r on the outside (exact for the 1/r tail). The steady rise's mean over the water shell against the
  monopole P/(4π k_w r), whatever the source's shape (the higher multipoles average to zero over a shell); the
  particle's mean after the pulse, with the heat spread evenly in the particle (as Baffou), against the exact
  Laplace solution of a sphere in a medium (``spheres.sphere_temperature``). The optical source's own shape
  against the even one: notes.
* **Γ = T_max(R⁺)/T_cw(R⁺), exact** (pass/fail): the gain of one pulse over the light kept on (Eq. 48, Fig. 7e), at
  R = 5 nm for G = ∞, 500 and 100 MW/(m² K) (``interfaces``): the FEM's peak in the water at 1.001 R against the
  exact one there. At these sizes the water's boundary layer at the peak is under a nanometre.
* **Against the paper** (context; ``paper_context``, which needs no FEM, but for Fig. 2): Fig. 6's peaks of the
  centre (0.92 T₀ at 6.8 ps for 2R = 100 nm, 0.48 T₀ at 3.2 ps for 2R = 10 nm) against the exact solution; Fig. 2
  (T₀ = 31 °C, T_cw = 9.2 °C for R = 50 nm) against the chain's σ, in its notes; the table of Fig. 7e (Γ for seven
  radii and twelve G; its first row's label, a glyph the text layer does not carry, is read as G = ∞), against
  the exact Γ; Hu & Hartland's calculated stretched exponentials (Table 1: τ and β of a sphere at a uniform start,
  G → ∞, read at r = 2R/3) against the exact solution fitted over 0-1 ns (their window is not stated; with G → ∞
  the problem has no length scale, so β is the same at every size, 0.456, fitted to the curve itself).

Found (VALIDATION.md, "A gold sphere in water: the chain"): Fig. 2's numbers follow σ_ext, not σ_abs (Johnson &
Christy at 520 nm: σ_ext 34,404 nm², 0.8% from the 34,680 that 9.2 °C needs; σ_abs gives 5.3 and 17.8 °C); Fig. 7e
differs from the exact Γ by -36% to +18%, and its first row does not fit Fig. 6 (at R = 5 nm it needs a surface 0.55
T₀ hot when the centre peaks at 0.48 T₀). Its rows G ≥ 400 MW/(m² K) are their scheme's first-order error at the
interface on a coarse grid; the rows G ≤ 300, 20-42% low, are a difference with the paper: neither the particle's
own CW rise (1 + K) as the denominator, nor the particle's peak over it, nor a run that stops before the water's
peak gives them, and the 300 row repeats the 250 row (most likely a copying slip). Hu & Hartland's τ are 11-16%
above the exact solution's fitted over 0-1 ns, and within 2% fitted their way (over their Fig. 1's 0-0.49 ns, from a
reference 2.3 K below the ambient: HU_THEIR_WINDOW, HU_BELOW).

Units: the constants of the geometry (CHAIN_RADIUS, SMALL_RADIUS) and the meshes are in µm; `gamma_exact` takes R
and r in m and G in W/(m² K), as the exact solution of spheres.py; `hu_hartland_fit` takes a diameter in nm.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from . import BenchmarkReport, Comparison, references, shared, spheres

if TYPE_CHECKING:
    from collections.abc import Callable
    from typing import Any

    from ..materials import Gold, Water
    from ..model import Model

WAVELENGTH = 0.52  # µm: Eq. 24 is for 520 nm
INTENSITY = 1e8  # W/m²: 0.1 mW/µm² (Fig. 2)
RATE = 86e6  # Hz, the pulses' repetition rate
TAU_E = 1.7e-12  # s: the electrons' energy reaches the lattice as e^{-t/τ_e} (Eq. 43)
CHAIN_RADIUS = 0.05  # µm (Fig. 2)
SMALL_RADIUS = 0.005  # µm (Fig. 6b, Fig. 7e)
CHAIN_TIMES = (0.3e-9, 1e-9, 3e-9)  # s
FIG2 = {"T0": 31.0, "T_cw": 9.2}  # °C, R = 50 nm
FIG6 = {0.05: (0.92, 6.8e-12), 0.005: (0.48, 3.2e-12)}  # radius (µm): the centre's peak / T₀, and when
GAMMA_RADII = (5, 10, 15, 20, 30, 40, 50)  # nm
GAMMA_TABLE = {  # G in MW/(m² K), as the paper prints it: Γ at GAMMA_RADII (Fig. 7e, as printed)
    np.inf: (184, 61, 30, 18, 8.6, 4.9, 3.2),
    1500: (148, 49, 25, 15, 7.4, 4.4, 2.9),
    1000: (134, 45, 23, 14, 6.9, 4.2, 2.8),
    700: (120, 41, 21, 13, 6.4, 3.9, 2.6),
    500: (106, 36, 19, 12, 5.9, 3.5, 2.4),
    400: (96, 32, 17, 11, 5.4, 3.3, 2.3),
    300: (75, 26, 13, 8.5, 4.8, 3.0, 2.1),
    250: (76, 26, 13, 8.5, 4.5, 2.8, 2.0),
    200: (66, 23, 12, 7.5, 4.0, 2.6, 1.8),
    150: (56, 19, 10, 6.3, 3.4, 2.2, 1.6),
    100: (42, 14, 7.5, 4.8, 2.6, 1.7, 1.3),
    50: (25, 8.3, 4.4, 2.9, 1.6, 1.1, 0.78),
}
GAMMA_CHECKS = (np.inf, 500e6, 100e6)  # G in W/(m² K) (SI, not the table's MW): the FEM's Γ at SMALL_RADIUS
OUTSIDE = 1.001  # the FEM's Γ is read at r = 1.001 R: on the face itself a point may fall in the particle's part
HU_HARTLAND = {15: (17.0, 0.35), 26: (55.0, 0.40), 40: (129.0, 0.43), 50: (199.0, 0.44)}  # D (nm): τ (ps), β
HU_WINDOW = 1e-9  # s, the window of our fit
HU_THEIR_WINDOW = 0.49e-9  # s, where their Fig. 1 ends (p. 7031)
HU_START = 80.0  # K, the rise their Fig. 1 starts from
HU_BELOW = 2.3  # K, the reference below the ambient that reproduces Table 1 (inferred, not stated: 298 against 300?)
LEVELS = {
    #        order; the chain's elements in the sphere and the medium over R; the small sphere's over R
    "smoke": dict(order=3, in_sphere=0.3, in_medium=1.0, small_size=0.2),
    "full": dict(order=4, in_sphere=0.15, in_medium=0.6, small_size=0.12),
}


def materials() -> tuple[Gold, Water]:
    """Gold and water at 520 nm with Baffou & Rigneault's thermal constants (Table I).

    Returns
    -------
    tuple of Gold and Water
        The two materials.
    """
    from ..materials import Gold, Water

    return Gold(WAVELENGTH, thermal="baffou2011"), Water(WAVELENGTH, thermal="baffou2011")


def chain_radii() -> tuple[float, float]:
    """Where the chain's water ends and the PML begins, and the PML's outer radius (``mie_absorption``'s rule).

    Returns
    -------
    tuple of float
        The two radii, in µm.
    """
    from .mie_absorption import MEDIUM_WAVELENGTHS, PML_WAVELENGTHS

    _, water = materials()
    inside = WAVELENGTH / np.sqrt(water.permittivity.real)  # µm, in the water
    start = CHAIN_RADIUS + MEDIUM_WAVELENGTHS * inside
    return start, start + PML_WAVELENGTHS * inside


def build_chain(level: str = "smoke") -> Model:
    """A quarter of the R = 50 nm sphere in water with a radial PML, for the optics and the heat on one mesh.

    The geometry of ``mie_absorption.geometry``.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        The element sizes (`LEVELS`).

    Returns
    -------
    Model
        Regions "sphere", "medium", "pml" (the last two water, also for the heat); faces "outer", ``sym_x``,
        ``sym_y``. Curved to the level's order.
    """
    from .. import units
    from ..mesh.meshing import preset
    from .mie_absorption import geometry, sphere_structure

    gold, water = materials()
    settings, radius = LEVELS[level], CHAIN_RADIUS
    start, end = chain_radii()
    in_sphere, in_medium = settings["in_sphere"] * radius, settings["in_medium"] * radius
    structure = sphere_structure(
        geometry(radius, in_sphere, start, end),
        {"sphere": gold, "medium": water, "pml": water},
        in_sphere,
        in_medium,
        start,
        end - start,
        units.SPEED_OF_LIGHT / (WAVELENGTH * 1e-6),
        "gold sphere in water, Baffou & Rigneault 2011",
    )
    return structure.mesh("smoke", settings=preset("smoke", order=settings["order"]), quiet=True)


def peak(evaluate: Callable[[float], float], start: float = 0.3e-12, end: float = 3e-9) -> tuple[float, float]:
    """The largest value of a function of time and when: on 80 times spaced in log, then refined between neighbours.

    Parameters
    ----------
    evaluate : callable
        The value at a time t (s).
    start, end : float
        The range searched, in s.

    Returns
    -------
    tuple of float
        The value and the time.
    """
    from scipy.optimize import minimize_scalar

    grid = np.log(np.geomspace(start, end, 80))
    i = int(np.argmax([evaluate(np.exp(g)) for g in grid]))
    lo, hi = grid[max(i - 1, 0)], grid[min(i + 1, len(grid) - 1)]
    best = minimize_scalar(lambda g: -evaluate(np.exp(g)), bounds=(lo, hi), method="bounded", options={"xatol": 1e-7})
    return float(-best.fun), float(np.exp(best.x))


def gamma_exact(radius: float, conductance: float, r: float | None = None) -> tuple[float, float]:
    """Γ = T_max(r)/T_cw(R⁺) of one pulse (Eq. 48), exact, and when the water at r peaks.

    Parameters
    ----------
    radius : float
        R, in m.
    conductance : float
        G, in W/(m² K) (inf for perfect contact).
    r : float, optional
        Where in the water, in m. Default: R.

    Returns
    -------
    tuple of float
        Γ, and the time of the peak in s.
    """
    from ..physics.thermal import pulses

    gold, water = materials()
    pulse = pulses.Exponential(1.0, TAU_E)
    value, time = peak(
        lambda t: spheres.sphere_temperature([t], pulse, radius, gold, water, conductance, "out", r or radius)[0]
    )
    return 4 * np.pi * water.thermal.conductivity * radius * value / RATE, time


def hu_hartland_fit(diameter: float, window: float = HU_WINDOW, below: float = 0.0) -> tuple[float, float]:
    """The stretched exponential exp[-(t/τ)^β] fitted to the exact cooling of a sphere at r = 2R/3.

    The sphere is heated evenly at t = 0 and cools with G → ∞, with Hu & Hartland's constants (``thermal="hu2002"``);
    the fit runs over 0 to `window`.

    Parameters
    ----------
    diameter : float
        D, in nm.
    window : float, default HU_WINDOW
        The end of the fit, in s.
    below : float, default 0.0
        The reference of the normalised curve below the ambient, in K, for a start HU_START above it: the curve
        fitted is (HU_START ΔT/ΔT₀ + below)/(HU_START + below). HU_BELOW with HU_THEIR_WINDOW gives Table 1's τ
        within 1% and β within 0.01 (VALIDATION.md, "Hu & Hartland's fit").

    Returns
    -------
    tuple of float
        The time τ in s, and β.
    """
    from scipy.optimize import curve_fit

    from ..materials import Gold, Water
    from ..physics.thermal import pulses

    gold, water = Gold(thermal="hu2002"), Water(thermal="hu2002")
    radius = diameter / 2 * 1e-9
    heat = 4 / 3 * np.pi * radius**3 * gold.volumetric_heat_capacity  # J for 1 K
    times = np.linspace(window / 3000, window, 3000)
    flash = pulses.Exponential(heat, 1e-16)
    rise = spheres.sphere_temperature(times, flash, radius, gold, water, np.inf, "in", 2 * radius / 3)
    tau, beta = HU_HARTLAND.get(round(diameter), (diameter**2 * 0.08, 0.45))
    curve = (HU_START * rise + below) / (HU_START + below)
    (tau, beta), _ = curve_fit(lambda t, a, b: np.exp(-((t / a) ** b)), times, curve, p0=(tau * 1e-12, beta))
    return float(tau), float(beta)


def run(level: str = "smoke", backend: str = "auto") -> BenchmarkReport:
    """Baffou & Rigneault 2011: the chain on a 100 nm gold sphere and Γ at R = 5 nm against exact answers.

    Baffou's and Hu & Hartland's own numbers are context (`paper_context`: notes, and Fig. 6 with a wide tolerance).

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        Mesh, order and tolerances (LEVELS, references.toml).
    backend : str, default "auto"
        The direct solver.

    Returns
    -------
    BenchmarkReport
        The cross sections against Mie; the steady rise over the water shell against the monopole; the particle's
        mean after the pulse against the exact solution; Γ by the FEM against the exact one; Fig. 6 against the exact
        solution (paper).
    """
    settings, tolerances = LEVELS[level], references("baffou2011")[level]
    report = BenchmarkReport("baffou2011", level)
    notes = {}
    model, response, sigma = _optics(report, level, tolerances, backend)
    _chain_heat(report, notes, model, response, sigma, settings["order"], tolerances, backend)
    del model, response
    _gamma_by_fem(report, notes, settings, tolerances, backend)
    context = paper_context(level)
    report.comparisons += context.comparisons
    notes.update(context.notes)
    report.notes = notes
    return report


def _optics(report: BenchmarkReport, level: str, tolerances: dict, backend: str) -> tuple[Model, Any, dict[str, float]]:
    """The chain's first step: the sphere of R = 50 nm in a plane wave, σ_abs and σ_ext against Mie.

    Returns the model, the optical response and the cross sections in µm².
    """
    from .. import units
    from ..solve import driven
    from .mie_absorption import mie_efficiencies

    order = LEVELS[level]["order"]
    gold, water = materials()
    eps_w = water.permittivity.real
    model = build_chain(level)
    wave = driven.plane_wave((0, 0, 1), (1, 0, 0), background=eps_w)
    frequency = units.SPEED_OF_LIGHT / (WAVELENGTH * 1e-6)
    response = driven.solve(model, wave, [frequency], order=order, quiet=True, backend=backend)
    sigma = {key: float(value[0]) for key, value in driven.cross_sections(response).items()}  # µm²
    size = np.sqrt(eps_w) * 2 * np.pi / WAVELENGTH * CHAIN_RADIUS
    q_ext, q_abs = mie_efficiencies(gold.permittivity, eps_w, size)
    area = np.pi * CHAIN_RADIUS**2
    report.comparisons.append(
        Comparison(
            "R = 50 nm at 520 nm: σ_abs (µm²)", sigma["absorption"], q_abs * area, tolerances["optics_rel_tol"], "Mie"
        )
    )
    report.comparisons.append(
        Comparison(
            "R = 50 nm at 520 nm: σ_ext (µm²)", sigma["extinction"], q_ext * area, tolerances["optics_rel_tol"], "Mie"
        )
    )
    return model, response, sigma


def _chain_heat(
    report: BenchmarkReport,
    notes: dict,
    model: Model,
    response: Any,
    sigma: dict[str, float],
    order: int,
    tolerances: dict,
    backend: str,
) -> None:
    """The chain's second step: the absorbed power of `_optics` as the heat source, steady and after the pulse."""
    from ..physics import thermal
    from ..physics.thermal import pulses
    from ..solve import driven

    gold, water = materials()
    k_w = water.thermal.conductivity
    pulse = pulses.Exponential(1.0, TAU_E)
    radius = CHAIN_RADIUS * 1e-6
    volume = 4 / 3 * np.pi * radius**3
    outer = chain_radii()[1] * 1e-6
    kw = dict(fixed=[], convective={"outer": k_w / outer}, order=order, quiet=True, backend=backend)
    optical = driven.heat_source(response, 0)
    steady = thermal.respond(model, optical, 0.0, **kw)
    ours, exact = spheres.monopole_integrals(model, steady.temperature(0), ["medium"], k_w, order)
    report.comparisons.append(
        Comparison(
            "steady, the optical source: T integrated over the water shell (K µm³/W)",
            ours,
            exact,
            tolerances["steady_rel_tol"],
            "monopole",
        )
    )
    times = np.array(CHAIN_TIMES)
    exact = spheres.sphere_temperature(times, pulse, radius, gold, water, np.inf, "mean")
    even = thermal.uniform(model, ["sphere"])
    means = {}
    for label, source in (("even", even), ("optical", optical)):
        reduced = thermal.reduce(model, source, times=(times[0] / 100, 3 * times[-1]), **kw)
        means[label] = np.array([shared.region_mean(model, reduced.temperature(pulse, t), "sphere") for t in times])
    for t, a, b in zip(times, means["even"], exact):
        report.comparisons.append(
            Comparison(
                f"the particle's mean {t * 1e9:g} ns after the pulse, heated evenly (K/J)",
                a,
                b,
                tolerances["pulse_rel_tol"],
                "exact",
            )
        )
    notes["optical source against even, the particle's mean after the pulse"] = ", ".join(
        f"{a / b - 1:+.1e}" for a, b in zip(means["optical"], means["even"])
    )
    notes["chain: unknowns (optics, heat)"] = f"{len(response.free_dofs):,}, {steady.info.get('unknowns', '')}"
    energy = {key: s * 1e-12 * INTENSITY / RATE for key, s in sigma.items()}  # J per pulse
    for key, label in (("absorption", "σ_abs"), ("extinction", "σ_ext")):
        t0 = energy[key] / (volume * gold.volumetric_heat_capacity)
        t_cw = sigma[key] * 1e-12 * INTENSITY / (4 * np.pi * k_w * radius)
        notes[f"Fig. 2 from {label} ({sigma[key] * 1e6:,.0f} nm²): T₀, T_cw (°C)"] = (
            f"{t0:.2f}, {t_cw:.2f} (paper {FIG2['T0']}, {FIG2['T_cw']})"
        )


def _gamma_by_fem(report: BenchmarkReport, notes: dict, settings: dict, tolerances: dict, backend: str) -> None:
    """Γ of one pulse at R = 5 nm for the G of GAMMA_CHECKS: the FEM's peak in the water against the exact one."""
    from ..physics import thermal
    from ..physics.thermal import pulses

    order = settings["order"]
    gold, water = materials()
    k_w = water.thermal.conductivity
    pulse = pulses.Exponential(1.0, TAU_E)
    small = SMALL_RADIUS * 1e-6
    sphere = spheres.build_sphere(SMALL_RADIUS, gold, water, settings["small_size"], order)
    source = thermal.uniform(sphere, ["particle"])
    point = (SMALL_RADIUS * OUTSIDE / np.sqrt(3),) * 3
    scale = 4 * np.pi * k_w * small / RATE
    robin = {"outer": k_w / (spheres.FAR * small)}
    for g in GAMMA_CHECKS:
        interfaces = {} if np.isinf(g) else {"surface": g}
        reduced = thermal.reduce(
            sphere,
            source,
            times=(1e-13, 1e-8),
            tolerance=1e-7,
            fixed=[],
            convective=robin,
            interfaces=interfaces,
            order=order,
            quiet=True,
            backend=backend,
        )
        ours, when = peak(lambda t, reduced=reduced: reduced.at(point, pulse, [t])[0])
        exact, _ = gamma_exact(small, g, OUTSIDE * small)
        label = "∞" if np.isinf(g) else f"{g / 1e6:g} MW/(m² K)"
        report.comparisons.append(
            Comparison(
                f"Γ at 1.001 R, R = 5 nm, G = {label}", ours * scale, exact, tolerances["gamma_rel_tol"], "exact"
            )
        )
        notes[f"Γ, G = {label}: the peak in the water at 1.001 R"] = f"{when * 1e12:.2f} ps"
    notes["Γ: unknowns at R = 5 nm"] = reduced.info["unknowns"]


def paper_context(level: str = "smoke") -> BenchmarkReport:
    """The exact solution against the papers' own numbers: Baffou's Figs. 6 and 7e, Hu & Hartland's Table 1. No FEM.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        Whose ``paper_tol`` Fig. 6 is held to (references.toml).

    Returns
    -------
    BenchmarkReport
        Fig. 6: the centre's peak over T₀ and its time, for 2R = 100 and 10 nm, as comparisons. In the notes: the
        exact Γ beside each entry of Fig. 7e's table and the range of their differences; the stretched exponential
        fitted to the exact cooling beside Hu & Hartland's τ and β. `run` appends both to its own report.
    """
    from ..physics.thermal import pulses

    tolerances = references("baffou2011")[level]
    report = BenchmarkReport("baffou2011 paper", level)
    gold, water = materials()
    pulse = pulses.Exponential(1.0, TAU_E)
    for radius_um, (fraction, when) in FIG6.items():
        rad = radius_um * 1e-6
        start = 1 / (4 / 3 * np.pi * rad**3 * gold.volumetric_heat_capacity)
        value, time = peak(
            lambda t, rad=rad: spheres.sphere_temperature([t], pulse, rad, gold, water, np.inf, "centre")[0],
            0.5e-12,
            1e-10,
        )
        name = f"Fig. 6, 2R = {2 * radius_um * 1e3:g} nm"
        report.comparisons.append(
            Comparison(
                f"{name}: the centre's peak / T₀ (exact)", value / start, fraction, tolerances["paper_tol"], "Fig. 6"
            )
        )
        report.comparisons.append(
            Comparison(f"{name}: its time (ps, exact)", time * 1e12, when * 1e12, tolerances["paper_tol"], "Fig. 6")
        )
    off = {}
    for g, row in GAMMA_TABLE.items():
        ours = [gamma_exact(n * 1e-9, g * 1e6)[0] for n in GAMMA_RADII]
        differences = [b / a - 1 for a, b in zip(ours, row)]
        off[g] = differences
        label = "∞" if np.isinf(g) else f"{g:g}"
        report.notes[f"Fig. 7e, G = {label}: exact Γ (paper/exact - 1)"] = "  ".join(
            f"{a:.3g} ({d:+.0%})" for a, d in zip(ours, differences)
        )
    spread = np.concatenate([np.array(d) for d in off.values()])
    report.notes["Fig. 7e against the exact Γ: range of paper/exact - 1"] = (
        f"{spread.min():+.1%} to {spread.max():+.1%}"
    )
    for diameter, (tau, beta) in HU_HARTLAND.items():
        fit_tau, fit_beta = hu_hartland_fit(diameter)
        report.notes[f"Hu & Hartland, D = {diameter} nm: τ (ps), β fitted over 0-1 ns"] = (
            f"{fit_tau * 1e12:.1f}, {fit_beta:.3f} (Table 1: {tau:g}, {beta:g})"
        )
        as_theirs = hu_hartland_fit(diameter, HU_THEIR_WINDOW, HU_BELOW)
        report.notes[
            f"Hu & Hartland, D = {diameter} nm: τ (ps), β fitted over 0-{HU_THEIR_WINDOW * 1e9:g} ns, the reference "
            f"{HU_BELOW:g} K below the ambient"
        ] = f"{as_theirs[0] * 1e12:.1f}, {as_theirs[1]:.3f}"
    return report
