r"""Benchmark: the thermal triangle and the thermo-optic bistability of a cavity, against Carmon, Yang & Vahala, Opt.
Express 12, 4742 (2004).

Their lumped model of a silica microtoroid (Eqs. 2-5): the resonance drifts as λ_r = λ₀ (1 + a ΔT), a = 6e-6 1/K; the
cavity absorbs I_h / (((λ_p - λ_r) / (Δλ/2))² + 1) and loses K ΔT, with heat capacity C_p; fitted I_h / K = 7.16 K and
I_h / C_p = 18000 K/s (so τ = C_p / K = 0.398 ms), λ₀ = 1545 nm, Q = λ₀ / Δλ = 2e7 (Fig. 1a, a scan at 46 Å/s) or
5e5 (Fig. 1b, Fig. 3). No geometry: this tests thermal.thermo_optic (steady_states and scan), not the heat equation.

It maps onto thermal.thermo_optic with K = 1 W/K (the absorbed power in W is ΔT in K): a straight-line curve of
Δω = -ω₀ a per W, κ = ω₀ / Q, κ_e = κ_abs = κ/2 and P_in = I_h (then the absorbed power on resonance is I_h). The
Lorentzian in frequency and the one in wavelength differ by O(Δλ/λ) = 1e-5.

What is compared:

- at the stated Q = 5e5: the equilibria at λ_p - λ₀ = +0.56 Å with the roots of their Eq. 5 (6.11, 5.97, 0.005 K),
  and their stability with the text: the warm one (the resonance just beyond the pump) stable, the middle one
  unstable, the cold one stable.
- the text's triplet at +0.56 Å, 6.3, 5.7 and 0.1 K (drifts 0.58, 0.52, 0.01 Å), and the window of three equilibria
  in Fig. 3a, from +0.23 Å to +0.625 Å (read off the figure), at Q = 1.2e5, not the caption's 5e5: neither fits
  5e5, and 1.2e5 gives the triplet to 0.2% (BENCHMARK_DATA.md, Carmon 2004, has the argument).
- the up-scan of Fig. 1a (Q = 2e7, 46 Å/s): the transmission jumps back at λ_p - λ₀ ≈ +0.64 Å (read off the figure).

And the dynamics, against their Eq. 4 itself (the figure does not say where its scan starts, so its times cannot
be compared):

- Fig. 1a's up-scan with ``scan`` and with Eq. 4 integrated directly in wavelength (`equation4`): ΔT along the
  scan, up to where Eq. 4's temperature peaks.
- the peak temperature of that scan against the narrow-line limit: the resonance can follow a pump moving at v
  only while heating outruns cooling, I_h / C_p (1 - ΔT K / I_h) ≥ v / (a λ₀), which ends at
  ΔT_c = (I_h / K)(1 - v C_p / (I_h a λ₀)) = 6.963 K. The finite line lets the peak run a little past it.
- how the cavity settles into the triplet's cold and warm states at Q = 1.2e5 (switched on at +0.56 Å, and a slow
  up-scan stopped there, as in their Fig. 4a): the rate of the last approach against Eq. 4 linearized about the
  state, d/dΔT of its right side (`relaxation_rate`). The middle state's rate is positive: it runs away (Fig. 4b).
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from ..units import SPEED_OF_LIGHT
from . import BenchmarkReport, Comparison, references

if TYPE_CHECKING:
    from collections.abc import Callable

    from numpy.typing import NDArray

    from ..physics.thermal.thermo_optic import Scan, ThermoOpticCurve

WAVELENGTH = 1545e-9  # m
A = 6e-6  # 1/K
HEATING = 7.16  # I_h / K in K
RATE = 18000.0  # I_h / C_p in K/s
TAU = HEATING / RATE  # C_p / K in s
PUMP_OFFSET = 0.56e-10  # m, the pump of the text's triplet
STATED_Q, FIGURE_Q, SCAN_Q = 5e5, 1.2e5, 2e7  # the caption's, the one Fig. 3 and the triplet fit, Fig. 1a's
SCAN_RATE = 46e-10  # m/s


def omega0() -> float:
    """The cold resonance ω₀ = 2π c / λ₀, for λ₀ = 1545 nm.

    Returns
    -------
    float
        The angular frequency ω₀, in rad/s.
    """
    return 2 * np.pi * SPEED_OF_LIGHT / WAVELENGTH


def detuning(offset: float) -> float:
    """The detuning Δ₀ = ω_L - ω₀ of a pump at λ₀ + `offset`.

    Parameters
    ----------
    offset : float
        The pump's wavelength less the cold resonance's, λ_p - λ₀, in m.

    Returns
    -------
    float
        The detuning Δ₀, in rad/s.
    """
    return 2 * np.pi * SPEED_OF_LIGHT / (WAVELENGTH + offset) - omega0()


def cavity(q: float) -> tuple[ThermoOpticCurve, dict[str, float]]:
    """The cavity of quality factor `q`, as thermal.thermo_optic takes it.

    Parameters
    ----------
    q : float
        The quality factor Q = λ₀ / Δλ.

    Returns
    -------
    curve : ThermoOpticCurve
        The straight-line curve of Δω = -ω₀ a per W.
    options : dict of str to float
        The keyword arguments of the steady states: ``input_power`` (I_h, in W with K = 1 W/K), ``omega0``,
        ``kappa`` (ω₀ / Q), ``kappa_e`` and ``kappa_abs`` (both κ/2), the rates in rad/s.
    """
    from ..physics.thermal import thermo_optic

    kappa = omega0() / q
    curve = thermo_optic.ThermoOpticCurve.linear(-omega0() * A, 100.0)
    return curve, dict(input_power=HEATING, omega0=omega0(), kappa=kappa, kappa_e=kappa / 2, kappa_abs=kappa / 2)


def equation5_roots(offset: float, q: float) -> NDArray[np.floating]:
    """The ΔT that solve Eq. 5: K x (((λ_p - λ₀(1 + a x)) / (Δλ/2))² + 1) = I_h, with K = 1, I_h = 7.16.

    Parameters
    ----------
    offset : float
        The pump offset λ_p - λ₀, in m.
    q : float
        The quality factor Q = λ₀ / Δλ.

    Returns
    -------
    ndarray of float
        The real roots ΔT in K, in rising order.
    """
    half = WAVELENGTH / q / 2
    b = WAVELENGTH * A / half  # the drift per kelvin in half-widths
    d = offset / half
    roots = np.roots([b**2, -2 * d * b, d**2 + 1, -HEATING])
    return np.sort(roots[np.abs(roots.imag) < 1e-9 * np.abs(roots).max()].real)


def bistable_window(q: float, offsets: NDArray[np.floating]) -> tuple[float, float]:
    """The first and the last pump offset with three equilibria, on the grid `offsets`.

    Parameters
    ----------
    q : float
        The quality factor.
    offsets : ndarray of float
        The pump offsets λ_p - λ₀ to look at, in m.

    Returns
    -------
    first : float
        The first offset of the grid with three equilibria, in m.
    last : float
        The last one, in m.
    """
    from ..physics.thermal import thermo_optic

    curve, options = cavity(q)
    states = thermo_optic.steady_states(curve, detunings=[detuning(o) for o in offsets], **options)
    three = np.array([len(row) == 3 for row in states.states])
    return offsets[three][0], offsets[three][-1]


def up_scan(q: float, start: float = -0.2e-10, stop: float = 0.8e-10) -> Scan:
    """The Scan of Fig. 1a: λ_p from λ₀ + `start` to λ₀ + `stop` at 46 Å/s.

    Parameters
    ----------
    q : float
        The quality factor.
    start : float, default -0.2e-10
        Where the scan starts, as λ_p - λ₀ in m.
    stop : float, default 0.8e-10
        Where it ends, as λ_p - λ₀ in m.

    Returns
    -------
    Scan
        The scan, with the thermal time τ = C_p / K.
    """
    from ..physics.thermal import thermo_optic

    curve, options = cavity(q)
    duration = (stop - start) / SCAN_RATE
    options = dict(options)
    return thermo_optic.scan(
        curve,
        options.pop("input_power"),
        lambda t: detuning(start + SCAN_RATE * t),
        (0.0, duration),
        tau=TAU,
        **options,
    )


def equation4(
    q: float, pump: Callable[[float], float], times: NDArray[np.floating], start: float
) -> NDArray[np.floating]:
    """Their Eq. 4 integrated directly, in wavelength.

    C_p dΔT/dt = I_h / (((λ_p - λ₀(1 + a ΔT)) / (Δλ/2))² + 1) - K ΔT.

    Parameters
    ----------
    q : float
        The quality factor Q = λ₀ / Δλ.
    pump : callable
        The pump offset λ_p(t) - λ₀ in m, a function of time (s).
    times : ndarray of float
        The times (s) at which ΔT is given; the first is the start.
    start : float
        ΔT at ``times[0]``, in K.

    Returns
    -------
    ndarray of float
        ΔT at `times`, in K.

    Raises
    ------
    RuntimeError
        If the integration stops early.
    """
    from scipy.integrate import solve_ivp

    half = WAVELENGTH / q / 2

    def rate(t, y):
        return [RATE / (((pump(t) - WAVELENGTH * A * y[0]) / half) ** 2 + 1) - y[0] / TAU]

    span = (float(times[0]), float(times[-1]))
    step = (span[1] - span[0]) / len(times) * 4
    solution = solve_ivp(rate, span, [start], t_eval=times, method="Radau", rtol=1e-11, atol=1e-12, max_step=step)
    if not solution.success:
        raise RuntimeError(f"Eq. 4 could not be integrated: {solution.message}")
    return solution.y[0]


def relaxation_rate(offset: float, q: float, rise: float) -> float:
    """The rate at which ΔT returns to an equilibrium of Eq. 4 after a small kick: d/dΔT of its right side.

    Parameters
    ----------
    offset : float
        The pump offset λ_p - λ₀, in m.
    q : float
        The quality factor.
    rise : float
        The equilibrium ΔT, in K.

    Returns
    -------
    float
        The rate, in 1/s: negative for a stable equilibrium (the kick decays as exp(rate t)), positive for an
        unstable one.
    """
    half = WAVELENGTH / q / 2
    u = (offset - WAVELENGTH * A * rise) / half
    return 2 * RATE * (WAVELENGTH * A / half) * u / (u**2 + 1) ** 2 - 1 / TAU


def offset_of(detuning_value: float) -> float:
    """The pump offset λ_p - λ₀ of a detuning Δ₀.

    Parameters
    ----------
    detuning_value : float
        The detuning Δ₀ = ω_L - ω₀, in rad/s.

    Returns
    -------
    float
        The offset λ_p - λ₀, in m.
    """
    return 2 * np.pi * SPEED_OF_LIGHT / (omega0() + detuning_value) - WAVELENGTH


def dynamics(tol: dict[str, float]) -> list[Comparison]:
    """The scan against Eq. 4, its peak against the narrow-line limit, and the relaxation into the triplet's states.

    Parameters
    ----------
    tol : dict of str to float
        The tolerances of the level.

    Returns
    -------
    list of Comparison
        The comparisons.
    """
    from ..physics.thermal import thermo_optic

    start = -0.2e-10
    up = up_scan(SCAN_Q, start)
    rise = up.shifts / (-omega0() * A)  # ΔT in K, with K = 1 W/K
    direct = equation4(SCAN_Q, lambda t: start + SCAN_RATE * t, up.times, rise[0])
    before = slice(0, int(np.argmax(direct)))
    critical = HEATING * (1 - SCAN_RATE / (A * WAVELENGTH) / RATE)
    comparisons = [
        Comparison(
            "Q 2e7 up-scan: largest |ΔT - Eq. 4's| up to its peak, per I_h / K",
            float(np.abs(rise[before] - direct[before]).max()) / HEATING,
            0.0,
            tol["equation4_abs_tol"],
            "Eq. 4",
        ),
        Comparison(
            "Q 2e7 up-scan: peak ΔT (K)", float(rise.max()), critical, tol["critical_rel_tol"], "narrow-line limit"
        ),
    ]
    curve, options = cavity(FIGURE_Q)
    options = dict(options)
    power = options.pop("input_power")
    held = 12 * TAU
    states = thermo_optic.steady_states(curve, power, [detuning(PUMP_OFFSET)], **options).states[0]
    cold, warm = (s["absorbed"] for s in sorted(states, key=lambda s: s["absorbed"])[::2])
    on = thermo_optic.scan(
        curve, power, lambda t: detuning(PUMP_OFFSET), (0.0, held), tau=TAU, switched_on=True, **options
    )
    speed = 0.2e-10 / (10 * TAU)  # slow: 0.2 Å per 10 τ
    stop = (PUMP_OFFSET - start) / speed
    slow = thermo_optic.scan(
        curve, power, lambda t: detuning(start + speed * min(t, stop)), (0.0, stop + held), tau=TAU, **options
    )
    for name, result, target, since, window in (
        ("cold, switched on", on, cold, 0.0, (3, 10)),
        ("warm, an up-scan stopped there", slow, warm, stop, (0.5, 2.5)),
    ):
        rise = result.shifts / (-omega0() * A)
        inside = (result.times > since + window[0] * TAU) & (result.times < since + window[1] * TAU)
        fitted = np.polyfit(result.times[inside], np.log(np.abs(rise[inside] - target)), 1)[0]
        comparisons.append(
            Comparison(
                f"Q 1.2e5 at +0.56 Å, {name}: rate of approach (1/τ)",
                fitted * TAU,
                relaxation_rate(PUMP_OFFSET, FIGURE_Q, target) * TAU,
                tol["relaxation_rel_tol"],
                "Eq. 4, linearized",
            )
        )
    return comparisons


def run(level: str = "smoke") -> BenchmarkReport:
    """The equilibria, their stability, the bistable window and the scan, against the paper.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        Which tolerances of references.toml to compare within.

    Returns
    -------
    BenchmarkReport
        The comparisons, with the equilibria at the caption's Q and at the figure's, and the scan, under ``results``
        ("stated", "figure", "scan").
    """
    from ..physics.thermal import thermo_optic

    ref, tol = references("carmon2004_triangle"), references("carmon2004_triangle")[level]
    report = BenchmarkReport("carmon2004_triangle", level)

    def equilibria(q):
        curve, options = cavity(q)
        states = thermo_optic.steady_states(curve, detunings=[detuning(PUMP_OFFSET)], **options).states[0]
        return sorted(states, key=lambda s: s["absorbed"])  # ΔT in K, with K = 1 W/K

    stated = equilibria(STATED_Q)
    names = ("cold", "middle", "warm")
    for name, state, target in zip(names, stated, equation5_roots(PUMP_OFFSET, STATED_Q)):
        quantity = f"Q 5e5: ΔT of the {name} state at +0.56 Å (K)"
        report.comparisons.append(Comparison(quantity, state["absorbed"], target, tol["root_rel_tol"], "Eq. 5"))
    as_the_text = float([s["stable"] for s in stated] == [True, False, True])
    report.comparisons.append(
        Comparison("Q 5e5: cold, middle, warm stable (1 = as the text)", as_the_text, 1.0, 0.0, "Sec. 3")
    )
    figure = equilibria(FIGURE_Q)
    for name, state, target, key in zip(names, figure, ref["triplet_K"], ("cold_rel_tol",) + ("triplet_rel_tol",) * 2):
        quantity = f"Q 1.2e5: ΔT of the {name} state at +0.56 Å (K)"
        report.comparisons.append(Comparison(quantity, state["absorbed"], target, tol[key], "Sec. 3 (text)"))
    first, last = bistable_window(FIGURE_Q, np.arange(0.0, 0.8e-10, 0.0005e-10))
    window_tol, read = tol["window_rel_tol"], "Fig. 3a (read)"
    result = up_scan(SCAN_Q)
    jumps = [offset_of(d) * 1e10 for d in result.jumps]
    jump = jumps[0] if jumps else np.nan
    report.comparisons += [
        Comparison("Q 1.2e5: three states from λ_p - λ₀ (Å)", first * 1e10, ref["window_start_A"], window_tol, read),
        Comparison("Q 1.2e5: three states up to λ_p - λ₀ (Å)", last * 1e10, ref["window_end_A"], window_tol, read),
        Comparison(
            "Q 2e7, 46 Å/s up-scan: the jump at λ_p - λ₀ (Å)",
            jump,
            ref["scan_jump_A"],
            tol["scan_rel_tol"],
            "Fig. 1a (read)",
        ),
    ]
    report.comparisons += dynamics(tol)
    first5, last5 = bistable_window(STATED_Q, np.arange(0.0, 0.8e-10, 0.0005e-10))
    report.notes = {
        "Q 5e5, the caption's: three states": f"from {first5 * 1e10:.4f} to {last5 * 1e10:.4f} Å",
        "largest drift λ₀ a I_h / K (Å)": f"{WAVELENGTH * A * HEATING * 1e10:.4f}",
        "τ = C_p / K (ms)": f"{TAU * 1e3:.4f}",
        "Q 1.2e5 at +0.56 Å, the middle state's rate (1/τ)": (
            f"{relaxation_rate(PUMP_OFFSET, FIGURE_Q, equation5_roots(PUMP_OFFSET, FIGURE_Q)[1]) * TAU:+.3f}: it runs away"
        ),
    }
    report.results = {"stated": stated, "figure": figure, "scan": result}
    return report
