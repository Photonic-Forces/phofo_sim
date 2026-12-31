r"""The static shift of an optical mode by the heat it deposits, and the thermo-optic nonlinearity of the cavity.

>>> curve = thermal.thermo_optic.shift_curve(model, source, optical, powers=np.linspace(0, 2e-6, 9))
>>> states = thermal.thermo_optic.steady_states(curve, input_power=10e-6, detunings=..., omega0=..., kappa=...,
...                                             kappa_e=..., kappa_abs=...)

**The static shift.** At an absorbed power P the structure heats by ΔT(r) (``thermal.heat``: k, ρ c_p, α and dn/dT
along their curves, physics/thermal/curves.py). The optical mode shifts in first-order perturbation, by the
change of the index:

.. math::

    \frac{d\omega}{\omega} &= -\frac{\int \varepsilon \, (\Delta n / n) \, |E|^2}{\int \varepsilon \, |E|^2}, \\
    \Delta n &= \int \frac{dn}{dT} \, dT \quad \text{from the bath to the local } T,

and by the deformation: the release of the thermal strain ∫ α dT (``mechanics.release(model, temperature=heating)``),
with its moving-boundary and photoelastic shift computed as g0 does for a mode (``g0.Coupling``).

``shift_curve`` does this at several powers: a ThermoOpticCurve, Δω(P). With constants that follow their curves it
is not a straight line (k falls and α grows as a cold Si device heats); without, it is (``static_shift`` at one
power and a straight line through 0 are the same).

**The steady states.** A laser at ω_L with power P_in in the input waveguide fills the cavity with

.. math::

    n &= \frac{\kappa_e \, (P_\mathrm{in} / \hbar \omega_L)}{\Delta^2 + \kappa^2 / 4}, \\
    \Delta &= \omega_L - \omega_c(P_\mathrm{abs}), \qquad P_\mathrm{abs} = \hbar \omega_c \, \kappa_\mathrm{abs} \, n,

(ȧ = (iΔ - κ/2) a + √κ_e s_in, ``|s_in|²`` = P_in / ħω_L), with ω_c(P) = ω₀ + Δω(P) from the curve.
``steady_states`` solves P_abs = ħω₀ κ_abs n(P_abs) for each laser detuning Δ₀ = ω_L - ω₀ from the cold cavity: one
root, or three where the cavity is bistable (the thermal triangle of a laser swept across the resonance; Carmon,
Yang & Vahala, Opt. Express 12, 4742 (2004)). A root is stable when the absorbed power falls faster than the heat it
makes as P grows: d/dP [P - ħω₀κ_abs n(P)] > 0 (the slow thermal dynamics relax towards it).
The photon number is that of a quasi-static cavity: the heat follows the light, not the reverse. The optical mode is
the cold one, which holds while the shift is small against its free spectral range.

**A laser scan** (``scan``): with one thermal time τ, the shift relaxes towards its steady value at the present
absorbed power, dΔω/dt = (Δω_ss(P_abs(t)) - Δω) / τ; for a straight-line curve this is the lumped model of Carmon et
al. (their Eq. 4, τ = C_p / K). It gives the thermal triangle of a laser swept across the resonance at a finite rate,
and the jump back where the hot branch ends.

**Several thermal times** (``scan(..., modes=(taus, per_watt))``): the heat of a real structure is a sum of thermal
modes, or of the Ritz vectors of a reduced model (``thermal.reduce``), each relaxing at its own rate. The curve gives
the steady shift; the modes how it gets there: mode k carries the share w_k = s_k / Σ s_j of it (s_k its static shift
per watt, from `mode_couplings`), dΔω_k/dt = (w_k Δω_ss(P_abs(t)) - Δω_k) / τ_k and Δω = Σ Δω_k. For heat with the
constants at the bath and a straight-line curve this is the reduced model integrated together with the cavity, exact
up to the model's error; along a sampled curve each mode follows the curve's shape at the present power, an
approximation. The heat stays linear: the nonlinearity is in the cavity.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np
from scipy.optimize import brentq

from ...messages import ShowsTable, warn
from ...units import HBAR

if TYPE_CHECKING:
    from collections.abc import Callable, Mapping, Sequence
    from typing import Any

    from numpy.typing import ArrayLike, NDArray

    from ...model import Model
    from ...results import Mode
    from ..optomechanics.g0 import Coupling
    from .reduced import ReducedThermal
    from .solve import Heating, ThermalModes
    from .sources import HeatSource


def static_shift(
    model: Model,
    heating: Heating,
    optical: Mode,
    deformation: bool = True,
    quiet: bool = True,
    backend: str = "auto",
    coupling: Coupling | None = None,
) -> dict[str, Any]:
    """The shift of an optical mode (rad/s) at a heating, part by part.

    Parameters
    ----------
    model : Model
        The meshed structure.
    heating : Heating
        A Heating (``thermal.heat``) of this model.
    optical : Mode
        The optical Mode.
    deformation : bool, default True
        Also the shift of the thermal deformation (needs a model that ``mechanics.release`` can hold).
    quiet : bool, default True
        No progress line of the release.
    backend : str, default "auto"
        The direct solver of the release and of g0's extension of its displacement into the air.
    coupling : Coupling, optional
        A Coupling of the model (``static_shift_coupling``) to use for the shift of the deformation, so that
        several heatings share its factorized extension into the air and the integrals of the optical mode.
        Default: one made here, and closed after.

    Returns
    -------
    dict
        The shifts in rad/s under ``"index"``, ``"moving_boundary"``, ``"photoelastic"`` and ``"total"``, and
        under ``"release"`` the Release of the thermal strain, or None.

    Warns
    -----
    SimulationWarning
        If a solid has no photoelastic constants: its photoelastic shift under the thermal strain is left out.
    """
    index = heating.thermo_optic_shift(optical)
    result = {"index": index, "moving_boundary": 0.0, "photoelastic": 0.0, "release": None}
    if deformation:
        from ..mechanics import release
        from ..problem import pml_set

        released = release(model, temperature=heating, quiet=quiet, backend=backend)
        with pml_set(model.mesh, model.pml("optics")):
            own = coupling is None or coupling.order_mechanics != released.order
            if own:
                coupling = static_shift_coupling(model, optical, released.order, backend)
            try:
                prepared = coupling.prepared(optical)
                components = tuple(released.displacement.components)
                extended = coupling.extension.extend(released.vector())
                elastooptic = [r for r in coupling.solids if model.materials[r].photoelastic is not None]
                if len(elastooptic) < len(coupling.solids):
                    warn(
                        f"The solids {sorted(set(coupling.solids) - set(elastooptic))} have no photoelastic constants: "
                        f"their photoelastic shift under the thermal strain is left out."
                    )
                shifts = coupling.for_mode(optical).shifts(
                    optical.field, prepared, components, extended, photoelastic_regions=elastooptic
                )
            finally:
                if own:
                    coupling.close()
            omega = 2 * np.pi * optical.frequency.real
            result.update(
                moving_boundary=float(np.real(omega * shifts["moving_boundary"])),
                photoelastic=float(np.real(omega * shifts["photoelastic"])),
                release=released,
            )
    result["total"] = result["index"] + result["moving_boundary"] + result["photoelastic"]
    return result


def static_shift_coupling(
    model: Model, optical: Mode, order_mechanics: int | None = None, backend: str = "auto"
) -> Coupling:
    """The Coupling (optomechanics/g0.py) that `static_shift` uses for the shift of the thermal deformation.

    Parameters
    ----------
    model : Model
        The meshed structure.
    optical : Mode
        The optical Mode.
    order_mechanics : int, optional
        The element order of the release of the thermal strain. Default: that of the Model's settings, as
        ``mechanics.release`` takes.
    backend : str, default "auto"
        The direct solver of g0's extension of the displacement into the air.

    Returns
    -------
    Coupling
        The Coupling, to give to `static_shift` as ``coupling=`` for one heating after another. Close it after.
    """
    from ..optomechanics.g0 import Coupling

    order_optics = optical.field.space.globalorder
    order_mechanics = order_mechanics or model.settings.order
    overlap_order = max(2 * order_optics + order_mechanics, 2 * order_mechanics + 1)
    return Coupling(model, order_mechanics, overlap_order, 2 * order_optics + 2, backend=backend)


class ThermoOpticCurve(ShowsTable):
    """The static shift Δω (rad/s) of an optical mode against the absorbed power P (W).

    From `shift_curve`, or ``ThermoOpticCurve.linear(slope)`` for a straight line. ``curve(P)`` interpolates
    linearly between the sampled powers (and beyond the last one along the last segment).

    Parameters
    ----------
    powers : array_like of float
        The absorbed powers, in W. If 0 is not among them, a first point at 0 W with no shift is added.
    shifts : array_like of float
        The total shift at each power, in rad/s.
    parts : dict of str to array_like of float, optional
        The parts of the shift at each power, as arrays under ``"index"``, ``"moving_boundary"`` and
        ``"photoelastic"``.
    rises : array_like of float, optional
        The largest ΔT at each power, in K.
    label : str, default "sampled"
        What the curve is, for the table.
    """

    def __init__(
        self,
        powers: ArrayLike,
        shifts: ArrayLike,
        parts: Mapping[str, ArrayLike] | None = None,
        rises: ArrayLike | None = None,
        label: str = "sampled",
    ) -> None:
        order = np.argsort(powers)
        self.powers = np.asarray(powers, dtype=float)[order]
        self.shifts = np.asarray(shifts, dtype=float)[order]
        self.parts = {k: np.asarray(v, dtype=float)[order] for k, v in (parts or {}).items()}
        self.rises = None if rises is None else np.asarray(rises, dtype=float)[order]
        self.label = label
        if self.powers[0] != 0:
            self.powers = np.concatenate([[0.0], self.powers])
            self.shifts = np.concatenate([[0.0], self.shifts])
            self.parts = {k: np.concatenate([[0.0], v]) for k, v in self.parts.items()}
            if self.rises is not None:
                self.rises = np.concatenate([[0.0], self.rises])

    @classmethod
    def linear(cls, slope: float, power: float = 1.0) -> ThermoOpticCurve:
        """The straight line Δω = slope x P: the curve of constants that do not change with temperature.

        Parameters
        ----------
        slope : float
            The shift per absorbed power, in rad/s per W.
        power : float, default 1.0
            The power of the line's second sample, in W.

        Returns
        -------
        ThermoOpticCurve
            The curve through 0 and (`power`, `slope` x `power`).
        """
        return cls([0.0, power], [0.0, slope * power], label=f"linear, {slope:.4g} rad/s per W")

    def __call__(self, power: ArrayLike) -> NDArray[np.floating]:
        power = np.asarray(power, dtype=float)
        inside = np.interp(power, self.powers, self.shifts)
        slope = (self.shifts[-1] - self.shifts[-2]) / (self.powers[-1] - self.powers[-2])
        beyond = self.shifts[-1] + slope * (power - self.powers[-1])
        return np.where(power > self.powers[-1], beyond, inside)

    @property
    def slope(self) -> float:
        """The slope dω/dP at the lowest power sampled (rad/s per W): the linear coefficient."""
        return (self.shifts[1] - self.shifts[0]) / (self.powers[1] - self.powers[0])

    def table(self) -> str:
        """The curve as text: the largest ΔT, the shift and its parts at each power.

        Returns
        -------
        str
            The table, one line per power.
        """
        names = [k for k in ("index", "moving_boundary", "photoelastic") if k in self.parts]
        lines = [
            f"thermo-optic shift ({self.label}): slope at 0 {self.slope / 2 / np.pi:.4g} Hz per W",
            f"  {'P (W)':>10} {'max ΔT (K)':>11} {'Δω/2π (Hz)':>12} {'/ linear':>9}"
            + "".join(f" {name + ' (Hz)':>22}" for name in names),
        ]
        for i, power in enumerate(self.powers):
            rise = "" if self.rises is None else f"{self.rises[i]:.4g}"
            ratio = self.shifts[i] / (self.slope * power) if power else 1.0
            row = f"  {power:>10.4g} {rise:>11} {self.shifts[i] / 2 / np.pi:>12.4g} {ratio:>9.4f}"
            row += "".join(f" {self.parts[name][i] / 2 / np.pi:>22.4g}" for name in names)
            lines.append(row)
        return "\n".join(lines)


def shift_curve(
    model: Model,
    source: HeatSource,
    optical: Mode,
    powers: Sequence[float] | NDArray[np.floating],
    deformation: bool = True,
    quiet: bool = True,
    backend: str = "auto",
    **heat_options: Any,
) -> ThermoOpticCurve:
    """The static shift of an optical mode at each absorbed power: ``thermal.heat`` and `static_shift` at each.

    Parameters
    ----------
    model : Model
        The meshed structure.
    source : HeatSource
        The shape of the absorbed power.
    optical : Mode
        The optical Mode.
    powers : sequence of float
        The absorbed powers, in W. A power of 0 is not solved for.
    deformation : bool, default True
        Also the shift of the thermal deformation, as for `static_shift`.
    quiet : bool, default True
        No progress lines.
    backend : str, default "auto"
        The direct solver, for ``thermal.heat`` and `static_shift`.
    **heat_options
        For ``thermal.heat``: ``order``, ``fixed``, ``convective``, ``radiating``, ``tolerance``.

    Returns
    -------
    ThermoOpticCurve
        The shift and its parts at each power, with the largest ΔT.
    """
    from .solve import heat

    shifts, rises, parts = [], [], {"index": [], "moving_boundary": [], "photoelastic": []}
    # What does not depend on the power is made once: the extension of the displacement into the air and the
    # integrals of the optical mode (the release's matrix does not depend on it either, and is still factorized
    # for each power).
    coupling = static_shift_coupling(model, optical, backend=backend) if deformation else None
    try:
        for power in powers:
            if power == 0:
                continue
            heating = heat(model, source, power, quiet=quiet, backend=backend, **heat_options)
            result = static_shift(model, heating, optical, deformation, quiet, backend, coupling)
            shifts.append(result["total"])
            rises.append(heating.maximum())
            for name in parts:
                parts[name].append(result[name])
    finally:
        if coupling is not None:
            coupling.close()
    powers = [p for p in powers if p != 0]
    return ThermoOpticCurve(powers, shifts, parts, rises, label=f"{source.label}, along the materials' curves")


class SteadyStates(ShowsTable):
    """The steady states of a cavity with a thermo-optic shift at each laser detuning: from `steady_states`.

    Parameters
    ----------
    detunings : array_like of float
        The laser detunings Δ₀ = ω_L - ω₀, in rad/s.
    states : list of list of dict
        One list per detuning, of dicts with ``"absorbed"`` (W), ``"photons"``, ``"shift"`` (rad/s),
        ``"detuning"`` (Δ = ω_L - ω_c, rad/s) and ``"stable"``.
    settings : dict of str to float
        What the states were found for: ``input_power``, ``omega0``, ``kappa``, ``kappa_e`` and ``kappa_abs``.
    """

    def __init__(self, detunings: ArrayLike, states: list[list[dict[str, Any]]], settings: dict[str, float]) -> None:
        self.detunings, self.states, self.settings = np.asarray(detunings, dtype=float), states, settings

    @property
    def bistable(self) -> NDArray[np.bool_]:
        """The detunings with more than one stable state: True for each of them."""
        return np.array([sum(s["stable"] for s in row) > 1 for row in self.states])

    def follow(self, direction: int = 1) -> NDArray[np.floating]:
        """The state reached sweeping the laser up or down in frequency, staying on a branch until it ends.

        The thermal triangle and its hysteresis.

        Parameters
        ----------
        direction : int, default 1
            Sweep the laser up (+1) or down (-1) in frequency.

        Returns
        -------
        ndarray of float
            The absorbed powers (W), one per detuning.
        """
        order = range(len(self.detunings)) if direction > 0 else range(len(self.detunings) - 1, -1, -1)
        path, previous = np.full(len(self.detunings), np.nan), None
        for i in order:
            stable = [s["absorbed"] for s in self.states[i] if s["stable"]]
            if not stable:
                continue
            previous = stable[0] if previous is None else min(stable, key=lambda p: abs(p - previous))
            path[i] = previous
        return path

    def table(self) -> str:
        """The states as text: the absorbed power, the photons, the shift and the stability of each.

        Returns
        -------
        str
            The table, one line per state.
        """
        lines = [
            f"thermo-optic steady states: P_in {self.settings['input_power']:.4g} W, κ/2π "
            f"{self.settings['kappa'] / 2 / np.pi:.4g} Hz, {int(self.bistable.sum())} of {len(self.detunings)} "
            f"detunings bistable",
            f"  {'Δ₀/2π (Hz)':>12} {'P_abs (W)':>11} {'photons':>10} {'Δω/2π (Hz)':>12} {'stable':>7}",
        ]
        for detuning, row in zip(self.detunings, self.states):
            for s in row:
                lines.append(
                    f"  {detuning / 2 / np.pi:>12.4g} {s['absorbed']:>11.4g} {s['photons']:>10.4g} "
                    f"{s['shift'] / 2 / np.pi:>12.4g} {'yes' if s['stable'] else 'no':>7}"
                )
        return "\n".join(lines)


def photon_number(
    laser_detuning: float,
    detuning: float | NDArray[np.floating],
    input_power: float,
    omega0: float,
    kappa: float,
    kappa_e: float,
) -> float | NDArray[np.floating]:
    """The photon number n = κ_e (P_in / ħω_L) / (Δ² + κ²/4) of the cavity, for a laser at ω_L = ω₀ + laser_detuning.

    Parameters
    ----------
    laser_detuning : float
        The detuning ω_L - ω₀ of the laser from the cold resonance, in rad/s.
    detuning : float or ndarray of float
        The detuning Δ of the laser from the cavity where it is now, in rad/s.
    input_power : float
        The input power P_in, in W.
    omega0 : float
        The cold resonance ω₀, in rad/s.
    kappa : float
        The total decay rate κ, in rad/s.
    kappa_e : float
        The coupling rate κ_e, in rad/s.

    Returns
    -------
    float or ndarray of float
        The photon number n, one for each `detuning`.
    """
    return kappa_e * input_power / (HBAR * (omega0 + laser_detuning)) / (detuning**2 + kappa**2 / 4)


def steady_states(
    curve: ThermoOpticCurve,
    input_power: float,
    detunings: ArrayLike,
    omega0: float,
    kappa: float,
    kappa_e: float,
    kappa_abs: float,
    samples: int = 20001,
) -> SteadyStates:
    """Every steady state of the cavity at each laser detuning, with the shift Δω(P_abs) of `curve`.

    Parameters
    ----------
    curve : ThermoOpticCurve
        A ThermoOpticCurve: the shift Δω(P_abs).
    input_power : float
        The input power P_in, in W.
    detunings : float or array_like of float
        The laser detunings Δ₀ = ω_L - ω₀ from the cold resonance, in rad/s.
    omega0 : float
        The cold resonance ω₀, in rad/s.
    kappa : float
        The total decay rate κ, in rad/s.
    kappa_e : float
        The coupling rate κ_e, in rad/s.
    kappa_abs : float
        The absorption rate κ_abs, in rad/s.
    samples : int, default 20001
        The number of absorbed powers, from 0 to the absorption on resonance, between which the states are sought.

    Returns
    -------
    SteadyStates
        The states at each detuning (module docstring).

    Warns
    -----
    SimulationWarning
        If `curve` was sampled up to less than the cavity can absorb on resonance at this input power: beyond it
        the shift is extrapolated along its last segment.
    """
    detunings = np.atleast_1d(np.asarray(detunings, dtype=float))
    per_photon = HBAR * omega0 * kappa_abs  # W absorbed per photon
    states, largest = [], 0.0
    for detuning in detunings:
        most = per_photon * photon_number(detuning, 0.0, input_power, omega0, kappa, kappa_e)  # P_abs on resonance
        largest = max(largest, most)

        def excess(p):
            return p - per_photon * photon_number(detuning, detuning - curve(p), input_power, omega0, kappa, kappa_e)

        grid = np.linspace(0.0, most * 1.000001, samples)
        values = excess(grid)
        row = []
        for i in np.nonzero(np.sign(values[:-1]) != np.sign(values[1:]))[0]:
            p = brentq(excess, grid[i], grid[i + 1], xtol=most * 1e-13)
            h = 1e-7 * most
            slope = (excess(p + h) - excess(p - h)) / (2 * h)
            photons = p / per_photon
            row.append(
                {
                    "absorbed": p,
                    "photons": photons,
                    "shift": float(curve(p)),
                    "detuning": float(detuning - curve(p)),
                    "stable": bool(slope > 0),
                }
            )
        states.append(row)
    if curve.powers[-1] < largest:
        warn(
            f"The thermo-optic curve was sampled up to {curve.powers[-1]:.3g} W absorbed, less than the cavity can "
            f"absorb on resonance at this input power: beyond it the shift is extrapolated along its last segment."
        )
    settings = dict(input_power=input_power, omega0=omega0, kappa=kappa, kappa_e=kappa_e, kappa_abs=kappa_abs)
    return SteadyStates(detunings, states, settings)


JUMP_WINDOW = 5.0
"""How fast a jump of a scan is, in thermal times τ: Scan.jumps looks for half the transmission's range crossed
within this time."""


class Scan(ShowsTable):
    """A laser scan across a cavity with a thermo-optic shift: from `scan`.

    Parameters
    ----------
    times : ndarray of float
        The times, in s.
    detunings : ndarray of float
        The laser detunings Δ₀(t) = ω_L - ω₀, in rad/s.
    shifts : ndarray of float
        The shifts Δω(t), in rad/s.
    absorbed : ndarray of float
        The absorbed power at each time, in W.
    photons : ndarray of float
        The photon number at each time.
    transmission : ndarray of float
        The transmission ``|t|²`` of a waveguide side-coupled at κ_e.
    tau : float, optional
        The thermal time, in s; with several, their mean weighted by their shares, Σ w_k τ_k (the area above the
        normalized step response).
    """

    def __init__(
        self,
        times: NDArray[np.floating],
        detunings: NDArray[np.floating],
        shifts: NDArray[np.floating],
        absorbed: NDArray[np.floating],
        photons: NDArray[np.floating],
        transmission: NDArray[np.floating],
        tau: float | None = None,
    ) -> None:
        self.times, self.detunings, self.shifts = times, detunings, shifts
        self.absorbed, self.photons, self.transmission = absorbed, photons, transmission
        self.tau = tau

    @property
    def jumps(self) -> NDArray[np.floating]:
        """The detunings (rad/s) where the transmission jumps.

        Where, within ``JUMP_WINDOW`` thermal times, it crosses more than half its range and the resonance moves at
        least twice as far as the laser (it falls back or catches up), each at the steepest step of that stretch.
        The jump takes a few τ, so a slow scan spreads it over many points; the branches change over many τ.
        Crossing a resonance's flank fast, without bistability, moves the resonance about as far as the laser; a
        jump moves it many times as far. Without τ: within one step.
        """
        transmission = self.transmission
        span = transmission.max() - transmission.min()
        if len(transmission) < 2 or span == 0:
            return self.detunings[:0]
        width = 1
        if self.tau:
            spacing = (self.times[-1] - self.times[0]) / (len(self.times) - 1)
            width = int(min(max(1, np.ceil(JUMP_WINDOW * self.tau / spacing)), len(transmission) - 1))

        def change(values):
            return np.abs(values[width:] - values[:-width])

        crosses = change(transmission) > span / 2
        resonance_moves = change(self.shifts) > 2 * change(self.detunings)
        fast = np.flatnonzero(crosses & resonance_moves)  # the starts of the windows
        steps = np.abs(np.diff(transmission))
        jumps = []
        # stretches closer than a window are one jump (into the dip and part of the way back out, swept up)
        for run in np.split(fast, np.flatnonzero(np.diff(fast) > width) + 1) if len(fast) else []:
            steepest = run[0] + int(np.argmax(steps[run[0] : run[-1] + width]))
            jumps.append(self.detunings[steepest + 1])
        return np.array(jumps)

    def table(self) -> str:
        """The scan as text: its points and its length, the largest shift and the detunings of the jumps.

        Returns
        -------
        str
            The table.
        """
        lines = [f"thermo-optic scan: {len(self.times)} points over {self.times[-1] - self.times[0]:.4g} s"]
        lines.append(
            f"  largest shift {self.shifts.min() / 2 / np.pi:.4g} Hz; jumps at Δ₀/2π = "
            + ", ".join(f"{d / 2 / np.pi:.4g} Hz" for d in self.jumps)
        )
        return "\n".join(lines)


def scan(
    curve: ThermoOpticCurve,
    input_power: float,
    detuning: Callable[[float], float],
    times: Sequence[float] | NDArray[np.floating],
    omega0: float,
    kappa: float,
    kappa_e: float,
    kappa_abs: float,
    tau: float | None = None,
    points: int = 20001,
    modes: tuple[ArrayLike, ArrayLike] | None = None,
    switched_on: bool = False,
) -> Scan:
    """A laser scanned across the cavity, with one thermal time τ or several (module docstring).

    The shift starts at its steady value of the first detuning on the branch of no heating, or at 0 if the laser is
    `switched_on` at ``times[0]``.

    Parameters
    ----------
    curve : ThermoOpticCurve
        The shift Δω(P_abs), as for `steady_states`.
    input_power : float
        The input power P_in in W, as for `steady_states`.
    detuning : callable
        The detuning Δ₀(t) = ω_L - ω₀ (rad/s), a function of time (s).
    times : sequence of float
        The scan runs from ``times[0]`` to ``times[-1]``, in s.
    omega0 : float
        The cold resonance ω₀ in rad/s, as for `steady_states`.
    kappa : float
        The total decay rate κ in rad/s, as for `steady_states`.
    kappa_e : float
        The coupling rate κ_e in rad/s, as for `steady_states`.
    kappa_abs : float
        The absorption rate κ_abs in rad/s, as for `steady_states`.
    tau : float, optional
        The thermal time τ, in s. Give this or `modes`.
    points : int, default 20001
        The number of times, evenly spaced over the scan, at which the result is given.
    modes : tuple of array_like, optional
        (τ_k, s_k): the times (s) and the static shifts per absorbed watt (rad/s per W) of several thermal modes,
        the ``taus`` of ``thermal.modes`` or ``thermal.reduce`` and the second result of `mode_couplings`. Their
        shares w_k = s_k / Σ s_j split the curve's shift.
    switched_on : bool, default False
        The laser is switched on at ``times[0]`` on the cold cavity.

    Returns
    -------
    Scan
        The detuning, the shift, the absorbed power, the photons and the transmission at each time.

    Raises
    ------
    ValueError
        If neither or both of `tau` and `modes` are given, or a time τ_k is not finite and positive.
    RuntimeError
        If the integration stops before the last time.
    """
    from scipy.integrate import solve_ivp

    if (tau is None) == (modes is None):
        raise ValueError("Give one thermal time tau or the modes, not both.")
    if modes is None:
        taus, shares = np.array([tau], dtype=float), np.array([1.0])
    else:
        taus, per_watt = (np.asarray(m, dtype=float) for m in modes)
        if not np.all(np.isfinite(taus) & (taus > 0)):
            raise ValueError("Every thermal time must be finite and positive: heat must be able to leave.")
        shares = per_watt / per_watt.sum()
        tau = float(shares @ taus)
    per_photon = HBAR * omega0 * kappa_abs

    def photons(t, shift):
        return photon_number(detuning(t), detuning(t) - shift, input_power, omega0, kappa, kappa_e)

    def rate(t, y):
        return (shares * float(curve(per_photon * photons(t, y.sum()))) - y) / taus

    span = times[-1] - times[0]
    first = 0.0
    if not switched_on:
        start = steady_states(curve, input_power, [detuning(times[0])], omega0, kappa, kappa_e, kappa_abs).states[0]
        first = min(start, key=lambda s: s["absorbed"])["shift"] if start else 0.0
    grid = np.linspace(times[0], times[-1], points)
    solution = solve_ivp(
        rate,
        (times[0], times[-1]),
        shares * first,
        t_eval=grid,
        method="LSODA",
        rtol=1e-8,
        atol=1e-6,
        max_step=span / points * 4,
    )
    if not solution.success:
        raise RuntimeError(f"The scan could not be integrated to {times[-1]:.3g} s: {solution.message}")
    shifts = solution.y.sum(axis=0)
    n = np.array([photons(t, s) for t, s in zip(grid, shifts)])
    d = np.array([detuning(t) for t in grid])
    amplitude = 1 - kappa_e / (kappa / 2 - 1j * (d - shifts))
    return Scan(grid, d, shifts, per_photon * n, n, np.abs(amplitude) ** 2, tau)


def mode_couplings(
    modes: ThermalModes | ReducedThermal, optical: Mode
) -> tuple[NDArray[np.floating], NDArray[np.floating]]:
    """The thermo-optic coupling of each thermal mode, or of each Ritz vector of a reduced model.

    Parameters
    ----------
    modes : ThermalModes or ReducedThermal
        The thermal modes, from ``thermal.modes(..., source=...)``, or a reduced model from ``thermal.reduce``: its
        Ritz vectors are orthonormal in C as the modes are, and the sum of their shifts is the static shift up to
        the model's error.
    optical : Mode
        The optical mode.

    Returns
    -------
    G : ndarray of float
        The coupling G_θ,k in rad/(s K), the shift of the optical mode per kelvin of the largest ``|T_k|`` (T_k
        normalized to its maximum at the vertices, as in Primo et al. 2021 and Jansen et al. 2026;
        positive, as a mode's sign is arbitrary): ω (dn/dT / n) weighted by ``ε|E|²``.
    per_watt : ndarray of float
        The static shift of the optical mode per absorbed watt from each thermal mode, T_k b_k τ_k (rad/s per W;
        negative where heating lowers the frequency). Its magnitude is G_θ,k R_th,k of the papers; the sum over
        all modes is the static thermo-optic shift per watt (``thermal.respond``, Ω = 0).
    """
    # The shift is linear in T: its integrals once, as a functional on the thermal space, and a dot product for
    # each mode (modes.thermo_optic_shift(optical, modes.field(k)) integrates the mesh again for each).
    shifts = np.real(modes.thermo_optic_functional(optical) @ modes.vectors)  # per unit of T_k
    largest = np.abs(modes.vectors[modes.problem.vertices]).max(axis=0)
    return np.abs(shifts) / largest, shifts * modes.weights * modes.taus
