r"""A particle in a beam whose absorption follows its temperature: its steady states, and how it gets there.

A particle at the temperature T absorbs P = I σ_abs(T) of a beam of intensity I, and heats by ΔT(P). Where σ_abs rises
with T (silicon in the visible, Duh et al., Nat. Commun. 11, 4101 (2020)) the two feed each other: the particle heats
more than its cold σ_abs would make it, and may have two stable temperatures at one intensity.

- `particle_states`: every steady state, the crossings of the optics σ_abs(T) (from solves at a few temperatures,
  ``driven.cross_sections``) with the heat ΔT(P) (from ``thermal.heat`` at a few powers), and which of them are stable.
- `particle_transient`: the same feedback in time, the heat as the relaxations of a reduced model
  (``thermal.reduce``: τ_k and ``thermal_resistances()``) and the optics following the temperature at once.

One temperature stands for the particle in the optics (its source-weighted mean): good while it stays nearly uniform,
as a particle much smaller than its heat's reach does. The cavity's counterpart, where the heat shifts a resonance, is
thermo_optic.py.

>>> states = thermal.particle.particle_states(temperatures, sigma, powers, rises, intensities, bath=300.0)
>>> states.follow(+1)                                      # T sweeping the intensity up, K
>>> reduced = thermal.reduce(model, source, times=(1e-11, 1e-5))
>>> on = thermal.particle.particle_transient(temperatures, sigma, reduced.taus, reduced.thermal_resistances(),
...                                          3e9, np.geomspace(1e-10, 1e-5, 200), bath=300.0)
>>> on.time_to(0.9)                                        # s
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from ...messages import ShowsTable, warn

if TYPE_CHECKING:
    from collections.abc import Callable
    from typing import Any

    from numpy.typing import ArrayLike, NDArray


class ParticleStates(ShowsTable):
    """The steady states of a particle whose absorption follows its temperature: from `particle_states`.

    Parameters
    ----------
    intensities : array_like of float
        The intensities I, in W/m².
    states : list of list of dict
        One list per intensity, of dicts with ``"temperature"`` (K), ``"rise"`` (K), ``"absorbed"`` (W),
        ``"cross_section"`` (m²) and ``"stable"``.
    bath : float
        The bath temperature T₀, in K.
    """

    def __init__(self, intensities: ArrayLike, states: list[list[dict[str, Any]]], bath: float) -> None:
        self.intensities = np.atleast_1d(np.asarray(intensities, dtype=float))  # one intensity is a list of one
        self.states, self.bath = states, bath

    @property
    def bistable(self) -> NDArray[np.bool_]:
        """The intensities with more than one stable state: True for each of them."""
        return np.array([sum(s["stable"] for s in row) > 1 for row in self.states])

    def follow(self, direction: int = 1) -> NDArray[np.floating]:
        """The temperature reached sweeping the intensity up or down, staying on a branch until it ends.

        Parameters
        ----------
        direction : int, default 1
            Sweep the intensity up (+1) or down (-1).

        Returns
        -------
        ndarray of float
            The temperatures (K), one per intensity; NaN where no stable state was found.
        """
        order = range(len(self.intensities)) if direction > 0 else range(len(self.intensities) - 1, -1, -1)
        path, previous = np.full(len(self.intensities), np.nan), None
        for i in order:
            stable = [s["temperature"] for s in self.states[i] if s["stable"]]
            if not stable:
                continue
            previous = (
                stable[0 if direction > 0 else -1] if previous is None else min(stable, key=lambda t: abs(t - previous))
            )
            path[i] = previous
        return path

    def table(self) -> str:
        """The states as text: the temperature, the absorbed power, σ_abs and the stability of each.

        Returns
        -------
        str
            The table, one line per state.
        """
        lines = [
            f"steady states of a particle heated by its own absorption (bath {self.bath:g} K): "
            f"{int(self.bistable.sum())} of {len(self.intensities)} intensities bistable",
            f"  {'I (mW/µm²)':>11} {'T (K)':>8} {'P_abs (W)':>11} {'σ_abs (µm²)':>12} {'stable':>7}",
        ]
        for intensity, row in zip(self.intensities, self.states):
            for s in row:
                lines.append(
                    f"  {intensity * 1e-9:>11.4g} {s['temperature']:>8.1f} {s['absorbed']:>11.4g} "
                    f"{s['cross_section'] * 1e12:>12.4g} {'yes' if s['stable'] else 'no':>7}"
                )
        return "\n".join(lines)


def particle_states(
    temperatures: ArrayLike,
    cross_sections: ArrayLike,
    powers: ArrayLike,
    rises: ArrayLike,
    intensities: ArrayLike,
    bath: float,
    samples: int = 20001,
) -> ParticleStates:
    """Every steady state of a particle in a beam whose absorption cross section follows its temperature.

    The particle at T absorbs P = I σ(T) and heats by ΔT(P): its steady states are the temperatures where T - T₀ =
    ΔT(I σ(T)), the crossings of the optics (σ at a few T, from solves with the permittivity of each) and the heat
    (ΔT at a few P, from ``thermal.heat``), both sampled and interpolated linearly. One temperature stands for the
    particle in the optics, as Duh et al. 2020 iterate C_abs(T) (their Methods): its mean, say, while it stays
    nearly uniform. A state is stable where d/dT [T - T₀ - ΔT(I σ(T))] > 0 (a little warmer, it absorbs less than
    it would need to stay there); three states, the middle one unstable, make a bistable intensity.

    Parameters
    ----------
    temperatures : array_like of float
        The temperatures where σ was found, in K, increasing; the states are sought between the first and the last.
    cross_sections : array_like of float
        The cross section σ_abs at each, in m².
    powers : array_like of float
        Absorbed powers, in W, increasing; 0 is added.
    rises : array_like of float
        The particle's rise ΔT at each power, in K, increasing.
    intensities : array_like of float
        The intensities I, in W/m².
    bath : float
        The bath temperature T₀, in K.
    samples : int, default 20001
        The temperatures between which the crossings are sought.

    Returns
    -------
    ParticleStates
        The states at each intensity.

    Warns
    -----
    SimulationWarning
        If a state needs more power than `powers` reach (ΔT extrapolated along its last segment), or a crossing
        lies at the last temperature sampled (there may be more beyond it).
    """
    temperatures, sigma = np.asarray(temperatures, dtype=float), np.asarray(cross_sections, dtype=float)
    powers, rises = np.asarray(powers, dtype=float), np.asarray(rises, dtype=float)
    if powers[0] != 0:
        powers, rises = np.concatenate([[0.0], powers]), np.concatenate([[0.0], rises])
    slope = (rises[-1] - rises[-2]) / (powers[-1] - powers[-2])

    def rise(p):
        return np.where(p > powers[-1], rises[-1] + slope * (p - powers[-1]), np.interp(p, powers, rises))

    grid = np.linspace(temperatures[0], temperatures[-1], samples)
    states, beyond, edge = [], False, False
    for intensity in np.atleast_1d(np.asarray(intensities, dtype=float)):

        def excess(t, intensity=intensity):
            return t - bath - rise(intensity * np.interp(t, temperatures, sigma))

        values = excess(grid)
        row = []
        for i in np.nonzero(np.sign(values[:-1]) != np.sign(values[1:]))[0]:
            t = brentq(excess, grid[i], grid[i + 1], xtol=1e-9)
            h = 1e-3 * (grid[1] - grid[0])
            stable = bool((excess(min(t + h, grid[-1])) - excess(max(t - h, grid[0]))) > 0)
            p = float(intensity * np.interp(t, temperatures, sigma))
            beyond |= p > powers[-1]
            row.append(
                {
                    "temperature": float(t),
                    "rise": float(t - bath),
                    "absorbed": p,
                    "cross_section": float(np.interp(t, temperatures, sigma)),
                    "stable": stable,
                }
            )
        edge |= bool(values[-1] < 0)  # still absorbing more than it loses at the last temperature
        states.append(row)
    if beyond:
        warn("A steady state absorbs more than the heating was sampled for: its rise is extrapolated.")
    if edge:
        warn(
            f"At some intensity the particle still heats at {temperatures[-1]:g} K, the last temperature sampled: "
            "there may be states beyond it."
        )
    return ParticleStates(intensities, states, bath)


class ParticleTransient(ShowsTable):
    """A particle whose absorption follows its temperature, in time: from `particle_transient`.

    Parameters
    ----------
    times : ndarray of float
        The times, in s.
    rises : ndarray of float
        The particle's rise ΔT (source-weighted) at each, in K.
    absorbed : ndarray of float
        The absorbed power at each, in W.
    bath : float
        The bath temperature T₀, in K.
    """

    def __init__(
        self, times: NDArray[np.floating], rises: NDArray[np.floating], absorbed: NDArray[np.floating], bath: float
    ) -> None:
        self.times, self.rises, self.absorbed, self.bath = times, rises, absorbed, bath

    def time_to(self, fraction: float) -> float:
        """The first time the rise reaches `fraction` of its last value, by linear interpolation.

        Parameters
        ----------
        fraction : float
            The fraction, between 0 and 1.

        Returns
        -------
        float
            The time in s; NaN if it never does.
        """
        target = fraction * self.rises[-1]
        above = np.flatnonzero(self.rises >= target)
        if not len(above):
            return float("nan")
        i = above[0]
        if i == 0:
            return float(self.times[0])
        r0, r1, t0, t1 = self.rises[i - 1], self.rises[i], self.times[i - 1], self.times[i]
        return float(t0 + (target - r0) / (r1 - r0) * (t1 - t0))

    def table(self) -> str:
        """The run as text: its length, the last rise and the times to 63% and 90% of it.

        Returns
        -------
        str
            The table.
        """
        return (
            f"particle in time: {len(self.times)} times to {self.times[-1]:.4g} s; last ΔT {self.rises[-1]:.4g} K "
            f"(T {self.bath + self.rises[-1]:.4g} K); 63% at {self.time_to(1 - np.exp(-1)):.4g} s, 90% at "
            f"{self.time_to(0.9):.4g} s"
        )


def particle_transient(
    temperatures: ArrayLike,
    cross_sections: ArrayLike,
    taus: ArrayLike,
    resistances: ArrayLike,
    intensity: float | Callable[[float], float],
    times: ArrayLike,
    bath: float,
) -> ParticleTransient:
    """A particle switched on in a beam, its absorption following its temperature: the reduced model with the optics.

    The heat is linear (its constants at the bath), a sum of relaxations: the Ritz vectors of ``thermal.reduce`` for
    the particle's source (or its thermal modes), each with its time τ_k and its share R_k of the static
    source-weighted rise per watt (``thermal_resistances()``); dΔT_k/dt = (R_k P(t) - ΔT_k) / τ_k, ΔT = Σ ΔT_k. The
    optics follow the temperature at once, P(t) = I(t) σ(T₀ + ΔT), σ interpolated linearly between the temperatures
    where it was solved, as in `particle_states`, whose stable states this reaches at long times when the heating is
    linear. The particle starts at the bath at ``times[0]``.

    Parameters
    ----------
    temperatures : array_like of float
        The temperatures where σ was found, in K, increasing; held at the last beyond it.
    cross_sections : array_like of float
        The cross section σ_abs at each, in m².
    taus : array_like of float
        The times τ_k, in s, finite and positive.
    resistances : array_like of float
        R_k of each, in K/W.
    intensity : float or callable
        The intensity I in W/m², or I(t).
    times : array_like of float
        The times of the result, in s, increasing.
    bath : float
        The bath temperature T₀, in K.

    Returns
    -------
    ParticleTransient
        The rise and the absorbed power at each time.

    Raises
    ------
    ValueError
        If a time τ_k is not finite and positive.
    RuntimeError
        If the integration stops before the last time.
    """
    temperatures, sigma = np.asarray(temperatures, dtype=float), np.asarray(cross_sections, dtype=float)
    taus, resistances = np.asarray(taus, dtype=float), np.asarray(resistances, dtype=float)
    if not np.all(np.isfinite(taus) & (taus > 0)):
        raise ValueError("Every thermal time must be finite and positive: heat must be able to leave.")
    times = np.asarray(times, dtype=float)
    beam = intensity if callable(intensity) else (lambda t: intensity)

    def absorbed(t, rise):
        return float(beam(t)) * float(np.interp(bath + rise, temperatures, sigma))

    def rate(t, y):
        return (resistances * absorbed(t, y.sum()) - y) / taus

    solution = solve_ivp(
        rate,
        (times[0], times[-1]),
        np.zeros(len(taus)),
        t_eval=times,
        method="LSODA",
        rtol=1e-9,
        atol=1e-9,
        first_step=min(taus.min(), (times[-1] - times[0]) / len(times)) / 10,
    )
    if not solution.success:
        raise RuntimeError(f"The particle's heating could not be integrated to {times[-1]:.3g} s: {solution.message}")
    rises = solution.y.sum(axis=0)
    return ParticleTransient(times, rises, np.array([absorbed(t, r) for t, r in zip(times, rises)]), bath)
