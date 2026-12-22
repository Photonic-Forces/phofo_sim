r"""Heat in time from a reduced model: a few solves of the full equation, then any pulse in closed form.

For the linear heat equation C dT/dt + K T = P(t) b (K and C at the bath; b = ∫ q̂ v for 1 W), ``thermal.reduce``

1. solves (K + s_j C) x_j = b at real shifts s_j, spaced logarithmically from 1/(MARGIN t_max) to MARGIN/t_min,
   SHIFTS_PER_DECADE a decade, and at s = 0 (the static field) when heat can leave: a rational Krylov space;
2. makes the x_j orthonormal in C, dropping those that add nothing, into V;
3. projects: K_r = Vᵀ K V (C_r = I), and takes the eigenpairs K_r y_k = λ_k y_k: Ritz vectors φ_k = V y_k, which
   are orthonormal in C and decouple the projected equation into dz_k/dt = -λ_k z_k + P(t) β_k, β_k = φ_kᵀ b;
4. checks the model at the geometric midpoint between neighbouring shifts against a full solve there, in the C norm,
   and adds each solve that misses by more than `tolerance` to the space; again, until every midpoint passes.

So T(t) = Σ_k φ_k β_k g_k(t) with g_k(t) = ∫₀ᵗ P(t') e^{-λ_k (t - t')} dt' (``Pulse.response``): any pulse, at any
time, in closed form. The transfer function of the reduced model interpolates the full one at every shift.

K and C are symmetric and positive (semi)definite, and so are K_r and C_r: the reduced model is stable and passive
whatever its space (the property of PRIMA, Odabasioglu, Celik & Pileggi, IEEE Trans. CAD 17, 645 (1998)). The
λ_k are Ritz values: they converge to the thermal modes that the source drives (``thermal.modes``), but the space is
built from this source, so the heat that stays near it at early times, a sum of many fast modes, takes a few vectors.
Model reduction of thermal finite-element models by Krylov spaces: Bechtold, Rudnyi & Korvink, *Fast Simulation of
Electro-Thermal MEMS* (Springer, 2006).

>>> reduced = thermal.reduce(model, source, times=(1e-12, 1e-6))
>>> pulse = thermal.pulses.Gaussian(energy=1e-12, fwhm=100e-15, center=1e-12)
>>> reduced.at((0, 0, 0), pulse, np.geomspace(1e-12, 1e-6, 50))          # T in K
>>> reduced.periodic_at((0, 0, 0), pulse, rate=80e6, times=...)           # the steady state of an 80 MHz train
"""

from __future__ import annotations

import time
from typing import TYPE_CHECKING

import numpy as np
import scipy.linalg
from ngsolve import GridFunction

from ...linalg import linear
from ...linalg.operators import shifted_matrix, to_scipy
from ...messages import ShowsTable, Status, warn
from .solve import SYMMETRY, _Fields, _largest, _problem

if TYPE_CHECKING:
    from collections.abc import Mapping, Sequence
    from typing import Any

    from numpy.typing import ArrayLike, NDArray

    from ...model import Model
    from .forms import ThermalProblem
    from .pulses import Pulse
    from .sources import HeatSource

SHIFTS_PER_DECADE = 2
"""The shifts of the first space, per decade of 1/t."""

MARGIN = 10.0
"""The shifts reach this factor beyond the window of times on both sides."""

TOLERANCE = 1e-6
"""The default largest error of the reduced model at the midpoints between its shifts, relative in the C norm."""

MAX_SOLVES = 80
"""The default largest number of full solves."""

DEPENDENT = 1e-10
"""A vector adds nothing when what is left of it after the others, in the C norm, is below this fraction of it."""


def _orthonormal(vectors: NDArray[np.floating], c_matrix: Any) -> NDArray[np.floating]:
    """A basis of the span of the columns, orthonormal in C, without the directions that add nothing.

    Gram-Schmidt, each column against the basis so far, twice (the second pass restores the orthogonality lost to
    rounding). A refinement adds a solve that the model misses by about `tolerance`, so its new direction is about
    that fraction of it: the cut must lie far below every tolerance. (Until 12 December the eigenvalues of the Gram
    matrix were cut at 1e-12 of the largest, a direction of 1e-6 in norm: such solves were dropped, and a model asked
    for 1e-6 refined the same checks until `max_solves`.)

    Parameters
    ----------
    vectors : ndarray of float, shape (n, m)
        The solves, as columns.
    c_matrix : sparse matrix
        C on the free DOF.

    Returns
    -------
    ndarray of float, shape (n, k)
        The basis, k ≤ m columns, orthonormal in C.
    """
    basis = np.zeros((vectors.shape[0], 0))
    for v in vectors.T:
        x = v / np.sqrt(v @ (c_matrix @ v))
        for _ in range(2):
            x = x - basis @ (basis.T @ (c_matrix @ x))
        norm = np.sqrt(x @ (c_matrix @ x))
        if norm > DEPENDENT:
            basis = np.column_stack([basis, x / norm])
    return basis


class ReducedThermal(_Fields, ShowsTable):
    """A reduced model of the heat equation for one source: from ``thermal.reduce``.

    Parameters
    ----------
    model : Model
        The meshed structure.
    source : HeatSource
        The heat source, normalized to 1 W.
    problem : ThermalProblem
        The assembled heat equation.
    rates : ndarray of float
        The rates λ_k (1/s) of the Ritz vectors, smallest first.
    vectors : ndarray of float, shape (DOF, n)
        The Ritz vectors φ_k on all DOF (0 on the fixed ones), orthonormal in C (SI: J/K).
    load : ndarray of float
        The load ∫ q̂ v of the source on all DOF.
    shifts : ndarray of float
        The shifts s_j of the space, in 1/s.
    checks : list of tuple of float
        (s, error) of the checks against a full solve that the final model passed: the Laplace variable between two
        shifts and the relative error in the C norm there. A check that missed became a shift.
    info : dict
        ``unknowns``, ``solves``, ``tolerance``, ``window``, ``complete`` (False if refining stopped at max_solves),
        the largest ``residual`` of the solves, and ``seconds``.

    Attributes
    ----------
    weights : ndarray of float
        β_k = φ_kᵀ b, the weight of each Ritz vector in the response (K/J per unit z).
    """

    def __init__(
        self,
        model: Model,
        source: HeatSource,
        problem: ThermalProblem,
        rates: NDArray[np.floating],
        vectors: NDArray[np.floating],
        load: NDArray[np.floating],
        shifts: NDArray[np.floating],
        checks: list[tuple[float, float]],
        info: dict[str, Any],
    ) -> None:
        self.model, self.source, self.problem = model, source, problem
        self.rates, self.vectors, self.load = rates, vectors, load
        self.shifts, self.checks, self.info = shifts, checks, info
        self.weights = vectors.T @ load
        self._points: dict[tuple[float, ...], NDArray[np.floating]] = {}

    def __len__(self) -> int:
        return len(self.rates)

    @property
    def taus(self) -> NDArray[np.floating]:
        """The times 1/λ_k of the Ritz vectors in s, longest first as `rates` (inf for λ = 0)."""
        with np.errstate(divide="ignore"):
            return 1 / self.rates

    def thermal_resistances(self) -> NDArray[np.floating]:
        """The part R_k = N β_k² / λ_k (K/W) of each Ritz vector in the static ∫ q̂ T (they sum to R_th).

        As ``ThermalModes.thermal_resistances``: what each relaxes to, in the source-weighted rise per watt.

        Returns
        -------
        ndarray of float
            R_k in K/W.
        """
        return self.model.mass_factor * self.weights**2 * self.taus

    @property
    def error(self) -> float:
        """The largest relative error at the checks the model passed, in the C norm.

        Each is the error of the model as it was when that check was made; the final model holds every later
        solve too.
        """
        return max((e for _, e in self.checks), default=np.nan)

    def _row(self, point: Sequence[float]) -> NDArray[np.floating]:
        """The value of every Ritz vector at a point, kept."""
        key = tuple(float(p) for p in point)
        if key not in self._points:
            where = self.model.mesh(*key)
            self._points[key] = np.array([self._field(self.vectors[:, k])(where).real for k in range(len(self))])
        return self._points[key]

    def amplitudes(self, pulse: Pulse, times: ArrayLike) -> NDArray[np.floating]:
        """The amplitude z_k(t) = β_k g_k(t) of each Ritz vector.

        Parameters
        ----------
        pulse : Pulse
            The absorbed power P(t) of the full structure.
        times : array_like of float
            The times, in s.

        Returns
        -------
        ndarray of float, shape (len(self), len(times))
            The amplitudes; T(t) = Σ_k φ_k z_k(t).
        """
        return self.weights[:, None] * pulse.response(self.rates, times)

    def temperature(self, pulse: Pulse, time: float) -> GridFunction:
        """The temperature rise at one time.

        Parameters
        ----------
        pulse : Pulse
            The absorbed power P(t) of the full structure.
        time : float
            The time, in s.

        Returns
        -------
        ngsolve.GridFunction
            The rise in K, on the thermal regions.
        """
        return self._field(self.vectors @ self.amplitudes(pulse, [time])[:, 0])

    def at(self, point: Sequence[float], pulse: Pulse, times: ArrayLike) -> NDArray[np.floating]:
        """The temperature rise at a point inside a thermal region, at each time.

        Parameters
        ----------
        point : sequence of float, shape (3,)
            The point (x, y, z), in µm.
        pulse : Pulse
            The absorbed power P(t) of the full structure.
        times : array_like of float
            The times, in s.

        Returns
        -------
        ndarray of float
            The rise in K, one value per time.
        """
        return self._row(point) @ self.amplitudes(pulse, times)

    def source_weighted(self, pulse: Pulse, times: ArrayLike) -> NDArray[np.floating]:
        """∫ q̂ T dV over the full structure at each time: the temperature weighted by where the power is absorbed.

        Parameters
        ----------
        pulse : Pulse
            The absorbed power P(t) of the full structure.
        times : array_like of float
            The times, in s.

        Returns
        -------
        ndarray of float
            The weighted rise in K, one value per time.
        """
        return self.model.mass_factor * ((self.load @ self.vectors) @ self.amplitudes(pulse, times))

    def maximum(self, pulse: Pulse, times: ArrayLike) -> NDArray[np.floating]:
        """The largest rise at the vertices of the mesh, at each time.

        Parameters
        ----------
        pulse : Pulse
            The absorbed power P(t) of the full structure.
        times : array_like of float
            The times, in s.

        Returns
        -------
        ndarray of float
            The largest ``|T|`` in K, one value per time.
        """
        fields = self.vectors @ self.amplitudes(pulse, times)
        return np.array([_largest(fields[:, i], self.problem.vertices) for i in range(fields.shape[1])])

    def periodic_amplitudes(self, pulse: Pulse, rate: float, times: ArrayLike) -> NDArray[np.floating]:
        """The amplitudes z_k(t) of the steady state under an endless train of the pulse.

        The response to every earlier pulse summed: for a mode of rate λ, g(t) + e^{-λ(t - t_e)} g(t_e) e^{-λ/f} /
        (1 - e^{-λ/f}), with t_e the end of the pulse.

        Parameters
        ----------
        pulse : Pulse
            One pulse, over before 1/`rate` (``pulse.end``).
        rate : float
            The repetition rate f, in Hz.
        times : array_like of float
            Times within one period, 0 ≤ t < 1/f, in s.

        Returns
        -------
        ndarray of float, shape (len(self), len(times))
            The amplitudes; T(t) = Σ_k φ_k z_k(t).

        Raises
        ------
        ValueError
            If the pulse lasts longer than a period, or if the model loses no heat (the train would heat it forever).
        """
        times = np.asarray(times, dtype=float)
        period = 1 / rate
        if pulse.end > period:
            raise ValueError(f"The pulse lasts to {pulse.end:.3g} s, beyond its period {period:.3g} s.")
        if np.any(self.rates <= 0):
            raise ValueError("The model loses no heat: under an endless train it heats without end.")
        lam = self.rates[:, None]
        g_end = pulse.response(self.rates, [pulse.end])
        # e^{-λ(t - t_e)} e^{-λT} as one exponent, ≤ 0 since t_e ≤ T
        earlier = np.exp(-lam * (times[None, :] - pulse.end + period)) * g_end / -np.expm1(-lam * period)
        return self.weights[:, None] * (pulse.response(self.rates, times) + earlier)

    def periodic_at(self, point: Sequence[float], pulse: Pulse, rate: float, times: ArrayLike) -> NDArray[np.floating]:
        """The steady state under an endless train of the pulse, at a point (``periodic_amplitudes``).

        Parameters
        ----------
        point : sequence of float, shape (3,)
            The point (x, y, z), in µm.
        pulse : Pulse
            One pulse, over before 1/`rate` (``pulse.end``).
        rate : float
            The repetition rate f, in Hz.
        times : array_like of float
            Times within one period, 0 ≤ t < 1/f, in s.

        Returns
        -------
        ndarray of float
            The rise in K, one value per time.
        """
        return self._row(point) @ self.periodic_amplitudes(pulse, rate, times)

    def periodic_source_weighted(self, pulse: Pulse, rate: float, times: ArrayLike) -> NDArray[np.floating]:
        """The steady state under an endless train of the pulse, weighted by the source as ``source_weighted``.

        For a source spread evenly over a particle, the particle's mean temperature.

        Parameters
        ----------
        pulse : Pulse
            One pulse, over before 1/`rate` (``pulse.end``).
        rate : float
            The repetition rate f, in Hz.
        times : array_like of float
            Times within one period, 0 ≤ t < 1/f, in s.

        Returns
        -------
        ndarray of float
            The weighted rise in K, one value per time.
        """
        return self.model.mass_factor * ((self.load @ self.vectors) @ self.periodic_amplitudes(pulse, rate, times))

    def energy_balance(self, pulse: Pulse, times: ArrayLike) -> dict[str, NDArray[np.floating]]:
        """The energy absorbed, stored and lost by each time, for the full structure.

        The equation tested with the field 1 (DOF vector u), on every row: the fixed rows hold the heat let out
        through the fixed faces, r = C dT/dt + K T - P b there. So d/dt ∫ ρc_p T + (uᵀ K T - uᵀ r) = P uᵀ b: what is
        stored and what has left (through the fixed and convective faces) add up to what was absorbed, exactly for
        the discrete equation and up to the reduction for the model.

        Parameters
        ----------
        pulse : Pulse
            The absorbed power P(t) of the full structure.
        times : array_like of float
            The times, in s.

        Returns
        -------
        dict of str to ndarray
            ``absorbed``, ``stored`` and ``lost`` in J, and ``error``: ``|stored + lost - absorbed| / max(absorbed)``.
        """
        free, n = self.problem.free, self.model.mass_factor
        fixed = np.setdiff1d(np.arange(len(self.load)), free)
        constant = GridFunction(self.problem.space)  # the field 1: its DOF vector is not all ones in a high-order basis
        for part in self.problem.parts.each(constant):
            part.Set(1.0)
        u = constant.vec.FV().NumPy().real.copy()
        c_rows = to_scipy(self.problem.c.mat).real[:, free]  # every row: the fixed rows carry the heat let out there
        k_rows = to_scipy(self.problem.k.mat).real[:, free]
        basis = self.vectors[free]
        stored_k = (u @ (c_rows @ basis)) * self.weights  # ∫ ρc_p φ_k
        lost_k = (u[free] @ (k_rows[free] @ basis)) * self.weights
        returned_k = (u[fixed] @ (c_rows[fixed] @ basis)) * self.weights
        g = pulse.response(self.rates, times)
        absorbed = pulse.absorbed(times)
        integral = np.zeros_like(g)  # ∫₀ᵗ g dt' = (∫₀ᵗ P - g) / λ; a mode of λ = 0 loses nothing
        losing = self.rates > 0
        integral[losing] = (absorbed[None, :] - g[losing]) / self.rates[losing, None]
        stored = n * (stored_k @ g)
        lost = n * (lost_k @ integral - returned_k @ g + (u[fixed] @ self.load[fixed]) * absorbed)
        absorbed_here = n * (u @ self.load) * absorbed
        scale = max(float(np.max(np.abs(absorbed_here))), 1e-300)
        return {
            "absorbed": absorbed_here,
            "stored": stored,
            "lost": lost,
            "error": np.abs(stored + lost - absorbed_here) / scale,
        }

    def transfer(self, s: complex) -> NDArray[np.complexfloating]:
        """The reduced model's (K + sC)⁻¹ b on all DOF: the response per watt at the Laplace variable s.

        Parameters
        ----------
        s : complex
            The Laplace variable, in 1/s (s = -iΩ for the response at the angular frequency Ω).

        Returns
        -------
        ndarray of complex
            Σ_k φ_k β_k / (λ_k + s), in K/W.
        """
        return self.vectors @ (self.weights / (self.rates + s))

    def table(self) -> str:
        """The reduced model as text: its size, its checks and its slowest rates, under the mesh status.

        Returns
        -------
        str
            The table.
        """
        info = self.info
        lines = [
            self.model.report.status_line(),
            f"reduced heat model for {self.source.label}: {len(self)} vectors from {info['solves']} solves, "
            f"{info['unknowns']:,} unknowns, window {info['window'][0]:.3g} to {info['window'][1]:.3g} s",
            f"  largest error at its checks {self.error:.2e} (tolerance {info['tolerance']:.0e}), "
            f"largest solve residual {info['residual']:.1e}",
            f"  {'k':>3} {'τ_k (s)':>11} {'weight β_k':>12}",
        ]
        for k in range(min(len(self), 10)):
            lines.append(f"  {k + 1:>3} {self.taus[k]:>11.4g} {self.weights[k]:>12.4g}")
        if len(self) > 10:
            lines.append(f"  ... {len(self) - 10} more, the fastest τ = {self.taus[-1]:.3g} s")
        return "\n".join(lines)


def reduce(
    model: Model,
    source: HeatSource,
    times: tuple[float, float],
    tolerance: float = TOLERANCE,
    max_solves: int = MAX_SOLVES,
    order: int | None = None,
    fixed: Sequence[str] | None = None,
    convective: Mapping[str, float] | None = None,
    radiating: Mapping[str, float] | None = None,
    interfaces: Mapping[str, float] | None = None,
    quiet: bool = False,
    backend: str = "auto",
) -> ReducedThermal:
    """A reduced model of the heat equation for one source, accurate over a window of times.

    The space is built from solves of (K + sC) x = b at real shifts s across the window and refined where a check
    against a full solve misses (module docstring). The constants are those at the bath.

    Parameters
    ----------
    model : Model
        A meshed structure, as for ``thermal.respond``.
    source : HeatSource
        The shape of the absorbed power (normalized to 1 W).
    times : tuple of float
        (t_min, t_max): the shortest and the longest time that matter, in s, such as a pulse's width and the end of
        its cooling. The shifts reach MARGIN beyond them.
    tolerance : float, default TOLERANCE
        The largest relative error, in the C norm, at the midpoints between the shifts.
    max_solves : int, default MAX_SOLVES
        Stop refining after this many full solves (with a warning if a check still misses).
    order : int, optional
        Element order. Default: the mesh settings'.
    fixed : sequence of str, optional
        Boundaries with T = 0, as for ``thermal.respond``.
    convective : dict of str to float or CoefficientFunction, optional
        The convective boundaries, as for ``thermal.respond``.
    radiating : dict of str to float, optional
        ``{boundary: emissivity}``: faces radiating to surroundings at the bath temperature, linearized there
        (h_rad = 4εσT₀³, thermal.forms).
    interfaces : dict of str to float, optional
        ``{boundary: G in W/(m² K)}``: an interface conductance on named faces between two thermal regions, across
        which T jumps (physics/thermal/parts.py).
    quiet : bool, default False
        No progress line.
    backend : str, default "auto"
        The direct solver (``"auto"`` or one of ``linalg.direct.BACKENDS``).

    Returns
    -------
    ReducedThermal
        The reduced model.

    Raises
    ------
    ValueError
        If the window is not 0 < t_min < t_max.

    Warns
    -----
    SimulationWarning
        If the model still misses a check by more than `tolerance` after `max_solves` solves.
    """
    t_min, t_max = (float(t) for t in times)
    if not 0 < t_min < t_max:
        raise ValueError(f"The window of times must be 0 < t_min < t_max, not {times}.")
    started = time.perf_counter()
    with Status(quiet, indent="thermal: ") as status:
        status("assembling")
        problem = _problem(model, order, fixed, convective, radiating=radiating, interfaces=interfaces)
        free = problem.free
        load = np.real(source.load(problem))
        b = load[free]
        c_matrix = to_scipy(problem.c.mat, free).real
        k_matrix = to_scipy(problem.k.mat, free).real
        counts = {"solves": 0, "residual": 0.0}

        def full(s: float) -> NDArray[np.floating]:
            matrix = shifted_matrix(problem.k.mat, problem.c.mat, -s)
            x, info = linear.solve(matrix, b, SYMMETRY, free, backend, residual_limit=problem.residual_limit)
            counts["solves"] += 1
            counts["residual"] = max(counts["residual"], info["residual"])
            return np.real(x)

        def project(space: list[NDArray[np.floating]]) -> tuple[NDArray[np.floating], NDArray[np.floating]]:
            basis = _orthonormal(np.column_stack(space), c_matrix)
            reduced_k = basis.T @ (k_matrix @ basis)
            rates, y = scipy.linalg.eigh((reduced_k + reduced_k.T) / 2)
            rates = np.maximum(rates, 0.0)
            if not problem.loses_heat:  # a uniform rise never decays; rounding leaves its rate tiny, of either sign
                rates[0] = 0.0
            return rates, basis @ y

        low, high = 1 / (MARGIN * t_max), MARGIN / t_min
        count = int(np.ceil(np.log10(high / low) * SHIFTS_PER_DECADE)) + 1
        shifts = ([0.0] if problem.loses_heat else []) + list(np.geomspace(low, high, count))
        space = []
        for s in shifts:
            status(f"solve {len(space) + 1} of {len(shifts)} (s = {s:.3g}/s), {len(free):,} unknowns")
            space.append(full(s))
        checks: list[tuple[float, float]] = []  # (s, error) of the checks the final model passed
        complete = True
        while True:
            rates, ritz = project(space)
            beta = ritz.T @ b
            ordered = sorted(shifts)
            checked = {s for s, _ in checks}
            middles = [np.sqrt(a * c) if a > 0 else c / np.sqrt(MARGIN) for a, c in zip(ordered, ordered[1:])]
            added = []
            for m in (m for m in middles if m not in checked):
                if counts["solves"] >= max_solves:
                    complete = False
                    break
                status(f"check at s = {m:.3g}/s ({len(space)} vectors)")
                x = full(m)
                miss = x - ritz @ (beta / (rates + m))
                error = float(np.sqrt(miss @ (c_matrix @ miss) / (x @ (c_matrix @ x))))
                if error > tolerance:  # the model now interpolates there
                    added.append((m, x))
                else:
                    checks.append((float(m), error))
            for m, x in added:
                shifts.append(m)
                space.append(x)
            if not added or not complete:
                if added:
                    rates, ritz = project(space)
                break
        if not complete:
            warn(
                f"The reduced heat model stopped after {max_solves} solves with checks still to make or missed "
                f"(tolerance {tolerance:.0e}): raise max_solves, or narrow the window of times."
            )
        vectors = np.zeros((problem.space.ndof, ritz.shape[1]))
        vectors[free] = ritz
        info = {
            "unknowns": len(free),
            "solves": counts["solves"],
            "tolerance": tolerance,
            "window": (t_min, t_max),
            "complete": complete,
            "residual": counts["residual"],
            "seconds": time.perf_counter() - started,
        }
        solves = counts["solves"]
        status.done(f"thermal: reduced model of {ritz.shape[1]} vectors from {solves} solves, {info['seconds']:.0f} s")
    return ReducedThermal(model, source, problem, rates, vectors, load, np.array(sorted(shifts)), checks, info)
