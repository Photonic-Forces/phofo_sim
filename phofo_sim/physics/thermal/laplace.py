r"""The temperature in time by the inverse Laplace transform on a Talbot contour: the exact route for linear heat.

With T̂(s) = (K + sC)⁻¹ b P̂(s) the Laplace transform of the solution of C dT/dt + K T = P(t) b (T = 0 at t = 0),

.. math::

    T(t) = \frac{1}{2\pi i} \int_\Gamma e^{st} \, \hat T(s) \, ds,

along a contour Γ that encloses the poles of T̂, which lie on the negative real axis (-1/τ_k). On the optimized Talbot
contour of Trefethen, Weideman & Schmelzer (BIT 46, 653 (2006)), s = z(θ)/t with

.. math::

    z(\theta) = N \left( 0.5017\, \theta \cot(0.6407\, \theta) - 0.6122 + 0.2645\, i \theta \right),
    \qquad -\pi < \theta < \pi,

and the midpoint rule in θ with N nodes converges geometrically: 2×10⁻¹² for N = 24 on e^{-λt} and its step response
(tests/test_thermal_time.py). Since T̂(s̄) is the conjugate of T̂(s), the nodes with θ > 0 suffice: N/2 complex solves
per time, each a factorization of K + sC.

There is no time step and no basis: up to the solver's accuracy this is the solution of the discretized heat
equation, which is what it is for, the check of the reduced model (reduced.py) and of any stepper.

Pulses are sums of pieces that begin at a delay a: a step, each edge of a rectangle, an exponential, a Gaussian from 0
(``Pulse.pieces``). Each is inverted on a contour of its own in the time t - a since it began, s = z/(t - a):

.. math::

    T(t) = \sum_{\text{pieces}} \frac{2}{N (t - a)} \sum_{\theta_k > 0}
        \operatorname{Im}\left( e^{z_k} K(z_k / (t - a)) \, z'_k \, (K + s_k C)^{-1} b \right).

One contour for the whole pulse would see power still to come as e^{-s × delay}, which grows without bound where the
contour reaches into Re s < 0, and a jump at a lies at (t - a)/t of the time, which costs the rule its accuracy:
6×10⁻⁶ just after the end of a rectangle, against 10⁻¹² per piece. So each time costs N/2 solves per piece begun.

Inside a smooth pulse (a Gaussian), the piece is the pulse cut at t, which leaves a kink at the very time evaluated:
there the rule converges only as 1/N, about 5% at N = 24 during the rise. ``invert`` warns then; the reduced model has
no such limit (its pulse responses are closed forms).

>>> pulse = thermal.pulses.Rectangle(power=1e-3, width=10e-9)
>>> exact = thermal.invert(model, source, pulse, times=[1e-9, 5e-9, 20e-9])
>>> exact.at((0, 0, 0))                                  # T in K at the point, one value per time
"""

from __future__ import annotations

import time
from typing import TYPE_CHECKING

import numpy as np

from ...linalg import linear
from ...linalg.operators import shifted_matrix
from ...messages import ShowsTable, Status, warn
from .solve import SYMMETRY, _Fields, _largest, _problem

if TYPE_CHECKING:
    from collections.abc import Mapping, Sequence
    from typing import Any

    from ngsolve import GridFunction
    from numpy.typing import ArrayLike, NDArray

    from ...model import Model
    from .forms import ThermalProblem
    from .pulses import Pulse
    from .sources import HeatSource

TALBOT = (0.5017, 0.6407, 0.6122, 0.2645)
"""The parameters (a, b, c, d) of the contour z(θ) = N (a θ cot(bθ) - c + i d θ) (Trefethen, Weideman & Schmelzer)."""

NODES = 24
"""The default number of nodes N: N/2 solves per time."""


def talbot_nodes(nodes: int = NODES) -> tuple[NDArray[np.complexfloating], NDArray[np.complexfloating]]:
    """The nodes z_k of the Talbot contour with θ_k > 0, and dz/dθ there.

    Parameters
    ----------
    nodes : int, default NODES
        The number of nodes N of the whole contour, even.

    Returns
    -------
    z : ndarray of complex, shape (N/2,)
        The nodes z(θ_k), θ_k = -π + (2k - 1)π/N with θ_k > 0.
    dz : ndarray of complex, shape (N/2,)
        The derivative dz/dθ at the nodes.

    Raises
    ------
    ValueError
        If `nodes` is odd or below 4.
    """
    if nodes % 2 or nodes < 4:
        raise ValueError(f"The number of nodes must be even and at least 4, not {nodes}.")
    a, b, c, d = TALBOT
    theta = -np.pi + (2 * np.arange(1, nodes + 1) - 1) * np.pi / nodes
    theta = theta[theta > 0]
    z = nodes * (a * theta / np.tan(b * theta) - c + 1j * d * theta)
    dz = nodes * (a / np.tan(b * theta) - a * b * theta / np.sin(b * theta) ** 2 + 1j * d)
    return z, dz


def inverse_laplace_scalar(transform: Any, t: float, nodes: int = NODES) -> float:
    """A real function f(t) from its Laplace transform F(s): (2 / N t) Σ_k Im(e^{z_k} F(z_k/t) z'_k).

    Parameters
    ----------
    transform : callable
        F, taking an array of complex s (1/s) and returning F(s) there.
    t : float
        The time, in s (> 0).
    nodes : int, default NODES
        The number of nodes N of the contour.

    Returns
    -------
    float
        The value f(t).
    """
    z, dz = talbot_nodes(nodes)
    return float(2 / (nodes * t) * np.sum(np.imag(np.exp(z) * transform(z / t) * dz)))


def pulse_response(pulse: Pulse, t: float, transfer: Any, nodes: int = NODES) -> Any:
    """The response at t to a pulse through a transfer function H(s): Σ over the pieces of the pulse.

    Parameters
    ----------
    pulse : Pulse
        The absorbed power P(t).
    t : float
        The time, in s (> 0).
    transfer : callable
        H, taking one complex s (1/s) and returning a number or a numpy vector: (K + sC)⁻¹ b for the heat equation,
        1/(s + λ) for one mode.
    nodes : int, default NODES
        The number of nodes N of each contour.

    Returns
    -------
    float or ndarray of float
        The response, real: ∫₀ᵗ P(t') h(t - t') dt' with h the inverse transform of H.
    """
    z, dz = talbot_nodes(nodes)
    total = 0.0
    for delay, factor in pulse.pieces(t):
        span = t - delay
        weights = factor(z / span) * dz  # e^{s span} = e^{z}; ds = dz / span is in 2 / (N span)
        total = total + 2 / (nodes * span) * sum(np.imag(w * transfer(s)) for s, w in zip(z / span, weights))
    return total


class LaplaceInversion(_Fields, ShowsTable):
    """The temperature of a pulse at given times, by the inverse Laplace transform: from ``thermal.invert``.

    Parameters
    ----------
    model : Model
        The meshed structure.
    source : HeatSource
        The heat source, normalized to 1 W.
    pulse : Pulse
        The absorbed power P(t).
    times : ndarray of float
        The times, in s.
    problem : ThermalProblem
        The assembled heat equation.
    values : ndarray of float, shape (DOF, len(times))
        The temperature rise in K at each time, on all DOF.
    load : ndarray
        The load ∫ q̂ v of the source on all DOF.
    info : dict
        ``unknowns``, ``nodes``, ``solves``, the largest ``residual`` of the solves, and ``seconds``.
    """

    def __init__(
        self,
        model: Model,
        source: HeatSource,
        pulse: Pulse,
        times: NDArray[np.floating],
        problem: ThermalProblem,
        values: NDArray[np.floating],
        load: NDArray[np.floating],
        info: dict[str, Any],
    ) -> None:
        self.model, self.source, self.pulse, self.times = model, source, pulse, times
        self.problem, self.values, self.load, self.info = problem, values, load, info

    def temperature(self, index: int) -> GridFunction:
        """The temperature rise at one of the times.

        Parameters
        ----------
        index : int
            The index of the time in `times`.

        Returns
        -------
        ngsolve.GridFunction
            The rise in K, on the thermal regions (real values in the complex space of the problem).
        """
        return self._field(self.values[:, index])

    def at(self, point: Sequence[float]) -> NDArray[np.floating]:
        """The temperature rise at a point inside a thermal region, at each of the times.

        Parameters
        ----------
        point : sequence of float, shape (3,)
            The point (x, y, z), in µm.

        Returns
        -------
        ndarray of float
            The rise in K, one value per time.
        """
        where = self.model.mesh(*point)
        return np.array([self.temperature(i)(where).real for i in range(len(self.times))])

    def source_weighted(self) -> NDArray[np.floating]:
        """∫ q̂ T dV over the full structure at each time: the temperature weighted by where the power is absorbed.

        Returns
        -------
        ndarray of float
            The weighted rise in K, one value per time.
        """
        return self.model.mass_factor * (self.load @ self.values)

    def maximum(self) -> NDArray[np.floating]:
        """The largest rise at the vertices of the mesh, at each time.

        Returns
        -------
        ndarray of float
            The largest ``|T|`` in K, one value per time.
        """
        return np.array([_largest(self.values[:, i], self.problem.vertices) for i in range(len(self.times))])

    def table(self) -> str:
        """The result as text: the source-weighted and the largest rise at each time, under the mesh status.

        Returns
        -------
        str
            The table, one line per time.
        """
        lines = [
            self.model.report.status_line(),
            f"inverse Laplace transform, {self.info['nodes']} Talbot nodes: {self.info['solves']} solves, "
            f"{self.info['unknowns']:,} unknowns, largest residual {self.info['residual']:.1e}",
            f"  {'t (s)':>11} {'∫ q̂ T (K)':>12} {'max T (K)':>12}",
        ]
        for t, weighted, top in zip(self.times, self.source_weighted(), self.maximum()):
            lines.append(f"  {t:>11.4g} {weighted:>12.5g} {top:>12.5g}")
        return "\n".join(lines)


def invert(
    model: Model,
    source: HeatSource,
    pulse: Pulse,
    times: ArrayLike,
    nodes: int = NODES,
    order: int | None = None,
    fixed: Sequence[str] | None = None,
    convective: Mapping[str, float] | None = None,
    radiating: Mapping[str, float] | None = None,
    interfaces: Mapping[str, float] | None = None,
    quiet: bool = False,
    backend: str = "auto",
) -> LaplaceInversion:
    """The temperature rise under a pulse at each of the given times, by the inverse Laplace transform.

    Each piece of the pulse on a Talbot contour of its own (module docstring): N/2 complex solves per time and per
    piece begun, the bath temperature at t = 0. The constants are those at the bath.

    Parameters
    ----------
    model : Model
        A meshed structure, as for ``thermal.respond``.
    source : HeatSource
        The shape of the absorbed power (normalized to 1 W, as ``thermal.absorption`` and ``thermal.uniform`` give).
    pulse : Pulse
        The absorbed power P(t) of the full structure (``thermal.pulses``).
    times : array_like of float
        The times, in s, all > 0.
    nodes : int, default NODES
        The number of nodes N of the contour.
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
    LaplaceInversion
        The temperature at each time.

    Raises
    ------
    ValueError
        If a time is not positive.
    """
    times = np.atleast_1d(np.asarray(times, dtype=float))
    if np.any(times <= 0):
        raise ValueError("The times of an inverse Laplace transform must be > 0.")
    inside = [t for t in times if pulse.changing(t)]
    if inside:
        warn(
            f"{len(inside)} of the times fall where the pulse still changes smoothly (inside a Gaussian; the first "
            f"{inside[0]:.3g} s), where the inverse Laplace transform converges only as 1/N: a few % at N = 24. Use it "
            "after the pulse, or the reduced model."
        )
    started = time.perf_counter()
    with Status(quiet, indent="thermal: ") as status:
        status("assembling")
        problem = _problem(model, order, fixed, convective, radiating=radiating, interfaces=interfaces)
        free = problem.free
        load = np.real(source.load(problem))
        values = np.zeros((problem.space.ndof, len(times)))
        counts = {"solves": 0, "residual": 0.0}

        def transfer(s: complex) -> NDArray[np.complexfloating]:
            x, info = linear.solve(
                shifted_matrix(problem.k.mat, problem.c.mat, -s),
                load[free],
                SYMMETRY,
                free,
                backend,
                residual_limit=problem.residual_limit,
            )
            counts["solves"] += 1
            counts["residual"] = max(counts["residual"], info["residual"])
            return x

        for column, t in enumerate(times):
            status(f"t = {t:.4g} s ({column + 1} of {len(times)}), {len(free):,} unknowns")
            values[free, column] = np.real(pulse_response(pulse, t, transfer, nodes))
        info = {
            "unknowns": len(free),
            "nodes": nodes,
            "solves": counts["solves"],
            "residual": counts["residual"],
            "seconds": time.perf_counter() - started,
        }
        status.done(f"thermal: inverse Laplace transform at {len(times)} times, {info['seconds']:.0f} s")
    return LaplaceInversion(model, source, pulse, times, problem, values, load, info)
