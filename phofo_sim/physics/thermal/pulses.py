r"""The absorbed power P(t) of a heat source in time: steps, rectangles, Gaussian and exponential pulses, and trains.

A linear heat equation C dT/dt + K T = P(t) b decouples on the eigenvectors of its pencil (thermal modes, or the
Ritz vectors of a reduced model, reduced.py) into dz/dt = -λ z + P(t) β, so every time response is built from

.. math::

    g_\lambda(t) = \int_0^t P(t') \, e^{-\lambda (t - t')} \, dt',

which `Pulse.response` gives in closed form for each shape, at many rates λ at once and without overflow for
λ t ≫ 1. The inverse Laplace transform (laplace.py) needs the transform of the pulse instead, as delayed pieces
(`Pulse.pieces`): a step, an exponential or a Gaussian, each inverted on a contour of its own, in the time since it
began.

The power is zero before t = 0: a Gaussian centred less than about 5 widths after 0 is cut there, and so absorbs less
than its `energy`.

>>> pulse = pulses.Gaussian(energy=1e-12, fwhm=100e-15, center=1e-12)      # 1 pJ absorbed, 100 fs FWHM
>>> pulses.Train(pulse, rate=80e6, count=10)                                  # ten of them at 80 MHz
>>> pulses.Rectangle(power=1e-3, width=1e-6)                                  # 1 mW for 1 µs
"""

from __future__ import annotations

import dataclasses
from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np
from scipy import special

if TYPE_CHECKING:
    from collections.abc import Callable

    from numpy.typing import ArrayLike, NDArray

FWHM_PER_SIGMA = 2 * np.sqrt(2 * np.log(2))
"""The full width at half maximum of a Gaussian in units of its standard deviation σ."""

GAUSSIAN_END = 10.0
"""A Gaussian counts as over this many σ after its centre (its power there is e^{-50} of its peak)."""

GAUSSIAN_RELEVANT = 1e-6
"""Below this fraction of its peak, a Gaussian's power no longer counts as changing (`Pulse.changing`)."""

EXPONENTIAL_END = 40.0
"""An exponential pulse counts as over this many τ after its start (e^{-40} of its peak)."""

GAUSSIAN_BREAKS = (-5.0, -2.0, 0.0, 2.0, 5.0)
"""Where a stepper lands around a Gaussian, in σ from its centre (`Pulse.breaks`)."""


def _grid(rates: ArrayLike, times: ArrayLike) -> tuple[NDArray[np.floating], NDArray[np.floating]]:
    """The rates as a column and the times as a row, float arrays."""
    return np.asarray(rates, dtype=float).reshape(-1, 1), np.asarray(times, dtype=float).reshape(1, -1)


def _relaxed(rates: NDArray[np.floating], u: NDArray[np.floating]) -> NDArray[np.floating]:
    """(1 - e^{-λu}) / λ for u ≥ 0 (u itself where λ = 0), 0 for u < 0; broadcast over rates and u."""
    lam, u = np.broadcast_arrays(rates, np.maximum(u, 0.0))
    out = u.astype(float).copy()
    decaying = lam > 0
    out[decaying] = -np.expm1(-lam[decaying] * u[decaying]) / lam[decaying]
    return out


def _positive(**values: float) -> None:
    """Raise ValueError for a width, time or rate that is not above 0."""
    for name, value in values.items():
        if not value > 0:
            raise ValueError(f"A pulse's {name} must be above 0, not {value!r}.")


class Pulse:
    """The absorbed power P(t) in W, zero before t = 0: a Step, Rectangle, Gaussian, Exponential or Train.

    A shape gives the hooks at the end of this class (`_end` to `_shifted`); the public methods above them turn
    their arguments into arrays and call these.
    """

    @property
    def end(self) -> float:
        """The time in s after which P = 0.

        Inf for a step; GAUSSIAN_END σ after a Gaussian's centre, EXPONENTIAL_END τ after an exponential's start.
        """
        return self._end()

    @property
    def breaks(self) -> list[float]:
        """The times in s where a stepper lands (``thermal.transient``), sorted, none negative.

        Where P jumps or bends: a step's start, a rectangle's edges, an exponential's start. A Gaussian has
        GAUSSIAN_BREAKS σ around its centre and the centre, so that no step can pass over it.
        """
        return sorted({float(t) for t in self._breaks() if t >= 0})

    def at(self, times: ArrayLike) -> NDArray[np.floating]:
        """The power P(t) at each time.

        Parameters
        ----------
        times : array_like of float
            The times, in s.

        Returns
        -------
        ndarray of float
            P(t) in W, the shape of `times`.
        """
        return self._at(np.asarray(times, dtype=float))

    def absorbed(self, times: ArrayLike) -> NDArray[np.floating]:
        """The energy ∫₀ᵗ P dt' absorbed by each time.

        Parameters
        ----------
        times : array_like of float
            The times, in s.

        Returns
        -------
        ndarray of float
            The energy in J, the shape of `times`.
        """
        return self._absorbed(np.asarray(times, dtype=float))

    def response(self, rates: ArrayLike, times: ArrayLike) -> NDArray[np.floating]:
        """The response g_λ(t) = ∫₀ᵗ P(t') e^{-λ (t - t')} dt' for each rate λ and each time t.

        The amplitude of a mode of rate λ that the pulse drives with unit weight, in closed form.

        Parameters
        ----------
        rates : array_like of float
            The rates λ ≥ 0, in 1/s.
        times : array_like of float
            The times t, in s.

        Returns
        -------
        ndarray of float, shape (len(rates), len(times))
            The response g_λ(t), in J.
        """
        lam, t = _grid(rates, times)
        return self._response(lam, t)

    def pieces(self, t: float) -> list[tuple[float, Callable]]:
        """The pulse before t as pieces that each begin at a delay a, with the factor of their inversion integral.

        The response at t depends on P before t only. Each piece is inverted in the time t - a since it began
        (laplace.py): its factor F(s) = e^{s(t - a)} K(s), with K the Laplace transform of the piece shifted to begin
        at 0, stays bounded where Re s → -∞ as the Talbot contour needs, and a jump or kink of the power at a lies at
        the start of that time, where the rule keeps its accuracy. A step, a rectangle's two edges and an exponential
        are such pieces; a Gaussian is one piece from 0, cut at t.

        Parameters
        ----------
        t : float
            The time, in s.

        Returns
        -------
        list of tuple of (float, callable)
            (a, F): the delay in s and F, which takes an array of complex s (1/s) and returns e^{s(t - a)} K(s) in J,
            without overflow where it is finite. Pieces that begin at or after t are left out.
        """
        return self._pieces(float(t))

    def changing(self, t: float) -> bool:
        """Whether the power still changes smoothly at t, so that cutting it there leaves a kink.

        The inverse Laplace transform at such a time converges only as 1/N in its nodes (laplace.py).

        Parameters
        ----------
        t : float
            The time, in s.

        Returns
        -------
        bool
            True inside a Gaussian pulse (power above GAUSSIAN_RELEVANT of its peak), False otherwise.
        """
        return self._changing(float(t))

    def shifted(self, delay: float) -> Pulse:
        """The same pulse later.

        Parameters
        ----------
        delay : float
            How much later, in s.

        Returns
        -------
        Pulse
            A pulse of the same kind, `delay` seconds later.
        """
        return self._shifted(float(delay))

    # The hooks of a shape. t is a float array for `_at` and `_absorbed`, a row (1, n) against the column of rates
    # lam (m, 1) for `_response`, and one float for `_pieces` and `_changing`.

    def _end(self) -> float:
        """`end`."""
        raise NotImplementedError

    def _breaks(self) -> list[float]:
        """`breaks`, in any order, negative ones too."""
        raise NotImplementedError

    def _at(self, t: NDArray[np.floating]) -> NDArray[np.floating]:
        """`at`."""
        raise NotImplementedError

    def _absorbed(self, t: NDArray[np.floating]) -> NDArray[np.floating]:
        """`absorbed`."""
        raise NotImplementedError

    def _response(self, lam: NDArray[np.floating], t: NDArray[np.floating]) -> NDArray[np.floating]:
        """`response`, shape (m, n)."""
        raise NotImplementedError

    def _pieces(self, t: float) -> list[tuple[float, Callable]]:
        """`pieces`."""
        raise NotImplementedError

    def _changing(self, t: float) -> bool:
        """`changing`: False unless the shape is smooth (a Gaussian)."""
        return False

    def _shifted(self, delay: float) -> Pulse:
        """`shifted`."""
        raise NotImplementedError


@dataclass(frozen=True)
class Step(Pulse):
    """A power switched on at `start` and kept on.

    Parameters
    ----------
    power : float
        The absorbed power after `start`, in W.
    start : float, default 0
        When it is switched on, in s.
    """

    power: float
    start: float = 0.0

    def _end(self):
        return np.inf

    def _breaks(self):
        return [self.start]

    def _at(self, t):
        return np.where(t >= self.start, self.power, 0.0)

    def _absorbed(self, t):
        return self.power * np.maximum(t - self.start, 0.0)

    def _response(self, lam, t):
        return self.power * _relaxed(lam, t - self.start)

    def _pieces(self, t):
        if t <= self.start:  # not on yet
            return []
        return [(self.start, lambda s: self.power * np.exp(s * (t - self.start)) / s)]

    def _shifted(self, delay):
        return dataclasses.replace(self, start=self.start + delay)


@dataclass(frozen=True)
class Rectangle(Pulse):
    """A constant power for a time `width` from `start`.

    Parameters
    ----------
    power : float
        The absorbed power during the pulse, in W.
    width : float
        Its length, in s.
    start : float, default 0
        When it starts, in s.

    Raises
    ------
    ValueError
        If `width` is not above 0.
    """

    power: float
    width: float
    start: float = 0.0

    def __post_init__(self) -> None:
        _positive(width=self.width)

    def _steps(self):
        return Step(self.power, self.start), Step(self.power, self.start + self.width)

    def _end(self):
        return self.start + self.width

    def _breaks(self):
        return [self.start, self.start + self.width]

    def _at(self, t):
        on, off = self._steps()
        return on._at(t) - off._at(t)

    def _absorbed(self, t):
        on, off = self._steps()
        return on._absorbed(t) - off._absorbed(t)

    def _response(self, lam, t):
        on, off = self._steps()
        return on._response(lam, t) - off._response(lam, t)

    def _pieces(self, t):
        on, off = self._steps()
        return on._pieces(t) + [(a, lambda s, f=f: -f(s)) for a, f in off._pieces(t)]

    def _shifted(self, delay):
        return dataclasses.replace(self, start=self.start + delay)


@dataclass(frozen=True)
class Gaussian(Pulse):
    """A Gaussian pulse in time: P(t) = E / (σ √(2π)) e^{-(t - t₀)² / 2σ²} for t ≥ 0.

    Parameters
    ----------
    energy : float
        The energy E of the whole pulse, in J (absorbed in full when it is not cut at t = 0).
    fwhm : float
        Its full width at half maximum, in s (σ = fwhm / 2√(2 ln 2)).
    center : float
        The time t₀ of its peak, in s: at least about 5σ, or the pulse is cut at t = 0.

    Raises
    ------
    ValueError
        If `fwhm` is not above 0.
    """

    energy: float
    fwhm: float
    center: float

    def __post_init__(self) -> None:
        _positive(fwhm=self.fwhm)

    @property
    def sigma(self) -> float:
        """The standard deviation σ, in s."""
        return self.fwhm / FWHM_PER_SIGMA

    def _end(self):
        return self.center + GAUSSIAN_END * self.sigma

    def _breaks(self):
        return [self.center + k * self.sigma for k in GAUSSIAN_BREAKS]

    def _at(self, t):
        sigma = self.sigma
        shape = np.exp(-((t - self.center) ** 2) / (2 * sigma**2)) / (sigma * np.sqrt(2 * np.pi))
        return np.where(t >= 0, self.energy * shape, 0.0)

    def _absorbed(self, t):
        t, sigma = np.maximum(t, 0.0), self.sigma
        return self.energy * (special.ndtr((t - self.center) / sigma) - special.ndtr(-self.center / sigma))

    def _tail(self, lam, u):
        """∫_{-∞}^{u} G(v) e^{-λ (u - v)} dv for the unit Gaussian G of width σ centred at 0, without overflow."""
        sigma = self.sigma
        lam, u = np.broadcast_arrays(lam, u)
        a = (lam * sigma**2 - u) / (sigma * np.sqrt(2))
        out = np.empty(a.shape)
        pos = a > 0  # erfc(a) = erfcx(a) e^{-a²}, and the exponents combine to -u²/2σ²
        out[pos] = 0.5 * special.erfcx(a[pos]) * np.exp(-(u[pos] ** 2) / (2 * sigma**2))
        neg = ~pos  # here λσ² ≤ u, so -λu + λ²σ²/2 ≤ 0
        out[neg] = 0.5 * np.exp(-lam[neg] * u[neg] + lam[neg] ** 2 * sigma**2 / 2) * special.erfc(a[neg])
        return out

    def _response(self, lam, t):
        before = np.full_like(t, -self.center)  # the part before t = 0, which is cut off
        g = self._tail(lam, t - self.center) - np.exp(-lam * np.maximum(t, 0.0)) * self._tail(lam, before)
        return np.where(t > 0, self.energy * g, 0.0)

    def _pieces(self, t):
        if t <= 0:
            return []
        return [(0.0, lambda s: self._cut(s, t))]

    def _cut(self, s, t):
        # ∫₀ᵗ P(t') e^{s(t - t')} dt' = (E/2) e^{X} [erfc(z₀) - erfc(z_t)], X = s(t - t₀) + s²σ²/2,
        # z_a = (sσ² + a - t₀) / (σ√2); with erfc(z) = erfcx(z) e^{-z²} the exponents X - z_a² are
        # st - t₀²/2σ² (a = 0) and -(t - t₀)²/2σ² (a = t), and every term stays below about e^{Re(s) t}.
        sigma, c = self.sigma, self.center
        root2 = sigma * np.sqrt(2)
        z0, zt = (s * sigma**2 - c) / root2, (s * sigma**2 + t - c) / root2
        e0, et = np.exp(s * t - c**2 / (2 * sigma**2)), np.exp(-((t - c) ** 2) / (2 * sigma**2))
        right0, right_t = z0.real >= 0, zt.real >= 0  # Re z_t > Re z₀
        out = np.empty(s.shape, dtype=complex)
        both = right0  # erfcx of both
        out[both] = special.erfcx(z0[both]) * e0[both] - special.erfcx(zt[both]) * et
        neither = ~right_t  # erfc(z) = 2 - erfcx(-z) e^{-z²} for both: the 2 e^{X} cancel
        out[neither] = -special.erfcx(-z0[neither]) * e0[neither] + special.erfcx(-zt[neither]) * et
        split = ~right0 & right_t
        whole = np.exp(s[split] * (t - c) + s[split] ** 2 * sigma**2 / 2)
        out[split] = 2 * whole - special.erfcx(-z0[split]) * e0[split] - special.erfcx(zt[split]) * et
        return 0.5 * self.energy * out

    def _changing(self, t):
        return t > 0 and np.exp(-((t - self.center) ** 2) / (2 * self.sigma**2)) > GAUSSIAN_RELEVANT

    def _shifted(self, delay):
        return dataclasses.replace(self, center=self.center + delay)


@dataclass(frozen=True)
class Exponential(Pulse):
    """A power that rises at once and decays: P(t) = (E / τ) e^{-(t - t₀)/τ} after t₀.

    The heating of a metal's lattice by its hot electrons (Baffou & Rigneault 2011, Eq. 43: τ ≈ 1.7 ps for gold).

    Parameters
    ----------
    energy : float
        The energy E absorbed, in J.
    tau : float
        The decay time τ, in s.
    start : float, default 0
        When it starts, t₀, in s.

    Raises
    ------
    ValueError
        If `tau` is not above 0.
    """

    energy: float
    tau: float
    start: float = 0.0

    def __post_init__(self) -> None:
        _positive(tau=self.tau)

    def _end(self):
        return self.start + EXPONENTIAL_END * self.tau

    def _breaks(self):
        return [self.start]

    def _at(self, t):
        u = t - self.start
        return np.where(u >= 0, self.energy / self.tau * np.exp(-np.maximum(u, 0.0) / self.tau), 0.0)

    def _absorbed(self, t):
        return -self.energy * np.expm1(-np.maximum(t - self.start, 0.0) / self.tau)

    def _response(self, lam, t):
        lam, u = np.broadcast_arrays(lam, np.maximum(t - self.start, 0.0))
        rate = 1 / self.tau
        delta = rate - lam
        low = np.minimum(lam, rate)
        # e^{-λu} - e^{-u/τ} = -sign(δ) e^{-min(λ, 1/τ) u} expm1(-|δ| u), over τδ; at δ = 0, (u/τ) e^{-u/τ}
        with np.errstate(divide="ignore", invalid="ignore"):
            g = -np.sign(delta) * np.exp(-low * u) * np.expm1(-np.abs(delta) * u) / (self.tau * delta)
        equal = np.abs(delta) * u < 1e-9
        g[equal] = (u[equal] / self.tau) * np.exp(-u[equal] * rate)
        return self.energy * g

    def _pieces(self, t):
        if t <= self.start:
            return []
        return [(self.start, lambda s: self.energy * np.exp(s * (t - self.start)) / (1 + s * self.tau))]

    def _shifted(self, delay):
        return dataclasses.replace(self, start=self.start + delay)


@dataclass(frozen=True)
class Train(Pulse):
    """`count` copies of a pulse, one every 1/`rate` seconds, the first as given.

    For the steady state of an endless train, see ``ReducedThermal.periodic_at``.

    Parameters
    ----------
    pulse : Pulse
        One pulse.
    rate : float
        The repetition rate, in Hz.
    count : int
        How many pulses, at least 1.

    Raises
    ------
    ValueError
        If `rate` is not above 0 or `count` is not a whole number of at least 1.
    """

    pulse: Pulse
    rate: float
    count: int

    def __post_init__(self) -> None:
        _positive(rate=self.rate)
        if self.count != int(self.count) or self.count < 1:
            raise ValueError(f"A train has a whole number of pulses, at least 1, not {self.count!r}.")

    @property
    def copies(self) -> list[Pulse]:
        """The pulses of the train, one Pulse each."""
        return [self.pulse.shifted(m / self.rate) for m in range(self.count)]

    def _end(self):
        return self.copies[-1].end

    def _breaks(self):
        return [t for p in self.copies for t in p._breaks()]

    def _at(self, t):
        return sum(p._at(t) for p in self.copies)

    def _absorbed(self, t):
        return sum(p._absorbed(t) for p in self.copies)

    def _response(self, lam, t):
        return sum(p._response(lam, t) for p in self.copies)

    def _pieces(self, t):
        return [piece for p in self.copies for piece in p._pieces(t)]

    def _changing(self, t):
        return any(p._changing(t) for p in self.copies)

    def _shifted(self, delay):
        return dataclasses.replace(self, pulse=self.pulse.shifted(delay))
