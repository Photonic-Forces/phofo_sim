r"""Thermal constants that follow their curve: k, ρ c_p, α and dn/dT at the local temperature of the solution.

A material whose ThermalConstants has a curve (Silicon: silicon_thermal at any T, from the measurements) changes
its constants where the structure heats up. For the temperature rise ΔT(r) above the bath T₀ the heat equation
becomes nonlinear,

.. math::

    -\nabla \cdot \left( k(T_0 + \Delta T) \, \nabla \Delta T \right) = q,

which ``thermal.heat`` solves by Newton's method at a given absorbed power, and the strain and the index change are
the integrals along the curve:

.. math::

    \varepsilon_\mathrm{th}(r) &= \int_{T_0}^{T_0 + \Delta T} \alpha(T') \, dT' \; I
        \qquad \text{thermal strain (not } \alpha(T_0) \, \Delta T \text{)} \\
    \Delta n(r) &= \int_{T_0}^{T_0 + \Delta T} \frac{dn}{dT}(T') \, dT'
        \qquad \text{index change}

A small signal on top of the heated state (the photothermal force at Ω) sees the linearized equation around it,

.. math::

    -i \Omega \, \rho c_p(T) \, \delta T
    - \nabla \cdot \left( k(T) \, \nabla \delta T + k'(T) \, \delta T \, \nabla \Delta T \right) = \delta q,

with α(T) and dn/dT(T) at the local T. That is what ``thermal.respond(..., around=heating)`` solves.

How: each curve is sampled at `SAMPLES` temperatures between `low` and `high` and made into piecewise-linear
NGSolve BSplines of the absolute temperature (exact at the samples; between them off by (ΔT_s)² k''/8, with ΔT_s
the spacing); the integrals ε_th and Δn are the trapezoid sums of the same samples, so the derivative of ε_th is the
sampled α. A solution that leaves the sampled range is resampled over a wider one (``ThermalState.cover``), no
further than the temperatures the material's curve can be called at (``ThermalConstants.limits``: for Silicon the
range of the conductivity data). Where forms are assembled again and again at a moving state (the Newton of
``thermal.heat`` and of ``thermal.transient``), `AtPoints` holds the same pieces as values at the quadrature points
instead, looked up once per state.
"""

from __future__ import annotations

import warnings
from functools import cached_property
from typing import TYPE_CHECKING

import numpy as np
from ngsolve import VOL, BilinearForm, BSpline, GridFunction, LinearForm, TaskManager, dx
from ngsolve.comp import IntegrationRuleSpace
from scipy import sparse

from ...messages import warn
from ..problem import quadrature_rule
from .parts import Parts

if TYPE_CHECKING:
    from collections.abc import Iterable

    from ngsolve import CoefficientFunction
    from numpy.typing import ArrayLike, NDArray

    from ...materials import Material
    from ...model import Model

SAMPLES = 801
"""Temperatures sampled along a curve."""


def spline(
    temperatures: Iterable[float], values: Iterable[float], slope_below: float = 0.0, slope_above: float | None = None
) -> BSpline:
    """A piecewise-linear NGSolve BSpline through (temperatures, values): callable on a coefficient function.

    Above the last sample it goes on along its last piece (as an NGSolve BSpline does), or with `slope_above` for as
    far as the samples span. Below the first it goes on with `slope_below` for as far as the samples span: an NGSolve
    BSpline is 0 before its first knot, and a temperature of a high-order field that dips below the sampled range
    between the vertices (where ``ThermalState.range`` does not look) would otherwise see k = ρc_p = 0 there.

    Parameters
    ----------
    temperatures : iterable of float
        The temperatures of the samples, increasing.
    values : iterable of float
        The value at each temperature.
    slope_below : float, default 0
        The slope below the first sample: 0 for a constant (k, ρc_p, α, dn/dT), the first constant for its integral
        (∫ ρc_p dT, ∫ α dT, ∫ dn/dT dT), so that the two stay each other's derivative there.
    slope_above : float, optional
        The slope above the last sample, likewise (the last constant for an integral); None: along the last piece.

    Returns
    -------
    ngsolve.BSpline
        The spline, exact at the samples and linear between them.
    """
    t = [float(x) for x in temperatures]
    v = [float(x) for x in values]
    span = t[-1] - t[0]
    t, v = [t[0] - span] + t, [v[0] - slope_below * span] + v
    if slope_above is not None:
        t, v = t + [t[-1] + span], v + [v[-1] + slope_above * span]
    return BSpline(2, [t[0]] + t + [t[-1]], v)


class ThermalCurve:
    """The thermal constants of one material between two temperatures, as functions of the absolute temperature.

    Each constant is an NGSolve BSpline of the absolute temperature (K), sampled between `low` and `high`.

    Parameters
    ----------
    material : Material
        The material, with thermal constants (``material.thermal``).
    low : float
        The lowest temperature sampled, in K; raised to the lower limit of the material's curve
        (``ThermalConstants.limits``) when below it.
    high : float
        The highest temperature sampled, in K; lowered to the upper limit of the curve when above it.
    samples : int, default 801
        The number of temperatures sampled (``SAMPLES``).

    Attributes
    ----------
    base : float
        The bath temperature, in K: the temperature of the material's thermal constants.
    k : ngsolve.BSpline
        The conductivity k.
    dk : ngsolve.BSpline
        The derivative of k.
    rho_cp : ngsolve.BSpline
        The heat capacity ρ c_p in J/(m³ K).
    dn_dT : ngsolve.BSpline
        The thermo-optic coefficient dn/dT.
    index : ngsolve.BSpline
        The integral ∫ dn/dT dT from the bath temperature `base`.
    enthalpy : ngsolve.BSpline
        The heat ∫ ρ c_p dT from the bath temperature `base`, in J/m³: what ``thermal.transient`` steps.

    Warns
    -----
    SimulationWarning
        If the material's constants warned while the curve was sampled: the first of those warnings, and how many
        there were.
    """

    def __init__(self, material: Material, low: float, high: float, samples: int = SAMPLES) -> None:
        thermal = material.thermal
        if thermal.limits is not None:  # the margins around a solution may leave the curve's data: stop there
            low, high = max(low, thermal.limits[0]), min(high, thermal.limits[1])
        # Up to the end of the data, the constants are held there beyond it (as below the samples), not extrapolated
        self.held_above = thermal.limits is not None and high >= thermal.limits[1]
        self.material, self.base, self.low, self.high = material, float(thermal.temperature), float(low), float(high)
        # Sampled at offsets from the bath, equally spaced: `lookup` works in the rise, and ∫ ρc_p dT is 0 at offset 0
        self.offsets = np.linspace(self.low - self.base, self.high - self.base, samples)
        temperatures = self.base + self.offsets
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            k, heat_capacity, alpha, dn, density = thermal.sample(temperatures)
        if caught:
            warn(
                f"The thermal curve of {material.name} between {low:.4g} and {high:.4g} K: "
                f"{str(caught[0].message)} ({len(caught)} warnings while sampling it)"
            )
        own = np.nan if material.density is None else material.density  # (a set without either does not get here)
        rho_cp = np.where(np.isnan(density), own, density) * heat_capacity
        self.temperatures, self.k_values, self.rho_cp_values = temperatures, k, rho_cp
        self._alpha_given = alpha  # NaN where the curve gives none
        self._pieces = None  # for lookup

        from_base, last = self._from_base, self._last
        held = 0.0 if self.held_above else None
        self.k = spline(temperatures, k, slope_above=held)
        self.dk = self.k.Differentiate()
        self.rho_cp = spline(temperatures, rho_cp, slope_above=held)
        self.dn_dT = spline(temperatures, dn, slope_above=held)
        self.index = spline(temperatures, from_base(dn), slope_below=dn[0], slope_above=last(dn))
        self.enthalpy_values = from_base(rho_cp)
        self.enthalpy = spline(temperatures, self.enthalpy_values, slope_below=rho_cp[0], slope_above=last(rho_cp))

    def _from_base(self, rate: NDArray[np.floating]) -> NDArray[np.floating]:
        """The integral of a sampled constant over the temperature, from the bath (trapezoid sums)."""
        integral = np.concatenate([[0.0], np.cumsum((rate[1:] + rate[:-1]) / 2 * np.diff(self.offsets))])
        return integral - np.interp(0.0, self.offsets, integral)

    def _last(self, rate: NDArray[np.floating]) -> float | None:
        """The slope of an integral above the samples: the constant held there, or None (along the last piece)."""
        return rate[-1] if self.held_above else None

    # The expansion is made when it is first asked for: a heat problem does not need it, and it may not be known.

    @cached_property
    def alpha_values(self) -> NDArray[np.floating]:
        """α at the samples: the curve's, or where it gives none, the material's α(T).

        Raises
        ------
        ValueError
            If the material has neither (``Material.heating_expansion``).
        NotImplementedError
            If its α(T) depends on the direction.
        """
        if not np.any(np.isnan(self._alpha_given)):
            return self._alpha_given
        if self.material.thermal_expansion is None:
            self.material.heating_expansion()  # raises, and says what to give
        values = np.asarray(self.material.thermal_expansion(self.temperatures), dtype=float)
        if values.shape != self.temperatures.shape:
            raise NotImplementedError(
                f"{self.material.name} follows a curve in temperature and its α(T) depends on the direction; the "
                "strain along a curve is isotropic. Give ThermalConstants without a curve."
            )
        return values

    @cached_property
    def alpha(self) -> BSpline:
        """The expansion α."""
        return spline(self.temperatures, self.alpha_values, slope_above=0.0 if self.held_above else None)

    @cached_property
    def dalpha(self) -> BSpline:
        """The derivative of α."""
        return self.alpha.Differentiate()

    @cached_property
    def strain(self) -> BSpline:
        """The integral ∫ α dT from the bath temperature `base`."""
        alpha = self.alpha_values
        return spline(self.temperatures, self._from_base(alpha), slope_below=alpha[0], slope_above=self._last(alpha))

    def lookup(self, rise: ArrayLike, heat_capacity: bool = True) -> tuple[NDArray[np.floating] | None, ...]:
        """The conductivity, its slope, ρc_p and ∫ ρc_p dT at many rises above the bath at once, from the splines.

        The samples are equally spaced, so each rise's piece is found by arithmetic, and each value is the piece's
        start plus its slope times the rise past it: the same values as the splines to round-off, for many points in
        one pass of numpy. In the rise ΔT, not the absolute temperature: in T₀ + ΔT a rise of 1e-6 K at 30 K keeps
        only 1e-9 of its digits, and ∫ ρc_p dT with it, which stalled ``thermal.transient``'s Newton at the start of
        a weak heating (11 December 2026).

        Parameters
        ----------
        rise : array_like of float
            Rises ΔT above the bath temperature `base`, in K.
        heat_capacity : bool, default True
            Also ρc_p (False: None in its place, for a caller that needs it less often).

        Returns
        -------
        k : ndarray of float
            The conductivity, the shape of `rise`.
        dk : ndarray of float
            Its derivative in T.
        rho_cp : ndarray of float or None
            The volumetric heat capacity; None if `heat_capacity` is False.
        enthalpy : ndarray of float
            The heat from the bath, ∫ ρc_p dT.
        """
        o, at = self.offsets, np.asarray(rise, dtype=float)
        if self._pieces is None:  # start and slope of each piece, for k, ρc_p and H
            values = (self.k_values, self.rho_cp_values, self.enthalpy_values)
            self._pieces = [(v[:-1], np.diff(v) / np.diff(o)) for v in values]
        piece = ((at - o[0]) * (1 / (o[1] - o[0]))).astype(np.intp)
        np.clip(piece, 0, len(o) - 2, out=piece)  # beyond the samples the first and last pieces go on
        past = at - o.take(piece)
        (k0, ks), (r0, rs), (h0, hs) = self._pieces
        dk = ks.take(piece)
        k, heat = k0.take(piece) + past * dk, h0.take(piece) + past * hs.take(piece)
        rho_cp = r0.take(piece) + past * rs.take(piece) if heat_capacity else None
        below = at < o[0]
        if np.any(below):  # constants below the samples, the heat along them; nothing below as far again
            k[below], dk[below] = self.k_values[0], 0.0
            heat[below] = self.enthalpy_values[0] + self.rho_cp_values[0] * (at[below] - o[0])
            if rho_cp is not None:
                rho_cp[below] = self.rho_cp_values[0]
            gone = at < o[0] - (o[-1] - o[0])
            for values in (k, dk, heat, rho_cp):
                if values is not None:
                    values[gone] = 0.0
        above = at > o[-1]
        if self.held_above and np.any(above):  # beyond the end of the data: held there, as the splines
            k[above], dk[above] = self.k_values[-1], 0.0
            heat[above] = self.enthalpy_values[-1] + self.rho_cp_values[-1] * (at[above] - o[-1])
            if rho_cp is not None:
                rho_cp[above] = self.rho_cp_values[-1]
            gone = at > o[-1] + (o[-1] - o[0])
            for values in (k, dk, heat, rho_cp):
                if values is not None:
                    values[gone] = 0.0
        return k, dk, rho_cp, heat

    def covers(self, lowest: float, highest: float) -> bool:
        """Whether a range of temperatures is inside the sampled range, and sampled finely enough.

        Parameters
        ----------
        lowest : float
            The lowest absolute temperature of the range, in K.
        highest : float
            The highest absolute temperature of the range, in K.

        Returns
        -------
        bool
            True if [lowest, highest] is inside the sampled range, and the sampling is not much coarser than that
            range needs (the sampled range at most 20 times the span of the solution).
        """
        fine = self.high - self.low <= 20 * max(highest - lowest, 0.05)
        return self.low <= lowest and highest <= self.high and fine


class ThermalState:
    """A temperature rise ΔT and the curves of the materials that follow one.

    What ``forms(..., state=...)`` linearizes around, and what release and the photothermal force read.

    Parameters
    ----------
    model : Model
        The meshed structure.
    regions : iterable of str
        The thermal regions.
    rise : ngsolve.GridFunction
        The temperature rise ΔT (K): a real GridFunction on the thermal regions, of ``parts.space(...,
        complex=False)``.
    parts : Parts, optional
        The parts of the thermal regions between interfaces (physics/thermal/parts.py). Default: one part.

    Attributes
    ----------
    field : ngsolve.GridFunction
        The GridFunction of the rise: its DOF vector.
    rise : ngsolve.GridFunction or ngsolve.CoefficientFunction
        The rise ΔT as one coefficient function (``Parts.scalar``): `field` itself without interfaces.
    parts : Parts
        The parts.
    curves : dict of str to ThermalCurve
        ``{region: ThermalCurve}`` for the regions whose material follows a curve.
    """

    def __init__(self, model: Model, regions: Iterable[str], rise: GridFunction, parts: Parts | None = None) -> None:
        self.model, self.regions, self.field, self.curves = model, list(regions), rise, {}
        self._vertices: dict[str, NDArray[np.intp]] = {}
        self._beyond: set[str] = set()  # the regions warned of as beyond their data
        self.parts = parts if parts is not None else Parts(model.mesh, self.regions)
        self.rise = self.parts.scalar(rise)
        self.cover()

    def on(self, region: str) -> GridFunction:
        """The rise in a thermal region: `field`, or its part's component (for its gradient).

        Parameters
        ----------
        region : str
            A thermal region.

        Returns
        -------
        ngsolve.GridFunction
            The rise there, in K.
        """
        return self.parts.on(self.field, region)

    def range(self, region: str | None = None) -> tuple[float, float]:
        """The range of ΔT at the vertices of the mesh, or of one region's elements, with 0 (the bath) in it.

        A region's curve needs only its own range: a warm block's start (``thermal.transient(..., initial=...)``)
        undershoots in the oil around it by hundreds of K, below the silicon's data, for longer than in the silicon.

        Parameters
        ----------
        region : str, optional
            A thermal region; default all.

        Returns
        -------
        lowest : float
            The lowest ΔT (K), at most 0.
        highest : float
            The highest ΔT (K), at least 0.
        """
        if region is None:
            indices = self.parts.vertices(self.field.space)
        else:
            if region not in self._vertices:
                numbers = {
                    v.nr for element in self.model.mesh.Elements(VOL) if element.mat == region for v in element.vertices
                }
                numbers = np.array(sorted(numbers), dtype=np.intp)
                if not self.parts.single:
                    numbers = numbers + self.field.space.Range(self.parts.part(region)).start
                self._vertices[region] = numbers
            indices = self._vertices[region]
        values = self.field.vec.FV().NumPy()[indices]
        return float(min(values.min(), 0.0)), float(max(values.max(), 0.0))

    def bounds(self, region: str) -> tuple[float, float]:
        """The absolute temperatures a region's curve can be sampled between: its data, and never below 1 K.

        Parameters
        ----------
        region : str
            A region whose material follows a curve.

        Returns
        -------
        floor : float
            In K.
        ceiling : float
            In K; infinite for a curve without limits.
        """
        limits = self.model.materials[region].thermal.limits
        return (max(limits[0], 1.0), limits[1]) if limits is not None else (1.0, np.inf)

    def clipped(self, region: str) -> tuple[float, float]:
        """A region's range of absolute temperature, clipped to `bounds`: what its curve has to cover.

        Beyond the bounds the constants are held at them (`ThermalCurve`), so sampling cannot follow the rise there.
        Clipping keeps a rise that rings past them from asking for the curve to be sampled again at every stage.

        Parameters
        ----------
        region : str
            A region whose material follows a curve.

        Returns
        -------
        lowest : float
            In K.
        highest : float
            In K.
        """
        lowest, highest = self.range(region)
        base = self.model.materials[region].thermal.temperature
        floor, ceiling = self.bounds(region)
        return min(max(base + lowest, floor), ceiling), max(min(base + highest, ceiling), floor)

    def _check_bounds(self, region: str) -> None:
        """Warn once if a region's rise goes beyond its curve's data (held there); raise if its mean does."""
        lowest, highest = self.range(region)
        material = self.model.materials[region]
        base, (floor, ceiling) = material.thermal.temperature, self.bounds(region)
        if floor <= base + lowest and base + highest <= ceiling:
            return
        values = self.field.vec.FV().NumPy()[self._vertices[region]]
        mean = base + float(values.mean())
        if not np.isfinite(mean):
            raise FloatingPointError(
                f"The temperature of {region!r} is not finite (NaN or infinity): the solve before this broke down."
            )
        if not floor <= mean <= ceiling:
            raise ValueError(
                f"The temperature of {region!r} is between {base + lowest:.4g} and {base + highest:.4g} K, its mean "
                f"{mean:.4g} K, outside the thermal curve of {material.name}: its data cover {floor:g}-{ceiling:g} K."
            )
        if region not in self._beyond:
            self._beyond.add(region)
            outside = float(np.mean((base + values < floor) | (base + values > ceiling)))
            warn(
                f"The temperature of {region!r} reaches {base + lowest:.4g}-{base + highest:.4g} K at {outside:.1%} of "
                f"its vertices, beyond the thermal curve of {material.name} ({floor:g}-{ceiling:g} K); its constants "
                "are held at the data's ends there (its mean stays inside). A start projected at a jump undershoots "
                'so: thermal.transient(..., start="bounded") does not.'
            )

    def cover(self) -> bool:
        """Sample the curves (again) wide enough for the present rise, with room to grow.

        Each region over its own range: up to T₀ + span, span twice the largest ``|ΔT|`` there and at least 1 K, and
        down to T₀ - span/8 + 2 min(ΔT, 0) (never below 1 K absolute), both no further than the limits of the
        material's curve.

        Where the rise goes beyond a curve's data (``ThermalConstants.limits``, and 1 K), the constants are held at
        the data's ends there, with a warning once per region: a start projected at a jump rings so for a while.

        Returns
        -------
        bool
            True if any curve was resampled.

        Raises
        ------
        ValueError
            If the mean rise of a region is outside the limits of its material's curve.
        FloatingPointError
            If the rise of a region is not finite.

        Warns
        -----
        SimulationWarning
            If the rise of a region goes beyond its curve's data, its mean inside (once per region).
        """
        changed = False
        for region in self.regions:
            material = self.model.materials[region]
            if not (material.thermal is not None and material.thermal.follows_curve):
                continue
            lowest, highest = self.range(region)
            self._check_bounds(region)
            base = material.thermal.temperature
            curve = self.curves.get(region)
            if curve is not None and curve.covers(*self.clipped(region)):
                continue
            span = max(2 * max(abs(lowest), abs(highest)), 1.0)
            self.curves[region] = ThermalCurve(material, max(base - span / 8 + 2 * lowest, 1.0), base + span)
            changed = True
        return changed

    def fit(self) -> None:
        """Sample the curves again over just the present range of ΔT: the finest sampling once the solution is known.

        Each region over its own range, with a margin of a quarter of it on each side (at least 0.1 K; never below 1
        K absolute, and no further than the limits of the material's curve).
        """
        for region in list(self.curves):
            lowest, highest = self.range(region)
            margin = max((highest - lowest) / 4, 0.1)
            material = self.model.materials[region]
            base = material.thermal.temperature
            self.curves[region] = ThermalCurve(material, max(base + lowest - margin, 1.0), base + highest + margin)

    def absolute(self, region: str) -> CoefficientFunction:
        """T₀ + ΔT in a region that follows a curve (a coefficient function in K).

        Parameters
        ----------
        region : str
            A region whose material follows a curve.

        Returns
        -------
        ngsolve.CoefficientFunction
            The absolute temperature, in K.
        """
        return self.curves[region].base + self.rise

    def follows(self, region: str) -> bool:
        """Whether the material of a region follows a curve.

        Parameters
        ----------
        region : str
            A region name.

        Returns
        -------
        bool
            True if the region has a ThermalCurve in `curves`.
        """
        return region in self.curves

    def _along(
        self, region: str, spline: str, constant: float | CoefficientFunction | None
    ) -> CoefficientFunction | float | None:
        """A constant at the local temperature: the curve's spline of that name where the region follows a curve,
        `constant` (the value at the bath) where it does not."""
        return getattr(self.curves[region], spline)(self.absolute(region)) if self.follows(region) else constant

    def enthalpy(self, region: str) -> CoefficientFunction:
        """The heat ∫ ρ c_p dT from the bath to the local temperature, in J/m³.

        Parameters
        ----------
        region : str
            A thermal region.

        Returns
        -------
        ngsolve.CoefficientFunction
            Along the curve where the region follows one; ρ c_p ΔT where it does not.
        """
        if self.follows(region):
            return self.curves[region].enthalpy(self.absolute(region))
        return self.model.materials[region].volumetric_heat_capacity * self.rise

    def conductivity(self, region: str) -> CoefficientFunction | float:
        """The conductivity k (W/(m K)) at the local temperature.

        Parameters
        ----------
        region : str
            A thermal region.

        Returns
        -------
        ngsolve.CoefficientFunction or float
            The curve's k at the local temperature where the region follows a curve, the value at the bath where it
            does not.
        """
        return self._along(region, "k", self.model.materials[region].thermal.conductivity)

    def heat_capacity(self, region: str) -> CoefficientFunction | float:
        """The heat capacity ρ c_p (J/(m³ K)) at the local temperature.

        Parameters
        ----------
        region : str
            A thermal region.

        Returns
        -------
        ngsolve.CoefficientFunction or float
            The curve's ρ c_p at the local temperature where the region follows a curve, the value at the bath where
            it does not.
        """
        return self._along(region, "rho_cp", self.model.materials[region].volumetric_heat_capacity)

    def _isotropic(self, region: str) -> float:
        """α of a material without a curve, as one number (``Material.heating_expansion``)."""
        material = self.model.materials[region]
        alpha = material.heating_expansion()
        if np.any(alpha != alpha[0] * np.array([1, 1, 1, 0, 0, 0])):
            raise NotImplementedError(
                f"The expansion of {material.name} depends on the direction: take Material.heating_expansion()."
            )
        return float(alpha[0])

    def expansion(self, region: str) -> CoefficientFunction | float:
        """The expansion α (1/K) at the local temperature: the small-signal expansion.

        Parameters
        ----------
        region : str
            A thermal region.

        Returns
        -------
        ngsolve.CoefficientFunction or float
            The curve's α at the local temperature where the region follows a curve, the value at the bath where it
            does not.
        """
        return self.curves[region].alpha(self.absolute(region)) if self.follows(region) else self._isotropic(region)

    def thermal_strain(self, region: str) -> CoefficientFunction:
        """The strain of the heating: ∫ α dT from the bath to the local temperature (α ΔT without a curve).

        Parameters
        ----------
        region : str
            A thermal region.

        Returns
        -------
        ngsolve.CoefficientFunction
            The thermal strain.
        """
        if self.follows(region):
            return self.curves[region].strain(self.absolute(region))
        return self._isotropic(region) * self.rise

    def dn_dT(self, region: str) -> CoefficientFunction | float:
        """The thermo-optic coefficient dn/dT (1/K) at the local temperature.

        Parameters
        ----------
        region : str
            A thermal region.

        Returns
        -------
        ngsolve.CoefficientFunction or float
            The curve's dn/dT at the local temperature where the region follows a curve, the value at the bath where
            it does not.
        """
        return self._along(region, "dn_dT", self.model.materials[region].thermal.dn_dT)

    def index_change(self, region: str) -> CoefficientFunction:
        """The index change Δn = ∫ dn/dT dT from the bath to the local temperature (dn/dT ΔT without a curve).

        Parameters
        ----------
        region : str
            A thermal region.

        Returns
        -------
        ngsolve.CoefficientFunction
            The index change Δn.
        """
        return self._along(region, "index", self.model.materials[region].thermal.dn_dT * self.rise)


class AtPoints:
    """The constants of a ThermalState at the quadrature points of the heat equation's forms, as stored values.

    An NGSolve BSpline in a form is evaluated at each quadrature point in each assembly: where the forms are
    assembled again and again at a moving state (Newton in ``thermal.heat`` and ``thermal.transient``) that is most
    of their cost. Here T is taken to the points of each region that follows a curve by a sparse matrix, and the
    curves are looked up there in numpy (``ThermalCurve.lookup``, the same pieces as the splines) once per state;
    the forms read GridFunctions of an IntegrationRuleSpace holding those values. The space of order o holds the
    points of the rule of order 2o: the rule of ``quadrature_rule`` at the even orders thermal.forms uses (at an odd
    order, the next even one). So a form made with `within` and these coefficients assembles to what the same form
    with the splines does, to round-off. `refresh` before assembling: it looks again only when the rise or the
    curves changed.

    Parameters
    ----------
    state : ThermalState
        The state: its curves and its rise, on a real H1 space.
    quadrature_order : int
        The order of the forms' rule (``ThermalProblem.quadrature_order``).

    Attributes
    ----------
    state : ThermalState
        The state.
    """

    def __init__(self, state: ThermalState, quadrature_order: int) -> None:
        self.state = state
        mesh, space = state.model.mesh, state.field.space
        self._within, self._points, self._last, self._curves = {}, {}, None, {}
        self._capacity = False
        for region in state.regions:
            where = mesh.Materials(region)
            if not state.follows(region):
                self._within[region] = dx(definedon=where, intrules=quadrature_rule(quadrature_order))
                continue
            points = IntegrationRuleSpace(mesh, order=(quadrature_order + 1) // 2, definedon=where)
            self._within[region] = dx(definedon=where, intrules=points.GetIntegrationRules())
            fields = tuple(GridFunction(points) for _ in range(4))  # k, k', ρc_p, H
            trial = state.parts.on(space.TrialFunction(), region)
            self._points[region] = (_interpolation(space, trial, points, self._within[region]), fields)

    def within(self, region: str):
        """The measure of a region, on the points the values are stored at: ``dx`` with its rule.

        Parameters
        ----------
        region : str
            A thermal region.

        Returns
        -------
        ngsolve.comp.DifferentialSymbol
            The region's dx.
        """
        return self._within[region]

    def _value(self, region: str, which: int, constant: CoefficientFunction | float | None):
        return self._points[region][1][which] if region in self._points else constant

    def conductivity(self, region: str) -> CoefficientFunction | float:
        """The conductivity k at the local temperature: stored where the region follows a curve, else the constant.

        Parameters
        ----------
        region : str
            A thermal region.

        Returns
        -------
        ngsolve.GridFunction or float
            The conductivity, in W/(m K).
        """
        return self._value(region, 0, self.state.model.materials[region].thermal.conductivity)

    def conductivity_slope(self, region: str) -> CoefficientFunction | None:
        """The slope dk/dT at the local temperature where the region follows a curve; None where it does not.

        Parameters
        ----------
        region : str
            A thermal region.

        Returns
        -------
        ngsolve.GridFunction or None
            The slope, in W/(m K²).
        """
        return self._value(region, 1, None)

    def heat_capacity(self, region: str) -> CoefficientFunction | float:
        """The heat capacity ρc_p at the local temperature (``refresh(heat_capacity=True)`` first), or the constant.

        Parameters
        ----------
        region : str
            A thermal region.

        Returns
        -------
        ngsolve.GridFunction or float
            The heat capacity, in J/(m³ K).
        """
        return self._value(region, 2, self.state.model.materials[region].volumetric_heat_capacity)

    def enthalpy(self, region: str) -> CoefficientFunction:
        """The heat ∫ ρc_p dT from the bath: stored where the region follows a curve, ρc_p ΔT where it does not.

        Parameters
        ----------
        region : str
            A thermal region.

        Returns
        -------
        ngsolve.CoefficientFunction
            In J/m³.
        """
        constant = self.state.model.materials[region].volumetric_heat_capacity
        return self._value(region, 3, None) if region in self._points else constant * self.state.rise

    def refresh(self, heat_capacity: bool = False) -> None:
        """The values at the points for the present rise and curves, if either changed since the last time.

        Parameters
        ----------
        heat_capacity : bool, default False
            Also ρc_p, which only C needs.
        """
        values = self.state.field.vec.FV().NumPy()
        moved = self._last is None or not np.array_equal(values, self._last)
        moved = moved or any(self._curves.get(r) is not self.state.curves[r] for r in self._points)
        if not moved and (self._capacity or not heat_capacity):
            return
        for region, (interpolation, fields) in self._points.items():
            curve = self.state.curves[region]
            looked = curve.lookup(interpolation @ values, heat_capacity=heat_capacity)
            for field, value in zip(fields, looked):
                if value is not None:
                    field.vec.FV().NumPy()[:] = value
            self._curves[region] = curve
        self._last, self._capacity = values.copy(), heat_capacity


def _interpolation(space, u, points, within):
    """The matrix from the coefficients of `space`, through its trial function `u` (the region's part of it), to the
    values at the quadrature points of `points`: its mixed mass matrix over the diagonal of its own. A product with
    it took a quarter of the time of ``GridFunction.Interpolate`` on the Hauer claw."""
    q = points.TestFunction()
    mixed = BilinearForm(trialspace=space, testspace=points)
    mixed += u * q * within
    weights = LinearForm(points)
    weights += q * within
    with TaskManager():
        mixed.Assemble()
        weights.Assemble()
    values, columns, rows = mixed.mat.CSR()
    matrix = sparse.csr_matrix(
        (np.array(values).real, np.array(columns), np.array(rows)), shape=(mixed.mat.height, mixed.mat.width)
    )
    return (sparse.diags(1 / weights.vec.FV().NumPy().real) @ matrix).tocsr()
