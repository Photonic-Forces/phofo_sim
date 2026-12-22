r"""Heat in time by adaptive stepping: ``thermal.transient``, for the problems the reduced model cannot take.

Where k and ρc_p follow their curves (curves.py: at 4 K both grow as T³), the heat equation is nonlinear. It is
stepped in the heat H(T) = ∫ ρc_p dT from the bath rather than in T,

.. math::

    \frac{d}{dt} \int H(T) \, v \, dV + \int k(T) \, \nabla T \cdot \nabla v \, dV = P(t) \int \hat q \, v \, dV,

so that the heat absorbed, stored and let out adds up whatever c_p does within a step. A linear problem (constants at
the bath) is the same equation with H = ρc_p T, and runs through the same stepper.

The stepper is ESDIRK3(2)4L[2]SA of Kennedy & Carpenter (NASA/TM-2016-219173, §5.1.1): four stages, the first
explicit, the other three implicit with one diagonal γ = 0.4358665215, third order, L-stable and stiffly accurate (the
last stage is the step), with an embedded second-order solution for the error. The coefficients are in ``TABLEAU``;
tests/test_thermal_time.py checks their order conditions and stability. Each implicit stage solves

.. math::

    F(X) + \gamma h \, K(X) X = F(T_n) + h \sum_{j<i} a_{ij} f_j + \gamma h P(t_n + c_i h) \, b,
    \qquad F(X) = \int H(X) v \, dV,

with the matrix C(X) + γh K_T(X), K_T with the k'(T) term (forms.py). The error of a step, h Σ (b_j - b̂_j) f_j in
heat, is turned into kelvin with the same matrix (the filter of Hairer & Wanner that keeps the estimate of a stiff
step bounded), and compared with `tolerance` times the largest ``|ΔT|`` of the step (or, while the rise is still
NEGLIGIBLE, times that floor: the time before a late pulse is not resolved); the next step is 0.9 (error)^(-1/3)
times this one, between 0.2 and 5 times, and kept as it is when it would grow by less than HOLD (its factorization is
then used again).

The matrices:

- **Linear**: C + γhK is real, symmetric and positive definite, factorized by ``linalg.ShiftedSolver`` as K - λC
  with λ = -1/(γh): PARDISO's analysis once, a numeric factorization for each new step size, none while h is held.
- **Nonlinear**: Newton per stage on the matrix at the present state, factorized in real numbers and kept from
  stage to stage and step to step while the Newton steps shrink by more than RENEW_ABOVE each (solve.py: a chord
  method) and the step size is held. Each stage starts from x_n + c_i h (x_n - x_{n-1}) / h_{n-1}, the slope of
  the last step (from the stage before it after a break). A step on a fresh matrix is halved while the residual
  grows. A stage that does not converge in MAX_NEWTON steps rejects the step; it is tried again a quarter as long.
  The curves are sampled for the present range at the start of each step, and within it only widened, when a stage
  leaves their range.

The steps land on the output times and on the pulse's breaks (``Pulse.breaks``: a step's start, a rectangle's
edges, around a Gaussian), and start again at `first_step` after a break, where the power may jump. A stage at the end
of a step takes the power just before it (P is continuous from the right).
"""

from __future__ import annotations

import time
from typing import TYPE_CHECKING

import numpy as np
from ngsolve import BilinearForm, GridFunction, Integrate, LinearForm, Parameter, TaskManager, dx, grad

from ...linalg import linear
from ...linalg.direct import factorize
from ...linalg.linear import ShiftedSolver
from ...linalg.operators import to_scipy
from ...messages import ShowsTable, Status, warn
from ..problem import quadrature_rule
from .curves import AtPoints, ThermalState
from .solve import RENEW_ABOVE, SYMMETRY, _backtracked, _contracts, _face_terms, _Fields, _largest, _problem

if TYPE_CHECKING:
    from collections.abc import Mapping, Sequence
    from typing import Any

    from numpy.typing import ArrayLike, NDArray

    from ...linalg.direct import Factorization
    from ...model import Model
    from .forms import ThermalProblem
    from .pulses import Pulse
    from .sources import HeatSource

GAMMA = 1767732205903 / 4055673282236
"""The diagonal of the implicit stages: the root of 6γ³ - 18γ² + 9γ - 1 that makes the method L-stable."""

TABLEAU = {
    "a": np.array(
        [
            [0.0, 0.0, 0.0, 0.0],
            [GAMMA, GAMMA, 0.0, 0.0],
            [2746238789719 / 10658868560708, -640167445237 / 6845629431997, GAMMA, 0.0],
            [
                1471266399579 / 7840856788654,
                -4482444167858 / 7529755066697,
                11266239266428 / 11593286722821,
                GAMMA,
            ],
        ]
    ),
    "b_embedded": np.array(
        [
            2756255671327 / 12835298489170,
            -10771552573575 / 22201958757719,
            9247589265047 / 10645013368117,
            2193209047091 / 5459859503100,
        ]
    ),
    "c": np.array([0.0, 2 * GAMMA, 3 / 5, 1.0]),
}
"""ESDIRK3(2)4L[2]SA (Kennedy & Carpenter 2016, §5.1.1): stage matrix ``a`` (its last row is b), the embedded
weights ``b_embedded`` and the stage times ``c``."""

TOLERANCE = 1e-4
"""The default error of a step, relative to the largest ``|ΔT|`` at its start or end."""

SAFETY, GROW, SHRINK, HOLD = 0.9, 5.0, 0.2, 1.2
"""The step controller: the next step is SAFETY (error)^(-1/3) times this one, within [SHRINK, GROW], and this one
again when that would be less than HOLD times it."""

MAX_NEWTON = 10
"""Newton steps per stage before the step is rejected."""

NEWTON_SHARE = 1e-1
"""A stage's Newton stops when its step is below this fraction of the error allowed for the step."""

FIRST_STEP = 1e-6
"""The first step, and the step after a break of the pulse, relative to the last output time."""

NEGLIGIBLE = 1e-6
"""A rise below this fraction of the mean rise that the heat absorbed by the last output time would give the whole
structure is not resolved further: the error of a step is then relative to that floor, not to the rise. Without it
the steps before a Gaussian centred 24σ after t = 0 resolved a rise of 1e-100 K to `tolerance`: 1,228 of 1,324 steps
on the heated bar."""


class Transient(_Fields, ShowsTable):
    """The temperature under a pulse, stepped in time: from ``thermal.transient``.

    Parameters
    ----------
    model : Model
        The meshed structure.
    source : HeatSource
        The heat source, normalized to 1 W.
    pulse : Pulse
        The absorbed power P(t).
    times : ndarray of float
        The output times, in s.
    problem : ThermalProblem
        The heat equation at the bath.
    values : ndarray of float, shape (DOF, len(times))
        The temperature rise in K at each output time, on all DOF.
    load : ndarray
        The load ∫ q̂ v of the source on all DOF.
    heat : ndarray of float
        The heat ∫ H dV in the full structure at each output time, in J.
    steps : ndarray of float
        The end of every accepted step, in s.
    info : dict
        ``unknowns``, ``steps``, ``rejected``, ``newton`` (Newton steps of all stages, 0 for a linear problem),
        ``factorizations``, ``linear``, ``tolerance`` and ``seconds``.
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
        heat: NDArray[np.floating],
        steps: NDArray[np.floating],
        info: dict[str, Any],
    ) -> None:
        self.model, self.source, self.pulse, self.times = model, source, pulse, times
        self.problem, self.values, self.load, self.heat = problem, values, load, heat
        self.steps, self.info = steps, info

    def temperature(self, index: int) -> GridFunction:
        """The temperature rise at one of the output times.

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
        """The temperature rise at a point inside a thermal region, at each output time.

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

    def maximum(self) -> NDArray[np.floating]:
        """The largest rise at the vertices of the mesh, at each output time.

        Returns
        -------
        ndarray of float
            The largest ``|T|`` in K, one value per time.
        """
        return np.array([_largest(self.values[:, i], self.problem.vertices) for i in range(len(self.times))])

    def table(self) -> str:
        """The result as text: the largest rise and the heat held at each output time, under the mesh status.

        Returns
        -------
        str
            The table, one line per time.
        """
        info = self.info
        lines = [
            self.model.report.status_line(),
            f"stepped (ESDIRK3(2)4L[2]SA, tolerance {info['tolerance']:.0e}): {info['steps']} steps, "
            f"{info['rejected']} rejected, {info['newton']} Newton steps, {info['factorizations']} factorizations, "
            f"{info['unknowns']:,} unknowns, {info['seconds']:.1f} s",
            f"  {'t (s)':>11} {'max T (K)':>12} {'heat (J)':>12} {'absorbed (J)':>13}",
        ]
        for t, top, held, absorbed in zip(self.times, self.maximum(), self.heat, self.pulse.absorbed(self.times)):
            lines.append(f"  {t:>11.4g} {top:>12.5g} {held:>12.5g} {absorbed:>13.5g}")
        return "\n".join(lines)


class _Equation:
    """What the stepper needs of the heat equation, on the free unknowns x (the rise in K): `_Linear` with the
    constants at the bath, `_Nonlinear` along the curves. Both count their `factorizations` and `newton` steps.
    """

    factorizations = 0
    newton = 0

    def __init__(self, model: Model, base: ThermalProblem, rise: GridFunction, free: NDArray[np.integer]) -> None:
        self.model, self.base, self.rise, self.free = model, base, rise, free

    def stored(self, x: NDArray[np.floating]) -> NDArray[np.floating]:
        """F(x) = ∫ H(T) v dV: the heat held, tested."""
        raise NotImplementedError

    def flow(self, x: NDArray[np.floating]) -> NDArray[np.floating]:
        """K(x) x: what conduction and the faces carry away, tested."""
        raise NotImplementedError

    def begin(self, x: NDArray[np.floating]) -> None:
        """The start of a step at x."""

    def stage(
        self, rhs: NDArray[np.floating], gh: float, guess: NDArray[np.floating], tolerance: float
    ) -> NDArray[np.floating] | None:
        """X with F(X) + γh K(X) X = rhs, from `guess`; None if it was not found (the step is then rejected)."""
        raise NotImplementedError

    def filtered(self, gh: float, error: NDArray[np.floating]) -> NDArray[np.floating]:
        """(C + γh K)⁻¹ error: an error in heat as one in kelvin."""
        raise NotImplementedError

    def changed(self) -> int:
        """A number that changes when the equation itself did under a step (the curves sampled wider)."""
        return 0

    def enthalpy(self, x: NDArray[np.floating]) -> dict[str, Any]:
        """H at the rise x, in J/m³, as a coefficient function for each thermal region."""
        raise NotImplementedError

    def held(self, x: NDArray[np.floating]) -> float:
        """∫ H dV over the full structure at the rise x, in J."""
        mesh, density = self.model.mesh, self.enthalpy(x)
        total = sum(Integrate(density[r] * 1e-18, mesh, definedon=mesh.Materials(r)) for r in self.base.regions)
        return self.model.mass_factor * float(np.real(total))

    def capacity(self) -> float:
        """The heat capacity ∫ ρc_p dV of the full structure at the bath, in J/K."""
        mesh, materials = self.model.mesh, self.model.materials
        return self.model.mass_factor * sum(
            Integrate(materials[r].volumetric_heat_capacity * 1e-18, mesh, definedon=mesh.Materials(r))
            for r in self.base.regions
        )

    def close(self) -> None:
        """Free the factorizations."""


class _Linear(_Equation):
    """The heat equation with the constants at the bath: F(x) = C x, and C + γhK by a ShiftedSolver.

    Real symmetric positive definite, with interfaces too (G (T₁ - T₂)(v₁ - v₂) is): MKL PARDISO keeps its ordering
    from one γh to the next and factorizes by Cholesky. Its symmetric indefinite factorization perturbed hundreds
    of pivots of C + γhK, whose mass diagonal spans 1e-8 at order 4 (the slab of ``heat_in_time.run_slab`` at
    smoke: a residual of 1 before refinement, which brought it below 1e-8 at order 3 but not at order 4, 1e-5 to
    1e-2 at full level on a workstation); on a gold sphere in water 1e-4, and through an interface 1e-2. Cholesky leaves
    1e-13 with no pivot perturbed.
    """

    def __init__(
        self, model: Model, problem: ThermalProblem, rise: GridFunction, free: NDArray[np.integer], backend: str
    ) -> None:
        super().__init__(model, problem, rise, free)
        self.c = to_scipy(problem.c.mat, free).real.tocsr()
        self.k = to_scipy(problem.k.mat, free).real.tocsr()
        self.solver = ShiftedSolver(
            self.k,
            self.c,
            "real_symmetric",
            backend=backend,
            residual_limit=problem.residual_limit,
            positive_definite=True,
        )
        self.factorizations, self.newton, self._gh = 0, 0, None

    def stored(self, x: NDArray[np.floating]) -> NDArray[np.floating]:
        return self.c @ x

    def flow(self, x: NDArray[np.floating]) -> NDArray[np.floating]:
        return self.k @ x

    def _solve(self, gh: float, rhs: NDArray[np.floating]) -> NDArray[np.floating]:
        if gh != self._gh:
            self.factorizations, self._gh = self.factorizations + 1, gh
        x, _ = self.solver.solve(-1 / gh, rhs / gh)  # (K + C/γh) x = rhs/γh
        return np.real(x)

    def stage(
        self, rhs: NDArray[np.floating], gh: float, guess: NDArray[np.floating], tolerance: float
    ) -> NDArray[np.floating] | None:
        return self._solve(gh, rhs)

    def filtered(self, gh: float, error: NDArray[np.floating]) -> NDArray[np.floating]:
        return self._solve(gh, error)

    def enthalpy(self, x: NDArray[np.floating]) -> dict[str, Any]:
        self.rise.vec.FV().NumPy()[self.free] = x
        rise, materials = self.base.parts.scalar(self.rise), self.model.materials
        return {r: materials[r].volumetric_heat_capacity * rise for r in self.base.regions}

    def close(self) -> None:
        self.solver.close()


class _Nonlinear(_Equation):
    """The heat equation with the constants along their curves, at the state of `rise`: F(x) = ∫ H(T) v, the
    conduction K(T) x (with the radiated εσ[(T₀ + ΔT)⁴ - T₀⁴] on radiating faces), and Newton per stage on
    C(T) + γh K_T(T).

    Its own forms, on the real space of `rise`, read k, k', ρc_p and H as values stored at the quadrature points
    (``curves.AtPoints``) instead of the curves' splines. The residual F(x) + γh K(x) x - rhs is one vector assembly,
    and C + γh K_T one matrix assembly. On the Hauer claw at smoke (8,092 unknowns) a Newton step took 44 ms with
    the splines and takes 13 ms, on the office desktop.
    """

    def __init__(self, model: Model, base: ThermalProblem, rise: GridFunction, free: NDArray[np.integer], backend: str):
        super().__init__(model, base, rise, free)
        self.backend = backend
        self.state = ThermalState(model, base.regions, rise, base.parts)
        self.points = AtPoints(self.state, base.quadrature_order)
        self.values = rise.vec.FV().NumPy()
        self.factorizations, self.newton, self.version = 0, 0, 0
        self._tangent: Factorization | None = None
        self._tangent_gh = None
        self._gh = Parameter(0.0)
        space, points, parts = rise.space, self.points, base.parts
        u_all, v_all = space.TnT()
        self._heat, self._flow, self._residual = LinearForm(space), LinearForm(space), LinearForm(space)
        self._jacobian = BilinearForm(space)
        gh = self._gh
        for region in base.regions:
            u, v, field = parts.on(u_all, region), parts.on(v_all, region), parts.on(rise, region)
            within = points.within(region)
            k, rho_cp, heat = points.conductivity(region), points.heat_capacity(region), points.enthalpy(region)
            slope = points.conductivity_slope(region)
            tangent = 0 if slope is None else slope * u * grad(field) * grad(v)
            self._heat += heat * 1e-18 * v * within
            self._flow += k * 1e-6 * grad(field) * grad(v) * within
            self._residual += (heat * 1e-18 * v + gh * k * 1e-6 * grad(field) * grad(v)) * within
            self._jacobian += (rho_cp * 1e-18 * u * v + gh * 1e-6 * (k * grad(u) * grad(v) + tangent)) * within
        faces_flow, _ = _face_terms(self.state, base)  # the convective and radiating faces, the interfaces
        if faces_flow is not None:
            weighted_flow, weighted_tangent = _face_terms(self.state, base, weight=gh)
            self._flow += faces_flow
            self._residual += weighted_flow
            self._jacobian += weighted_tangent

    def _set(self, x: NDArray[np.floating]) -> None:
        if np.array_equal(self.values[self.free], x):
            return  # the state is there: its values at the points stand
        self.values[self.free] = x
        if self._outside() and self.state.cover():  # the curves sampled wider
            self.version += 1

    def begin(self, x: NDArray[np.floating]) -> None:
        """The start of a step at x: the curves sampled for the present range, finer if it allows."""
        self._set(x)
        if self.state.cover():
            self.version += 1

    def _outside(self) -> bool:
        """Whether the rise has left the range a curve is sampled over. Only then are they sampled again: the
        stages of a step go back and forth around its start, where resampling for a finer range (as
        ``ThermalState.cover`` also does) would move the curves under every step."""
        for region, curve in self.state.curves.items():
            lowest, highest = self.state.clipped(region)  # beyond its data a curve is held, not sampled further
            if not curve.low <= lowest <= highest <= curve.high:
                return True
        return False

    def _assembled(self, form: LinearForm) -> NDArray[np.floating]:
        self.points.refresh()
        with TaskManager():
            form.Assemble()
        return form.vec.FV().NumPy()[self.free].copy()

    def stored(self, x: NDArray[np.floating]) -> NDArray[np.floating]:
        self._set(x)
        return self._assembled(self._heat)

    def flow(self, x: NDArray[np.floating]) -> NDArray[np.floating]:
        self._set(x)
        return self._assembled(self._flow)

    def _residual_at(self, x: NDArray[np.floating], gh: float, rhs: NDArray[np.floating]) -> NDArray[np.floating]:
        self._set(x)
        self._gh.Set(gh)
        return self._assembled(self._residual) - rhs

    def _renew(self, gh: float) -> None:
        self._close_tangent()
        self.points.refresh(heat_capacity=True)
        self._gh.Set(gh)
        with TaskManager():
            self._jacobian.Assemble()
        matrix = to_scipy(self._jacobian.mat, self.free).real.tocsr()
        self._tangent, self._tangent_gh = factorize(matrix, SYMMETRY, backend=self.backend), gh
        self.factorizations += 1

    def stage(
        self, rhs: NDArray[np.floating], gh: float, guess: NDArray[np.floating], tolerance: float
    ) -> NDArray[np.floating] | None:
        """Newton for F(X) + γh K(X) X = rhs from `guess`, until a step is below `tolerance` times the largest |X|;
        None if it does not converge."""
        x, previous = guess.copy(), None
        if self._tangent_gh != gh:
            self._close_tangent()

        def residual(x):
            return self._residual_at(x, gh, rhs)

        g = residual(x)
        for _ in range(MAX_NEWTON):
            fresh = self._tangent is None
            if fresh:
                self._renew(gh)
            delta = np.real(self._tangent.solve(g))
            size = float(np.abs(delta).max())
            if not fresh and previous is not None and size >= previous:  # the old matrix no longer contracts
                self._renew(gh)
                fresh, delta = True, np.real(self._tangent.solve(g))
                size = float(np.abs(delta).max())
            self.newton += 1
            if not np.isfinite(size):
                return None
            if size == 0:
                return x
            if _contracts(size, previous, tolerance * max(np.abs(x - delta).max(), 1e-300), fresh):
                return x - delta
            x, g, damping, grew = _backtracked(x, -delta, residual, np.linalg.norm(g), 8 if fresh else 1)
            if fresh and grew:
                return None  # no descent along a fresh Newton step: a shorter time step
            if damping < 1 or grew or (previous and size / previous > RENEW_ABOVE):
                self._close_tangent()
            previous = damping * size  # the step taken
        return None

    def filtered(self, gh: float, error: NDArray[np.floating]) -> NDArray[np.floating]:
        if self._tangent is None or self._tangent_gh != gh:
            self._renew(gh)
        return np.real(self._tangent.solve(error))

    def changed(self) -> int:
        return self.version

    def enthalpy(self, x: NDArray[np.floating]) -> dict[str, Any]:
        self._set(x)
        return {r: self.state.enthalpy(r) for r in self.base.regions}

    def _close_tangent(self) -> None:
        if self._tangent is not None:
            self._tangent.close()
        self._tangent, self._tangent_gh = None, None

    def close(self) -> None:
        self._close_tangent()


def _targets(pulse: Pulse, times: NDArray[np.floating]) -> tuple[NDArray[np.floating], set[float]]:
    """The times the steps land on, sorted, and those of them where the pulse breaks."""
    end = times[-1]
    breaks = {t for t in pulse.breaks if 0 < t < end}
    return np.array(sorted(breaks | set(times.tolist()))), breaks


def transient(
    model: Model,
    source: HeatSource,
    pulse: Pulse,
    times: ArrayLike,
    order: int | None = None,
    fixed: Sequence[str] | None = None,
    convective: Mapping[str, float] | None = None,
    radiating: Mapping[str, float] | None = None,
    interfaces: Mapping[str, float] | None = None,
    tolerance: float = TOLERANCE,
    along_curves: bool = True,
    first_step: float | None = None,
    max_step: float = np.inf,
    initial: Mapping[str, float] | ArrayLike | None = None,
    start: str = "projected",
    quiet: bool = False,
    backend: str = "auto",
) -> Transient:
    """The rise under a pulse at each given time, by adaptive steps from the bath (or an `initial` rise) at t = 0.

    For the problems that are nonlinear (constants along their curves, curves.py); a linear one runs too, but
    ``thermal.reduce`` gives it at any time from a few solves. The constants follow their curves where the material
    has one (as in ``thermal.heat``; ``Silicon()`` has one at any temperature), unless `along_curves` is False;
    elsewhere they are those at the bath. Not for periodic cells.

    Parameters
    ----------
    model : Model
        A meshed structure, as for ``thermal.respond``.
    source : HeatSource
        A HeatSource, normalized to 1 W, as for ``thermal.respond``.
    pulse : Pulse
        The absorbed power P(t) (pulses.py).
    times : array_like of float
        The output times, in s, all > 0; the steps land on them.
    order : int, optional
        Element order, as for ``thermal.respond``.
    fixed : sequence of str, optional
        Boundaries with T = 0, as for ``thermal.respond``.
    convective : dict of str to float or CoefficientFunction, optional
        The convective boundaries, as for ``thermal.respond``.
    radiating : dict of str to float, optional
        ``{boundary: emissivity}``: faces radiating to surroundings at the bath temperature T₀, with the full loss
        εσ[(T₀ + ΔT)⁴ - T₀⁴] (thermal.forms): stepped as a nonlinear problem even with constant k and ρc_p, unless
        `along_curves` is False (then linearized at the bath, as ``thermal.reduce`` has it).
    interfaces : dict of str to float, optional
        ``{boundary: G in W/(m² K)}``: an interface conductance on named faces between two thermal regions, across
        which T jumps (physics/thermal/parts.py).
    tolerance : float, default TOLERANCE
        The error allowed per step, relative to the largest ``|ΔT|`` at its start or end (or to the floor NEGLIGIBLE
        sets, while the rise is below it).
    along_curves : bool, default True
        The constants along the materials' curves where they have one. False: all at the bath, the linear problem
        (as ``thermal.reduce`` solves it).
    first_step : float, optional
        The first step, and the step after each break of the pulse, in s. Default: FIRST_STEP times the last time.
    max_step : float, default inf
        The longest step, in s.
    initial : dict of str to float or array_like of float, optional
        The rise at t = 0. ``{region: ΔT}``: uniform in each region named (K), the others at the bath; a block heated
        by a pulse much shorter than its cooling (with ``pulses.Step(0.0)`` it then only cools). The jump at a
        region's faces is not in the space, so the start is its projection in the heat capacity at the bath, C x =
        ∫ ρc_p ΔT v: the state an impulse of that heat leaves, with the heat Σ ρc_p ΔT V but for what falls on a
        fixed face. It overshoots next to the jump (Gibbs: by half the jump in the corners of a block at order 3)
        and undershoots below the bath outside it, and smooths out only as heat crosses an element (h²/D: ns in an
        oil at 25 nm). Along a curve the undershoot may leave its data: the constants are then held at its ends
        there (`ThermalState.cover`, with a warning), or start `"bounded"`. Or an array: the rise on all DOF of
        this problem, such as ``result.values[:, -1]`` of an earlier `transient` on the same model and order.
    start : {"projected", "bounded"}, default "projected"
        For an `initial` of ``{region: ΔT}``. ``"projected"``: the projection above, with the heat of the jump
        exactly, ringing. ``"bounded"``: its lumped projection, linear between the vertices, each vertex at the
        mean of ΔT around it weighted by ρc_p and its hat (∫ ρc_p ΔT φ / ∫ ρc_p φ): it stays between the bath and
        the largest ΔT, so it cannot ring past a curve's data, and holds the same heat (`Transient.info["start
        heat"]`, the ratio, 1 to round-off); the jump is spread over the elements on either side of the faces.
    quiet : bool, default False
        No progress line.
    backend : str, default "auto"
        The direct solver, as for ``thermal.respond``.

    Returns
    -------
    Transient
        The rise at each time, on all DOF, with the heat held and the steps taken.

    Raises
    ------
    NotImplementedError
        If the model is a periodic cell.
    ValueError
        If a time is not positive; if a region of `initial` is not a thermal region, or an array of it has the wrong
        size; if `start` is neither name; or if the mean temperature of a region leaves its material's curve.
    FloatingPointError
        If the temperature at the start is not finite (the direct solver broke down on its projection).

    Warns
    -----
    SimulationWarning
        If a step had to be made shorter than 10⁻⁹ of the last time (its stages did not converge, or gave values
        that are not finite): the stepping stops there, and the later times are NaN.

    Examples
    --------
    >>> claw = hauer2019.model("smoke")
    >>> source = thermal.HeatSource(claw, surface={"free": hauer2019.heated_face()})
    >>> result = thermal.transient(claw, source, thermal.pulses.Step(6e-6), np.geomspace(1e-10, 1e-7, 30))
    >>> result.at(hauer2019.probe_points()[0])
    """
    if model.structure.lattice:
        raise NotImplementedError("thermal.transient is not written for periodic cells.")
    times = np.asarray(times, dtype=float)
    if times.ndim != 1 or len(times) == 0 or np.any(times <= 0):
        raise ValueError("thermal.transient needs output times above 0.")
    started = time.perf_counter()
    with Status(quiet, indent="thermal: ") as status:
        status("assembling at the bath temperature")
        base = _problem(model, order, fixed, convective, radiating=radiating, interfaces=interfaces)
        free = base.free
        load = np.real(source.load(base))
        b = load[free]
        rise = GridFunction(base.parts.space(base.order, base.fixed, complex=False))
        follows_curves = bool(ThermalState(model, base.regions, rise, base.parts).curves)
        if along_curves and (follows_curves or base.radiating):
            equation: _Equation = _Nonlinear(model, base, rise, free, backend)
        else:
            equation = _Linear(model, base, rise, free, backend)
        if start not in ("projected", "bounded"):
            raise ValueError(f'start is "projected" or "bounded", not {start!r}.')
        start_heat = None
        if initial is None:
            x = np.zeros(len(free))
        elif hasattr(initial, "items") and start == "bounded":
            x, start_heat = _bounded_rise(model, base, initial)
        elif hasattr(initial, "items"):
            x = _initial_rise(model, base, initial, backend)
        else:
            x = np.real(np.asarray(initial, dtype=complex))
            if x.shape != (len(load),):
                raise ValueError(f"initial has {x.size} values; the problem has {len(load)} DOF.")
            x = x[free].copy()
        if not np.all(np.isfinite(x)):
            raise FloatingPointError("thermal.transient: the temperature at the start is not finite (NaN or infinity).")
        order_of_times = np.argsort(times)
        outputs = times[order_of_times]
        values = np.full((len(load), len(times)), np.nan)
        fixed_dofs = np.setdiff1d(np.arange(len(load)), free)
        heat = np.full(len(times), np.nan)
        targets, breaks = _targets(pulse, outputs)
        first = first_step or FIRST_STEP * outputs[-1]
        floor = NEGLIGIBLE * abs(float(pulse.absorbed(outputs[-1]))) / equation.capacity()
        a, b_hat, c = TABLEAU["a"], TABLEAU["b_embedded"], TABLEAU["c"]
        difference = a[-1] - b_hat
        slope = None  # dΔT/dt over the last step, for the stages' first guess
        t, proposed, steps, rejected, accepted_ends = 0.0, first, 0, 0, []
        output, target_index = 0, 0
        try:
            while target_index < len(targets):
                target = targets[target_index]
                h, cut = min(proposed, max_step), False
                if t + h >= target:  # land on the target
                    h, cut = target - t, True
                elif t + 1.5 * h > target:  # not a sliver before it: halve what is left
                    h, cut = (target - t) / 2, True
                equation.begin(x)
                version = equation.changed()
                f_now = equation.stored(x)
                gh = GAMMA * h
                stage_values, derivatives, failed = [x], [], False
                for i in range(4):
                    stage_time = t + c[i] * h if i < 3 else np.nextafter(t + h, -np.inf)
                    power = float(pulse.at(stage_time))
                    if i == 0:  # explicit: f = P b - K(x) x, from the step's own start
                        derivatives.append(power * b - equation.flow(x))
                        continue
                    known = f_now + h * sum(a[i, j] * derivatives[j] for j in range(i))
                    guess = x + c[i] * h * slope if slope is not None else stage_values[-1]
                    solved = equation.stage(known + gh * power * b, gh, guess, NEWTON_SHARE * tolerance)
                    if solved is None:
                        failed = True
                        break
                    stage_values.append(solved)
                    derivatives.append((equation.stored(solved) - known) / gh)
                if not failed:
                    error = equation.filtered(gh, h * sum(difference[j] * derivatives[j] for j in range(4)))
                    failed = not np.all(np.isfinite(error))  # NaN would compare as below the tolerance: not a step
                if failed:
                    rejected += 1
                    proposed = h / 4
                    if proposed < 1e-9 * outputs[-1]:
                        warn(f"thermal.transient: the step fell below 1e-9 of the last time at t = {t:.4g} s; stopped.")
                        break
                    continue
                new = stage_values[-1]
                scale = max(np.abs(x).max(), np.abs(new).max(), floor)
                ratio = float(np.abs(error).max() / (tolerance * scale)) if scale > 0 else 0.0
                factor = min(GROW, max(SHRINK, SAFETY * ratio ** (-1 / 3))) if ratio > 0 else GROW
                if ratio > 1 or equation.changed() != version:  # too large, or the curves moved under the step
                    rejected += 1
                    proposed = h * min(factor, 1.0)
                    continue
                slope = (new - x) / h
                t, x, steps = t + h, new, steps + 1
                landed = cut and np.isclose(t, target, rtol=1e-12, atol=0)
                if landed:
                    t, target_index = target, target_index + 1
                accepted_ends.append(t)
                if cut:  # shortened to land: the controller's step stands, unless this one asks for less
                    proposed = min(proposed, h * factor) if factor < 1 else proposed
                elif not 1 <= factor < HOLD:  # held otherwise, so that its factorization is used again
                    proposed = h * factor
                if landed and t in breaks:
                    proposed, slope = min(proposed, first), None  # the power may jump here
                while output < len(outputs) and landed and t == outputs[output]:
                    values[free, order_of_times[output]] = x
                    values[fixed_dofs, order_of_times[output]] = 0.0
                    heat[order_of_times[output]] = equation.held(x)
                    status(f"t = {t:.4g} s: {steps} steps, largest ΔT {np.abs(x).max():.4g} K")
                    output += 1
        finally:
            equation.close()
        info = {
            "unknowns": len(free),
            "steps": steps,
            "rejected": rejected,
            "newton": equation.newton,
            "factorizations": equation.factorizations,
            "linear": isinstance(equation, _Linear),
            "tolerance": tolerance,
            "seconds": time.perf_counter() - started,
        }
        if start_heat is not None:
            info["start heat"] = start_heat
        status.done(f"thermal: stepped to {t:.4g} s in {steps} steps ({rejected} rejected), {info['seconds']:.1f} s")
    return Transient(model, source, pulse, times, base, values, load, heat, np.array(accepted_ends), info)


def _bounded_rise(
    model: Model, problem: ThermalProblem, initial: Mapping[str, float]
) -> tuple[NDArray[np.floating], float]:
    """A uniform rise in each region of `initial`, on the free DOF, as its lumped projection: linear between the
    vertices, each at ∫ ρc_p ΔT φ / ∫ ρc_p φ over its own hat φ (the heat-weighted mean of the rise around it), so
    between the bath and the largest ΔT, with the heat of the jump. Returns it and the heat it holds over that heat
    (1 to round-off)."""
    space, parts = problem.space, problem.parts
    heat = _heat_form(model, problem, initial)
    capacity = _heat_form(model, problem, dict.fromkeys(problem.regions, 1.0))
    vertices = parts.vertices(space)  # the hats: NGSolve's vertex shape functions, the first mesh.nv DOF of each part
    values = np.zeros(space.ndof)
    weights = capacity[vertices]
    values[vertices] = np.divide(heat[vertices], weights, out=np.zeros(len(vertices)), where=weights > 0)
    fixed = np.setdiff1d(np.arange(space.ndof), problem.free)
    values[fixed] = 0.0
    held = float(np.real(capacity) @ values)  # ∫ ρc_p ΔT: the coefficients of the constant 1 are those of the hats
    wanted = float(heat[vertices].sum())
    return values[problem.free], (held / wanted if wanted else 1.0)


def _heat_form(model: Model, problem: ThermalProblem, initial: Mapping[str, float]) -> NDArray[np.floating]:
    """∫ ρc_p ΔT v for a uniform ΔT in each region of `initial`, on all DOF (the µm³ of the mesh, as C)."""
    unknown = sorted(set(initial) - set(problem.regions))
    if unknown:
        raise ValueError(f"No thermal region {unknown} for the initial rise; the thermal regions: {problem.regions}.")
    mesh, v_all = model.mesh, problem.space.TestFunction()
    rule = quadrature_rule(problem.quadrature_order)
    form = LinearForm(problem.space)
    for region, rise in initial.items():
        rho_cp = model.materials[region].volumetric_heat_capacity
        v = problem.parts.on(v_all, region)
        form += rho_cp * 1e-18 * float(rise) * v * dx(definedon=mesh.Materials(region), intrules=rule)
    with TaskManager():
        form.Assemble()
    return np.real(form.vec.FV().NumPy()).copy()


def _initial_rise(
    model: Model, problem: ThermalProblem, initial: Mapping[str, float], backend: str
) -> NDArray[np.floating]:
    """A uniform rise in each region of `initial`, on the free DOF: its projection in C at the bath, C x = ∫ ρc_p
    ΔT v."""
    free = problem.free
    heat = _heat_form(model, problem, initial)
    values, _ = linear.solve(problem.c.mat, heat[free], SYMMETRY, free, backend, residual_limit=problem.residual_limit)
    return np.real(values)
