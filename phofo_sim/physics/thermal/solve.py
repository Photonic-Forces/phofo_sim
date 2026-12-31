r"""The two routes to the temperature of a heat source: the direct solve at each frequency, and the thermal modes.

``respond`` is the direct solve at each frequency; ``modes`` gives the thermal modes, which give the same answer as
a sum and show which modes matter.

>>> response = thermal.respond(model, source, omegas=[0, 2 * np.pi * 5.5e6])   # T per watt absorbed
>>> response.temperature(1)                                                      # T̂(r, Ω) at omegas[1], K/W
>>> response.thermal_resistance(0)                                               # ∫ q̂ T̂ over the structure

>>> tm = thermal.modes(model, n_modes=50, source=source)
>>> tm.taus                                                                      # τ_k in s
>>> tm.temperature(omega)                                                        # Σ_k T_k b_k / (1/τ_k - iΩ)

``respond`` is the production route: one factorization of K - iΩC per frequency, no truncation. The matrices are
factorized as "general", not "complex_symmetric" (``SYMMETRY`` below says why); a scalar thermal problem is small,
so the general path's memory does not matter.

``modes`` solves K T = (1/τ) C T near 0 (shift-invert, linalg/eigen.py); with the modes normalized to
T_kᵀ C T_k = 1,

.. math::

    T(\Omega) = \sum_k \frac{T_k \, (T_k^T b)}{1 / \tau_k - i \Omega}, \qquad b = \int \hat{q} \, v,

which converges to ``respond`` as modes are added.

``heat`` is the steady temperature at a given absorbed power when the constants follow their curves (curves.py):

>>> heating = thermal.heat(model, source, power=1e-6)                           # Newton, k(T) at the local T
>>> heating.maximum(), heating.linear_maximum                                    # ΔT, and with constants at T₀
>>> response = thermal.respond(model, source, omegas, around=heating)           # small signal on top of it

Without a material that follows a curve, ``heat`` is power x the static response, in one step.
"""

from __future__ import annotations

import time
from typing import TYPE_CHECKING

import numpy as np
from ngsolve import BilinearForm, Conj, GridFunction, LinearForm, TaskManager, ds, dx, grad

from ...linalg import eigen, linear
from ...linalg.direct import factorize
from ...linalg.operators import matvec_on_free_dofs, shifted_matrix, to_scipy
from ...messages import ShowsTable, Status, warn
from ...solve.eigen.modes import integrate
from ..problem import pml_set, quadrature_rule
from .curves import AtPoints, ThermalState
from .forms import forms, radiated, radiative_coefficient
from .sources import optical_energy

if TYPE_CHECKING:
    from collections.abc import Callable, Iterable, Mapping, Sequence
    from typing import Any

    from ngsolve import BaseMatrix, CoefficientFunction
    from numpy.typing import ArrayLike, NDArray

    from ...linalg.direct import Factorization
    from ...model import Model
    from ...results import Mode
    from .forms import ThermalProblem
    from .sources import HeatSource

SYMMETRY = "general"
"""How the thermal matrices are factorized. With ρc_p 1e-12 below k in the µm scaling, PARDISO's symmetric indefinite
path left a residual of 1e-7 where the general path, UMFPACK and scipy reach 1e-15."""

RENEW_ABOVE = 0.25
"""Newton factorizes its tangent again when a step shrank by less than this from the one before: below it, the old
factorization (a chord step) costs one solve where a new one costs an analysis and a factorization."""

RAMP_TOLERANCE = 1e-4
"""The Newton tolerance of the stages of a power ramp before the last: each is only the start of the next."""


def _problem(
    model: Model,
    order: int | None,
    fixed: Sequence[str] | None,
    convective: Mapping[str, float] | None,
    state: ThermalState | None = None,
    tangent: bool = True,
    radiating: Mapping[str, float] | None = None,
    interfaces: Mapping[str, float] | None = None,
) -> ThermalProblem:
    bloch = model.bloch_condition(np.zeros(3)) if model.structure.lattice else None
    return forms(
        model.mesh,
        model.materials,
        order=order or model.settings.order,
        fixed=fixed,
        convective=convective,
        bloch=bloch,
        state=state,
        tangent=tangent,
        radiating=radiating,
        interfaces=interfaces,
    )


def _factorized(matrix: BaseMatrix, free: NDArray[np.integer], backend: str) -> Factorization:
    """An assembled thermal matrix factorized on the free DOF in real arithmetic: the heat equation has no imaginary
    part, and the real factorization took half the time of the complex one, its solves a fifth (17,854 unknowns)."""
    return factorize(to_scipy(matrix, free).real.tocsr(), SYMMETRY, backend=backend)


def _contracts(size: float, previous: float | None, limit: float, fresh: bool) -> bool:
    """Whether a Newton step of `size` ends the iteration: it is below `limit`, and on an older tangent (a chord
    step) so is its error bound, the step times rate / (1 - rate), with rate its ratio to the step before."""
    if size >= limit:
        return False
    if fresh:
        return True
    if not previous:
        return False
    rate = size / previous
    return rate < 1 and rate * size / (1 - rate) < limit


def _backtracked(
    start: NDArray[np.floating],
    step: NDArray[np.floating],
    residual: Callable[[NDArray[np.floating]], NDArray[np.floating]],
    norm: float,
    tries: int,
) -> tuple[NDArray[np.floating], NDArray[np.floating], float, bool]:
    """A Newton step halved while it makes the residual grow: start + d step for d = 1, 1/2, ..., at most `tries`.

    Where c_p or k change steeply with T (as T³ at 4 K), the tangent at a cold start overshoots far. A step on an
    older tangent is tried once (``tries=1``): if the residual grows there, the tangent is the thing to renew.

    Parameters
    ----------
    start : ndarray of float
        The unknowns before the step.
    step : ndarray of float
        The Newton step.
    residual : callable
        ``residual(x)``: the residual vector at x.
    norm : float
        The norm of the residual at `start`.
    tries : int
        The most values of d tried.

    Returns
    -------
    x : ndarray of float
        The point taken, start + d step.
    r : ndarray of float
        The residual there.
    d : float
        The d taken.
    grew : bool
        True if the residual at x is still above that at `start`.
    """
    damping = 1.0
    for attempt in range(tries):
        x = start + damping * step
        r = residual(x)
        if np.linalg.norm(r) <= norm or damping < 0.01 or attempt == tries - 1:
            break
        damping /= 2
    return x, r, damping, bool(np.linalg.norm(r) > norm)


def _face_terms(state: ThermalState, base: ThermalProblem, weight: Any = None) -> tuple[Any, Any]:
    """What leaves through faces at the present state, for a residual and for its tangent: the convective h ΔT, the
    radiated εσ[(T₀ + ΔT)⁴ - T₀⁴] and the interfaces' G (ΔT₁ - ΔT₂), each times `weight` (the stepper's γh).

    Parameters
    ----------
    state : ThermalState
        The state, its rise on a real space.
    base : ThermalProblem
        The problem at the bath: its convective and radiating faces.
    weight : ngsolve.CoefficientFunction, optional
        A factor on every term.

    Returns
    -------
    flow : ngsolve.comp.SumOfIntegrals or None
        The terms in the rise and the test function; None without such faces.
    tangent : ngsolve.comp.SumOfIntegrals or None
        Their derivative, in the trial and the test function.
    """
    parts, mesh = state.parts, state.model.mesh
    u_all, v_all = state.field.space.TnT()
    scale = 1e-12 if weight is None else weight * 1e-12
    flow, tangent = [], []
    for u, v, rise in zip(parts.each(u_all), parts.each(v_all), parts.each(state.field)):
        # each part's field is 0 on the outside faces of the others
        for boundary, h in base.convective.items():
            on = ds(definedon=mesh.Boundaries(boundary))
            flow.append(scale * h * rise * v * on)
            tangent.append(scale * h * u * v * on)
        for boundary, (emissivity, bath) in base.radiating.items():
            on = ds(definedon=mesh.Boundaries(boundary))
            flow.append(scale * radiated(emissivity, bath, rise) * v * on)
            tangent.append(scale * radiative_coefficient(emissivity, bath + rise) * u * v * on)
    if parts.interfaces:
        flow.append(parts.coupling(state.field, v_all, weight=weight))
        tangent.append(parts.coupling(u_all, v_all, weight=weight))

    def total(terms):
        out = None
        for term in terms:
            out = term if out is None else out + term
        return out

    return total(flow), total(tangent)


def _largest(values: NDArray[Any], vertices: NDArray[np.intp]) -> float:
    """The largest |value| at the vertices of the mesh: `vertices` the DOF of the vertex values
    (``ThermalProblem.vertices``; the first unknowns of an H1 field are its vertex values)."""
    return float(np.abs(values[vertices]).max())


class _Fields:
    """What a thermal result shares: the model, the problem, the source, and fields from DOF vectors."""

    def _field(self, values: ArrayLike) -> CoefficientFunction:
        """The field of a DOF vector: a GridFunction, or with interfaces the sum of its parts (``Parts.scalar``)."""
        field = GridFunction(self.problem.space)
        field.vec.FV().NumPy()[:] = values
        return self.problem.parts.scalar(field)

    def _resistance(self, values: NDArray[Any]) -> complex:
        """∫ q̂ T over the full structure (K/W) for a DOF vector: the temperature weighted by the source."""
        if self.source is None:
            raise ValueError("No source was given.")
        return complex(self.model.mass_factor * (self.load @ values))

    def thermo_optic_shift(self, mode: Mode, field: CoefficientFunction) -> complex:
        """The shift dω (rad/s) of an optical mode under a temperature field.

        The shift is -ω ∫ ε (dn/dT / n) ``|E|²`` T / ∫ ``ε|E|²``, outside the PML (with ε + ½ ω ∂ε/∂ω in the second
        integral for a dispersive material: `optical_energy`). Per watt absorbed for a
        response; the mirror images cancel in the ratio. dn/dT is at the bath, or for a response around a heating
        at the local temperature of the heating.

        Parameters
        ----------
        mode : Mode
            The optical mode.
        field : ngsolve.CoefficientFunction
            The temperature field (K), such as ``response.temperature(0)`` (then K/W).

        Returns
        -------
        complex
            The shift dω in rad/s (per watt absorbed for the field of a response).
        """
        state = getattr(self, "state", None)
        model = self.model

        def change(region):
            thermal = model.materials[region].thermal
            if thermal is None:
                return None
            return (thermal.dn_dT if state is None else state.dn_dT(region)) * field

        return _optical_shift(model, mode, change, self.problem.order)

    def thermo_optic_functional(self, mode: Mode) -> NDArray[np.complexfloating]:
        """The thermo-optic shift of an optical mode as a functional of the temperature's DOF vector.

        `thermo_optic_shift` is linear in the temperature: for many fields of this problem (its thermal modes) the
        integrals are done once here, and each field costs a dot product.

        Parameters
        ----------
        mode : Mode
            The optical mode.

        Returns
        -------
        ndarray of complex
            The vector f, one value per DOF of the problem: ``f @ values`` is ``thermo_optic_shift(mode, field)``
            (rad/s) for the field with the DOF vector ``values`` (``f @ modes.vectors`` for every thermal mode).
        """
        state = getattr(self, "state", None)
        model, problem = self.model.for_mode(mode), self.problem
        mesh, E = model.mesh, mode.field
        with pml_set(mesh, None):
            intensity = (E * Conj(E)).real
            rule = quadrature_rule(2 * E.space.globalorder + problem.order)  # the rule of _optical_shift
            v_all = problem.space.TestFunction()
            functional = LinearForm(problem.space)
            for region in model.regions("solid", "air"):
                thermal = model.materials[region].thermal
                if thermal is None:
                    continue
                eps = model.materials[region].permittivity
                dn_dT = thermal.dn_dT if state is None else state.dn_dT(region)
                v = problem.parts.on(v_all, region)
                weight = eps / np.emath.sqrt(eps) * dn_dT
                functional += weight * intensity * v * dx(definedon=mesh.Materials(region), intrules=rule)
            with TaskManager():
                functional.Assemble()
            numerator = functional.vec.FV().NumPy().copy()
            return -2 * np.pi * mode.frequency.real * numerator / optical_energy(model, mode)


def _optical_shift(
    model: Model, mode: Mode, change: Callable[[str], CoefficientFunction | None], order: int
) -> complex:
    """dω (rad/s) of an optical mode for an index change Δn(r): -ω ∫ ε (Δn / n) |E|² / `optical_energy`, outside the PML.
    change(region) gives Δn there (a coefficient function), or None for no change."""
    model = model.for_mode(mode)
    mesh, E = model.mesh, mode.field
    with pml_set(mesh, None):
        intensity = (E * Conj(E)).real
        quadrature = 2 * E.space.globalorder + order
        numerator = 0j
        for region in model.regions("solid", "air"):
            delta = change(region)
            if delta is None:
                continue
            eps = model.materials[region].permittivity
            where = mesh.Materials(region)
            numerator += complex(
                integrate(eps / np.emath.sqrt(eps) * delta * intensity, mesh, order=quadrature, definedon=where)
            )
        return -2 * np.pi * mode.frequency.real * numerator / optical_energy(model, mode)


class ThermalResponse(_Fields, ShowsTable):
    """The temperature of a heat source per watt absorbed, at each frequency: from ``thermal.respond``.

    ``temperature(i)`` is the field T̂(r, omegas[i]) in K/W (a GridFunction); ``at(point, i)`` its value at a point
    (µm).

    Parameters
    ----------
    model : Model
        The meshed structure.
    source : HeatSource
        The heat source.
    omegas : array_like of float
        The angular frequencies, in rad/s.
    problem : ThermalProblem
        The assembled heat equation (the ThermalProblem).
    values : list of ndarray
        The DOF vectors, one per frequency.
    load : ndarray
        The load of the source on all DOF of the problem.
    info : dict
        How the solves went: ``unknowns``, ``solves`` (what each solve reported) and ``seconds``.
    state : ThermalState, optional
        The ThermalState of the heating it is linearized around (``respond(..., around=)``), or None (the bath).
    """

    def __init__(
        self,
        model: Model,
        source: HeatSource,
        omegas: ArrayLike,
        problem: ThermalProblem,
        values: list[NDArray[np.complexfloating]],
        load: NDArray[np.complexfloating],
        info: dict[str, Any],
        state: ThermalState | None = None,
    ) -> None:
        self.model, self.source, self.omegas = model, source, np.asarray(omegas, dtype=float)
        self.problem, self.values, self.load, self.info = problem, values, load, info
        self.state = state

    def temperature(self, index: int = 0) -> GridFunction:
        """The field T̂(r, Ω) in K/W at one frequency.

        Parameters
        ----------
        index : int, default 0
            The index of the frequency in `omegas`.

        Returns
        -------
        ngsolve.GridFunction
            The complex temperature per watt absorbed, on the thermal regions.
        """
        return self._field(self.values[index])

    def static_temperature(self, power: float, index: int = 0) -> CoefficientFunction:
        """The temperature rise in K for `power` watts absorbed, a real coefficient function.

        What ``mechanics.release(model, temperature=...)`` takes.

        Parameters
        ----------
        power : float
            The absorbed power, in W.
        index : int, default 0
            The index of a frequency 0 in `omegas` (the first by default).

        Returns
        -------
        ngsolve.CoefficientFunction
            The temperature rise, in K.

        Raises
        ------
        ValueError
            If ``omegas[index]`` is not 0: a static temperature needs Ω = 0.
        """
        if self.omegas[index] != 0:
            raise ValueError(f"omegas[{index}] is {self.omegas[index]} rad/s, not 0: a static temperature needs Ω = 0.")
        return power * self.temperature(index).real

    def at(self, point: Sequence[float], index: int = 0) -> complex:
        """The value of T̂ (K/W) at a point inside a thermal region.

        Parameters
        ----------
        point : sequence of float, shape (3,)
            The point (x, y, z), in µm.
        index : int, default 0
            The index of the frequency in `omegas`.

        Returns
        -------
        complex
            The temperature per watt absorbed at the point, in K/W.
        """
        return complex(self.temperature(index)(self.model.mesh(*point)))

    def thermal_resistance(self, index: int = 0) -> complex:
        """The thermal resistance R_th = ∫ q̂ T̂ dV over the full structure, in K/W.

        The source-weighted temperature per absorbed watt. With an optical absorption source and Ω = 0, the static
        R_th of Primo and Jansen.

        Parameters
        ----------
        index : int, default 0
            The index of the frequency in `omegas`.

        Returns
        -------
        complex
            The thermal resistance R_th at that frequency, in K/W.
        """
        return self._resistance(self.values[index])

    def maximum(self, index: int = 0) -> float:
        """The largest ``|T̂|`` (K/W) at the vertices of the mesh.

        Parameters
        ----------
        index : int, default 0
            The index of the frequency in `omegas`.

        Returns
        -------
        float
            The largest ``|T̂|``, in K/W.
        """
        return _largest(self.values[index], self.problem.vertices)

    def table(self) -> str:
        """The response as text: R_th and the largest ``|T|`` at each frequency, under the mesh status.

        Returns
        -------
        str
            The table, one line per frequency.
        """
        lines = [
            self.model.report.status_line(),
            f"thermal response to {self.source.label}: {self.info['unknowns']:,} unknowns, {self.problem.description}",
            f"  {'Ω/2π (Hz)':>12} {'R_th (K/W)':>24} {'max |T| (K/W)':>14}",
        ]
        for i, omega in enumerate(self.omegas):
            r = self.thermal_resistance(i)
            lines.append(f"  {omega / 2 / np.pi:>12.4g} {r.real:>11.4g} {r.imag:+11.4g}i {self.maximum(i):>14.4g}")
        return "\n".join(lines)


def respond(
    model: Model,
    source: HeatSource,
    omegas: ArrayLike = 0.0,
    order: int | None = None,
    fixed: Sequence[str] | None = None,
    convective: Mapping[str, float] | None = None,
    radiating: Mapping[str, float] | None = None,
    interfaces: Mapping[str, float] | None = None,
    quiet: bool = False,
    backend: str = "auto",
    around: Heating | None = None,
) -> ThermalResponse:
    """The temperature rise per watt absorbed with the shape of `source`, at each angular frequency in `omegas`.

    Parameters
    ----------
    model : Model
        A meshed structure whose solids have thermal constants (``Material.thermal``).
    source : HeatSource
        A HeatSource (``thermal.absorption``, ``thermal.uniform``, ...).
    omegas : float or array_like of float, default 0.0
        The angular frequencies, in rad/s; 0 is the static field.
    order : int, optional
        Element order. Default: the mesh settings'.
    fixed : sequence of str, optional
        Boundaries with T = 0. Default: "outer" where it touches a thermal region.
    convective : dict of str to float or CoefficientFunction, optional
        The convective boundaries, as ``{boundary: h in W/(m² K)}``; h may be an NGSolve CoefficientFunction (of
        x, y, z in µm), to vary over the face: k/r of the medium on each side of an outer sphere cut by a substrate.
    radiating : dict of str to float, optional
        ``{boundary: emissivity}``: faces radiating to surroundings at the bath temperature, linearized at the bath,
        or at the local temperature `around` a heating (h_rad = 4εσT₀³, thermal.forms).
    interfaces : dict of str to float, optional
        ``{boundary: G in W/(m² K)}``: an interface conductance on named faces between two thermal regions, across
        which T jumps (physics/thermal/parts.py).
    quiet : bool, default False
        No progress line.
    backend : str, default "auto"
        The direct solver (``"auto"`` or one of ``linalg.direct.BACKENDS``).
    around : Heating, optional
        A Heating (``thermal.heat``): the small signal on top of that steady state, with the constants at its
        local temperature and the k'(T) term (curves.py); give the same `fixed` and `convective`. At Ω = 0 it is
        dΔT/dP, the incremental response. Default: around the bath.

    Returns
    -------
    ThermalResponse
        The temperature per watt absorbed at each frequency.
    """
    omegas = np.atleast_1d(np.asarray(omegas, dtype=float))
    started = time.perf_counter()
    state = None if around is None else around.state
    with Status(quiet, indent="thermal: ") as status:
        status("assembling")
        problem = _problem(model, order, fixed, convective, state=state, radiating=radiating, interfaces=interfaces)
        free = problem.free
        load = source.load(problem)
        values, infos = [], []
        for omega in omegas:
            status(f"solving at Ω/2π = {omega / 2 / np.pi:.4g} Hz: {len(free):,} unknowns")
            matrix = shifted_matrix(problem.k.mat, problem.c.mat, 1j * omega) if omega else problem.k.mat
            solution, info = linear.solve(
                matrix, load[free], SYMMETRY, free, backend, residual_limit=problem.residual_limit
            )
            full = np.zeros(len(load), dtype=complex)
            full[free] = solution
            values.append(full)
            infos.append(info)
        info = {"unknowns": len(free), "solves": infos, "seconds": time.perf_counter() - started}
        status.done(f"thermal: {len(omegas)} frequencies, {len(free):,} unknowns, {info['seconds']:.0f} s")
    return ThermalResponse(model, source, omegas, problem, values, load, info, state)


class ThermalModes(_Fields, ShowsTable):
    """The thermal modes of a model: from ``thermal.modes``.

    ``field(k)`` is mode k as a GridFunction; ``temperature(omega, n)`` is Σ over the first n modes of
    T_k b_k / (1/τ_k - iΩ).

    Parameters
    ----------
    model : Model
        The meshed structure.
    problem : ThermalProblem
        The assembled heat equation.
    taus : ndarray of float
        The times τ_k in s, longest first.
    vectors : ndarray of float, shape (DOF, modes)
        The modes on all DOF, normalized to T_kᵀ C T_k = 1 (C in SI: J/K).
    residuals : ndarray of float
        The residual of each mode, from the eigensolver.
    source : HeatSource or None
        The heat source the weights are for, or None.
    load : ndarray of float or None
        The load ∫ q̂ v of the source on all DOF, or None without a source.
    info : dict
        How the solve went: ``unknowns``, ``seconds`` and what the eigensolver reported.

    Attributes
    ----------
    weights : ndarray of float or None
        The weights b_k = T_kᵀ ∫ q̂ v of the source (None without one): the share of mode k in the response.
    """

    def __init__(
        self,
        model: Model,
        problem: ThermalProblem,
        taus: NDArray[np.floating],
        vectors: NDArray[np.floating],
        residuals: NDArray[np.floating],
        source: HeatSource | None,
        load: NDArray[np.floating] | None,
        info: dict[str, Any],
    ) -> None:
        self.model, self.problem, self.taus, self.vectors = model, problem, taus, vectors
        self.residuals, self.source, self.load, self.info = residuals, source, load, info
        self.weights = None if load is None else vectors.T @ load

    def __len__(self) -> int:
        return len(self.taus)

    def field(self, k: int) -> GridFunction:
        """Mode k as a GridFunction.

        Parameters
        ----------
        k : int
            The index of the mode, 0 for the slowest.

        Returns
        -------
        ngsolve.GridFunction
            The field T_k, normalized as `vectors`.
        """
        return self._field(self.vectors[:, k])

    def coefficients(self, omega: float, n: int | None = None) -> NDArray[np.complexfloating]:
        """The amplitude of each mode in T(Ω): b_k / (1/τ_k - iΩ) of the first n modes.

        Parameters
        ----------
        omega : float
            The angular frequency Ω, in rad/s.
        n : int, optional
            The number of modes. Default: all.

        Returns
        -------
        ndarray of complex
            The amplitude b_k / (1/τ_k - iΩ) of each of the first n modes.
        """
        n = n or len(self)
        return self.weights[:n] / (1 / self.taus[:n] - 1j * omega)

    def temperature(self, omega: float = 0.0, n: int | None = None) -> GridFunction:
        """T(Ω) per watt from the first n modes, a GridFunction.

        Parameters
        ----------
        omega : float, default 0.0
            The angular frequency Ω, in rad/s.
        n : int, optional
            The number of modes. Default: all.

        Returns
        -------
        ngsolve.GridFunction
            The sum Σ_k T_k b_k / (1/τ_k - iΩ) over the first n modes.
        """
        n = n or len(self)
        return self._field(self.vectors[:, :n] @ self.coefficients(omega, n))

    def step_response(self, point: Sequence[float], times: ArrayLike) -> NDArray[np.floating]:
        """The rise ΔT (K/W) at a point at each time after the source is switched on.

        The sum Σ_k T_k(r) b_k τ_k (1 - e^{-t/τ_k}).

        Parameters
        ----------
        point : sequence of float, shape (3,)
            The point (x, y, z), in µm.
        times : array_like of float
            The times after the source is switched on, in s.

        Returns
        -------
        ndarray of float
            The rise ΔT at the point at each time, in K/W.
        """
        at_point = np.array([self.field(k)(self.model.mesh(*point)) for k in range(len(self))]).real
        return (at_point * self.weights * self.taus) @ (1 - np.exp(-np.outer(1 / self.taus, times)))

    def thermal_resistances(self) -> NDArray[np.floating]:
        """The part R_th,k = N b_k² τ_k (K/W) of each mode in the static ∫ q̂ T̂ (they sum to R_th).

        Returns
        -------
        ndarray of float
            The thermal resistance R_th,k of each mode, in K/W.
        """
        return self.model.mass_factor * self.weights**2 * self.taus

    def table(self) -> str:
        """The modes as text: τ_k, R_th,k and the residual of each mode, under the mesh status.

        Returns
        -------
        str
            The table, one line per mode.
        """
        lines = [
            self.model.report.status_line(),
            f"{len(self)} thermal modes: {self.info['unknowns']:,} unknowns, {self.problem.description}",
            f"  {'k':>3} {'τ (s)':>11} {'R_th,k (K/W)':>13} {'residual':>9}",
        ]
        r = self.thermal_resistances() if self.weights is not None else [np.nan] * len(self)
        for k, tau in enumerate(self.taus):
            lines.append(f"  {k + 1:>3} {tau:>11.4g} {np.real(r[k]):>13.4g} {self.residuals[k]:>9.1e}")
        return "\n".join(lines)


def modes(
    model: Model,
    n_modes: int = 20,
    source: HeatSource | None = None,
    order: int | None = None,
    fixed: Sequence[str] | None = None,
    convective: Mapping[str, float] | None = None,
    radiating: Mapping[str, float] | None = None,
    interfaces: Mapping[str, float] | None = None,
    quiet: bool = False,
    backend: str = "auto",
    around: Heating | None = None,
) -> ThermalModes:
    """The `n_modes` slowest thermal modes (the longest τ), K T = (1/τ) C T.

    Needs a fixed or convective boundary: a model that only insulates has a mode of τ = ∞.

    Parameters
    ----------
    model : Model
        A meshed structure, as for `respond`.
    n_modes : int, default 20
        The number of modes.
    source : HeatSource, optional
        A HeatSource, for the weights of the modes in its response.
    order : int, optional
        Element order, as for `respond`.
    fixed : sequence of str, optional
        Boundaries with T = 0, as for `respond`.
    convective : dict of str to float or CoefficientFunction, optional
        The convective boundaries, as for `respond`.
    radiating : dict of str to float, optional
        ``{boundary: emissivity}``: faces radiating to surroundings at the bath temperature, linearized at the bath,
        or at the local temperature `around` a heating (h_rad = 4εσT₀³, thermal.forms).
    interfaces : dict of str to float, optional
        ``{boundary: G in W/(m² K)}``: an interface conductance on named faces between two thermal regions, across
        which T jumps (physics/thermal/parts.py).
    quiet : bool, default False
        No progress line.
    backend : str, default "auto"
        The direct solver, as for `respond`.
    around : Heating, optional
        A Heating: the modes with k and ρ c_p at its local temperature. Without the k'(T) term of `respond`
        (which would make K unsymmetric and the modes need their left vectors too), so their sum differs from
        ``respond(..., around=)`` by that term: small where the heating is small.

    Returns
    -------
    ThermalModes
        The modes with their times τ_k, longest first, and, with a `source`, their weights.

    Raises
    ------
    ValueError
        If the model loses no heat (no fixed and no convective boundary): its slowest mode has τ = ∞.
    """
    started = time.perf_counter()
    with Status(quiet, indent="thermal modes: ") as status:
        status("assembling")
        problem = _problem(
            model,
            order,
            fixed,
            convective,
            state=None if around is None else around.state,
            tangent=False,
            radiating=radiating,
            interfaces=interfaces,
        )
        if not problem.loses_heat:
            raise ValueError(
                "The model loses no heat (no fixed and no convective boundary): its slowest mode has τ = ∞."
            )
        free = problem.free
        k_matrix, c_matrix = to_scipy(problem.k.mat, free), to_scipy(problem.c.mat, free)
        result = eigen.solve(
            k_matrix, c_matrix, 0.0, n_modes=n_modes, symmetry=SYMMETRY, backend=backend, progress=status
        )
        rates = np.real(result.eigenvalues)
        order_by = np.argsort(rates)
        vectors = np.zeros((problem.space.ndof, len(rates)))
        apply_c = matvec_on_free_dofs(c_matrix, None)
        for column, k in enumerate(order_by):
            x = np.real(result.vectors[:, k])
            x = x / np.sqrt(x @ np.real(apply_c(x)))
            vectors[free, column] = x
        load = None if source is None else np.real(source.load(problem))
        info = {"unknowns": len(free), "seconds": time.perf_counter() - started, **result.info}
        status.done(f"thermal modes: {len(rates)} modes, {len(free):,} unknowns, {info['seconds']:.0f} s")
    return ThermalModes(model, problem, 1 / rates[order_by], vectors, result.residuals[order_by], source, load, info)


class Heating(_Fields, ShowsTable):
    """The steady temperature rise at an absorbed power, with constants that follow their curves.

    From ``thermal.heat``. ``release(model, temperature=heating)`` relaxes its thermal strain ∫ α dT;
    ``respond(..., around=heating)`` gives the small signal on top of it; ``thermo_optic_shift(mode)`` the shift of
    an optical mode by Δn = ∫ dn/dT dT.

    Parameters
    ----------
    model : Model
        The meshed structure.
    source : HeatSource
        The heat source.
    power : float
        The absorbed power, in W.
    problem : ThermalProblem
        The heat equation as it was last assembled.
    state : ThermalState
        A ThermalState: the curves at the solution, with the rise ΔT.
    load : ndarray
        The load of the source on all DOF, per watt absorbed.
    linear : ndarray of float
        The rise ΔT with every constant at the bath temperature, a DOF vector.
    history : list of float
        The relative size of each Newton step.
    converged : bool
        Whether Newton's method converged.
    info : dict
        How the solve went: ``unknowns`` and ``seconds``.
    """

    def __init__(
        self,
        model: Model,
        source: HeatSource,
        power: float,
        problem: ThermalProblem,
        state: ThermalState,
        load: NDArray[np.complexfloating],
        linear: NDArray[np.floating],
        history: list[float],
        converged: bool,
        info: dict[str, Any],
    ) -> None:
        self.model, self.source, self.power, self.problem, self.state = model, source, power, problem, state
        self.load, self.linear, self.history, self.converged, self.info = load, linear, history, converged, info

    @property
    def rise(self) -> GridFunction:
        """The GridFunction ΔT in K, real."""
        return self.state.rise

    @property
    def iterations(self) -> int:
        """The number of Newton steps taken."""
        return len(self.history)

    def at(self, point: Sequence[float]) -> float:
        """The rise ΔT (K) at a point inside a thermal region.

        Parameters
        ----------
        point : sequence of float, shape (3,)
            The point (x, y, z), in µm.

        Returns
        -------
        float
            The rise ΔT at the point, in K.
        """
        return float(self.rise(self.model.mesh(*point)))

    def maximum(self) -> float:
        """The largest ΔT (K) at the vertices of the mesh.

        Returns
        -------
        float
            The largest ΔT, in K.
        """
        return _largest(self.state.field.vec.FV().NumPy(), self.problem.vertices)

    @property
    def linear_maximum(self) -> float:
        """The largest ΔT (K) with every constant at the bath temperature (the linear solution)."""
        return _largest(self.linear, self.problem.vertices)

    def thermal_resistance(self) -> float:
        """The source-weighted rise per watt at this power, ∫ q̂ ΔT dV / P (K/W): the secant R_th.

        Returns
        -------
        float
            The secant R_th, in K/W.
        """
        return float(self.model.mass_factor * np.real(self.load) @ self.state.field.vec.FV().NumPy()) / self.power

    def thermo_optic_shift(self, mode: Mode) -> float:
        """The shift dω (rad/s) of an optical mode at this heating, with Δn = ∫ dn/dT dT along the curves.

        Parameters
        ----------
        mode : Mode
            The optical mode.

        Returns
        -------
        float
            The shift dω, in rad/s.
        """
        model = self.model

        def change(region):
            if model.materials[region].thermal is None:
                return None
            return self.state.index_change(region)

        return _optical_shift(model, mode, change, self.problem.order).real

    def table(self) -> str:
        """The heating as text: the Newton steps, the largest ΔT and R_th, under the mesh status.

        Returns
        -------
        str
            The table.
        """
        lines = [
            self.model.report.status_line(),
            f"steady heating by {self.source.label} at {self.power:.4g} W: {self.info['unknowns']:,} unknowns, "
            f"{self.problem.description}",
            f"  following the curves of {sorted(self.state.curves) or 'no region'}: "
            f"{self.iterations} Newton steps, {'converged' if self.converged else 'NOT converged'}",
            f"  largest ΔT {self.maximum():.4g} K (with the constants at the bath: {self.linear_maximum:.4g} K), "
            f"R_th {self.thermal_resistance():.4g} K/W",
        ]
        return "\n".join(lines)


def heat(
    model: Model,
    source: HeatSource,
    power: float,
    order: int | None = None,
    fixed: Sequence[str] | None = None,
    convective: Mapping[str, float] | None = None,
    radiating: Mapping[str, float] | None = None,
    interfaces: Mapping[str, float] | None = None,
    tolerance: float = 1e-10,
    max_iterations: int = 40,
    quiet: bool = False,
    backend: str = "auto",
) -> Heating:
    """The steady temperature rise for `power` watts absorbed with the shape of `source`.

    The thermal constants of each material are those at the local temperature where it follows a curve (curves.py):
    the equation -div(k(T₀ + ΔT) grad ΔT) = q, by Newton's method from the linear solution. Not for periodic cells.

    Parameters
    ----------
    model : Model
        A meshed structure, as for `respond`.
    source : HeatSource
        A HeatSource, as for `respond`.
    power : float
        The absorbed power in W (over the full structure, as the source is normalized).
    order : int, optional
        Element order, as for `respond`.
    fixed : sequence of str, optional
        Boundaries with T = 0, as for `respond`.
    convective : dict of str to float or CoefficientFunction, optional
        The convective boundaries, as for `respond`.
    radiating : dict of str to float, optional
        ``{boundary: emissivity}``: faces radiating to surroundings at the bath temperature T₀, with the full loss
        εσ[(T₀ + ΔT)⁴ - T₀⁴] (thermal.forms); the problem is then nonlinear even with constant k and ρc_p.
    interfaces : dict of str to float, optional
        ``{boundary: G in W/(m² K)}``: an interface conductance on named faces between two thermal regions, across
        which T jumps (physics/thermal/parts.py).
    tolerance : float, default 1e-10
        Stop when the Newton step is below `tolerance` x the largest ΔT.
    max_iterations : int, default 40
        Newton steps per stage.
    quiet : bool, default False
        No progress line.
    backend : str, default "auto"
        The direct solver, as for `respond`.

    Returns
    -------
    Heating
        The steady rise ΔT, with the curves at the solution.

    Raises
    ------
    NotImplementedError
        If the model is a periodic cell.
    ValueError
        If the temperature leaves the range of a material's curve (``ThermalConstants.limits``: for Silicon the
        conductivity data, 1-1681 K).

    Warns
    -----
    SimulationWarning
        If Newton's method did not converge in `max_iterations` steps.

    Notes
    -----
    When the linear solution (constants at the bath) heats by more than half the bath temperature, the power is
    ramped up in doublings, each stage from the solution of the last (``_power_ramp``, ``_Newton``). At the end the
    curves are sampled again around the solution and Newton polishes it.
    """
    if model.structure.lattice:
        raise NotImplementedError("thermal.heat is not written for periodic cells.")
    started = time.perf_counter()
    with Status(quiet, indent="heat: ") as status:
        status("assembling at the bath temperature")
        base = _problem(model, order, fixed, convective, radiating=radiating, interfaces=interfaces)
        free = base.free
        load = source.load(base)
        b = power * np.real(load)
        solution, _ = linear.solve(
            base.k.mat, b[free].astype(complex), SYMMETRY, free, backend, residual_limit=base.residual_limit
        )
        linear_values = np.zeros(len(load))
        linear_values[free] = np.real(solution)
        real_space = base.parts.space(base.order, base.fixed, complex=False)
        fractions = _power_ramp(model, base.regions, _largest(linear_values, base.vertices))
        rise = GridFunction(real_space)
        rise.vec.FV().NumPy()[:] = linear_values * fractions[0]  # the curves are sampled for this first guess
        state = ThermalState(model, base.regions, rise, base.parts)
        history, converged, problem = [], True, base
        if state.curves or base.radiating:
            conduction = _Conduction(state, base)
            newton = _Newton(conduction, state, free, max_iterations, backend, history)
            values = rise.vec.FV().NumPy()

            def stage(fraction, last, tolerance=tolerance):
                status(f"Newton from step {len(history) + 1} at {fraction:.3g} of the power: {len(free):,} unknowns")
                return newton.solve(fraction * b[free], tolerance if last else max(tolerance, RAMP_TOLERANCE))

            try:
                for number, fraction in enumerate(fractions):
                    if number:  # predicted along the tangent of the last stage: dΔT = J⁻¹ b dP
                        values[free] += newton.predict((fraction - fractions[number - 1]) * b[free])
                        newton.close()  # far from where it was factorized: a new tangent for the first step
                    converged, handed = stage(fraction, last=number == len(fractions) - 1)
                    if not converged:
                        break
                if converged:
                    state.fit()  # the finest sampling of the curves, around the solution: Newton polishes it
                    converged, handed = stage(1.0, last=True)
            finally:
                newton.close()
            problem = _handed_out(
                handed,
                state,
                lambda: _problem(
                    model, order, fixed, convective, state, tangent=True, radiating=radiating, interfaces=interfaces
                ),
            )
            if not converged:
                warn(
                    f"thermal.heat did not converge in {max_iterations} Newton steps (last step {history[-1]:.1e} of "
                    f"the largest ΔT). The heating may be too strong for the curves' range, or the curve too steep."
                )
        info = {"unknowns": len(free), "seconds": time.perf_counter() - started}
        status.done(
            f"heat: {power:.4g} W, largest ΔT {_largest(rise.vec.FV().NumPy(), base.vertices):.4g} K, "
            f"{len(history)} Newton steps, {info['seconds']:.0f} s"
        )
    return Heating(model, source, power, problem, state, load, linear_values, history, converged, info)


def _power_ramp(model: Model, regions: Iterable[str], linear_rise: float) -> list[float]:
    """The fractions of the power that thermal.heat solves in turn, the last one 1. Only 1 unless the linear
    solution (largest rise linear_rise, K) heats by more than half the bath temperature of a material that follows
    a curve, as Si near 4 K does, where k ∝ T³ is tiny at the bath: then the power doubles from stage to stage."""
    following = [model.materials[r].thermal for r in regions]
    following = [thermal for thermal in following if thermal is not None and thermal.follows_curve]
    if not following:
        return [1.0]
    excess = linear_rise / (0.5 * min(thermal.temperature for thermal in following))
    stages = min(int(np.ceil(np.log2(excess))), 30) if excess > 1 else 0
    return [2.0**-k for k in range(stages, 0, -1)] + [1.0]


class _Conduction:
    """K(ΔT) ΔT and its tangent at the present ThermalState, for `_Newton`, with the constants as values stored at the
    quadrature points (``curves.AtPoints``) instead of the curves' splines: the flow ∫ k ∇ΔT·∇v (+ the convective
    and radiating faces) is one vector assembly, and the tangent K + ∫ k' v ∇ΔT·∇u one matrix assembly, on the real
    space of the rise. Both equal those of thermal.forms with the splines to round-off (``test_thermal_time.py``).

    Parameters
    ----------
    state : ThermalState
        The state, its rise on a real H1 space.
    base : ThermalProblem
        The problem at the bath: its regions, convective faces, quadrature order and free unknowns.
    """

    def __init__(self, state: ThermalState, base: ThermalProblem) -> None:
        self.points, self.free = AtPoints(state, base.quadrature_order), base.free
        parts, space = state.parts, state.field.space
        u_all, v_all = space.TnT()
        self._flow, self._tangent = LinearForm(space), BilinearForm(space)
        for region in base.regions:
            u, v, rise = parts.on(u_all, region), parts.on(v_all, region), state.on(region)
            within, k = self.points.within(region), self.points.conductivity(region)
            slope = self.points.conductivity_slope(region)
            self._flow += k * 1e-6 * grad(rise) * grad(v) * within
            self._tangent += k * 1e-6 * grad(u) * grad(v) * within
            if slope is not None:
                self._tangent += slope * 1e-6 * u * grad(rise) * grad(v) * within
        faces_flow, faces_tangent = _face_terms(state, base)
        if faces_flow is not None:
            self._flow += faces_flow
            self._tangent += faces_tangent

    def flow(self) -> NDArray[np.floating]:
        """K(ΔT) ΔT on the free unknowns, at the present state."""
        self.points.refresh()
        with TaskManager():
            self._flow.Assemble()
        return self._flow.vec.FV().NumPy()[self.free].copy()

    def tangent(self) -> BaseMatrix:
        """K + the k'(T) term at the present state."""
        self.points.refresh()
        with TaskManager():
            self._tangent.Assemble()
        return self._tangent.mat


def _handed_out(
    handed: tuple[NDArray[np.floating], dict] | None, state: ThermalState, make: Callable[[], ThermalProblem]
) -> ThermalProblem | None:
    """The problem thermal.heat hands out, made with the curves' splines (thermal.forms) at the state Newton's last
    step started from (`handed`: the rise there and the curves then), as before Newton read stored values."""
    if handed is None:
        return None
    values, curves = state.field.vec.FV().NumPy(), state.curves
    now = values.copy(), dict(curves)
    values[:], state.curves = handed[0], dict(handed[1])
    try:
        return make()
    finally:
        values[:], state.curves = now


class _Newton:
    """Newton's method for K(ΔT) ΔT = target on the free unknowns, from and into state.rise, keeping its tangent.

    conduction: K(ΔT) ΔT and the tangent at the present state (`_Conduction`). Each step solves
    K_tangent δ = target - K ΔT, with K_tangent factorized in real numbers (`_factorized`). The factorization is
    kept from step to step, and from one `solve` to the next, while the steps shrink by more than RENEW_ABOVE each
    (a chord method): it is factorized again at the present state when a step shrank by less, or grew. A step on a
    new tangent that would make the residual grow is halved (backtracking, at most 8 times). The relative size of
    each step is added to `history`.
    """

    def __init__(
        self,
        conduction: _Conduction,
        state: ThermalState,
        free: NDArray[np.integer],
        max_iterations: int,
        backend: str,
        history: list[float],
    ) -> None:
        self.conduction, self.state, self.free, self.history = conduction, state, free, history
        self.max_iterations, self.backend = max_iterations, backend
        self.x = state.field.vec.FV().NumPy()
        self._tangent: Factorization | None = None
        self.factorizations = 0

    def _cover(self) -> None:  # the curves wide enough for the present ΔT; the stored values follow
        self.state.cover()

    def _residual(self, target: NDArray[np.floating]) -> NDArray[np.floating]:
        return target - self.conduction.flow()

    def _renew(self) -> None:
        self.close()
        self._tangent = _factorized(self.conduction.tangent(), self.free, self.backend)
        self.factorizations += 1

    def _step(self, r: NDArray[np.floating]) -> NDArray[np.floating]:
        return np.real(self._tangent.solve(r))

    def _size(self, delta: NDArray[np.floating]) -> float:
        return float(np.abs(delta).max() / max(np.abs(self.x[self.free]).max(), 1e-300))

    def predict(self, change: NDArray[np.floating]) -> NDArray[np.floating]:
        """J⁻¹ change with the tangent held now (the change of ΔT for a change of the load), or zeros if none."""
        return self._step(change) if self._tangent is not None else np.zeros(len(self.free))

    def solve(self, target: NDArray[np.floating], tolerance: float) -> tuple[bool, tuple | None]:
        """Newton until a step is below `tolerance` of the largest ΔT (on an older tangent: its error bound, the step
        times rate / (1 - rate), as well). Returns (converged, the rise and the curves at the state the last step
        started from: where `_handed_out` makes the problem to hand out)."""
        x, free = self.x, self.free
        handed, previous = None, None
        for iteration in range(self.max_iterations):
            self._cover()
            r = self._residual(target)
            fresh = self._tangent is None
            if fresh:
                self._renew()
            delta = self._step(r)
            size = self._size(delta)
            if not fresh and previous is not None and size >= previous:  # the old tangent no longer contracts
                self._renew()
                fresh, delta = True, self._step(r)
                size = self._size(delta)
            self.history.append(size)
            done = _contracts(size, previous, tolerance, fresh)
            if done or iteration == self.max_iterations - 1:
                handed = x.copy(), dict(self.state.curves)  # the problem is handed out at this state
            start = x[free].copy()
            if done:  # converged: the residual is at round-off, take the step as it is
                x[free] = start + delta
                return True, handed

            def at(values):
                x[free] = values
                self._cover()
                return self._residual(target)

            _, _, damping, grew = _backtracked(start, delta, at, np.linalg.norm(r), 8 if fresh else 1)
            if damping < 1 or grew or (previous is not None and size / previous > RENEW_ABOVE):
                self.close()  # a new tangent for the next step
            previous = size
        return False, handed

    def close(self) -> None:
        """Free the factorized tangent."""
        if self._tangent is not None:
            self._tangent.close()
            self._tangent = None
