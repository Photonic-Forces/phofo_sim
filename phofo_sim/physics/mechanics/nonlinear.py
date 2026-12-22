r"""The geometrically nonlinear release: Newton's method on the Saint Venant-Kirchhoff energy of the release, with
the continuation past buckling (``release(model, nonlinear=True)``; physics/mechanics/release.py says what is solved).

From the linear release, Newton's method minimizes the energy of the Green-Lagrange strain (`green_lagrange`,
`energy_form`). Past buckling it starts just beyond the onset along the buckling mode (`_past_onset`) and goes on by
arc-length continuation (`_arc_length`); should that fail, the film stress is ramped up from zero (`_ramp`). The
stability of the shape found is the sign of the lowest eigenvalues of its tangent (`_lowest_eigenvalues`).
"""

from __future__ import annotations

import warnings
from typing import TYPE_CHECKING

import numpy as np
from ngsolve import (
    CF,
    H1,
    BilinearForm,
    FESpace,
    GridFunction,
    InnerProduct,
    Parameter,
    TaskManager,
    Variation,
    dx,
    grad,
)

from ...linalg.operators import free_dof_indices, to_scipy
from ...messages import InaccurateFactorizationWarning, Status, warn
from .forms import COMPONENTS, component_conditions

if TYPE_CHECKING:
    from collections.abc import Mapping, Sequence
    from typing import Any

    from ngsolve import CoefficientFunction, Region
    from numpy.typing import NDArray

    from ...materials import Material
    from ...model import Model
    from ...results import Mode
    from .release import Release

NEWTON_TOLERANCE = 1e-10
"""The nonlinear release stops when a Newton step changes u_s by less than this, relative to |u_s|."""
RAMP_TOLERANCE = 1e-6  # of the load steps on the way to the full film stress (_ramp): only that is solved to 1e-10
ONSET_STEP = 1.1  # past buckling, the first load step: this times the linear release's onset (_past_onset)
ARC_FIRST = 0.1  # arc-length continuation: the first step, as a share of the film stress (_arc_length)
ARC_ITERATIONS = 6  # arc-length continuation: the iterations a step should take; Δl grows or shrinks towards it
REFACTOR_ABOVE = 0.3  # Newton factorizes its tangent again when a step shrank by less than this (_newton_steps)
LINE_SEARCH_ABOVE = 1e-6  # relative to |u_s|: a Newton step this small is not cut back (_newton_steps)
NEWTON_FLOOR = 1e-6  # µm: |u_s| (of the DOF vector) below which a Newton step is measured against this instead:
# a release whose answer is u_s = 0 (a beam clamped at both ends, stressed along it alone) then converges
NEWTON_ITERATIONS = 20
"""The nonlinear release gives up after this many Newton steps (at one load step)."""
SMALLEST_LOAD_STEP = 1e-4
"""A nonlinear release ramped up in load steps fails when a step would be smaller than this share of the stress."""
STABILITY_SEARCH = 6  # the eigenvalues of the tangent nearest zero the stability check finds (_lowest_eigenvalues)


def newton(
    model: Model,
    order: int,
    conditions: Mapping[str, Sequence[str]],
    initial: Mapping[str, CoefficientFunction],
    start: NDArray[np.floating],
    info: dict[str, Any],
    imperfection: CoefficientFunction | Sequence[float | CoefficientFunction] | Mode | Release | None,
    steps: int,
    backend: str,
    status: Status,
) -> tuple[GridFunction, Sequence[GridFunction] | None, dict[str, Any]]:
    """The displacement of the geometrically nonlinear release (module docstring), by Newton's method.

    From `start`, as film.release's _newton; if that does not converge, from zero with the film stress ramped up in
    load steps. Past buckling, from just past its onset along the buckling mode.

    Parameters
    ----------
    model : Model
        The meshed structure.
    order : int
        The element order.
    conditions : dict of str to sequence of str
        The mechanical conditions of the release's class (component_conditions).
    initial : dict of str to ngsolve.CoefficientFunction
        The initial (film) stress of each region, in Voigt form.
    start : numpy.ndarray
        The linear release's DOF vector (real).
    info : dict
        The release's information so far.
    imperfection : CoefficientFunction, sequence, Mode, Release or None
        The stress-free imperfect shape (_imperfect_shape), or None for the perfect structure.
    steps : int
        The load steps of a ramp.
    backend : str
        The direct solver.
    status : Status
        For the progress lines.

    Returns
    -------
    displacement : ngsolve.GridFunction
        The displacement.
    shape : sequence of ngsolve.GridFunction or None
        The imperfect shape's components, or None.
    info : dict
        `info` with "newton", "load_steps", "imperfection", "lowest", "negative_eigenvalues" and "stable" added.

    Warns
    -----
    UserWarning
        If the release ends on an unstable shape.
    """
    materials, solids = model.materials, model.structure.solid_regions()
    space = nonlinear_space(model, order, conditions)
    shape = _imperfect_shape(space, model.mesh.Materials("|".join(solids)), imperfection)
    load = Parameter(1.0)  # the share of the film stress: 1, or less while it is ramped up
    form = energy_form(model, order, space, initial, shape, load)
    displacement = GridFunction(space)
    values = displacement.vec.FV().NumPy()
    values[:] = start
    free = free_dof_indices(space)
    newton = []
    load_steps, tangent = [1.0], None

    def lowest_eigenvalues():
        return _lowest_eigenvalues(form, space, materials, solids, displacement, free, backend)

    # Past buckling the linear release's tangent has a negative eigenvalue, and Newton from it would converge onto
    # the unbuckled shape, a saddle: then start just past the onset along the buckling mode instead (_past_onset)
    if _is_stable(*lowest_eigenvalues()):
        if _newton_steps(form, displacement, free, backend, newton):
            tangent = lowest_eigenvalues()
    else:
        status("nonlinear: past buckling, from its onset")
        load_steps = _past_onset(form, displacement, free, backend, newton, load, steps, status, start)
        if load_steps is not None:
            tangent = lowest_eigenvalues()
    if tangent is None or not _is_stable(*tangent):  # from zero, the film stress ramped up
        load_steps = _ramp(form, displacement, free, backend, newton, load, steps, status)
        tangent = lowest_eigenvalues()
    lowest, negative = tangent
    info = dict(info, newton=newton, load_steps=load_steps, imperfection=imperfection is not None, lowest=lowest,
                negative_eigenvalues=negative, stable=_is_stable(lowest, negative))  # fmt: skip
    if not info["stable"]:
        warn(
            "The nonlinear release ends on an unstable shape: its tangent stiffness has a negative eigenvalue in the "
            "class of the release. A perfect structure pushed past buckling stays straight in this solve; give it an "
            "imperfection in the shape of its buckling mode (imperfection=)."
        )
    return displacement, shape, info


def _is_stable(lowest: Sequence[float], negative: int | None) -> bool:
    """Whether a shape is stable, from _lowest_eigenvalues: no negative eigenvalue of its tangent counted (if they
    were counted) and none found at or below zero."""
    return bool(min(lowest) > 0 and not negative)


def nonlinear_space(model: Model, order: int, conditions: Mapping[str, Sequence[str]]) -> FESpace:
    """The space of the nonlinear release's displacement: three real H1 components on the solids.

    Parameters
    ----------
    model : Model
        The meshed structure.
    order : int
        The element order.
    conditions : dict of str to sequence of str
        The mechanical conditions: each component is held where they hold it.

    Returns
    -------
    ngsolve.FESpace
        The product space of the three components.

    Raises
    ------
    NotImplementedError
        If the conditions include an oblique mirror plane.
    """
    mesh = model.mesh
    zero_on, oblique, _ = component_conditions(mesh, conditions)
    if oblique:
        raise NotImplementedError(
            f"The nonlinear release has no oblique mirror planes yet ({[p for p, _, _ in oblique]}); use the linear "
            "one."
        )
    where = mesh.Materials("|".join(model.structure.solid_regions()))
    return FESpace([H1(mesh, order=order, definedon=where, dirichlet="|".join(zero_on[c])) for c in COMPONENTS])


def energy_form(
    model: Model,
    order: int,
    space: FESpace,
    initial: Mapping[str, CoefficientFunction],
    shape: Sequence[GridFunction] | None = None,
    load: float | Parameter = 1.0,
) -> BilinearForm:
    """The Saint Venant-Kirchhoff energy of the nonlinear release (module docstring) as a Variation on `space`.

    The energy is divided by C11 of the first solid, so that its numbers are of order one.

    Parameters
    ----------
    model : Model
        The meshed structure.
    order : int
        The element order (for the integration order).
    space : ngsolve.FESpace
        The displacement's space (`nonlinear_space`).
    initial : dict of str to ngsolve.CoefficientFunction
        The initial (film) stress of each region, in Voigt form.
    shape : sequence of ngsolve.GridFunction, optional
        The stress-free imperfect shape's components (`green_lagrange`).
    load : float or ngsolve.Parameter, default 1.0
        The share of the film stress (a Parameter while it is ramped up).

    Returns
    -------
    ngsolve.BilinearForm
        The energy, whose derivatives are the residual and the tangent.
    """
    mesh, materials, solids = model.mesh, model.materials, model.structure.solid_regions()
    strain = green_lagrange(space.TrialFunction(), shape)
    scale = materials[solids[0]].stiffness[0, 0]
    form = BilinearForm(space)
    for region in solids:
        stiffness = CF(tuple((materials[region].stiffness / scale).ravel()), dims=(6, 6))
        energy = 0.5 * InnerProduct(stiffness * strain, strain)
        if region in initial:
            energy = energy + load * InnerProduct(initial[region] / scale, strain)
        form += Variation(energy.Compile() * dx(definedon=mesh.Materials(region), bonus_intorder=order))
    return form


def _newton_steps(
    form: BilinearForm,
    displacement: GridFunction,
    free: NDArray[np.integer],
    backend: str,
    newton: list[float],
    tolerance: float = NEWTON_TOLERANCE,
) -> bool:
    """Newton's method on `form` (a Variation) from `displacement`, at the load set, as film.release's: each step cut
    back until the energy falls. Modified Newton: the tangent is factorized again only when a step on the last one
    shrank by less than REFACTOR_ABOVE, or was cut back; a step on an older tangent counts as converged only when
    the steps shrink fast as well. Appends each step's size relative to |u| to `newton`. Returns whether a step fell
    below `tolerance` within NEWTON_ITERATIONS steps; it gives up sooner once its steps no longer halve in three
    iterations."""
    from ...linalg.direct import factorize

    values = displacement.vec.FV().NumPy()
    residual = displacement.vec.CreateVector()
    trial = displacement.vec.CreateVector()
    first, factorization, refactor = len(newton), None, True
    try:
        for _ in range(NEWTON_ITERATIONS):
            with TaskManager():
                if refactor:
                    form.AssembleLinearization(displacement.vec)
                form.Apply(displacement.vec, residual)
            if refactor:  # the tangent is real and symmetric: a scipy matrix, factorized in real arithmetic
                if factorization is not None:
                    factorization.close()
                try:  # near buckling it is nearly singular; Newton's own test of its steps is what counts here
                    with warnings.catch_warnings():
                        warnings.simplefilter("ignore", InaccurateFactorizationWarning)
                        factorization = factorize(to_scipy(form.mat, free), "real_symmetric", backend=backend)
                except (RuntimeError, ValueError, ArithmeticError):  # a singular tangent: at a bifurcation
                    factorization = None
                    return False
            fresh, cut = refactor, False
            step = np.real(factorization.solve(-residual.FV().NumPy()[free]))
            size = np.linalg.norm(values[free]) + NEWTON_FLOOR
            # Past buckling a full step can climb onto an unstable shape: halve it until W falls. A step of under
            # LINE_SEARCH_ABOVE of |u| is taken whole: W then changes by round-off, and halving it on that noise
            # stalls a Newton that has converged.
            energy = form.Energy(displacement.vec) if np.linalg.norm(step) > LINE_SEARCH_ABOVE * size else None
            for _ in range(8 if energy is not None else 0):
                trial.data = displacement.vec
                trial.FV().NumPy()[free] += step
                if form.Energy(trial) <= energy + 1e-12 * abs(energy):
                    break
                step, cut = step / 2, True
            values[free] += step
            newton.append(float(np.linalg.norm(step) / max(np.linalg.norm(values[free]), NEWTON_FLOOR)))
            if not np.isfinite(newton[-1]):
                return False
            rate = newton[-1] / newton[-2] if len(newton) - first > 1 else 0.0  # the first: try its tangent again
            if newton[-1] < tolerance and (fresh or rate < 0.5):
                return True
            refactor = cut or rate > REFACTOR_ABOVE
            if len(newton) - first > 3 and newton[-1] > 0.5 * newton[-4] and fresh:  # crawling on halved steps
                return False  # a smaller load step converges sooner than the remaining iterations would
        return False
    finally:
        if factorization is not None:
            factorization.close()


def _ramp(
    form: BilinearForm,
    displacement: GridFunction,
    free: NDArray[np.integer],
    backend: str,
    newton: list[float],
    load: Parameter,
    steps: int,
    status: Status,
    share: float = 0.0,
) -> list[float]:
    """The film stress ramped up from zero to its full value, Newton at each load step: steps grow by half while
    Newton converges in four iterations or fewer, and are halved when it does not converge. Each load step starts
    from the shape extrapolated from the last two (a secant predictor), and is solved to RAMP_TOLERANCE; only the
    full load to NEWTON_TOLERANCE. share: where it starts, from zero (the displacement too), or from the shape and
    load reached (_past_onset). Returns the loads reached."""
    values = displacement.vec.FV().NumPy()
    if share == 0.0:
        values[:] = 0.0
    step, reached = min(1.0 / steps, 1.0 - share), []
    previous = None  # (share, values) of the load step before the last one reached
    while share < 1.0 - 1e-12:
        target = min(1.0, share + step)
        load.Set(target)
        saved, before = values.copy(), len(newton)
        if previous is not None:  # the secant through the last two shapes, out to the new load
            values += (target - share) / (share - previous[0]) * (saved - previous[1])
        status(f"nonlinear: load {target:.4f} of the film stress, step {step:.3g}")
        tolerance = NEWTON_TOLERANCE if target >= 1.0 - 1e-12 else RAMP_TOLERANCE
        if _newton_steps(form, displacement, free, backend, newton, tolerance):
            previous = (share, saved)
            share = target
            reached.append(target)
            if len(newton) - before <= 4:
                step = min(1.5 * step, 0.25)
        else:
            values[:] = saved
            step /= 2
            if step < SMALLEST_LOAD_STEP:
                raise RuntimeError(
                    f"The nonlinear release did not converge past {share:.4f} of the film stress: the load step fell "
                    f"below {SMALLEST_LOAD_STEP:g}. The structure may snap through there; give it an imperfection "
                    "(imperfection=), or release a smaller stress."
                )
    load.Set(1.0)
    return reached


def green_lagrange(
    u: Sequence[CoefficientFunction], shape: Sequence[GridFunction] | None = None
) -> CoefficientFunction:
    """The Green-Lagrange strain ½ (Fᵀ F − I) of a displacement, as film.release's in the plane.

    Parameters
    ----------
    u : sequence of ngsolve.CoefficientFunction
        The displacement's three components.
    shape : sequence of ngsolve.GridFunction, optional
        The components u0 of the imperfect shape, which is stress-free: the strain is then E(u0 + u) − E(u0).

    Returns
    -------
    ngsolve.CoefficientFunction
        (E_xx, E_yy, E_zz, 2 E_yz, 2 E_xz, 2 E_xy).
    """

    gradient = CF(tuple(grad(c) for c in u), dims=(3, 3))  # row i: the gradient of u_i
    # E(u0 + u) - E(u0) = ½ (F0ᵀ ∇u + ∇uᵀ F0 + ∇uᵀ ∇u) with F0 = I + ∇u0: written so, not as the difference, for a
    # small expression to differentiate (assembling the tangent is 14 times faster)
    stretched = (
        gradient if shape is None else gradient + CF(tuple(grad(c) for c in shape), dims=(3, 3)).trans * gradient
    )
    E = 0.5 * (stretched + stretched.trans + gradient.trans * gradient)
    return CF((E[0, 0], E[1, 1], E[2, 2], 2 * E[1, 2], 2 * E[0, 2], 2 * E[0, 1]))


def _imperfect_shape(
    space: FESpace,
    where: Region,
    imperfection: CoefficientFunction | Sequence[float | CoefficientFunction] | Mode | Release | None,
) -> Sequence[GridFunction] | None:
    """The imperfection on the displacement's own elements, as the components of a GridFunction (so that its
    gradient is of that space), or None. imperfection: a vector coefficient function, three numbers or
    coefficient functions, or anything with vector() (a Mode, a Release)."""
    if imperfection is None:
        return None
    if hasattr(imperfection, "vector"):
        imperfection = imperfection.vector()
    elif isinstance(imperfection, (tuple, list)):
        imperfection = CF(tuple(imperfection))
    shape = GridFunction(space)
    for index, component in enumerate(shape.components):
        component.Set(imperfection[index].real, definedon=where)
    return shape.components


def _past_onset(
    form: BilinearForm,
    displacement: GridFunction,
    free: NDArray[np.integer],
    backend: str,
    newton: list[float],
    load: Parameter,
    steps: int,
    status: Status,
    start: NDArray[np.floating],
) -> list[float] | None:
    """Past buckling: the onset s_c of the linear release (the smallest s with K0 + s (K1 - K0) singular, K0 the
    tangent of the unloaded, unmoved structure and K1 the tangent at the linear release `start`), then Newton at
    ONSET_STEP s_c from s u_lin plus the buckling mode, its amplitude the minimum of the energy along the mode (a
    quartic in it: SVK energy of a strain quadratic in u), then the ramp on from there. Returns the loads reached,
    or None if the onset is not found or Newton does not converge there (the caller ramps up from zero)."""
    from scipy.sparse.linalg import LinearOperator, eigsh

    from ...linalg.direct import factorize

    values = displacement.vec.FV().NumPy()
    with TaskManager():
        form.AssembleLinearization(displacement.vec)  # K1: at the linear release, the full load
        tangent = to_scipy(form.mat, free).real
        load.Set(0.0)
        values[:] = 0.0
        form.AssembleLinearization(displacement.vec)  # K0
        unloaded = to_scipy(form.mat, free).real
    factorization = factorize(unloaded, "real_symmetric", backend=backend)
    try:  # (K1 - K0) v = μ K0 v: the onset is at s = -1/μ for the most negative μ
        inverse = LinearOperator(unloaded.shape, matvec=lambda b: np.real(factorization.solve(b)))
        mu, vectors = eigsh(tangent - unloaded, k=1, M=unloaded, Minv=inverse, which="SA")
    except Exception:  # noqa: BLE001 (ARPACK's own errors): no onset, the ramp from zero instead
        return None
    finally:
        factorization.close()
    if not mu[0] < 0:
        return None
    onset = float(min(1.0, ONSET_STEP * (-1.0 / mu[0])))
    mesh = displacement.space.mesh
    size = float(np.ptp(np.array(mesh.ngmesh.Coordinates()), axis=0).min())  # the thinnest side of the model, µm
    mode = vectors[:, 0] / np.abs(vectors[:, 0]).max()  # 1 µm at its largest
    load.Set(onset)
    base = onset * start[free]
    amplitude, scale = 0.0, max(np.abs(start[free]).max(), 1e-3 * size)
    for _ in range(6):  # W along the mode is a quartic in its amplitude: five values give it exactly, if they are
        # spread over its minimum (else the a⁴ term is lost in round-off): sampled again around it until it is
        samples = amplitude + scale * np.array([-2.0, -1.0, 0.0, 1.0, 2.0])
        energies = []
        for a in samples:
            values[free] = base + a * mode
            energies.append(form.Energy(displacement.vec))
        quartic = np.polyfit(samples - amplitude, energies, 4)
        turning = [r.real for r in np.roots(np.polyder(quartic)) if abs(r.imag) < 1e-9 * (1 + abs(r))]
        best = min(turning, key=lambda a: np.polyval(quartic, a))
        amplitude += best
        if abs(best) <= 2 * scale:
            break
        scale = abs(best) / 2
    values[:] = 0.0
    values[free] = base + amplitude * mode
    status(f"nonlinear: load {onset:.4f} of the film stress, just past its onset, along the buckling mode")
    if not _newton_steps(form, displacement, free, backend, newton, NEWTON_TOLERANCE if onset >= 1 else RAMP_TOLERANCE):
        return None
    if onset >= 1.0:
        return [1.0]
    continued = _arc_length(form, displacement, free, backend, newton, load, onset, status)
    if continued is None:  # the load ramp instead, from the same shape
        load.Set(onset)
        continued = _ramp(form, displacement, free, backend, newton, load, steps, status, share=onset)
    return [onset] + continued


def _arc_length(
    form: BilinearForm,
    displacement: GridFunction,
    free: NDArray[np.integer],
    backend: str,
    newton: list[float],
    load: Parameter,
    share: float,
    status: Status,
) -> list[float] | None:
    """From the converged shape at `share` of the film stress on to the full load by arc-length continuation
    (Crisfield, cylindrical: each step a length Δl in u, the load following), with the factorization reused as in
    _newton_steps. Δl grows while a step takes few iterations and is halved when one fails; the last step is
    load-controlled onto the full load (_newton_steps). Unlike the load ramp it passes a limit point. Returns the
    loads reached, or None if it fails (the displacement is then as it started)."""
    from ...linalg.direct import factorize

    vector = displacement.vec
    values = vector.FV().NumPy()
    residual = vector.CreateVector()
    start_values, start_share = values.copy(), share

    def forces(s):  # R(u, s) and q = ∂R/∂s on the free DOF: R is affine in the load
        load.Set(s + 1.0)
        form.Apply(vector, residual)
        shifted = residual.FV().NumPy()[free].copy()
        load.Set(s)
        form.Apply(vector, residual)
        r = residual.FV().NumPy()[free].copy()
        return r, shifted - r

    def tangent(s):
        load.Set(s)
        with TaskManager():
            form.AssembleLinearization(vector)
        return factorize(to_scipy(form.mat, free), "real_symmetric", backend=backend)

    def solve(factorization, b):
        return np.real(factorization.solve(b))

    reached, direction, length = [], None, None
    factorization = None
    try:
        while share < 1.0 - 1e-12:
            if factorization is None:
                factorization = tangent(share)
            _, q = forces(share)
            b = solve(factorization, -q)  # the tangent of the path: du/ds
            if length is None:  # the first step: as a load step of ARC_FIRST
                length = ARC_FIRST * np.linalg.norm(b)
            sign = 1.0 if direction is None or direction @ b >= 0 else -1.0
            ds = sign * length / np.linalg.norm(b)
            if share + ds >= 1.0 - 1e-12:  # the last step: onto the full load, along the tangent
                held = values.copy()
                values[free] += (1.0 - share) * b
                load.Set(1.0)
                factorization.close()
                factorization = None
                saved_newton = len(newton)
                if _newton_steps(form, displacement, free, backend, newton):
                    return reached + [1.0]
                del newton[saved_newton:]
                values[:] = held  # back (Newton has moved it too): a shorter step to the full load
                length /= 2
                continue
            before, s_before = values.copy(), share
            values[free] += ds * b
            s, step_total = share + ds, ds * b
            fresh, converged, first = False, False, len(newton)
            for iteration in range(NEWTON_ITERATIONS):
                r, q = forces(s)
                a, bq = solve(factorization, -r), solve(factorization, -q)
                moved = values[free] - before[free]
                # |moved + a + δs bq|² = Δl²: a quadratic in δs; the root that keeps going the way the step went
                A, B, C = bq @ bq, 2 * (moved + a) @ bq, (moved + a) @ (moved + a) - length**2
                disc = B * B - 4 * A * C
                if disc < 0:
                    break
                roots = ((-B + np.sqrt(disc)) / (2 * A), (-B - np.sqrt(disc)) / (2 * A))
                delta = max(roots, key=lambda d: (moved + a + d * bq) @ step_total)
                correction = a + delta * bq
                values[free] += correction
                s += delta
                newton.append(float(np.linalg.norm(correction) / max(np.linalg.norm(values[free]), NEWTON_FLOOR)))
                if not np.isfinite(newton[-1]):
                    break
                rate = newton[-1] / newton[-2] if len(newton) - first > 1 else 0.0
                if newton[-1] < RAMP_TOLERANCE and (fresh or rate < 0.5):
                    converged = True
                    break
                fresh = rate > REFACTOR_ABOVE
                if fresh:
                    factorization.close()
                    factorization = tangent(s)
            if not converged or not (0.0 < s):
                values[:] = before
                share = s_before
                length /= 2
                if length < SMALLEST_LOAD_STEP * np.linalg.norm(b):
                    raise RuntimeError("arc-length step too small")
                continue
            if s > 1.0 + 1e-12:  # past the full load: back to it along the step, and Newton there
                values[:] = before + (1.0 - s_before) / (s - s_before) * (values - before)
                load.Set(1.0)
                factorization.close()
                factorization = None
                if _newton_steps(form, displacement, free, backend, newton):
                    return reached + [1.0]
                raise RuntimeError("no convergence at the full load")
            direction = values[free] - before[free]
            share = s
            reached.append(float(s))
            status(f"nonlinear: arc length, load {s:.4f} of the film stress")
            iterations = len(newton) - first
            length *= float(np.clip(np.sqrt(ARC_ITERATIONS / max(iterations, 1)), 0.5, 2.0))
            factorization.close()
            factorization = None
        return reached
    except (RuntimeError, ValueError, ArithmeticError):
        values[:] = start_values
        load.Set(start_share)
        return None
    finally:
        if factorization is not None:
            factorization.close()


def _lowest_eigenvalues(
    form: BilinearForm,
    space: FESpace,
    materials: Mapping[str, Material],
    solids: Sequence[str],
    displacement: GridFunction,
    free: NDArray[np.integer],
    backend: str = "auto",
    count: int = 2,
) -> tuple[list[float], int | None]:
    """The stability of the shape `displacement`, from the tangent stiffness K of `form` there against the mass M,
    in the class of the release. Returns (lowest, negative):

    lowest:   the `count` lowest of the STABILITY_SEARCH eigenvalues of K v = λ M v nearest zero (nearest a shift
              just below it): a negative one means that the shape is unstable.
    negative: the number of negative eigenvalues: those below the shift, counted exactly by MKL PARDISO from the
              signs of the pivots of K - shift M (Sylvester's law of inertia; linalg/pardiso.py), and those found
              between the shift and zero (all of them, unless every one of the STABILITY_SEARCH found lies there:
              then at least this many). None with another backend, or if pivots were perturbed: then a negative
              eigenvalue further from zero than STABILITY_SEARCH positive ones is not seen.

    The shape is stable if negative is 0 (or None) and the lowest are positive (_is_stable). With the count that is
    exact: none below the shift means that the eigenvalues found are the lowest there are."""
    from scipy.sparse.linalg import LinearOperator, eigsh

    from ...linalg.direct import factorize, negative_eigenvalues

    v, w = space.TnT()
    mass = BilinearForm(space)
    for region in solids:
        density = materials[region].density / materials[solids[0]].density
        mass += density * CF(tuple(v)) * CF(tuple(w)) * dx(definedon=space.mesh.Materials(region))
    with TaskManager():
        mass.Assemble()
        form.AssembleLinearization(displacement.vec)
    stiffness, inertia = to_scipy(form.mat, free).real, to_scipy(mass.mat, free).real
    shift = -1e-6 * abs(stiffness.diagonal()).max() / abs(inertia.diagonal()).max()
    factorization = factorize(stiffness - shift * inertia, "real_symmetric", backend=backend)
    below = negative_eigenvalues(factorization)  # below the shift
    search = max(count, min(STABILITY_SEARCH, stiffness.shape[0] - 2))
    try:
        operator = LinearOperator(stiffness.shape, matvec=lambda b: np.real(factorization.solve(b)))
        values = eigsh(
            stiffness, k=search, M=inertia, sigma=shift, OPinv=operator, which="LM", return_eigenvectors=False
        )
    finally:
        factorization.close()
    negative = None if below is None else below + int(np.sum((values > shift) & (values <= 0)))
    return sorted(float(value) for value in values)[:count], negative
