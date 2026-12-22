"""Releases and prestresses in a run folder: what is saved of them, and how they are made again and checked on load.

A Release is saved as its recipe (how it was released) and its displacement and stress fields (`release_record`).
On load it is made again on the loaded model and checked: the linear release's residual ``|A u - f| / |f|``, the
nonlinear one's ``|dW(u)| / |dW(0)|`` (`restore_release`). A mode solve's prestress is saved with its modes as a
reference to its release or as six Voigt numbers (`prestress_record`, `prestress_from_record`).
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np
from ngsolve import (
    BilinearForm,
    FESpace,
    GridFunction,
    TaskManager,
)

from ...linalg.operators import free_dof_indices
from ...messages import warn
from .cooldown import Cooldown, SampledExpansion
from .forms import forms
from .nonlinear import energy_form, green_lagrange, nonlinear_space
from .release import (
    Release,
    _held_matrix,
    _release_load,
    _release_setup,
    _stress_space,
    eigenstresses,
    prestress_stress,
    relaxed_stress,
    release,
)

if TYPE_CHECKING:
    from collections.abc import Mapping, Sequence
    from typing import Any

    from ngsolve import BaseVector, CoefficientFunction, Mesh
    from numpy.typing import NDArray

    from ...io.runs import FieldStore
    from ...materials import Material
    from ...model import Model
    from ..problem import EigenProblem


def prestress_record(prestress: Release | Sequence[float] | None) -> dict[str, Any] | None:
    """What a saved result keeps of its prestress, enough to make it again on the reloaded model.

    Parameters
    ----------
    prestress : Release or sequence of 6 float or None
        The prestress of a solve.

    Returns
    -------
    dict or None
        None, ``{"uniform": six values}``, or ``{"release": {"order": ...}}`` (with ``"scale"`` for a scaled
        release, ``"stiffen"`` for a stiffened one, ``"nonlinear"`` for a nonlinear one and ``"thermal"`` for one
        with a temperature rise; an imperfection is not kept).
    """
    if prestress is None:
        return None
    if isinstance(prestress, Release):
        scale = {} if prestress.scale == 1 else {"scale": prestress.scale}
        if "stiffened" in prestress.info:
            scale["stiffen"] = True
        if prestress.nonlinear:
            scale["nonlinear"] = True
        if prestress.cooldown is not None:
            scale["cooldown"] = prestress.cooldown.record()
        if prestress.temperature is not None:
            return {"release": {"order": prestress.order, "thermal": True, **scale}}
        return {"release": {"order": prestress.order, **scale}}
    return {"uniform": [float(value) for value in np.asarray(prestress, dtype=float)]}


def prestress_from_record(model: Model, record: Mapping[str, Any] | None) -> Release | tuple[float, ...] | None:
    """The prestress of a saved result on a reloaded model: a Release is solved again.

    Parameters
    ----------
    model : Model
        The reloaded model.
    record : dict or None
        What the saved result kept of its prestress (`prestress_record`).

    Returns
    -------
    Release, tuple of float, or None
        The release made again (scaled, stiffened or nonlinear as it was), the six values of a uniform stress, or
        None: for a result without prestress, and for a release that cannot be made again.

    Warns
    -----
    SimulationWarning
        If the release cannot be made again: it had a thermal stress (a run folder does not keep the temperature
        field), the reloaded materials have no film stress (it was given as a function of z, which a run folder
        does not keep), or a cooldown's materials have no α(T) (a run folder saved before it kept them). The
        results are then checked against the structure without its stress, and will not pass.
    """
    if not record:
        return None
    if "uniform" in record:
        return tuple(record["uniform"])
    if record["release"].get("thermal"):
        warn(
            "These results were solved on a structure with a thermal stress. A run folder does not keep the "
            "temperature field, so the release cannot be made again: the results are checked against the structure "
            "without it, and will not pass."
        )
        return None
    cooldown = Cooldown.from_record(record["release"]["cooldown"]) if "cooldown" in record["release"] else None
    solids = model.structure.solid_regions()
    if cooldown is not None and _without_expansion(model.materials, solids):
        warn(
            "These results were solved on a structure released after a cooldown, but the reloaded materials of "
            f"{_without_expansion(model.materials, solids)} have no α(T): the run was saved before a run folder kept "
            "it. The release cannot be made again, so the results are checked against the structure without its "
            "stress, and will not pass."
        )
        return None
    if cooldown is None and all(material.film_stress is None for material in model.materials.values()):
        warn(
            "These results were solved on a released structure, but the reloaded materials have no film stress: it "
            "was given as a function of z, which a run folder does not keep. The release cannot be made again, so "
            "the results are checked against the structure without its stress, and will not pass."
        )
        return None
    stiffen, nonlinear = record["release"].get("stiffen", False), record["release"].get("nonlinear", False)
    released = release(
        model, order=record["release"]["order"], quiet=True, stiffen=stiffen, nonlinear=nonlinear, cooldown=cooldown
    )
    return released.scaled(record["release"]["scale"]) if "scale" in record["release"] else released


# ----------------------------------------------------------------------------------------- in a run folder

RELOAD_LIMIT = 1e-8  # |A u - f| / |f| of a reloaded linear release: the model it was made on gives round-off
NONLINEAR_RELOAD_LIMIT = 1e-6  # |∂W(u)| / |∂W(0)| of a reloaded nonlinear release (Newton stops at steps of 1e-10)
SAMPLED_RELOAD_LIMIT = 1e-4  # a cooldown with an α(T) kept as samples (cooldown.SampledExpansion): ε* to 1e-5


def release_record(released: Release, store: FieldStore) -> dict[str, Any]:
    """What a run folder keeps of a release (io/kinds.py): its displacement and how it was made.

    The stress is computed again from the displacement on load, unless the release was made from something a run
    does not keep (a temperature field, an imperfection, a prestress it is an increment on): then its stress field
    is kept as well, and the release cannot be checked. A cooldown's stress field is kept too, and the release
    checked by its equilibrium (α(T) kept as samples gives ε* back only to about 1e-5).

    Parameters
    ----------
    released : Release
        The release to save.
    store : FieldStore
        The arrays of the run: the displacement is put in it, and the stress field when it has to be kept.

    Returns
    -------
    dict
        The record for the manifest: ``contents`` (one line of text), ``order``, ``nonlinear``, ``scale``,
        ``info``, ``not_kept``, the names of what the release was made from that a run does not keep,
        ``stress_kept`` and ``cooldown``.
    """
    used = (
        ("a temperature field", released.temperature is not None),
        ("an imperfection", released.info.get("imperfection", False)),
        ("a prestress it is an increment on", released.info.get("on_prestress", False)),
        ("a cooldown in stages", len(released.info.get("stages", ())) > 1),
    )
    not_kept = [name for name, is_used in used if is_used]
    store.put("displacement", released.displacement.vec.FV().NumPy().copy())
    # a cooldown's stress is kept too: an α(T) the run keeps as samples gives it back only to about 1e-5
    stress_kept = bool(not_kept) or released.cooldown is not None
    if stress_kept:
        store.put("stress", released.stress_field.vec.FV().NumPy().copy())
    kind = "nonlinear" if released.nonlinear else "stiffened" if "stiffened" in released.info else "linear"
    return dict(
        contents=f"{kind} release, largest displacement {released.largest_displacement * 1e3:.3g} nm",
        order=released.order,
        nonlinear=released.nonlinear,
        scale=released.scale,
        info=released.info,
        not_kept=not_kept,
        stress_kept=stress_kept,
        cooldown=None if released.cooldown is None else released.cooldown.record(),
    )


def restore_release(record: Mapping[str, Any], store: FieldStore, model: Model) -> tuple[Release, str]:
    """A release saved in a run folder, on the reloaded model.

    The displacement is put back on the release's space, the stress computed from it again, and the release
    checked by its equations on the rebuilt model (the linear one: ``|A u - f| / |f|``; stiffened: with the
    geometric stiffness of its own stress; nonlinear: the gradient of the energy against that of the load).

    Parameters
    ----------
    record : dict
        The record of the release (`release_record`).
    store : FieldStore
        The arrays of the run, which hold the displacement (and the stress, if it was kept).
    model : Model
        The reloaded model.

    Returns
    -------
    released : Release
        The release on the reloaded model.
    text : str
        How it was checked.

    Raises
    ------
    ValueError
        If the saved displacement does not have as many values as the release's space on the reloaded model.

    Warns
    -----
    SimulationWarning
        If the reloaded release is not in equilibrium on the rebuilt model; or if it relaxed a cooldown and the
        reloaded materials have no α(T) (a run folder saved before it kept them): its stress then leaves the
        cooldown out, and it is not checked.
    """
    order, nonlinear, scale = record["order"], record["nonlinear"], record["scale"]
    mesh, materials, solids = model.mesh, model.materials, model.structure.solid_regions()
    setup = _release_setup(model)
    conditions = setup.conditions
    info, not_kept = dict(record["info"]), record["not_kept"]
    if nonlinear:
        problem, space = None, nonlinear_space(model, order, conditions)
    else:
        problem = forms(mesh, materials, order=order, pml=None, bloch=setup.bloch, regions=solids, **conditions)
        space = problem.space
    displacement = GridFunction(space)
    saved = store.get("displacement")
    if len(saved) != len(displacement.vec):
        raise ValueError(
            f"The saved release has {len(saved):,} values; the release's space on the reloaded model has "
            f"{len(displacement.vec):,}. The model is not the one it was made on."
        )
    displacement.vec.FV().NumPy()[:] = saved
    cooldown = Cooldown.from_record(record["cooldown"]) if record.get("cooldown") else None
    kept_stress = None
    if not_kept or record.get("stress_kept"):
        kept_stress = GridFunction(_stress_space(mesh, solids, order))
        kept_stress.vec.FV().NumPy()[:] = store.get("stress")
    if not_kept:  # nothing to check it against: the stress as saved
        released = Release(
            model, order, displacement, kept_stress, info, scale=scale, nonlinear=nonlinear, cooldown=cooldown
        )
        return released, f"not checked: made with {', '.join(not_kept)}, which a run does not keep (stress as saved)"
    missing = _without_expansion(materials, solids) if cooldown is not None else []
    if missing:  # a run folder saved before materials kept α(T)
        warn(
            f"This release relaxed a cooldown, but the reloaded materials of {missing} have no α(T): the run was "
            "saved before a run folder kept it. Its displacement is as saved; its stress leaves the cooldown out, "
            "and it cannot be checked. Release the model again."
        )
        initial = eigenstresses(materials, solids)
        stress_field = relaxed_stress(mesh, materials, solids, displacement, order, initial or None)
        released = Release(model, order, displacement, stress_field, info, scale=scale, nonlinear=nonlinear)
        return released, "NOT checked: the materials have no α(T) (an older run folder); the stress lacks the cooldown"
    initial = {region: scale * stress for region, stress in eigenstresses(materials, solids, cooldown=cooldown).items()}
    if kept_stress is not None:
        stress_field = kept_stress
    else:
        strain = green_lagrange(displacement.components) if nonlinear else None
        stress_field = relaxed_stress(mesh, materials, solids, displacement, order, initial, strain=strain)
    released = Release(
        model, order, displacement, stress_field, info, scale=scale, nonlinear=nonlinear, cooldown=cooldown
    )
    if nonlinear:
        residual, limit = _nonlinear_residual(model, order, space, initial, displacement), NONLINEAR_RELOAD_LIMIT
    else:
        if "stiffened" in info:  # the geometric stiffness of its own stress, as its last pass had
            problem = forms(mesh, materials, order=order, pml=None, bloch=setup.bloch, regions=solids,
                            prestress=prestress_stress(model, released), **conditions)  # fmt: skip
        residual = _linear_residual(problem, setup.held, mesh, materials, initial, displacement)
        changes = info.get("stiffened", {}).get("changes") or [0.0]
        limit = max(RELOAD_LIMIT, 100 * changes[-1])  # a stiffened release stops at a change of its tolerance
    sampled = _sampled_expansion(materials, solids, cooldown)
    if sampled:
        limit = max(limit, SAMPLED_RELOAD_LIMIT)
    text = f"equilibrium on the rebuilt model to {residual:.0e}"
    if sampled:
        text += f" (α(T) of {sampled} from its samples: to {SAMPLED_RELOAD_LIMIT:.0e})"
    if not residual <= limit:
        warn(
            f"The reloaded release is not in equilibrium on the rebuilt model (residual {residual:.1e}, expected below "
            f"{limit:.0e}): the model is not the one it was made on, or the code has changed since (see the "
            f"CHANGELOG). Its displacement and stress cannot be trusted; release the model again."
        )
        text += " (NOT in equilibrium)"
    return released, text


def _without_expansion(materials: Mapping[str, Material], solids: Sequence[str]) -> list[str]:
    """The solid regions whose material has no α(T)."""
    return [region for region in solids if materials[region].thermal_expansion is None]


def _sampled_expansion(materials: Mapping[str, Material], solids: Sequence[str], cooldown: Cooldown | None) -> list:
    """The solid regions (and "substrate") of a cooldown whose α(T) a run folder kept as samples (SampledExpansion)."""
    if cooldown is None:
        return []
    sampled = [region for region in solids if isinstance(materials[region].thermal_expansion, SampledExpansion)]
    return sampled + (["substrate"] if isinstance(cooldown.substrate, SampledExpansion) else [])


def _linear_residual(
    problem: EigenProblem,
    held: bool,
    mesh: Mesh,
    materials: Mapping[str, Material],
    initial: Mapping[str, CoefficientFunction],
    displacement: GridFunction,
) -> float:
    """|A u - f| / |f| of a linear (or stiffened) release on the free DOF; on the reduced unknowns for oblique
    mirror planes."""
    from ...linalg.operators import matvec_on_free_dofs

    free = free_dof_indices(problem.space)
    rhs = _release_load(problem, mesh, materials, initial)[free]
    left = matvec_on_free_dofs(_held_matrix(problem, held), free)(displacement.vec.FV().NumPy()[free]) - rhs
    if problem.constraint is not None:
        left, rhs = problem.constraint.T @ left, problem.constraint.T @ rhs
    return float(np.linalg.norm(left) / max(np.linalg.norm(rhs), 1e-300))


def _nonlinear_residual(
    model: Model, order: int, space: FESpace, initial: Mapping[str, CoefficientFunction], displacement: GridFunction
) -> float:
    """|∂W(u)| / |∂W(0)| of the nonlinear release (energy_residual)."""
    return energy_residual(energy_form(model, order, space, initial), displacement.vec, free_dof_indices(space))


def energy_residual(form: BilinearForm, vector: BaseVector, free: NDArray[np.integer]) -> float:
    """The residual ``|∂W(u)| / |∂W(0)|`` of an energy on the free DOF.

    The gradient of the energy at u against that at zero, which is the load (a released solid's or film's film
    stress).

    Parameters
    ----------
    form : ngsolve.BilinearForm
        The energy W, as a Variation.
    vector : ngsolve.BaseVector
        The DOF vector u.
    free : ndarray of int
        The indices of the free DOF.

    Returns
    -------
    float
        The residual.
    """
    gradient, zero = vector.CreateVector(), vector.CreateVector()
    zero[:] = 0.0
    with TaskManager():
        form.Apply(vector, gradient)
        at_u = np.linalg.norm(gradient.FV().NumPy()[free])
        form.Apply(zero, gradient)
        at_zero = np.linalg.norm(gradient.FV().NumPy()[free])
    return float(at_u / max(at_zero, 1e-300))
