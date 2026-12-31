"""Eigenmodes of a Model: what ``optics.solve`` and ``mechanics.solve`` run.

>>> modes = optics.solve(model, near=194e12, n_modes=8, symmetry={"x": "pec", "y": "pec", "z": "pmc"})
>>> print(modes.table())
>>> best = modes.select(q_min=1e4)

Each symmetry class is a solve of its own. With ``symmetry=None`` every class of the model's mirror planes is
solved; together they hold every mode of the full structure.

Normalization: x^T M x = 1 (x^H M x = 1 for a Hermitian problem), with the M of the solve. For optics that is
∫ ε E·E dx = 1 over the model, PML included, without a complex conjugate; for mechanics ∫ (ρ/ρ_ref) u·u dx = 1,
with ρ_ref the density of the first solid region (physics/mechanics/forms.py). Lengths in µm.
"""

from __future__ import annotations

import time
from typing import TYPE_CHECKING

import numpy as np
from ngsolve import CF, GridFunction, IfPos, InnerProduct, Integrate, TaskManager

from ...linalg.operators import matvec_on_free_dofs
from ...messages import Status, duration
from ...model import symmetry_label
from ...physics.mechanics import forms as mechanical_forms
from ...physics.mechanics.prestress import dilution
from ...physics.mechanics.records import prestress_record
from ...physics.mechanics.release import prestress_stress, warn_if_unstable
from ...physics.mechanics.shape import shape_record
from ...physics.optics import forms as optical_forms
from ...physics.optics.dispersion import warn_if_metals_off
from ...physics.optics.forms import optical_space
from ...physics.piezo.coupled import coupling_settings
from ...physics.piezo.electrostatics import Electrodes
from ...physics.problem import DEFAULT_Q_MIN
from ...results.modes import Mode, ModeSet
from .dispersive import check_dispersive, settled_modes

if TYPE_CHECKING:
    from collections.abc import Sequence
    from typing import Any

    from ngsolve import CoefficientFunction, FESpace
    from numpy.typing import ArrayLike, NDArray

    from ...linalg.eigen import EigenResult
    from ...model import Model
    from ...physics.mechanics.release import Release
    from ...physics.problem import BlochCondition, EigenProblem
    from ...typehints import Measure, Physics, SymmetryClass, Window


def solve(
    model: Model,
    physics: Physics,
    near: float | None = None,
    window: Window | None = None,
    n_modes: int = 8,
    symmetry: SymmetryClass | Sequence[SymmetryClass] | None = None,
    order: int | None = None,
    q_min: float = DEFAULT_Q_MIN,
    quiet: bool = False,
    strict: bool = False,
    prestress: Release | Sequence[float] | None = None,
    piezoelectric: bool | Electrodes = False,
    dispersive: bool = False,
    **solver_options: Any,
) -> ModeSet:
    """The eigenmodes of a Model for one physics: what ``optics.solve`` and ``mechanics.solve`` run.

    The arguments but `physics` are theirs, and are described in full there (physics/optics/__init__.py,
    physics/mechanics/__init__.py).

    Parameters
    ----------
    model : Model
        A meshed structure.
    physics : {"optics", "mechanics"}
        Which equations to solve.
    near : float, optional
        Frequency in Hz to look around: the `n_modes` modes closest to it are found. Default, when no `window` is
        given either: the structure's nominal frequency for this physics.
    window : (float, float), optional
        (f_low, f_high) in Hz, in place of `near`: every mode in it, and only those.
    n_modes : int, default 8
        Modes per symmetry class (with a window: the first try; the search widens until it covers the window).
    symmetry : dict of str to str, or list of dict, optional
        One symmetry class, e.g. ``{"y": "pec", "z": "pmc"}``, or a list of classes. Default: every class of the
        model's mirror planes. Each class is a solve of its own.
    order : int, optional
        Element order. Default: the mesh settings'.
    q_min : float, default DEFAULT_Q_MIN
        Drop modes of lower Q (they are listed in ``ModeSet.dropped``); 0 keeps all. The default drops the PML and
        air-box modes (Q of order 10), which crowd every frequency.
    quiet : bool, default False
        No progress line.
    strict : bool, default False
        Raise instead of warning when the mesh misses its points-per-wavelength target.
    prestress : Release or sequence of 6 float, optional
        Mechanics only: the static stress the structure carries. Either the result of
        ``mechanics.release(model)``, or a uniform stress as six Voigt values in Pa (xx, yy, zz, yz, xz, xy).
        Each mode then gets its dissipation dilution factor, ``mode.diagnostics["dilution"]``.
    piezoelectric : bool or Electrodes, default False
        Mechanics only: solve the displacement and the electric potential together (physics/piezo/coupled.py).
        True: no electrodes, the outer boundary grounded; or the electrodes and their connection. Each mode gets
        ``mode.potential``.
    dispersive : bool, default False
        Optics only: ε at each mode's own frequency (solve/eigen/dispersive.py).
    **solver_options
        For the eigensolver (linalg/eigen.py): ``backend``, the direct solver (``"auto"`` or one of
        ``linalg.direct.BACKENDS``), and ``tolerance``, ARPACK's (1e-8).

    Returns
    -------
    ModeSet
        The modes of every class solved, sorted by frequency and normalized as the module docstring says.

    Raises
    ------
    ValueError
        If `physics` is not ``"optics"`` or ``"mechanics"``; if neither `near` nor `window` is given and the
        structure has no nominal frequency for this physics; if `prestress` is given for optics; with `strict`,
        if the mesh misses its points-per-wavelength target; or, with `dispersive`, for mechanics, with a window, or
        without a material that has optical data.
    """
    if physics not in ("optics", "mechanics"):
        raise ValueError(f'physics must be "optics" or "mechanics", not {physics!r}.')
    if piezoelectric is not False and physics != "mechanics":
        raise ValueError("piezoelectric is for the mechanics.")
    electrodes = None if piezoelectric is False else (Electrodes() if piezoelectric is True else piezoelectric)
    stress = prestress_stress(model, prestress, physics)
    if near is None and window is None:
        near = model.structure.nominal.get(physics)
        if not near:
            raise ValueError(f"The structure has no nominal {physics} frequency; give near= (Hz) or window=.")
    order = order or model.settings.order
    if dispersive:
        check_dispersive(model, physics, window)
    modes, dropped, runs = [], [], []
    classes = symmetry_classes(model, physics, symmetry)
    for number, symmetry_class in enumerate(classes, start=1):
        label = symmetry_label(symmetry_class)
        started = time.perf_counter()
        with Status(quiet, indent=f"{physics}, {label}: ") as status:
            if len(classes) > 1:  # which class, and from the second on the time left for all of them
                average = np.mean([run["seconds"] for run in runs]) if runs else None
                left = f", {duration(average * (len(classes) - number + 1))} left in all" if runs else ""
                status.prefix = f"class {number}/{len(classes)}{left}; "
            status("assembling")
            problem = model_forms(model, physics, symmetry_class, order, prestress=stress, electrodes=electrodes)
            options = {"progress": status, **solver_options}
            if runs:  # the classes are alike: the last one's ARPACK solves are the best guess for this one
                options.setdefault("expected_solves", runs[-1]["solves"])
            if dispersive:
                result, permittivities = settled_modes(model, problem, near, n_modes, q_min, status, options)
            else:
                result = problem.solve(near=near, window=window, n_modes=n_modes, q_min=q_min, **options)
                permittivities = [None] * len(result)
            if stress is not None:
                warn_if_unstable([*result.eigenvalues, *(entry["eigenvalue"] for entry in result.dropped)], label)
            status("normalizing the modes and measuring their share in the PML")
            vectors = result.vectors if dispersive else normalized_vectors(problem, result)
            for i in range(len(result)):
                field = grid_function(problem.space, vectors[:, i], result.free_dofs)
                field, potential = split_potential(problem, field)
                modes.append(
                    Mode(
                        physics=physics,
                        number=-1,
                        frequency=complex(result.frequencies[i]),
                        residual=float(result.residuals[i]),
                        symmetry=dict(symmetry_class),
                        field=field,
                        pml_share=0.0,
                        normalization="x^H M x = 1" if problem.symmetry == "hermitian" else "x^T M x = 1",
                        potential=potential,
                        permittivities=permittivities[i],
                    )
                )
                modes[-1].pml_share = pml_share(model.for_mode(modes[-1]), physics, field)
                if potential is not None:
                    modes[-1].diagnostics["piezoelectric"] = "coupled"
                if stress is not None:
                    modes[-1].diagnostics["dilution"] = dilution(model, modes[-1], stress, order)
            dropped += [dict(entry, symmetry=label) for entry in result.dropped]
            seconds = time.perf_counter() - started
            runs.append(
                dict(
                    symmetry=label,
                    unknowns=problem.free_dofs,
                    found=len(result),
                    seconds=seconds,
                    solves=result.info["solves"],
                )
            )
            largest = f", largest residual {result.residuals.max():.0e}" if len(result) else ""
            status.done(
                f"{physics} modes, {label}: {len(result)} found{largest}, {problem.free_dofs:,} unknowns, {seconds:.0f} s"
            )
    modes.sort(key=lambda mode: mode.frequency.real)
    for number, mode in enumerate(modes):
        mode.number = number
    if modes:
        model.report.check_frequency(physics, max(m.frequency.real for m in modes), strict=strict, order=order)
    parameters = dict(
        near=near, window=window, n_modes=n_modes, symmetry=classes, order=order, q_min=q_min, options=solver_options
    )
    if electrodes is not None:
        parameters["piezoelectric"] = dict(
            surfaces=electrodes.surfaces, connection=electrodes.connections, outer=electrodes.outer
        )
    if dispersive:
        parameters["dispersive"] = True
    elif physics == "optics":
        warn_if_metals_off(model, [mode.frequency for mode in modes], "the mode at")
    if prestress is not None:
        parameters["prestress"] = prestress_record(prestress)
    shape = shape_record(model)
    if shape is not None:
        parameters["shape"] = shape  # solved on a released shape (physics/mechanics/shape.py)
    return ModeSet(physics, modes, dropped, runs, model.report, order, model, parameters, prestress)


def symmetry_classes(
    model: Model, physics: Physics, symmetry: SymmetryClass | Sequence[SymmetryClass] | None
) -> list[SymmetryClass]:
    """The symmetry classes to solve, as a list.

    Parameters
    ----------
    model : Model
        A meshed structure.
    physics : {"optics", "mechanics"}
        The physics the classes are of.
    symmetry : dict of str to str, list of dict, or None
        One class (a dict), a list of classes, or None for every class of the model.

    Returns
    -------
    list of dict
        The classes, each such as ``{"y": "pec", "z": "pmc"}``.
    """
    if symmetry is None:
        return model.symmetry_classes(physics)
    if isinstance(symmetry, dict):
        return [symmetry]
    return list(symmetry)


def model_forms(
    model: Model,
    physics: Physics,
    symmetry_class: SymmetryClass,
    order: int,
    bloch: BlochCondition | None = None,
    prestress: CoefficientFunction | Sequence[float] | None = None,
    electrodes: Electrodes | None = None,
) -> EigenProblem:
    """The assembled EigenProblem of a Model for one physics and symmetry class.

    Parameters
    ----------
    model : Model
        A meshed structure.
    physics : {"optics", "mechanics"}
        Which equations to assemble.
    symmetry_class : dict of str to str
        The symmetry class, e.g. ``{"y": "pec", "z": "pmc"}``.
    order : int
        Element order.
    bloch : BlochCondition, optional
        The Bloch-periodic faces and their phases, for the bands of a unit cell.
    prestress : ngsolve.CoefficientFunction or sequence of 6 float, optional
        For the mechanics: a static Voigt stress as ``mechanics.forms`` takes it.
    electrodes : Electrodes, optional
        For the mechanics: solve with the electric potential, with these electrodes (physics/piezo/coupled.py).

    Returns
    -------
    EigenProblem
        The assembled matrices of the model, ready to solve.
    """
    if physics == "optics":
        conditions, forms = _optical_conditions(model, symmetry_class), optical_forms
    else:
        conditions, forms = model.mechanical_conditions(symmetry_class), mechanical_forms
        conditions = {**conditions, "regions": model.structure.solid_regions()}  # not the held ones
        if prestress is not None:
            conditions = {**conditions, "prestress": prestress}
        if electrodes is not None:
            settings = coupling_settings(model, electrodes, symmetry_class, bloch=bloch)
            conditions = {**conditions, "piezoelectric": settings}
    return forms(model.mesh, model.materials, order=order, pml=model.pml(physics), bloch=bloch, **conditions)


def _optical_conditions(model: Model, symmetry_class: SymmetryClass | None) -> dict[str, Any]:
    """The PEC and PMC faces of the optics, and the regions of E when the structure leaves some to the mechanics."""
    conditions = model.optical_conditions(symmetry_class)
    if model.structure.mechanics_only:
        conditions = {**conditions, "regions": model.optical_regions()}
    return conditions


def optical_model_space(
    model: Model, order: int, bloch: BlochCondition | None = None, symmetry_class: SymmetryClass | None = None
) -> FESpace:
    """The space of E that `model_forms` assembles the optics of a Model on, without assembling.

    For a field saved as its coefficients: it is read back on this space, made with the same arguments.

    Parameters
    ----------
    model : Model
        A meshed structure.
    order : int
        Element order.
    bloch : BlochCondition, optional
        The Bloch-periodic faces and their phases.
    symmetry_class : dict of str to str, optional
        The symmetry class; None for a model without mirror planes.

    Returns
    -------
    ngsolve.FESpace
        The space.
    """
    conditions = _optical_conditions(model, symmetry_class)
    return optical_space(model.mesh, order, conditions["pec"], bloch, conditions.get("regions"))


def energy_density(model: Model, physics: Physics, vector: CoefficientFunction) -> CoefficientFunction:
    """The energy density of a field: ``ε|E|²`` (optics) or ``ρ|u|²`` (mechanics).

    What the shares of a mode are measured with (`pml_share`, a structure's selectors). 0 in a region without that
    physics.

    Parameters
    ----------
    model : Model
        A meshed structure.
    physics : {"optics", "mechanics"}
        The physics of the field.
    vector : ngsolve.CoefficientFunction
        The field E or u, as a vector coefficient function.

    Returns
    -------
    ngsolve.CoefficientFunction
        The density, as a coefficient function on the model's mesh.
    """
    if physics == "optics":
        weights = {r: float(np.real(m.permittivity)) for r, m in model.materials.items()}
    else:
        weights = {r: model.materials[r].density for r in model.structure.solid_regions()}
    return model.mesh.MaterialCF(weights, default=0) * InnerProduct(vector, vector).real


def share_in(
    low: Sequence[float | None] = (None, None, None), high: Sequence[float | None] = (None, None, None)
) -> Measure:
    """A per-mode measure for ``bloch.solve(measures=...)``: the share of a mode's energy in a box.

    The share of ``ε|E|²`` (optics) or ``ρ|u|²`` (mechanics) that lies in the box low < (x, y, z) < high, outside
    the PML. ``|E|²`` and ``|u|²`` are the norms squared, so the share holds for the complex fields of Bloch modes
    too.

    Parameters
    ----------
    low : sequence of 3 float or None, default (None, None, None)
        The lower bounds (x, y, z) of the box, in µm; None for no bound on that side.
    high : sequence of 3 float or None, default (None, None, None)
        The upper bounds (x, y, z) of the box, in µm; None for no bound on that side.

    Returns
    -------
    callable
        The measure, ``function(model, field, physics) -> float``.

    Examples
    --------
    >>> bands = bloch.solve(model, k=..., physics="mechanics", measures={"strip": share_in(high=(None, 0.36, None))})
    >>> bands.measured("strip")          # (k, band) table beside bands.frequencies()
    """

    def measure(model, field, physics):
        vector = field if physics == "optics" else CF(tuple(field.components))
        return energy_share(model, physics, vector, box_window(low, high))

    return measure


def box_window(low: Sequence[float | None], high: Sequence[float | None]) -> CoefficientFunction:
    """1 inside the box low < (x, y, z) < high and 0 outside, as a coefficient function.

    Parameters
    ----------
    low : sequence of 3 float or None
        The lower bounds (x, y, z), in µm; None for no bound on that side.
    high : sequence of 3 float or None
        The upper bounds (x, y, z), in µm; None for no bound on that side.

    Returns
    -------
    ngsolve.CoefficientFunction
        The indicator of the box.
    """
    from ngsolve import x, y, z

    inside = CF(1.0)
    for coordinate, a, b in zip((x, y, z), low, high):
        if a is not None:
            inside = inside * IfPos(coordinate - float(a), 1, 0)
        if b is not None:
            inside = inside * IfPos(float(b) - coordinate, 1, 0)
    return inside


def energy_share(model: Model, physics: Physics, vector: CoefficientFunction, inside: CoefficientFunction) -> float:
    """The share of a field's energy that lies where `inside` is positive.

    The share of ``ε|E|²`` (optics) or ``ρ|u|²`` (mechanics), outside the PML. What a structure's selectors
    measure.

    Parameters
    ----------
    model : Model
        A meshed structure.
    physics : {"optics", "mechanics"}
        The physics of the field.
    vector : ngsolve.CoefficientFunction
        E or u as a vector coefficient function (``Mode.vector()``).
    inside : ngsolve.CoefficientFunction
        Positive where the energy counts, e.g. ``defect_end - x`` for the part at x < defect_end.

    Returns
    -------
    float
        The share; 0 for a field without energy.
    """
    regions = model.regions("solid", "air") if physics == "optics" else model.moving_regions()
    density = energy_density(model, physics, vector)
    where = model.mesh.Materials("|".join(regions))
    # the total and the part in one pass over the mesh
    total, part = integrate(CF((density, IfPos(inside, density, 0))), model.mesh, definedon=where)
    return float(np.real(part) / np.real(total)) if np.real(total) else 0.0


def box_share(
    model: Model,
    mode: Mode,
    low: Sequence[float | None] = (None, None, None),
    high: Sequence[float | None] = (None, None, None),
) -> float:
    """The share of a mode's energy in a box.

    The share of ``ε|E|²`` or ``ρ|u|²``, outside the PML, in the box low < (x, y, z) < high: what the
    ``defect_fraction`` selectors of the cavity builders measure (`ModeSet.select`).

    Parameters
    ----------
    model : Model
        The model the mode was solved on.
    mode : Mode
        The mode.
    low : sequence of 3 float or None, default (None, None, None)
        The lower bounds (x, y, z) of the box, in µm; None for no bound on that side.
    high : sequence of 3 float or None, default (None, None, None)
        The upper bounds (x, y, z) of the box, in µm; None for no bound on that side.

    Returns
    -------
    float
        The share; 0 for a field without energy.
    """
    return energy_share(model, mode.physics, mode.vector(), box_window(low, high))


def envelope_order(
    model: Model,
    mode: Mode,
    cells: Sequence[tuple[float, float]],
    y: tuple[float, float],
    z_top: float,
    regions: Sequence[str],
) -> int | None:
    """Sign changes of the envelope of E_y along a row of holes: 0 for the fundamental mode of a cavity.

    Optics only. What the ``envelope_order`` selectors of the cavity builders count.

    Parameters
    ----------
    model : Model
        The model the mode was solved on.
    mode : Mode
        The mode.
    cells : sequence of (float, float)
        (x_start, x_end) of each cell of the row in the part modelled, in order along x.
    y : (float, float)
        E_y is integrated over each cell at y[0] < y < y[1] and z < `z_top`, in µm.
    z_top : float
        The upper bound in z of that integral, in µm.
    regions : sequence of str
        The regions it is integrated over, e.g. ``("air",)`` for the air inside the holes.

    Returns
    -------
    int or None
        The number of sign changes; None for a mechanical mode.

    Notes
    -----
    A cavity mode comes from the X band edge, where E_y alternates in sign from cell to cell under the envelope,
    so (-1)^i times the integral of the i-th cell along the row is the envelope. In a model cut by the mirror plane
    x = 0, the cells at x < 0 are the mirror images of those modelled: E_y is odd about x = 0 with PEC there, even
    with PMC. Of a cell that the plane cuts in half, the half modelled is integrated and its mirror image added.
    Cells with less than 15% of the largest envelope value are left out (omc_ngs's envelope_order).
    """
    if mode.physics != "optics":
        return None
    E_y = mode.field[1]
    section = box_window((None, y[0], None), (None, y[1], z_top))
    windows = [box_window((start, None, None), (end, None, None)) * section for start, end in cells]
    where = model.mesh.Materials("|".join(regions))
    values = np.atleast_1d(np.array(integrate(CF(tuple(w * E_y for w in windows)), model.mesh, definedon=where)))
    if "x" in model.structure.mirrors:
        parity = -1 if model.structure.parse_symmetry(mode.symmetry, "optics")["x"] == "pec" else 1
        whole = {}  # {cell centre: integral} of every cell of the full row
        for (start, end), value in zip(cells, values):
            centre = round(float(start + end) / 2, 9)
            if start < -1e-9:  # cut in half by the mirror plane
                whole[0.0] = (1 + parity) * value
            else:
                whole[centre], whole[-centre] = value, parity * value
        values = np.array([whole[centre] for centre in sorted(whole)])
    values = (values * np.exp(-1j * np.angle(values[np.argmax(np.abs(values))]))).real
    envelope = (-1.0) ** np.arange(len(values)) * values
    envelope = envelope[np.abs(envelope) >= 0.15 * np.abs(envelope).max()]
    return int(np.sum(np.diff(np.sign(envelope)) != 0))


def pml_share(model: Model, physics: Physics, field: GridFunction) -> float:
    """The share of a field's energy in the PML regions of the model; 0 without a PML.

    Parameters
    ----------
    model : Model
        A meshed structure.
    physics : {"optics", "mechanics"}
        The physics of the field.
    field : ngsolve.GridFunction
        The field of a mode: E (optics) or the components of u (mechanics).

    Returns
    -------
    float
        The share of ``ε|E|²`` (optics) or ``ρ|u|²`` (mechanics) that lies in the PML regions.
    """
    pml_regions = list(model.pml(physics) or {})
    if not pml_regions:
        return 0.0
    density = energy_density(model, physics, field if physics == "optics" else CF(tuple(field.components)))
    in_pml = model.mesh.MaterialCF({region: 1 for region in pml_regions}, default=0)
    total, inside = integrate(CF((density, in_pml * density)), model.mesh)  # both in one pass over the mesh
    return float(abs(inside) / abs(total)) if abs(total) else 0.0


def integrate(*args: Any, **options: Any) -> Any:
    """NGSolve's ``Integrate`` on all the threads set by ``ps.limit_threads``.

    Outside a TaskManager, ``Integrate`` runs on one thread.

    Parameters
    ----------
    *args
        The arguments of ``ngsolve.Integrate``: the coefficient function and the mesh.
    **options
        Its keyword arguments, such as ``definedon``.

    Returns
    -------
    object
        What ``Integrate`` returns: the integral, with one value per component of a vector coefficient function.
    """
    with TaskManager():
        return Integrate(*args, **options)


def split_potential(problem: EigenProblem, field: GridFunction) -> tuple[GridFunction, GridFunction | None]:
    """A coupled piezoelectric field as the displacement (on the space of the displacement alone) and the potential
    in volts; any other field as it is, with None.

    Parameters
    ----------
    problem : EigenProblem
        The problem the field was solved on.
    field : ngsolve.GridFunction
        The field.

    Returns
    -------
    displacement : ngsolve.GridFunction
        u_x, u_y, u_z.
    potential : ngsolve.GridFunction or None
        φ in V.
    """
    if problem.potential_scale is None:
        return field, None
    displacement = GridFunction(problem.displacement_space)
    for target, source in zip(displacement.components, field.components[:3]):
        target.vec.data = source.vec
    potential = GridFunction(field.components[3].space)
    potential.vec.data = problem.potential_scale * field.components[3].vec
    return displacement, potential


def normalized_vectors(problem: EigenProblem, result: EigenResult) -> NDArray[np.complexfloating]:
    """The eigenvectors scaled to x^T M x = 1 (x^H M x = 1 for a Hermitian problem).

    Parameters
    ----------
    problem : EigenProblem
        The problem solved.
    result : EigenResult
        Its modes.

    Returns
    -------
    ndarray of complex
        The scaled vectors on the free DOF, one column per mode.
    """
    mass = matvec_on_free_dofs(problem.m.mat, result.free_dofs)  # x -> M x in NGSolve: no copy of the matrix
    vectors = np.array(result.vectors, dtype=complex)
    for i in range(vectors.shape[1]):
        x = vectors[:, i]
        if problem.symmetry == "hermitian":
            vectors[:, i] = x / np.sqrt((x.conj() @ mass(x)).real)
        else:
            vectors[:, i] = x / np.sqrt(x @ mass(x))
    return vectors


def grid_function(space: FESpace, values: ArrayLike, free_dofs: NDArray[np.integer] | None = None) -> GridFunction:
    """A field of a space from its coefficients: those of every DOF, or of the free DOF (the fixed ones are 0).

    Parameters
    ----------
    space : ngsolve.FESpace
        The space of the field.
    values : array_like
        The coefficients: one per DOF of the space, or one per free DOF.
    free_dofs : ndarray of int, optional
        The indices of the free DOF that `values` belong to; None when `values` covers every DOF.

    Returns
    -------
    ngsolve.GridFunction
        The field, 0 on the DOF not given.

    Raises
    ------
    ValueError
        If `values` without `free_dofs` does not have one value per DOF (a saved field on a rebuilt space of another
        size).
    """
    field = GridFunction(space)
    vector = field.vec.FV().NumPy()
    if free_dofs is None and len(values) != len(vector):
        raise ValueError(
            f"A saved field has {len(values)} degrees of freedom, the rebuilt space {len(vector)}: the run was made "
            f"with another element order or space. Rerun the solve."
        )
    vector[:] = 0
    vector[slice(None) if free_dofs is None else free_dofs] = values
    return field


# The names before they were public, kept for scripts that import them.
_gridfunction = grid_function
_window = box_window
_normalized = normalized_vectors
