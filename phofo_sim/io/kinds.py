"""The kinds of result a run folder holds (io/runs.py): what is kept of each, and how it is put back on the reloaded
model and checked against it.

::

    kind        class          kept                                        checked on load
    "modes"     ModeSet        the field of each mode, and its numbers     each residual, with the reassembled matrices
    "coupling"  CouplingTable  the rows and the quadrature settings        g0 computed again from the reloaded modes
    "bands"     Bands          frequencies, residuals and measures         the first wavevector solved again
    "release"   Release        the displacement, how it was made           its equilibrium on the rebuilt model, the
                                                                           stress computed again from u
    "film_release"   FilmRelease   the displacement, how it was made       its equilibrium on the reloaded film
    "film_modes"     FilmModes     each mode's w and its numbers           each residual (a Kirchhoff plate's)
    "thermal_state"  ThermalState  the temperature rise                    not checked (its heat source is not kept)
    "photothermal"   PhotothermalTable  the rows, the source's label       not checked

A run is on one Model or on one film (mechanics.film, whose results carry ``.film`` instead of ``.model``). Not kept:
driven responses, modal projections and fits (their sources are coefficient functions), and the thermo-optic
curves, steady states and scans, a few arrays that np.savez keeps as well.

Modes solved on a release (``mechanics.solve(prestress=released)``) refer to it: save puts the release in the run
as well (as "<name>_prestress" unless it is there already) and records its name with the modes, which then take
it on load instead of releasing the model again.

Each kind has two functions, with the same arguments for every kind::

    modes_record(result, store) -> dict      what to keep, as JSON-able values (complex numbers allowed), with a
                                             short "contents" text; arrays go in store.put(key, array)
    restore_modes(record, store, model, results) -> (result, check_text)
                                             the result again, on the reloaded model. results: the results
                                             loaded before it, by name, for one that refers to others (a coupling
                                             table to its modes). It is verified against the model, and check_text
                                             says how; a kind that cannot be checked says "not checked: <why>",
                                             never nothing.

To add a kind: write its two functions here and add its line to KINDS at the end of this file. Its class has a
``model`` attribute (the Model it was computed on), unless it carries none, like a CouplingTable; if it has a
``table()``, that text is kept in the manifest.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np
from ngsolve import H1

from ..linalg.operators import free_dof_indices, matvec_on_free_dofs, to_scipy
from ..messages import warn
from ..model import symmetry_label
from ..physics.mechanics.film.modes import FilmModes
from ..physics.mechanics.film.release import FilmRelease
from ..physics.mechanics.records import prestress_from_record, prestress_record, release_record, restore_release
from ..physics.mechanics.release import Release, prestress_stress
from ..physics.optomechanics.photothermal import PhotothermalTable
from ..physics.thermal.curves import ThermalState
from ..results.bands import Bands
from ..results.coupling import CouplingTable
from ..results.modes import Mode, ModeSet
from ..solve.eigen.dispersive import with_materials_of
from ..solve.eigen.modes import grid_function, model_forms, split_potential

if TYPE_CHECKING:
    from typing import Any

    import scipy.sparse as sp
    from numpy.typing import ArrayLike, NDArray

    from ..model import Model
    from ..physics.mechanics.film.model import Plate
    from ..physics.problem import EigenProblem
    from ..typehints import Physics, SymmetryClass
    from .runs import FieldStore

# ------------------------------------------------------------------------------------------------------ modes

# What a run folder keeps of a Mode beside its field (restore_modes puts a mode back together)
SAVED_MODE_FIELDS = (
    "number",
    "frequency",
    "residual",
    "symmetry",
    "pml_share",
    "normalization",
    "diagnostics",
    "permittivities",
)


def modes_record(modes: ModeSet, store: FieldStore) -> dict[str, Any]:
    """What a run folder keeps of a ModeSet: the field of each mode in `store`, the rest as a record.

    Parameters
    ----------
    modes : ModeSet
        The modes to save.
    store : FieldStore
        Takes the field of each mode, as ``"mode0"``, ``"mode1"``, ...

    Returns
    -------
    dict
        The record for the manifest: the physics, order, parameters, runs and dropped modes of the set, and of
        each mode the values named in SAVED_MODE_FIELDS and ``potential_order``, the element order of its
        potential (None without one; the potential itself as ``"potential0"``, ...).
    """
    records = []
    for i, mode in enumerate(modes.modes):
        store.put(f"mode{i}", mode.field.vec.FV().NumPy().copy())
        record = {name: getattr(mode, name) for name in SAVED_MODE_FIELDS}
        record["potential_order"] = None
        if mode.potential is not None:  # piezoelectric: the potential of the mode (g0's electro-optic part)
            store.put(f"potential{i}", mode.potential.vec.FV().NumPy().copy())
            record["potential_order"] = mode.potential.space.globalorder
        records.append(record)
    return dict(
        contents=f"{len(modes)} {modes.physics} modes",
        physics=modes.physics,
        order=modes.order,
        parameters=modes.parameters,
        runs=modes.runs,
        dropped=modes.dropped,
        modes=records,
    )


def restore_modes(
    record: dict[str, Any], store: FieldStore, model: Model, results: dict[str, Any]
) -> tuple[ModeSet, str]:
    """A ModeSet saved in a run folder, on the reloaded model.

    Per symmetry class the problem is assembled again and each field put back. Each mode's residual is then
    computed with the reassembled matrices. Modes solved inside ``Release.shape()`` (``parameters["shape"]``) are
    checked on the released shape: the release is their prestress, or is made again, and the problem is assembled
    inside its ``shape()``; a release that cannot be made again leaves them "not checked".

    Parameters
    ----------
    record : dict
        The record of the modes, as `modes_record` made it.
    store : FieldStore
        The arrays of this result: the field of each mode.
    model : Model
        The reloaded model.
    results : dict
        The results loaded before this one, by name: a release the modes were solved on is taken from them, when
        it was saved in the same run.

    Returns
    -------
    modes : ModeSet
        The modes on the reloaded model.
    check : str
        How they were checked.

    Warns
    -----
    SimulationWarning
        If reloaded modes no longer solve the reassembled problem (`reload_limit`).
    """
    if record.get("prestress_result") in results:  # the release they were solved on, saved in the same run
        prestress = results[record["prestress_result"]]
    else:  # a Release is solved again
        prestress = prestress_from_record(model, record["parameters"].get("prestress"))
    shape = record["parameters"].get("shape")
    if not shape:
        return _restore_modes(record, store, model, prestress)
    # solved inside Release.shape(): checked on the released shape, made again
    if isinstance(prestress, Release) and prestress_record(prestress)["release"] == shape["release"]:
        released = prestress
    else:
        released = prestress_from_record(model, {"release": shape["release"]})
    if released is None:
        result, _ = _restore_modes(record, store, model, prestress, check=False)
        return result, "not checked: solved on a released shape that cannot be made again"
    with released.shape(shape["scale"]):
        result, text = _restore_modes(record, store, model, prestress)
    return result, f"{text}, on the released shape"


def _restore_modes(
    record: dict[str, Any], store: FieldStore, model: Model, prestress: Any, check: bool = True
) -> tuple[ModeSet, str]:
    """`restore_modes` on the mesh as it is (drawn, or moved to a released shape); without the check if not
    `check`.

    Modes of a coupled piezoelectric solve (``parameters["piezoelectric"]``) are checked on the coupled problem,
    their displacement and potential together; a run saved before it kept their potential leaves them not checked.
    """
    physics, order = record["physics"], record["order"]
    stress = prestress_stress(model, prestress)
    electrodes, unchecked = None, ""
    if "piezoelectric" in record["parameters"]:
        if any(saved.get("potential_order") is None for saved in record["modes"]):  # the displacement alone
            check, unchecked = (
                False,
                "not checked: a coupled piezoelectric solve saved before the run kept its potential",
            )
        else:
            from ..physics.piezo import Electrodes

            electrodes = Electrodes(**record["parameters"]["piezoelectric"])
    problems, modes, floors = {}, [], []
    for i, saved in enumerate(record["modes"]):
        key = symmetry_label(saved["symmetry"])
        if key not in problems:  # the problem, and |A| on its free DOF: for the round-off level of the residuals
            problem = model_forms(model, physics, saved["symmetry"], order, prestress=stress, electrodes=electrodes)
            problems[key] = problem, abs(to_scipy(problem.a.mat, free_dof_indices(problem.space)))
        problem, a_abs = problems[key]
        vector = store.get(f"mode{i}")
        potential = None
        if electrodes is not None:  # the coupled field: the displacement, then the scaled potential
            vector = np.concatenate([vector, store.get(f"potential{i}") / problem.potential_scale])
        elif saved.get("potential_order") is not None:  # a potential of piezo.potentials: complex H1 on every region
            space = H1(
                model.mesh, order=saved["potential_order"], complex=True
            )  # its DOF, whatever its Dirichlet faces
            potential = grid_function(space, store.get(f"potential{i}"))
        permittivities = saved.get("permittivities")  # of a solve with dispersive=True: the ε of this mode's own M
        if permittivities:
            permittivities = {region: tuple(map(complex, values)) for region, values in permittivities.items()}
        if check:
            reference = _shift(record["parameters"], problem)
            if permittivities:  # each mode was solved near itself, not near `near`
                own = {**model.materials}
                own.update({r: own[r].with_permittivity(*values) for r, values in permittivities.items()})
                problem, reference = with_materials_of(model._with_materials(own, model.structure.stack), problem), None
            residual, floor = _residual(problem, a_abs, vector, saved["frequency"], reference)
        else:  # the residual when solved
            residual, floor = saved["residual"], 0.0
        floors.append(floor)
        field = grid_function(problem.space, vector)
        if electrodes is not None:
            field, potential = split_potential(problem, field)
        modes.append(
            Mode(
                physics=physics,
                number=saved["number"],
                frequency=complex(saved["frequency"]),
                residual=residual,
                symmetry=saved["symmetry"],
                field=field,
                pml_share=saved["pml_share"],
                normalization=saved["normalization"],
                diagnostics=saved["diagnostics"],
                potential=potential,
                permittivities=permittivities or None,
            )
        )
    del problems  # the assembled matrices; the fields keep only their spaces
    result = ModeSet(
        physics, modes, record["dropped"], record["runs"], model.report, order, model, record["parameters"], prestress
    )
    if not modes or not check:
        return result, "no modes" if not modes else unchecked
    solved = max(s["residual"] for s in record["modes"])
    text = f"residuals up to {result.residuals.max():.0e} reloaded ({solved:.0e} when solved)"
    bad = [m for m, s, f in zip(modes, record["modes"], floors) if m.residual > reload_limit(s["residual"], f)]
    if bad:
        warn(
            f"{len(bad)} of {len(modes)} reloaded {physics} modes no longer solve the reassembled problem (residual "
            f"up to {max(m.residual for m in bad):.1e}; they had {solved:.0e} when solved). The rebuilt model is not "
            f"the one they were solved on: the code may have changed since (see the CHANGELOG), or the recipe no "
            f"longer builds the same geometry. Their fields and frequencies cannot be trusted; rerun the solve."
        )
        text += f"; {len(bad)} do NOT solve the rebuilt model"
    return result, text


def reload_limit(saved_residual: float, round_off: float = 0.0) -> float:
    """The largest residual a reloaded mode may have.

    The same model gives back the residual it was solved with, up to round-off (2e-13 against 5e-14 for the Chan
    cavity); a mesh reloaded without its curving gave 2e-7, under the convergence limit 1e-6, so the limit is
    relative to the residual when solved.

    Parameters
    ----------
    saved_residual : float
        The residual of the mode when it was solved.
    round_off : float, default 0.0
        The level below which this mode's residual cannot be resolved (``_residual``); for a MHz bending mode in a
        model whose stiffness reaches GHz it is about 1e-7, and the reassembled matrices then differ from the
        solved ones at that level.

    Returns
    -------
    float
        The limit: the largest of 100 times `saved_residual`, 1e-10 and 1000 times `round_off`.
    """
    return max(100 * saved_residual, 1e-10, 1000 * round_off)  # reloads land about 40 times above round-off


def _residual(
    problem: EigenProblem, a_abs: sp.spmatrix, vector: np.ndarray, frequency: complex, reference: float | None = None
) -> tuple[float, float]:
    """|A x - λ M x| / max(|A x|, |λ_ref| |M x|) on the free DOF; on the reduced unknowns for a constrained problem.

    a_abs: |A| on the free DOF (scipy), for the round-off level.
    reference: the frequency (Hz) the solve was shifted to (default: the mode's own), the scale its residuals were
    measured with (linalg.eigen.eigen_residuals). For a mode far below the shift, such as a MHz bending mode solved
    in a window up to 20 MHz, A x is a small difference of large terms, and measured against itself alone its
    round-off would look like a residual of 1e-6. Returns (residual, round-off level of that residual)."""
    free = free_dof_indices(problem.space)
    x = vector[free]
    eigenvalue = complex(problem.eigenvalue_of(frequency))
    ax, mx = matvec_on_free_dofs(problem.a.mat, free)(x), matvec_on_free_dofs(problem.m.mat, free)(x)
    if problem.constraint is not None:
        ax, mx = problem.constraint.T @ ax, problem.constraint.T @ mx
    shift = eigenvalue if reference is None else complex(problem.eigenvalue_of(reference))
    scale = max(np.linalg.norm(ax), abs(eigenvalue) * np.linalg.norm(mx), abs(shift) * np.linalg.norm(mx))
    # round-off level: machine precision times |A| |x|, the size of the terms that cancel in A x
    terms = a_abs @ np.abs(x)
    if problem.constraint is not None:
        terms = abs(problem.constraint.T) @ terms
    floor = float(np.finfo(float).eps * np.linalg.norm(terms) / scale)
    return float(np.linalg.norm(ax - eigenvalue * mx) / scale), floor


def _shift(parameters: dict[str, Any], problem: EigenProblem) -> float | None:
    """The frequency (Hz) a solve was shifted to, from its parameters: `near`, or the eigenvalue in the middle of its
    window (as EigenProblem.solve shifts); None if not recorded."""
    if parameters.get("near"):
        return parameters["near"]
    window = parameters.get("window")
    if not window:
        return None
    middle = (problem.eigenvalue_of(window[0]) + problem.eigenvalue_of(window[1])) / 2
    return complex(problem.frequency_of(middle)).real


# --------------------------------------------------------------------------------------------------- coupling

PAIR_KEYS = (("optics", "optical"), ("mechanics", "mechanical"))
G0_RELOAD_LIMIT = 1e-8  # relative; the same modes give the same g0 to round-off


def coupling_record(table: CouplingTable, store: FieldStore) -> dict[str, Any]:
    """What a run folder keeps of a CouplingTable: its rows and its settings.

    Parameters
    ----------
    table : CouplingTable
        The table to save.
    store : FieldStore
        Not used: a table has no arrays.

    Returns
    -------
    dict
        The record for the manifest.
    """
    return dict(contents=f"g0 of {len(table)} pairs", rows=table.rows, settings=table.settings)


def restore_coupling(
    record: dict[str, Any], store: FieldStore, model: Model, results: dict[str, Any]
) -> tuple[CouplingTable, str]:
    """The CouplingTable as saved.

    With the modes of every pair saved in the same run (before it), g0 is computed again from the reloaded modes
    and compared.

    Parameters
    ----------
    record : dict
        The record of the table, as `coupling_record` made it.
    store : FieldStore
        Not used: a table has no arrays.
    model : Model
        The reloaded model.
    results : dict
        The results loaded before this one, by name: the modes of the pairs are looked for among them.

    Returns
    -------
    table : CouplingTable
        The table, with the mesh report of the reloaded model.
    check : str
        How it was checked, or why it was not.

    Warns
    -----
    SimulationWarning
        If g0 computed again differs from the saved table by more than G0_RELOAD_LIMIT (relative).
    """
    table = CouplingTable(record["rows"], mesh_report=model.report, settings=record["settings"])
    optical, mechanical = (_modes_of(results, physics, key, record["rows"]) for physics, key in PAIR_KEYS)
    if optical is None or mechanical is None:
        return table, "not checked: the run does not hold the modes of every pair"
    from ..physics.optomechanics import g0

    order = record["settings"].get("overlap_quadrature_order")  # as the table was made, not the default
    recomputed = g0(optical, mechanical, quadrature_order=order, quiet=True)
    again = {(row["optical"], row["mechanical"]): row for row in recomputed.rows}
    worst = max(
        abs(table.g0(again[(row["optical"], row["mechanical"])]) - table.g0(row)) / max(table.g0(row), 1e-300)
        for row in table.rows
    )
    text = f"g0 recomputed from the reloaded modes: agrees to {worst:.0e}"
    if worst > G0_RELOAD_LIMIT:
        warn(
            f"g0 recomputed from the reloaded modes differs from the saved table by up to {worst:.1e}: the "
            f"table does not belong to these modes, or the code that computes g0 has changed since."
        )
        text += " (DIFFERS)"
    return table, text


def _modes_of(results: dict[str, Any], physics: Physics, key: str, rows: list[dict[str, Any]]) -> ModeSet | None:
    """The modes of one side of the pairs, as one ModeSet, from the ModeSets loaded before; None if any is missing."""
    wanted = {(row[key], complex(row[f"{key}_frequency"])) for row in rows}
    found = {}
    for result in results.values():
        if isinstance(result, ModeSet) and result.physics == physics:
            for mode in result:
                if (mode.number, mode.frequency) in wanted:
                    found[mode.number] = (result, mode)
    if len(found) != len(wanted):
        return None
    first = next(iter(found.values()))[0]
    return first._with([mode for _, mode in sorted(found.values(), key=lambda pair: pair[1].number)])


# ------------------------------------------------------------------------------------------------------ bands

BANDS_RELOAD_LIMIT = 1e-8  # relative; the same model re-solved gives the same frequencies to round-off
BAND_FIELDS = ("physics", "k", "distance", "ticks", "tick_labels", "lattice", "window", "parameters")  # as saved


def bands_record(bands: Bands, store: FieldStore) -> dict[str, Any]:
    """What a run folder keeps of Bands: the frequencies, residuals and measures in `store`, the rest as a record.

    Parameters
    ----------
    bands : Bands
        The bands to save.
    store : FieldStore
        Takes, per symmetry class, the frequencies, the residuals and each measure, those of all wavevectors
        joined in one array.

    Returns
    -------
    dict
        The record for the manifest: the values named in BAND_FIELDS, and per symmetry class its label, the
        number of modes at each wavevector and what else the class holds.
    """
    classes = []
    for j, (label, entry) in enumerate(bands.classes.items()):
        store.put(f"class{j}.frequencies", np.concatenate([np.asarray(f, float) for f in entry["frequencies"]]))
        store.put(f"class{j}.residuals", np.concatenate([np.asarray(r, float) for r in entry["residuals"]]))
        for name, values in entry.get("measures", {}).items():
            store.put(f"class{j}.measure.{name}", np.concatenate([np.asarray(v, float) for v in values]))
        info = {key: value for key, value in entry.items() if key not in ("frequencies", "residuals", "measures")}
        if entry.get("measures"):
            info["measure_names"] = list(entry["measures"])
        classes.append(dict(label=label, counts=[len(f) for f in entry["frequencies"]], **info))
    return dict(
        contents=f"{bands.physics} bands, {len(bands.classes)} classes at {len(bands.k)} wavevectors",
        **{name: getattr(bands, name) for name in BAND_FIELDS},
        classes=classes,
    )


def restore_bands(
    record: dict[str, Any], store: FieldStore, model: Model, results: dict[str, Any]
) -> tuple[Bands, str]:
    """The Bands as saved.

    The first wavevector of each class is solved again on the reloaded model and its frequencies compared (bands
    keep no fields, so there is no residual to recompute).

    Parameters
    ----------
    record : dict
        The record of the bands, as `bands_record` made it.
    store : FieldStore
        The arrays of this result: the frequencies, residuals and measures of each class.
    model : Model
        The reloaded model.
    results : dict
        The results loaded before this one, by name. Not used.

    Returns
    -------
    bands : Bands
        The bands, on the reloaded model.
    check : str
        How they were checked.

    Warns
    -----
    SimulationWarning
        If the first wavevector, solved again, gives another number of modes or frequencies that differ by more
        than BANDS_RELOAD_LIMIT (relative).
    """
    bands = Bands(**{name: record[name] for name in BAND_FIELDS}, mesh_report=model.report, model=model)
    for j, entry in enumerate(record["classes"]):
        cuts = np.cumsum(entry["counts"])[:-1]  # where each saved array is cut into one piece per wavevector
        info = {key: value for key, value in entry.items() if key not in ("label", "counts", "symmetry")}
        names = info.pop("measure_names", [])
        if names:
            info["measures"] = {name: np.split(store.get(f"class{j}.measure.{name}"), cuts) for name in names}
        bands.add_class(
            entry["label"],
            entry["symmetry"],
            np.split(store.get(f"class{j}.frequencies"), cuts),
            np.split(store.get(f"class{j}.residuals"), cuts),
            **info,
        )
    worst = 0.0
    for entry in bands.classes.values():
        again = solve_wavevector(model, bands, entry["symmetry"], bands.k[0])
        saved = np.asarray(entry["frequencies"][0])
        if len(again) != len(saved):
            worst = np.inf
            break
        if len(saved):
            # In f², the eigenvalue, against the larger of the mode's own and the solver's shift (the middle of
            # the window): a rigid mode at Γ is round-off, a few hundred Hz that differ from run to run.
            scale = np.maximum(saved**2, (bands.window[0] ** 2 + bands.window[1] ** 2) / 2)
            worst = max(worst, float(np.max(np.abs(again**2 - saved**2) / (2 * scale))))
    text = f"first wavevector re-solved: frequencies agree to {worst:.0e}"
    if worst > BANDS_RELOAD_LIMIT:
        warn(
            f"The first wavevector of the reloaded bands, solved again, gives other frequencies (relative difference "
            f"up to {worst:.1e}, or another number of modes): the rebuilt model is not the one they were solved on, "
            f"or the code has changed since. Rerun the bands."
        )
        text = "first wavevector re-solved: frequencies DIFFER"
    return bands, text


def solve_wavevector(
    model: Model, bands: Bands, symmetry_class: SymmetryClass, k_vector: ArrayLike
) -> NDArray[np.floating]:
    """The frequencies at one wavevector, solved as `bands` were: to check reloaded bands.

    Parameters
    ----------
    model : Model
        The model to solve on.
    bands : Bands
        The bands whose physics, window and solver parameters are used.
    symmetry_class : dict of str to str
        The symmetry class to solve, e.g. ``{"y": "pec", "z": "pmc"}``.
    k_vector : array_like of float, shape (3,)
        The wavevector, in µm⁻¹.

    Returns
    -------
    ndarray of float
        The frequencies in Hz (real parts), sorted.
    """
    parameters = bands.parameters
    bloch = model.bloch_condition(k_vector)
    stress = prestress_stress(model, prestress_from_record(model, parameters.get("prestress")))
    problem = model_forms(model, bands.physics, symmetry_class, parameters.get("order"), bloch, stress)
    modes = problem.solve(
        window=bands.window,
        n_modes=parameters.get("n_modes", 8),
        q_min=parameters.get("q_min", 0.0),
        **parameters.get("options", {}),
    )
    return np.sort(modes.frequencies.real)


# ---------------------------------------------------------------------------------------------------- release


def restore_release_kind(
    record: dict[str, Any], store: FieldStore, model: Model, results: dict[str, Any]
) -> tuple[Release, str]:
    """A Release saved in a run folder, on the reloaded model, checked by its equations.

    The work is done by ``restore_release`` of physics/mechanics/records.py, which knows how the release was made.

    Parameters
    ----------
    record : dict
        The record of the release, as ``release_record`` made it.
    store : FieldStore
        The arrays of this result.
    model : Model
        The reloaded model.
    results : dict
        The results loaded before this one, by name. Not used.

    Returns
    -------
    released : Release
        The release on the reloaded model.
    check : str
        How it was checked.
    """
    return restore_release(record, store, model)  # physics/mechanics/records.py, which knows how it was made


# ---------------------------------------------------------------------------------------- a temperature field


def thermal_state_record(state: ThermalState, store: FieldStore) -> dict[str, Any]:
    """What a run folder keeps of a ThermalState: the temperature rise in `store`, the rest as a record.

    Parameters
    ----------
    state : ThermalState
        The temperature field to save.
    store : FieldStore
        Takes the temperature rise (K), as ``"rise"``.

    Returns
    -------
    dict
        The record for the manifest: the thermal regions, the order of the rise's space, its interfaces
        (``{boundary: G}``), and the regions whose material follows a curve in temperature (the curves themselves
        are not kept).
    """
    store.put("rise", state.field.vec.FV().NumPy().copy())
    lowest, highest = state.range()
    return dict(
        contents=f"temperature rise from {lowest:.3g} to {highest:.3g} K",
        regions=state.regions,
        order=(state.field.space if state.parts.single else state.field.space.components[0]).globalorder,
        interfaces=state.parts.interfaces,
        curves=sorted(state.curves),
    )


def restore_thermal_state(
    record: dict[str, Any], store: FieldStore, model: Model, results: dict[str, Any]
) -> tuple[ThermalState, str]:
    """The temperature rise on the thermal regions of the reloaded model.

    Not checked: without its heat source, which a run does not keep, it solves no equation that could be checked.
    The materials' curves in temperature are not kept either, so a state that followed them is reloaded without
    (at the bath temperature's constants).

    Parameters
    ----------
    record : dict
        The record of the state, as `thermal_state_record` made it.
    store : FieldStore
        The arrays of this result: the temperature rise.
    model : Model
        The reloaded model.
    results : dict
        The results loaded before this one, by name. Not used.

    Returns
    -------
    state : ThermalState
        The temperature rise on the reloaded model.
    check : str
        That it was not checked, and which curves were not kept.

    Raises
    ------
    ValueError
        If the saved rise does not have as many values as its space on the reloaded model.
    """
    from ngsolve import GridFunction

    from ..physics.thermal.parts import Parts

    parts = Parts(model.mesh, record["regions"], record.get("interfaces"))  # none in records before 11 December 2026
    space = parts.space(record["order"], complex=False)
    rise = GridFunction(space)  # the fixed boundaries change which DOF are free, not how they are numbered
    rise.vec.FV().NumPy()[:] = _sized(store.get("rise"), len(rise.vec), "temperature rise")
    text = "not checked: a run does not keep its heat source"
    if record["curves"]:
        text += f"; the curves of {', '.join(record['curves'])} are not kept (reloaded at fixed constants)"
    return ThermalState(model, record["regions"], rise, parts), text


def _sized(values: np.ndarray, size: int, what: str) -> np.ndarray:
    if len(values) != size:
        raise ValueError(
            f"The saved {what} has {len(values):,} values; its space on the reloaded model has {size:,}. The model "
            f"is not the one it was computed on."
        )
    return values


# -------------------------------------------------------------------------------------------------------- films


def film_release_record(released: FilmRelease, store: FieldStore) -> dict[str, Any]:
    """What a run folder keeps of a FilmRelease: its displacement in `store`, the rest as a record.

    Parameters
    ----------
    released : FilmRelease
        The film's release to save.
    store : FieldStore
        Takes the displacement, as ``"displacement"``.

    Returns
    -------
    dict
        The record for the manifest: the order, whether the release is nonlinear, and its info.
    """
    store.put("displacement", released.displacement.vec.FV().NumPy().copy())
    kind = "nonlinear" if released.nonlinear else "linear"
    return dict(
        contents=f"{kind} film release, largest displacement {released.largest_displacement * 1e3:.3g} nm",
        order=released.order,
        nonlinear=released.nonlinear,
        info=released.info,
    )


def restore_film_release(
    record: dict[str, Any], store: FieldStore, film: Plate, results: dict[str, Any]
) -> tuple[FilmRelease, str]:
    """The film's release on the reloaded film, checked by its own equations.

    These are ``|A u - f| / |f|`` for the linear release, the gradient of the energy against that of the load for
    the nonlinear one.

    Parameters
    ----------
    record : dict
        The record of the release, as `film_release_record` made it.
    store : FieldStore
        The arrays of this result: the displacement.
    film : Plate
        The reloaded film.
    results : dict
        The results loaded before this one, by name. Not used.

    Returns
    -------
    released : FilmRelease
        The release on the reloaded film.
    check : str
        How it was checked.

    Raises
    ------
    ValueError
        If the saved displacement does not have as many values as its space on the reloaded film.

    Warns
    -----
    SimulationWarning
        If the reloaded release is not in equilibrium on the reloaded film.
    """
    from ngsolve import GridFunction

    from ..linalg.operators import matvec_on_free_dofs
    from ..physics.mechanics.film.release import FilmRelease, _energy_form, _linear_forms
    from ..physics.mechanics.records import NONLINEAR_RELOAD_LIMIT, RELOAD_LIMIT, energy_residual

    order, nonlinear = record["order"], record["nonlinear"]
    space, a, load = _linear_forms(film, order)
    displacement = GridFunction(space)
    values = _sized(store.get("displacement"), len(displacement.vec), "film release")
    displacement.vec.FV().NumPy()[:] = values
    free = free_dof_indices(space)
    if nonlinear:
        real_space, form = _energy_form(film, order)
        at = GridFunction(real_space)
        at.vec.FV().NumPy()[:] = values.real
        residual, limit = energy_residual(form, at.vec, free), NONLINEAR_RELOAD_LIMIT
    else:
        rhs = load.vec.FV().NumPy()[free]
        left = matvec_on_free_dofs(a.mat, free)(values[free]) - rhs
        residual, limit = np.linalg.norm(left) / max(np.linalg.norm(rhs), 1e-300), RELOAD_LIMIT
    text = f"equilibrium on the reloaded film to {residual:.0e}"
    if not residual <= limit:
        warn(
            f"The reloaded film release is not in equilibrium on the reloaded film (residual {residual:.1e}, expected "
            f"below {limit:.0e}): the film is not the one it was released on, or the code has changed since."
        )
        text += " (NOT in equilibrium)"
    return FilmRelease(film, order, displacement, dict(record["info"]), nonlinear), text


FILM_MODE_FIELDS = ("frequency", "symmetry", "dilution", "effective_mass", "residual")


def film_modes_record(modes: FilmModes, store: FieldStore) -> dict[str, Any]:
    """What a run folder keeps of FilmModes: the field of each mode in `store`, the rest as a record.

    Parameters
    ----------
    modes : FilmModes
        The film's modes to save.
    store : FieldStore
        Takes the field of each mode, as ``"mode0"``, ``"mode1"``, ...; of a Mindlin plate's mode that is w only.

    Returns
    -------
    dict
        The record for the manifest: the order, the plate model, the runs, a prestress given as values (one that
        is a film's release is saved as a result of its own), and of each mode the values named in
        FILM_MODE_FIELDS.
    """
    for i, mode in enumerate(modes.modes):
        store.put(f"mode{i}", mode.field.vec.FV().NumPy().copy())  # a Mindlin plate's: w only
    prestress = modes.prestress
    return dict(
        contents=f"{len(modes)} film modes ({modes.plate})",
        order=modes.order,
        plate=modes.plate,
        runs=modes.runs,
        prestress_values=None if prestress is None or hasattr(prestress, "film") else np.asarray(prestress).tolist(),
        modes=[{name: getattr(mode, name) for name in FILM_MODE_FIELDS} for mode in modes.modes],
    )


def restore_film_modes(
    record: dict[str, Any], store: FieldStore, film: Plate, results: dict[str, Any]
) -> tuple[FilmModes, str]:
    """The film's modes on the reloaded film.

    A Kirchhoff plate's are checked by their residuals with the reassembled matrices; a Mindlin plate's mode keeps
    only w (its rotations are not in the FilmMode), so those are not checked.

    Parameters
    ----------
    record : dict
        The record of the modes, as `film_modes_record` made it.
    store : FieldStore
        The arrays of this result: the field of each mode.
    film : Plate
        The reloaded film.
    results : dict
        The results loaded before this one, by name: the film's release the modes were solved on is taken from
        them.

    Returns
    -------
    modes : FilmModes
        The modes on the reloaded film.
    check : str
        How they were checked, or why they were not.

    Raises
    ------
    ValueError
        If a saved field does not have as many values as its space on the reloaded film.

    Warns
    -----
    SimulationWarning
        If reloaded modes of a Kirchhoff plate no longer solve the reassembled problem (`reload_limit`).
    """
    from ngsolve import GridFunction

    from ..physics.mechanics.film.modes import FilmMode, FilmModes, _stress, forms

    order, plate = record["order"], record["plate"]
    prestress = results.get(record.get("prestress_result")) if record.get("prestress_result") else None
    if prestress is None and record.get("prestress_values") is not None:
        prestress = tuple(record["prestress_values"])
    stress = _stress(prestress)
    problems, modes, bad = {}, [], 0
    for i, saved in enumerate(record["modes"]):
        key = symmetry_label(saved["symmetry"])
        if key not in problems:
            problem = forms(film, saved["symmetry"], order, stress, plate=plate)[0]
            problems[key] = problem, abs(to_scipy(problem.a.mat, free_dof_indices(problem.space)))
        problem, a_abs = problems[key]
        field = GridFunction(problem.space)
        shown = field.components[0] if plate == "mindlin" else field
        shown.vec.FV().NumPy()[:] = _sized(store.get(f"mode{i}"), len(shown.vec), "film mode")
        if plate != "mindlin":
            residual, floor = _residual(problem, a_abs, field.vec.FV().NumPy(), saved["frequency"])
            bad += residual > reload_limit(saved["residual"], floor)
        modes.append(FilmMode(complex(saved["frequency"]), saved["symmetry"], shown, saved["dilution"],
                              saved["effective_mass"], saved["residual"]))  # fmt: skip
    del problems
    result = FilmModes(film, modes, order, prestress, record["runs"], plate)
    if plate == "mindlin":
        return result, "not checked: a Mindlin plate's mode keeps only w"
    text = f"residuals reloaded for {len(modes)} modes"
    if bad:
        warn(
            f"{bad} of {len(modes)} reloaded film modes no longer solve the reassembled problem: the film is not the "
            f"one they were solved on, or the code has changed since. Rerun the solve."
        )
        text += f"; {bad} do NOT solve the reloaded film"
    return result, text


# ------------------------------------------------------------------------------------------------------ tables


def photothermal_record(table: PhotothermalTable, store: FieldStore) -> dict[str, Any]:
    """What a run folder keeps of a PhotothermalTable: its rows, its settings and the label of its heat source.

    Parameters
    ----------
    table : PhotothermalTable
        The table to save.
    store : FieldStore
        Not used: a table has no arrays.

    Returns
    -------
    dict
        The record for the manifest.
    """
    from dataclasses import asdict

    return dict(
        contents=f"photothermal force of {len(table.rows)} pairs",
        rows=[asdict(row) for row in table.rows],
        source=table.source.label,
        settings=table.settings,
    )


def restore_photothermal(
    record: dict[str, Any], store: FieldStore, model: Model, results: dict[str, Any]
) -> tuple[PhotothermalTable, str]:
    """The PhotothermalTable as saved: its rows, and of the heat source only its label.

    The coefficient functions of the heat source cannot be kept.

    Parameters
    ----------
    record : dict
        The record of the table, as `photothermal_record` made it.
    store : FieldStore
        Not used: a table has no arrays.
    model : Model
        The reloaded model.
    results : dict
        The results loaded before this one, by name. Not used.

    Returns
    -------
    table : PhotothermalTable
        The table; its source holds only the label and the reloaded model.
    check : str
        That it was not checked: its heat source is not kept.
    """
    from types import SimpleNamespace

    from ..physics.optomechanics.photothermal import PhotothermalRow, PhotothermalTable

    rows = [PhotothermalRow(**row) for row in record["rows"]]
    source = SimpleNamespace(label=record["source"], model=model)
    return PhotothermalTable(rows, source, model.report, record["settings"]), "not checked: its heat source is not kept"


# ---------------------------------------------------------------------------------------------- every kind


# {name in the manifest: (class, its record function, its restore function)}, in the order they are saved and
# loaded: what others refer to first (a release before the modes solved on it)
KINDS = {
    "release": (Release, release_record, restore_release_kind),
    "film_release": (FilmRelease, film_release_record, restore_film_release),
    "thermal_state": (ThermalState, thermal_state_record, restore_thermal_state),
    "modes": (ModeSet, modes_record, restore_modes),
    "film_modes": (FilmModes, film_modes_record, restore_film_modes),
    "coupling": (CouplingTable, coupling_record, restore_coupling),
    "bands": (Bands, bands_record, restore_bands),
    "photothermal": (PhotothermalTable, photothermal_record, restore_photothermal),
}


def kind_of(result: object) -> str | None:
    """The name of a result's kind, or None for something a run folder does not take.

    Parameters
    ----------
    result : object
        A result, or anything else.

    Returns
    -------
    str or None
        The name in KINDS of the kind whose class is exactly the type of `result`; None if there is none.
    """
    for kind, (cls, _, _) in KINDS.items():
        if type(result) is cls:
            return kind
    return None
