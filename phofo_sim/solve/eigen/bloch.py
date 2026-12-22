"""Bloch bands of a periodic cell: the frequencies of the modes at each wavevector, per symmetry class.

At each wavevector k, the field is Bloch-periodic, u(r + T) = exp(i k·T) u(r) for each lattice vector T, so the
cell alone gives the modes of the infinite crystal. The cell may be periodic along one axis (a nanobeam) or in a
plane (a 2D crystal, e.g. hexagonal: ``k = bloch.path("Γ", "M", "K", "Γ")``).

A mirror plane that cuts the cell is only a valid cut at wavevectors it maps onto themselves (up to a reciprocal
lattice vector): for a nanobeam's y and z mirrors every k along x, for a mirror through the Γ-M line of a
hexagonal crystal only k on that line. Each k is checked, and a wavevector the mirrors do not allow is an error.

The weak forms are those of physics/optics and physics/mechanics, with the periodic faces added (their ``bloch``
option); the matrices are then Hermitian, or with a PML general, and complex symmetric with a PML at Γ and the
zone edge (phases ±1); the solver checks the declaration (``physics.problem.symmetry_of``).

Every mode in the frequency window is found at each k (the solver widens its search until none can be missing),
so bands are not lost between k points. Each k starts its search from the number of modes the one before had.

Frequencies in Hz, wavevectors in µm⁻¹.

.. For readers of the code; the site lists these itself.

    path
        Wavevectors through named zone points: Γ, X (one axis); Γ, X, Y, M (rectangle); Γ, M, K (hexagonal). The
        zone points of each lattice, and how a path becomes wavevectors, are in brillouin_zone.py.
    solve
        The bands, per symmetry class, as a `phofo_sim.results.Bands`.
    modes_at
        The modes at one wavevector with their fields (a waveguide's cross-section at its propagation constant).
    share_in
        A measure for ``solve(measures=...)``: the share of a mode's energy in a box.
    phases
        The Bloch phase of each periodic face pair of a mesh.

Examples
--------
>>> from phofo_sim import bloch
>>> from phofo_sim.geom import nanobeam
>>> cell = nanobeam.unit_cell(nanobeam.published("Chan2012"), "mirror").mesh("medium")
>>> bands = bloch.solve(cell, k=bloch.path("Γ", "X", n=30), physics="optics",
...                     symmetry={"y": "pec", "z": "pmc"}, window=(150e12, 250e12))
>>> bands.plot()
>>> bands.gap_at("X", around=194e12)
"""

from __future__ import annotations

import time
from typing import TYPE_CHECKING

import numpy as np

from ...mesh import identification_translations
from ...messages import Status, time_left
from ...model import symmetry_label
from ...model.symmetry import independent_vectors, wavevector_breaks
from ...physics.mechanics.records import prestress_record
from ...physics.mechanics.release import prestress_stress
from ...physics.piezo.electrostatics import Electrodes
from ...results import Bands
from .brillouin_zone import KPath, path, wavevectors
from .modes import _normalized, grid_function, model_forms, share_in, split_potential, symmetry_classes

if TYPE_CHECKING:
    from collections.abc import Mapping, Sequence
    from typing import Any

    from ngsolve import GridFunction, Mesh
    from numpy.typing import ArrayLike, NDArray

    from ...model import Model
    from ...physics.mechanics.release import Release
    from ...typehints import Measure, Physics, SymmetryClass, Window

__all__ = ["KPath", "default_window", "modes_at", "path", "phases", "share_in", "solve", "wavevectors"]

BLOCH_Q_MIN = 1e3  # with a PML, modes of lower Q leak into it (VALIDATION.md, "C-hole line cells": Q 8-10 for the
# edge modes of a C-hole mirror cell, 4e5 and more for the modes of the line)

# Each wavevector asks the eigensolver for as many modes as the one before had within its search radius, plus this
# many. A window is covered once a mode beyond the radius is found, so one spare covers the same number of modes
# and two cover a band that enters the window. With fewer, the solver finds the window not covered and starts
# again with more, and the first round is lost: at every wavevector, when each starts from n_modes.
SPARE_MODES = 2


def phases(mesh: Mesh, k_vector: ArrayLike) -> list[complex]:
    """The Bloch phase of each periodic identification of a mesh, for one wavevector.

    Parameters
    ----------
    mesh : ngsolve.Mesh
        A mesh with periodic faces, such as ``model.mesh`` of a unit cell.
    k_vector : array_like of float, shape (3,)
        The wavevector, in µm⁻¹.

    Returns
    -------
    list of complex
        The phase exp(i k·T) for the translation T of each identification, in NGSolve's numbering: the order in which
        NGSolve's Periodic space takes its phases.
    """
    return [complex(np.exp(1j * np.dot(k_vector, translation))) for translation in identification_translations(mesh)]


def default_window(model: Model, physics: Physics) -> Window:
    """A frequency window around the nominal frequency of the structure.

    Parameters
    ----------
    model : Model
        A meshed structure.
    physics : {"optics", "mechanics"}
        The physics whose nominal frequency sets the window.

    Returns
    -------
    tuple of float
        The window (f_low, f_high) in Hz: 0.6 to 1.3 times the nominal frequency for optics, 0 to 2 times for mechanics.

    Raises
    ------
    ValueError
        If the structure has no nominal frequency for this physics.
    """
    nominal = model.structure.nominal.get(physics)
    if not nominal:
        raise ValueError(f"The structure has no nominal {physics} frequency; give window=(f_low, f_high) in Hz.")
    return (0.6 * nominal, 1.3 * nominal) if physics == "optics" else (0.0, 2.0 * nominal)


def solve(
    model: Model,
    k: KPath | str | Sequence[str] | ArrayLike,
    physics: Physics = "optics",
    symmetry: SymmetryClass | Sequence[SymmetryClass] | None = None,
    window: Window | None = None,
    order: int | None = None,
    n_modes: int = 8,
    quiet: bool = False,
    strict: bool = False,
    measures: Mapping[str, Measure] | None = None,
    q_min: float | None = None,
    prestress: Release | Sequence[float] | None = None,
    piezoelectric: bool | Electrodes = False,
    **solver_options: Any,
) -> Bands:
    """Bands of a periodic Model, for one physics.

    Parameters
    ----------
    model : Model
        A meshed periodic structure, e.g. ``nanobeam.unit_cell(design).mesh("medium")``.
    k : KPath, str, sequence of str, or array_like of float
        The wavevectors, as one of:

        - a path through the zone, ``bloch.path("Γ", "X", n=30)``;
        - the name of one zone point, ``"X"``, or a list of names, ``["Γ", "K"]``: the path through them with
          20 steps on each leg;
        - wavevectors as 3-vectors, shape (N, 3), in µm⁻¹;
        - numbers: k along the first lattice vector, in µm⁻¹.
    physics : {"optics", "mechanics"}, default "optics"
        Which equations to solve.
    symmetry : dict of str to str, or list of dict, optional
        One symmetry class, e.g. ``{"y": "pec", "z": "pmc"}``, or a list of classes. Default: every class of the
        model's mirror planes. See phofo_sim/model for the names.
    window : (float, float), optional
        (f_low, f_high) in Hz: every mode in it is found. Default: around the nominal frequency
        (`default_window`). For optics keep f_low well above 0, where the (unphysical) gradient fields of the
        curl-curl form lie.
    order : int, optional
        Element order. Default: the mesh settings'.
    n_modes : int, default 8
        First guess of the number of modes in the window. The search widens as needed, and each wavevector
        starts from what the one before needed (never from fewer than `n_modes`).
    quiet : bool, default False
        No progress line.
    strict : bool, default False
        Raise instead of warning when the mesh misses its points-per-wavelength target.
    measures : dict of str to callable, optional
        ``{name: function(model, field, physics) -> number}``, evaluated on every mode (its normalized field)
        and kept beside the frequencies: ``Bands.measured(name)``. E.g. `share_in`, the share of the energy in a
        box, which tells a guided band from the bands of the crystal around it.
    q_min : float, optional
        Drop modes of lower Q. Default: `BLOCH_Q_MIN` for a cell with a PML (a C-hole cell whose slab runs into
        one), whose leaky modes, such as the edge modes of its rows, have Q of order 10 while the modes of the
        line have 10^5 and more; 0 (keep all) without a PML.
    prestress : Release or sequence of 6 float, optional
        Mechanics only: the static stress the cell carries, as for ``mechanics.solve``. Either the result of
        ``mechanics.release(model)``, or a uniform stress as six Voigt values in Pa (xx, yy, zz, yz, xz, xy).
    piezoelectric : bool or Electrodes, default False
        Mechanics only: the bands of the displacement and the electric potential together, as for
        ``mechanics.solve`` (physics/piezo/coupled.py); the potential has the Bloch phases of the displacement.
    **solver_options
        For the eigensolver (linalg/eigen.py), as for ``optics.solve``: ``backend``, the direct solver
        (``"auto"`` or one of ``linalg.direct.BACKENDS``), and ``tolerance``, ARPACK's (1e-8).

    Returns
    -------
    Bands
        The frequencies (Hz) and residuals of the modes at each wavevector, per symmetry class, with the mesh
        report of the cell.

    Raises
    ------
    ValueError
        If `physics` is not ``"optics"`` or ``"mechanics"``; if the structure has no lattice; if it has no nominal
        frequency and no `window` is given; if a mirror plane of the model does not map a wavevector onto itself;
        if the cell has more pairs of periodic faces than independent lattice vectors and a wavevector is not Γ;
        if `prestress` is given for optics; or, with `strict`, if the mesh misses its points-per-wavelength
        target.

    See Also
    --------
    path : A path through named zone points.
    share_in : A measure of each mode: the share of its energy in a box.
    default_window : The window used when none is given.

    Examples
    --------
    The optical band gap of the Chan 2012 mirror cell at X (the paper has 174 to 207 THz):

    >>> from phofo_sim import bloch
    >>> from phofo_sim.geom import nanobeam
    >>> cell = nanobeam.unit_cell(nanobeam.published("Chan2012"), "mirror").mesh("medium")
    >>> bands = bloch.solve(cell, k=bloch.path("Γ", "X", n=20), physics="optics",
    ...                     symmetry={"y": "pec", "z": "pmc"}, window=(120e12, 260e12))
    >>> bands.gap_at("X", around=194e12)    # (173.7e12, 206.3e12)
    """
    if physics not in ("optics", "mechanics"):
        raise ValueError(f'physics must be "optics" or "mechanics", not {physics!r}.')
    stress = prestress_stress(model, prestress, physics)
    if piezoelectric is not False and physics != "mechanics":
        raise ValueError("piezoelectric is for the mechanics.")
    electrodes = None if piezoelectric is False else (Electrodes() if piezoelectric is True else piezoelectric)
    if q_min is None:
        q_min = BLOCH_Q_MIN if model.pml(physics) else 0.0
    lattice = list(model.structure.lattice.values())
    if not lattice:
        raise ValueError("bloch.solve needs a periodic cell (Structure.periodic); this structure has no lattice.")
    k_vectors, distance, ticks, labels = wavevectors(k, lattice)
    check_mirrors_allow(model, k_vectors, lattice)
    check_identifications(model, k_vectors, lattice)
    window = tuple(window or default_window(model, physics))
    order = order or model.settings.order
    classes = symmetry_classes(model, physics, symmetry)

    bands = Bands(
        physics=physics,
        k=k_vectors,
        distance=distance,
        ticks=ticks,
        tick_labels=labels,
        lattice=lattice,
        window=window,
        mesh_report=model.report,
        model=model,
        parameters=dict(order=order, n_modes=n_modes, q_min=q_min, options=solver_options),
    )
    if prestress is not None:
        bands.parameters["prestress"] = prestress_record(prestress)
    for symmetry_class in classes:
        label = symmetry_label(symmetry_class)
        started = time.perf_counter()
        frequencies, residuals, unknowns = [], [], 0
        measured = {name: [] for name in measures or {}}
        with Status(quiet, indent=f"{physics} bands, {label}: ") as status:
            solves, asked = None, n_modes
            for i, k_vector in enumerate(k_vectors):
                status.prefix = f"k {i + 1}/{len(k_vectors)}{time_left(started, i, len(k_vectors))}; "
                status("assembling")
                bloch = model.bloch_condition(k_vector)
                problem = model_forms(model, physics, symmetry_class, order, bloch, stress, electrodes=electrodes)
                unknowns = problem.free_dofs
                options = {"progress": status, "expected_solves": solves, **solver_options}
                modes = problem.solve(window=window, n_modes=asked, q_min=q_min, **options)
                solves = modes.info["solves"]  # neighbouring wavevectors need about as many
                asked = max(n_modes, modes.info["modes_in_radius"] + SPARE_MODES)
                order_of = np.argsort(modes.frequencies.real)
                frequencies.append(modes.frequencies.real[order_of])
                residuals.append(modes.residuals[order_of])
                if measures:
                    status("measuring the modes")
                    vectors = _normalized(problem, modes)
                    fields = [
                        split_potential(problem, grid_function(problem.space, vectors[:, j], modes.free_dofs))[0]
                        for j in order_of
                    ]
                    for name, function in measures.items():
                        measured[name].append(np.array([function(model, field, physics) for field in fields], float))
            seconds = time.perf_counter() - started
            extra = {"measures": measured} if measures else {}
            bands.add_class(label, symmetry_class, frequencies, residuals, unknowns=unknowns, seconds=seconds, **extra)
            status.done(
                f"{physics} bands, {label}: {len(k_vectors)} wavevectors, {unknowns:,} unknowns, {seconds:.0f} s"
            )
    found = [f.max() for f in bands.all_frequencies() if len(f)]
    if found:
        model.report.check_frequency(physics, max(found), strict=strict, order=order)
    return bands


def modes_at(
    model: Model,
    k: ArrayLike,
    physics: Physics = "mechanics",
    near: float | None = None,
    window: Window | None = None,
    n_modes: int = 8,
    electrodes: Electrodes | None = None,
    order: int | None = None,
    symmetry: SymmetryClass | None = None,
    backend: str = "auto",
) -> list[tuple[complex, GridFunction, GridFunction | None]]:
    """The modes of a periodic cell at one wavevector, with their fields.

    `solve` keeps the frequencies of the bands (and measures of the fields, `share_in`), and ``optics.solve`` and
    ``mechanics.solve`` leave periodic faces free (no Bloch condition). This gives the fields at one k: the
    eigenproblem of ``solve.eigen.modes.model_forms`` with the Bloch phases of `k` (the modes of a waveguide's
    cross-section at its propagation constant, the standing waves of an IDT's cell at the zone edge).

    Parameters
    ----------
    model : Model
        A meshed periodic cell.
    k : array_like of float, shape (3,)
        The wavevector, in µm⁻¹.
    physics : {"optics", "mechanics"}, default "mechanics"
        Which equations to solve.
    near : float, optional
        Find the `n_modes` modes nearest this frequency (Hz), as for ``mechanics.solve``.
    window : (float, float), optional
        Or every mode in (f_low, f_high), Hz.
    n_modes : int, default 8
        How many (with `window`: the first guess).
    electrodes : Electrodes, optional
        Mechanics: solve the displacement with the potential (physics/piezo), these electrodes connected so.
    order : int, optional
        Element order. Default: the mesh settings'.
    symmetry : dict of str to str, optional
        The symmetry class on the model's mirror planes, e.g. ``{"y": "pec"}``; default none (a cell without
        mirror planes).
    backend : str, default "auto"
        The direct solver (``linalg.direct.BACKENDS``).

    Returns
    -------
    list of (complex, GridFunction, GridFunction or None)
        Each mode's frequency (Hz), field (E, or the displacement) and potential (V; None without `electrodes`),
        rising in frequency, each normalized to xᴴ M x = 1 (xᵀ M x = 1 in a cell with a PML).

    Raises
    ------
    ValueError
        If `physics` is not ``"optics"`` or ``"mechanics"``; if `electrodes` are given for optics; if the structure
        has no lattice; if a mirror plane of the model does not map `k` onto itself; or if the cell has more pairs of
        periodic faces than independent lattice vectors and `k` is not Γ.
    """
    if physics not in ("optics", "mechanics"):
        raise ValueError(f'physics must be "optics" or "mechanics", not {physics!r}.')
    if electrodes is not None and physics != "mechanics":
        raise ValueError("electrodes are for the mechanics.")
    lattice = list(model.structure.lattice.values())
    if not lattice:
        raise ValueError("bloch.modes_at needs a periodic cell (Structure.periodic); this structure has no lattice.")
    k_vector = np.asarray(k, dtype=float).reshape(3)
    check_mirrors_allow(model, [k_vector], lattice)
    check_identifications(model, [k_vector], lattice)
    bloch = model.bloch_condition(k_vector)
    problem = model_forms(model, physics, symmetry or {}, order or model.settings.order, bloch, electrodes=electrodes)
    result = problem.solve(near=near, window=window, n_modes=n_modes, q_min=0.0, backend=backend)
    vectors = _normalized(problem, result)
    modes = []
    for i in range(len(result)):
        field, potential = split_potential(problem, grid_function(problem.space, vectors[:, i], result.free_dofs))
        modes.append((complex(result.frequencies[i]), field, potential))
    return sorted(modes, key=lambda mode: mode[0].real)


def check_identifications(model: Model, k_vectors: NDArray[np.floating], lattice: Sequence[ArrayLike]) -> None:
    """Raise if the cell has more pairs of periodic faces than independent lattice vectors, away from Γ.

    A hexagonal Wigner-Seitz cell has three face pairs for two lattice vectors. Its corner unknowns are then tied
    to each other through two routes, and NGSolve gets their Bloch phases wrong away from Γ (VALIDATION.md, "The
    snowflake cell"). The rhombus spanned by the two lattice vectors has no such corners.

    Parameters
    ----------
    model : Model
        The meshed cell.
    k_vectors : ndarray of float, shape (N, 3)
        The wavevectors to solve at, in µm⁻¹.
    lattice : list of array_like of float, shape (3,)
        The lattice vectors of the cell, in µm.

    Raises
    ------
    ValueError
        If the cell has more face pairs than independent lattice vectors and a wavevector is not Γ.
    """
    pairs = len(identification_translations(model.mesh))
    vectors = len(independent_vectors(lattice))
    if pairs > vectors and any(np.linalg.norm(k_vector) > 0 for k_vector in k_vectors):
        raise ValueError(
            f"The cell has {pairs} pairs of periodic faces but only {vectors} independent lattice vectors (a "
            f"hexagonal cell, for example). NGSolve gets the Bloch phases of its corners wrong away from Γ. Use "
            f"the cell spanned by the lattice vectors (a rhombus for a hexagonal lattice) instead."
        )


def check_mirrors_allow(model: Model, k_vectors: NDArray[np.floating], lattice: Sequence[ArrayLike]) -> None:
    """Raise if a mirror plane of the model does not map some wavevector onto itself.

    A mirror plane is only a valid cut of the cell at the wavevectors it leaves unchanged, up to a reciprocal
    lattice vector (see the module docstring).

    Parameters
    ----------
    model : Model
        The meshed cell.
    k_vectors : ndarray of float, shape (N, 3)
        The wavevectors to solve at, in µm⁻¹.
    lattice : list of array_like of float, shape (3,)
        The lattice vectors of the cell, in µm.

    Raises
    ------
    ValueError
        If a mirror plane does not map one of the wavevectors onto itself.
    """
    for k_vector in k_vectors:
        broken = wavevector_breaks(model.mirrors, k_vector, lattice)
        if broken:
            k_text = ", ".join(f"{c:.4g}" for c in k_vector)
            raise ValueError(
                f"The mirror plane(s) {broken} do not map the wavevector k = ({k_text}) µm⁻¹ onto itself, "
                f"so a cell cut at them has no Bloch modes at this k that match the full crystal. Use "
                f"only wavevectors on the mirror lines (e.g. Γ-M for a mirror through Γ-M), or model "
                f"the full cell for this part of the path."
            )
