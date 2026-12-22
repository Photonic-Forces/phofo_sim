"""Mesh convergence as a recorded state.

::

    def frequencies(model):                       # any numbers computed from a Model
        modes = mechanics.solve(model, near=5.1e9, quiet=True)
        return {"f_m": modes.frequencies[0].real}

    study = ps.convergence(structure, frequencies, preset="smoke", tolerance=1e-3)
    print(study.table())                          # each refinement, its values and the change against the finest
    structure.mesh("smoke").report.convergence    # "yes (<study name>)" once the study passed

What a study does: it meshes the structure at the preset, then again with every target of the preset raised by
each factor (elements across, around and per wavelength, PML layers), and computes the quantities on each mesh.
A quantity has converged at the preset when it differs from its value on the finest mesh by less than its
tolerance (relative). When all have, the structure records it, and every later mesh of that structure at that
preset (and the same overrides) reports ``convergence: yes (<name>)``; otherwise ``no (<name>)``, with the quantity
that moved. Raising the element order is a different kind of refinement (it moved medium onto fine for the Chan
2012 cavity, VALIDATION.md); give it as ``orders=(2, 3)``.

The state belongs to the structure and the mesh settings, not to the results: a result computed on such a mesh
carries it in its mesh report. It holds for custom geometries too, since a study only remeshes. A Model.from_mesh
has no geometry to remesh, so it cannot be studied this way.
"""

from __future__ import annotations

import json
import time
from dataclasses import asdict, dataclass, field
from typing import TYPE_CHECKING

import numpy as np

from ..messages import ShowsTable, Status

if TYPE_CHECKING:
    from collections.abc import Callable, Mapping, Sequence
    from typing import Any

    from ..model import Model, Structure
    from .meshing import MeshSettings


@dataclass
class ConvergenceRun:
    """One mesh of a study.

    Parameters
    ----------
    label : str
        What the run is, e.g. "smoke, targets x1.5".
    settings : MeshSettings
        The mesh settings of the run.
    elements : int
        The number of elements of its mesh.
    values : dict of str to float
        ``{quantity: value}`` on this mesh.
    seconds : float
        The time the run took, in s.
    """

    label: str
    settings: MeshSettings
    elements: int
    values: dict[str, float]
    seconds: float


@dataclass
class ConvergenceStudy(ShowsTable):
    """The runs of a study, the tolerances, and the verdict per quantity (`converged`, `changes`).

    Parameters
    ----------
    name : str
        The name of the study, shown in the reports of later meshes.
    structure_name : str
        The name of the structure that was studied.
    settings : MeshSettings
        The mesh settings that were studied: the preset's, with the overrides.
    tolerance : dict of str to float
        ``{quantity: relative tolerance}``.
    runs : list of ConvergenceRun, optional
        The runs, the preset's own mesh first and the finest last.
    """

    name: str
    structure_name: str
    settings: MeshSettings
    tolerance: dict[str, float]
    runs: list[ConvergenceRun] = field(default_factory=list)

    @property
    def reference(self) -> ConvergenceRun:
        """The finest run: the last one."""
        return self.runs[-1]

    def change(self, run: ConvergenceRun, quantity: str) -> float:
        """Relative change of a quantity on a run against the finest run.

        Parameters
        ----------
        run : ConvergenceRun
            The run.
        quantity : str
            The name of the quantity.

        Returns
        -------
        float
            The difference from the value on the finest run, divided by that value, without sign.
        """
        reference = self.reference.values[quantity]
        return abs(run.values[quantity] - reference) / max(abs(reference), 1e-300)

    @property
    def changes(self) -> dict[str, float]:
        """The change of each quantity: ``{quantity: relative change of the first run against the finest}``.

        The first run is the preset's own mesh.
        """
        return {q: self.change(self.runs[0], q) for q in self.reference.values}

    @property
    def converged(self) -> dict[str, bool]:
        """The verdict per quantity: ``{quantity: whether its change is within its tolerance}``."""
        return {q: change <= self.tolerance[q] for q, change in self.changes.items()}

    @property
    def passed(self) -> bool:
        """Whether every quantity has converged."""
        return all(self.converged.values())

    def state(self) -> str:
        """The convergence state the mesh report shows.

        Returns
        -------
        str
            "yes (name)" or "no (name: quantity moved ...)", with each quantity that moved, its change and its
            tolerance.
        """
        if self.passed:
            return f"yes ({self.name})"
        moved = ", ".join(
            f"{q} {self.changes[q]:.1e} > {self.tolerance[q]:.0e}" for q, ok in self.converged.items() if not ok
        )
        return f"no ({self.name}: {moved})"

    def table(self) -> str:
        """The study as text.

        Returns
        -------
        str
            A line per run with its elements, time and values, each value with its relative change against the
            finest run, and a last line with the tolerances and whether each quantity is within its own.
        """
        quantities = list(self.reference.values)
        lines = [
            f"Convergence study {self.name!r}: {self.structure_name}, preset {self.settings.name}: "
            f"{'CONVERGED' if self.passed else 'NOT CONVERGED'}",
            f"  {'run':<24} {'elements':>9} {'time (s)':>8}  " + "  ".join(f"{q:>22}" for q in quantities),
        ]
        for run in self.runs:
            cells = []
            for q in quantities:
                change = "" if run is self.reference else f" ({self.change(run, q):+.1e})".replace("+", "")
                cells.append(f"{run.values[q]:>12.7g}{change:>10}")
            lines.append(f"  {run.label:<24} {run.elements:>9,} {run.seconds:>8.0f}  " + "  ".join(cells))
        lines.append(
            "  tolerance: "
            + ", ".join(f"{q} {self.tolerance[q]:.0e} ({'ok' if ok else 'NO'})" for q, ok in self.converged.items())
        )
        return "\n".join(lines)


def scaled(settings: MeshSettings, factor: float, order: int | None = None) -> MeshSettings:
    """The settings with every target raised by `factor`, and optionally another element order.

    Parameters
    ----------
    settings : MeshSettings
        The settings to start from.
    factor : float
        Every target is multiplied by it: elements across, around and per wavelength, and the PML layers
        (rounded up).
    order : int, optional
        Another element order (the elements are curved to it too). Default: the order of `settings`.

    Returns
    -------
    MeshSettings
        The raised settings, named after `settings`, the factor and the order.
    """
    import math
    from dataclasses import replace

    raised = replace(
        settings,
        name=f"{settings.name} x{factor:g}" + (f", order {order}" if order else ""),
        across={group: value * factor for group, value in settings.across.items()},
        perimeter=settings.perimeter * factor,
        points_per_wavelength={p: value * factor for p, value in settings.points_per_wavelength.items()},
        pml_layers=math.ceil(settings.pml_layers * factor - 1e-9),
    )
    if order:
        raised = replace(raised, order=order)
    return raised


def settings_key(settings: MeshSettings) -> str:
    """What identifies mesh settings for the recorded state.

    Parameters
    ----------
    settings : MeshSettings
        The mesh settings.

    Returns
    -------
    str
        Every field except the preset's name (every target, the order and the mesher options), as text.
    """
    return json.dumps({**asdict(settings), "name": None}, sort_keys=True, default=repr)


def convergence(
    structure: Structure,
    quantity: Callable[[Model], Mapping[str, complex]],
    preset: str = "medium",
    tolerance: float | dict[str, float] = 1e-3,
    factors: Sequence[float] = (1.5, 2.0),
    orders: Sequence[int] | None = None,
    name: str | None = None,
    quiet: bool = False,
    **overrides: Any,
) -> ConvergenceStudy:
    """Refine `structure` from `preset` and record whether `quantity` has converged there.

    Parameters
    ----------
    structure : Structure
        The structure to study. It needs its geometry, since a study remeshes it.
    quantity : callable
        A function ``Model -> {name: number}``, e.g. the frequency of a mode and its g0. The real part of each
        number is kept.
    preset : {"smoke", "medium", "fine"}, default "medium"
        The mesh settings to study, as for `Structure.mesh`.
    tolerance : float or dict of str to float, default 1e-3
        Relative, one for every quantity or ``{name: tolerance}``.
    factors : sequence of float, default (1.5, 2.0)
        The refinements: every target times each factor (the preset itself is factor 1).
    orders : sequence of int, optional
        Element orders to add as refinements of their own, at the preset's targets, e.g. ``(3,)``.
    name : str, optional
        The study's name, shown in the reports of later meshes. Default: quantity name, preset, date.
    quiet : bool, default False
        No progress line, and the table of the study is not printed.
    **overrides
        Changes to the preset's settings, as for `Structure.mesh`.

    Returns
    -------
    ConvergenceStudy
        The runs and the verdict. The state is also recorded on the structure, for the reports of its later
        meshes with these settings.

    Raises
    ------
    ValueError
        If the structure has no geometry (a ``Model.from_mesh``), or if `tolerance` is a dict that misses a
        quantity.

    Examples
    --------
    >>> def frequencies(model):                       # any numbers computed from a Model
    ...     modes = mechanics.solve(model, near=5.1e9, quiet=True)
    ...     return {"f_m": modes.frequencies[0].real}
    >>> study = ps.convergence(structure, frequencies, preset="smoke", tolerance=1e-3)
    >>> print(study.table())                          # each refinement, its values and the change against the finest
    >>> structure.mesh("smoke").report.convergence    # "yes (<study name>)" once the study passed
    """
    from datetime import date

    if structure.geometry is None:
        raise ValueError("A convergence study remeshes the structure, so it needs its geometry (not Model.from_mesh).")
    base = structure.mesh_settings(preset, **overrides)  # graded if the structure is by default
    refinements = [(f"{preset} (the preset)", base)]
    refinements += [(f"{preset}, targets x{f:g}", scaled(base, f)) for f in factors]
    refinements += [(f"{preset}, order {o}", scaled(base, 1.0, order=o)) for o in (orders or ())]
    study = ConvergenceStudy(
        name or f"{getattr(quantity, '__name__', 'quantity')}, {preset}, {date.today().isoformat()}",
        structure.name,
        base,
        {},
    )
    with Status(quiet, indent="convergence: ") as status:
        for i, (label, settings) in enumerate(refinements):
            status(f"{label} ({i + 1} of {len(refinements)}): meshing")
            started = time.perf_counter()
            model = structure.mesh(settings=settings, quiet=True)
            status(f"{label} ({i + 1} of {len(refinements)}): computing")
            values = {key: float(np.real(value)) for key, value in dict(quantity(model)).items()}
            study.runs.append(ConvergenceRun(label, settings, model.mesh.ne, values, time.perf_counter() - started))
        quantities = list(study.reference.values)
        study.tolerance = dict(tolerance) if isinstance(tolerance, dict) else {q: float(tolerance) for q in quantities}
        missing = [q for q in quantities if q not in study.tolerance]
        if missing:
            raise ValueError(f"No tolerance for {missing}; give one for every quantity, or a single number.")
        record(structure, base, study.state())
        status.done(f"convergence {study.name}: {'converged' if study.passed else 'not converged'}")
    if not quiet:
        print(study.table())
    return study


def record(structure: Structure, settings: MeshSettings, state: str) -> None:
    """Keep a convergence state on the structure for these mesh settings.

    Parameters
    ----------
    structure : Structure
        The structure that was studied.
    settings : MeshSettings
        The mesh settings the state holds for (`settings_key`).
    state : str
        The state, as `ConvergenceStudy.state` gives it.
    """
    states = getattr(structure, "_convergence", None)
    if states is None:
        states = structure._convergence = {}
    states[settings_key(settings)] = state


def recorded(structure: Structure, settings: MeshSettings) -> str:
    """The convergence state recorded on the structure for these settings, or "unknown".

    Parameters
    ----------
    structure : Structure
        The structure.
    settings : MeshSettings
        The mesh settings (`settings_key`).

    Returns
    -------
    str
        The state as `ConvergenceStudy.state` gave it, or "unknown" when no study was recorded for these
        settings.
    """
    return getattr(structure, "_convergence", {}).get(settings_key(settings), "unknown")
