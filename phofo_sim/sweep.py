"""Parameter sweeps: build a structure for each combination of parameter values, mesh it, compute named numbers on
it, and keep them in a table that plots directly.

::

    def build(pad_width, pad_length):                 # parameters -> Structure
        mirror = design.right.__class__(pad_width, pad_length, design.right.arm_width, design.right.arm_length)
        return snowflake.unit_cell(design.replace(right=mirror), "mirror")

    def measure(model):                               # a Model -> {name: number}, as for ps.convergence
        bands = bloch.solve(model, k=bloch.path("Γ", "X", n=8), physics="mechanics",
                            symmetry={"y": "symmetric", "z": "symmetric"}, window=(9e9, 11.2e9),
                            measures={"strip": snowflake.strip_share(design)}, quiet=True)
        top, bottom = bands.guided_range("strip")
        return {"guided_top": top, "guided_bottom": bottom, "crossings": len(bands.crossings(10.2e9, "strip"))}

    study = ps.sweep(build, {"pad_width": [0.17, 0.18, 0.19], "pad_length": [0.10, 0.12]}, measure, preset="smoke")
    print(study.table())
    study.plot("pad_width", ["guided_top", "guided_bottom"], by="pad_length")
    study.save("results/pad_sweep")                   # a folder: sweep.json and sweep.csv
    study = ps.load_sweep("results/pad_sweep")

Each point meshes its own structure (with the mesh report of ``Structure.mesh``), so the
mesh follows the geometry: a narrower web is refined without asking. A point that fails (a geometry that does not
fit, a solve that does not converge) is kept with NaN values and its error, and the sweep goes on. The mesh status
of every point is kept beside its numbers, so a table says on what mesh each number was computed.

Lengths in µm, frequencies in Hz.
"""

from __future__ import annotations

import csv
import itertools
import json
import time
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np

from .messages import ShowsTable, Status, clock, time_left

if TYPE_CHECKING:
    from collections.abc import Callable, Iterable, Mapping
    from typing import Any

    from matplotlib.axes import Axes

    from .model import Model, Structure


@dataclass
class SweepPoint:
    """One point of a sweep: its parameters, and what was computed there.

    Parameters
    ----------
    parameters : dict of str to float
        The value of each parameter at this point.
    values : dict of str to float
        The numbers computed there, ``{name: number}``.
    elements : int, default 0
        The element count of its mesh.
    mesh : str, default ""
        The mesh status.
    seconds : float, default 0.0
        The time the point took, in s.
    error : str, default ""
        The error, if the point failed.
    """

    parameters: dict[str, float]
    values: dict[str, float]
    elements: int = 0
    mesh: str = ""
    seconds: float = 0.0
    error: str = ""


@dataclass
class SweepStudy(ShowsTable):
    """The points of a sweep, in the order they were computed (the grid, last parameter fastest).

    Parameters
    ----------
    name : str
        The name of the sweep, for its table and plots.
    grid : dict of str to list of float
        The values of each parameter, ``{parameter: [values]}``.
    preset : str
        The mesh preset of every point.
    points : list of SweepPoint
        The points computed so far.
    """

    name: str
    grid: dict[str, list[float]]
    preset: str
    points: list[SweepPoint] = field(default_factory=list)

    @property
    def parameters(self) -> list[str]:
        """The names of the parameters, in the order of the grid."""
        return list(self.grid)

    @property
    def quantities(self) -> list[str]:
        """The names of the computed numbers, in the order the first successful point gave them."""
        names = []
        for point in self.points:
            names += [name for name in point.values if name not in names]
        return names

    def column(self, name: str) -> np.ndarray:
        """A parameter or a quantity at every point, as an array.

        Parameters
        ----------
        name : str
            The name of a parameter or of a quantity.

        Returns
        -------
        ndarray
            One value for each point, in the order of the points; NaN where a point failed.
        """
        if name in self.grid:
            return np.array([point.parameters[name] for point in self.points])
        return np.array([point.values.get(name, np.nan) for point in self.points], dtype=float)

    def values(self, name: str) -> np.ndarray:
        """A quantity on the grid.

        Parameters
        ----------
        name : str
            The name of a quantity or of a parameter.

        Returns
        -------
        ndarray
            An array of shape (len(values of the first parameter), ...).
        """
        return self.column(name).reshape([len(v) for v in self.grid.values()])

    def failed(self) -> list[SweepPoint]:
        """The points that failed.

        Returns
        -------
        list of SweepPoint
            The points that have an error.
        """
        return [point for point in self.points if point.error]

    def table(self) -> str:
        """The sweep as text: one line per point.

        Returns
        -------
        str
            The table: for each point its parameters, its quantities, the element count, the time (s) and the mesh
            status, or the error of a point that failed.
        """
        quantities = self.quantities
        lines = [f"Sweep {self.name!r}, preset {self.preset}: {len(self.points)} points, {len(self.failed())} failed"]
        header = [f"{p:>12}" for p in self.parameters] + [f"{q:>14}" for q in quantities]
        lines.append("  " + " ".join(header) + f" {'elements':>9} {'time (s)':>8}  mesh")
        for point in self.points:
            cells = [f"{point.parameters[p]:>12.6g}" for p in self.parameters]
            cells += [f"{point.values.get(q, np.nan):>14.7g}" for q in quantities]
            status = point.error or point.mesh
            lines.append("  " + " ".join(cells) + f" {point.elements:>9,} {point.seconds:>8.0f}  {status}")
        return "\n".join(lines)

    def plot(
        self,
        x: str,
        y: str | Iterable[str],
        by: str | None = None,
        ax: Axes | None = None,
        scale: float | None = None,
        marker: str = "o",
        **style: Any,
    ) -> Axes:
        """Quantities against a parameter, with one line per value of the other parameters.

        Parameters
        ----------
        x : str
            The parameter along the horizontal axis.
        y : str or list of str
            The quantity to plot: a name, or a list of names.
        by : str, optional
            The parameter that gets one line per value. Any other parameter of the grid gets its lines too.
        ax : matplotlib.axes.Axes, optional
            The axes to draw in. Default: a new figure.
        scale : float, optional
            Divide the values by this (1e9 for GHz).
        marker : str, default "o"
            The marker of the points.
        **style
            For matplotlib's ``plot``.

        Returns
        -------
        matplotlib.axes.Axes
            The axes.
        """
        import matplotlib.pyplot as plt

        if ax is None:
            _, ax = plt.subplots(figsize=(5, 3.5))
        ys = [y] if isinstance(y, str) else list(y)
        others = [p for p in self.parameters if p != x]
        groups = {}
        for point in self.points:
            key = tuple(point.parameters[p] for p in others)
            groups.setdefault(key, []).append(point)
        for key, points in groups.items():
            points = sorted(points, key=lambda p: p.parameters[x])
            xs = np.array([p.parameters[x] for p in points])
            label_parts = [f"{p} = {v:g}" for p, v in zip(others, key)]
            for name in ys:
                values = np.array([p.values.get(name, np.nan) for p in points], dtype=float) / (scale or 1)
                label = ", ".join(([name] if len(ys) > 1 else []) + label_parts) or name
                ax.plot(xs, values, marker=marker, label=label, **style)
        ax.set_xlabel(x)
        ax.set_ylabel(ys[0] if len(ys) == 1 else ", ".join(ys))
        if len(groups) > 1 or len(ys) > 1:
            ax.legend(fontsize="small")
        ax.set_title(f"{self.name} ({self.preset})", fontsize="small")
        return ax

    # ------------------------------------------------------------------------------------------- saving
    def save(self, path: str | Path) -> Path:
        """Save the sweep as a folder with sweep.json (everything) and sweep.csv (the table, for a spreadsheet).

        Parameters
        ----------
        path : str or Path
            The folder; it is made if it is not there.

        Returns
        -------
        Path
            The folder.
        """
        path = Path(path)
        path.mkdir(parents=True, exist_ok=True)
        record = {
            "name": self.name,
            "grid": {k: list(map(_plain, v)) for k, v in self.grid.items()},
            "preset": self.preset,
            "points": [
                {
                    **asdict(p),
                    "parameters": {k: _plain(v) for k, v in p.parameters.items()},
                    "values": {k: _plain(v) for k, v in p.values.items()},
                }
                for p in self.points
            ],
        }
        (path / "sweep.json").write_text(json.dumps(record, indent=1), encoding="utf-8")
        with (path / "sweep.csv").open("w", newline="", encoding="utf-8") as handle:
            writer = csv.writer(handle)
            writer.writerow([*self.parameters, *self.quantities, "elements", "seconds", "mesh", "error"])
            for p in self.points:
                writer.writerow(
                    [p.parameters[k] for k in self.parameters]
                    + [p.values.get(q, "") for q in self.quantities]
                    + [p.elements, round(p.seconds, 1), p.mesh, p.error]
                )
        return path


def load_sweep(path: str | Path) -> SweepStudy:
    """A SweepStudy saved with `SweepStudy.save`.

    Parameters
    ----------
    path : str or Path
        The folder it was saved in.

    Returns
    -------
    SweepStudy
        The sweep, with its points.
    """
    record = json.loads((Path(path) / "sweep.json").read_text(encoding="utf-8"))
    study = SweepStudy(record["name"], record["grid"], record["preset"])
    for p in record["points"]:
        p["values"] = {k: (np.nan if v is None else v) for k, v in p["values"].items()}  # JSON has no NaN
        study.points.append(SweepPoint(**p))
    return study


def sweep(
    build: Callable[..., Structure],
    grid: Mapping[str, Iterable[float]],
    measure: Callable[[Model], Mapping[str, float]],
    preset: str = "smoke",
    name: str = "sweep",
    quiet: bool = False,
) -> SweepStudy:
    """Build, mesh and measure a structure at every combination of the parameter values.

    Parameters
    ----------
    build : callable
        The structure of a point: ``function(**parameters) -> Structure``.
    grid : dict of str to list of float
        The values of each parameter, ``{parameter: [values]}``: every combination is computed (the last parameter
        changes fastest).
    measure : callable
        The numbers to keep at each point: ``function(Model) -> {name: number}``.
    preset : str, default "smoke"
        The mesh preset of every point.
    name : str, default "sweep"
        The name of the sweep, for its table and plots.
    quiet : bool, default False
        No progress line.

    Returns
    -------
    SweepStudy
        The points, each with its numbers and mesh status; a point that failed has NaN values and its error.
    """
    grid = {key: list(values) for key, values in grid.items()}
    combinations = list(itertools.product(*grid.values()))
    study = SweepStudy(name, grid, preset)
    with Status(quiet, indent=f"sweep {name!r}: ") as status:
        started = time.perf_counter()
        for number, combination in enumerate(combinations, start=1):
            parameters = dict(zip(grid, combination))
            status.prefix = f"point {number}/{len(combinations)}{time_left(started, number - 1, len(combinations))}; "
            status(", ".join(f"{k} = {v:g}" for k, v in parameters.items()))
            point_started = time.perf_counter()
            point = SweepPoint(parameters, {})
            try:
                model = build(**parameters).mesh(preset, quiet=True)
                point.elements, point.mesh = model.mesh.ne, model.report.status_line()
                point.values = {key: _number(value) for key, value in dict(measure(model)).items()}
            except Exception as error:  # a point that fails is kept, with its error, and the sweep goes on
                point.error = f"{type(error).__name__}: {error}"
            point.seconds = time.perf_counter() - point_started
            study.points.append(point)
        names = study.quantities
        for point in study.points:  # every point has every quantity (NaN where it failed)
            point.values = {name: point.values.get(name, np.nan) for name in names}
        status.done(
            f"sweep {name!r}: {len(combinations)} points in {clock(time.perf_counter() - started)}"
            f"{f', {len(study.failed())} failed' if study.failed() else ''}"
        )
    return study


def _number(value: complex | None) -> float:
    """A measured value as a float (NaN for None), so that tables and plots take it."""
    if value is None:
        return np.nan
    return float(np.real(value))


def _plain(value: Any) -> Any:
    """A value as JSON writes it (NaN as null)."""
    if isinstance(value, (np.floating, np.integer)):
        value = value.item()
    if isinstance(value, float) and not np.isfinite(value):
        return None
    return value


__all__ = ["SweepPoint", "SweepStudy", "load_sweep", "sweep"]
