"""Mode and ModeSet: the eigenmodes of a Model (optics.solve, mechanics.solve), with their quality and mesh status."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import TYPE_CHECKING

import numpy as np

from ..linalg.eigen import RESIDUAL_LIMIT
from ..messages import ShowsTable, mesh_status_line
from ..units import FREQUENCY_UNITS, frequency_unit, quality_factor

if TYPE_CHECKING:
    from collections.abc import Callable, Iterable, Iterator, Sequence
    from pathlib import Path
    from typing import Any

    from matplotlib.figure import Figure
    from ngsolve import CoefficientFunction, GridFunction
    from numpy.typing import NDArray

    from ..mesh.report import MeshReport
    from ..model import Model
    from ..physics.mechanics.release import Release
    from ..typehints import Physics, SymmetryClass, Window


@dataclass
class Mode:
    """One eigenmode.

    Parameters
    ----------
    physics : {"optics", "mechanics"}
        The physics the mode belongs to.
    number : int
        Its place in the ModeSet it was solved in, sorted by frequency (kept by ``ModeSet.select``).
    frequency : complex
        Complex frequency in Hz.
    residual : float
        ``|A x - λ M x| / |A x|``.
    symmetry : dict of str to str
        The symmetry class it belongs to, e.g. ``{"y": "pec", "z": "pmc"}``.
    field : ngsolve.GridFunction
        The electric field (optics), or the components u_x, u_y, u_z (mechanics).
    pml_share : float
        Share of the mode's energy in the PML regions; near 1 for a PML mode.
    normalization : str
        How the field is scaled (see solve/eigen/modes.py).
    diagnostics : dict, default {}
        Values of the structure's selectors, filled in by ``ModeSet.select``.
    potential : ngsolve.GridFunction, optional
        Mechanics in a piezoelectric crystal: the electric potential of the mode, in volts for the displacement as
        normalized (µm), on every region of the mesh. Set by a coupled solve (``mechanics.solve(...,
        piezoelectric=...)``) or by ``piezo.potentials``; None otherwise.
    permittivities : dict, optional
        Optics with ``dispersive=True``: ``{region: (ε, ω ∂ε/∂ω)}`` at the mode's own frequency, of the regions whose ε
        follows it. ``model.for_mode(mode)`` is the model with them, which g0, the mode volume and the heating use.
        None: ε is that of the model's materials.
    """

    physics: Physics
    number: int
    frequency: complex
    residual: float
    symmetry: dict[str, str]
    field: GridFunction
    pml_share: float
    normalization: str
    diagnostics: dict[str, Any] = field(default_factory=dict)
    potential: GridFunction | None = None
    permittivities: dict[str, tuple[complex, complex]] | None = None

    @property
    def Q(self) -> float:
        """Quality factor ``Q = Re f / (2 |Im f|)`` of the complex frequency; inf for a real frequency."""
        return float(quality_factor(self.frequency))

    @property
    def converged(self) -> bool:
        """Whether the residual is below the eigensolver's ``RESIDUAL_LIMIT`` (linalg/eigen.py)."""
        return self.residual < RESIDUAL_LIMIT

    @property
    def symmetry_label(self) -> str:
        """The symmetry class as a short label, e.g. "y pec, z pmc"."""
        from ..model import symmetry_label

        return symmetry_label(self.symmetry)

    def vector(self) -> CoefficientFunction:
        """The field as one vector-valued coefficient function.

        Returns
        -------
        ngsolve.CoefficientFunction
            E (optics) or u (mechanics), with three components.
        """
        if self.physics == "optics":
            return self.field
        from ngsolve import CF

        return CF(tuple(self.field.components))


class ModeSet(ShowsTable):
    """The modes of one solve, sorted by frequency.

    It works like a list: ``modes[0]`` is the lowest mode, ``len(modes)`` the number of modes, and
    ``for mode in modes`` goes through them. ``modes.table()`` shows them as text; ``modes.select(...)`` gives the
    modes that pass the criteria given, as a new ModeSet.

    Parameters
    ----------
    physics : {"optics", "mechanics"}
        The physics that was solved.
    modes : iterable of Mode
        The modes, in the order they are kept in: the solvers give them sorted by frequency.
    dropped : iterable of dict, default ()
        The modes removed by a filter (outside the window, Q too low), each with the reason.
    runs : iterable of dict, default ()
        One entry per symmetry class solved: its label, the number of unknowns, the modes found, the seconds.
    mesh_report : MeshReport, optional
        The mesh report of the model they were solved on; its status line heads the table and the plots.
    order : int, optional
        The element order of the solve.
    model : Model, optional
        The Model they were solved on. Without it the fields cannot be plotted, and `select` has no selectors.
    parameters : dict, optional
        How they were solved: near or window, n_modes, symmetry, order, ...
    prestress : Release or sequence of 6 float, optional
        The static stress mechanical modes were solved with (``mechanics.solve``), or None. Each such mode has its
        dissipation dilution factor D_Q in ``mode.diagnostics["dilution"]`` (a column of the table):
        Q = D_Q · Q_int.
    """

    def __init__(
        self,
        physics: Physics,
        modes: Iterable[Mode],
        dropped: Iterable[dict[str, Any]] = (),
        runs: Iterable[dict[str, Any]] = (),
        mesh_report: MeshReport | None = None,
        order: int | None = None,
        model: Model | None = None,
        parameters: dict[str, Any] | None = None,
        prestress: Release | Sequence[float] | None = None,
    ) -> None:
        self.physics = physics
        self.modes = list(modes)
        self.dropped = list(dropped)
        self.runs = list(runs)
        self.mesh_report = mesh_report
        self.order = order
        self.model = model
        self.parameters = parameters or {}  # how they were solved: near or window, n_modes, symmetry, order, ...
        self.prestress = prestress  # mechanics: the static stress they were solved with (mechanics.solve), or None

    def __len__(self) -> int:
        return len(self.modes)

    def __iter__(self) -> Iterator[Mode]:
        return iter(self.modes)

    def __getitem__(self, index: int | slice) -> Mode | ModeSet:
        if isinstance(index, slice):
            return self._with(self.modes[index])
        return self.modes[index]

    def _with(self, modes: Iterable[Mode]) -> ModeSet:
        return ModeSet(
            self.physics,
            modes,
            self.dropped,
            self.runs,
            self.mesh_report,
            self.order,
            self.model,
            self.parameters,
            self.prestress,
        )

    @property
    def frequencies(self) -> NDArray[np.complexfloating]:
        """The complex frequencies of the modes, in Hz, as an array."""
        return np.array([m.frequency for m in self.modes], dtype=complex)

    @property
    def quality_factors(self) -> NDArray[np.floating]:
        """The quality factors of the modes, as an array."""
        return np.array([m.Q for m in self.modes])

    @property
    def residuals(self) -> NDArray[np.floating]:
        """The residuals of the modes, as an array."""
        return np.array([m.residual for m in self.modes])

    def highest_q(self) -> ModeSet:
        """The mode with the highest Q.

        Returns
        -------
        ModeSet
            A ModeSet of that one mode.
        """
        best = int(np.argmax(self.quality_factors))
        return self[best : best + 1]

    def select(
        self,
        converged: bool = True,
        q_min: float | None = None,
        window: Window | None = None,
        pml_share_max: float | None = None,
        symmetry: SymmetryClass | None = None,
        **selectors: Any,
    ) -> ModeSet:
        """The modes that pass every criterion given.

        Parameters
        ----------
        converged : bool, default True
            Only converged modes.
        q_min : float, optional
            Q at least this.
        window : (float, float), optional
            (f_low, f_high) in Hz.
        pml_share_max : float, optional
            At most this share of the energy in the PML.
        symmetry : dict of str to str, optional
            A symmetry class, e.g. ``{"y": "pec", "z": "pmc"}``.
        **selectors
            The structure's own selectors (``Structure.selectors``), each a value to match, a range (low, high), or
            a function of the value returning True or False.

        Returns
        -------
        ModeSet
            The modes that pass, with their numbers as they were.

        Raises
        ------
        ValueError
            If a selector is given that the structure does not offer.
        """
        unknown = sorted(set(selectors) - set(self._selectors()))
        if unknown:
            raise ValueError(
                f"Unknown selector(s) {unknown}. This structure offers: {sorted(self._selectors()) or 'none'}."
            )
        kept = []
        for mode in self.modes:
            if converged and not mode.converged:
                continue
            if q_min is not None and mode.Q < q_min:
                continue
            if window is not None and not window[0] <= mode.frequency.real <= window[1]:
                continue
            if pml_share_max is not None and mode.pml_share > pml_share_max:
                continue
            if symmetry is not None and mode.symmetry != symmetry:
                continue
            if all(_matches(self._diagnostic(mode, name), wanted) for name, wanted in selectors.items()):
                kept.append(mode)
        return self._with(kept)

    def _selectors(self) -> dict[str, Callable[[Model, Mode], Any]]:
        return {} if self.model is None else self.model.structure.selectors

    def _diagnostic(self, mode: Mode, name: str) -> Any:
        if name not in mode.diagnostics:
            mode.diagnostics[name] = self._selectors()[name](self.model.for_mode(mode), mode)
        return mode.diagnostics[name]

    # ------------------------------------------------------------------------------------------ showing
    def unit(self) -> str:
        """The unit the frequencies are shown in.

        Returns
        -------
        str
            "THz" for optics; for mechanics "GHz", or "MHz" if every frequency is below 1 GHz.
        """
        return frequency_unit(self.frequencies, self.physics)

    def table(self) -> str:
        """The modes as text, with the mesh status above them.

        Returns
        -------
        str
            The mesh status line, a header, and a line per mode: its number, frequency, Q, residual, whether it
            converged, its share in the PML, its diagnostics and its symmetry class. A last line counts the dropped
            modes, with the reasons.
        """
        scale = FREQUENCY_UNITS[self.unit()]
        extra = sorted({name for mode in self.modes for name in mode.diagnostics})
        lines = [
            mesh_status_line(self.mesh_report),
            f"{self.physics} modes, element order {self.order}: {len(self.modes)} modes"
            + (f", {len(self.dropped)} dropped" if self.dropped else "")
            + (", ε at each mode's own frequency" if self.parameters.get("dispersive") else ""),
            f"  {'#':>3} {'f (' + self.unit() + ')':>12} {'Q':>10} {'residual':>9} {'conv.':>5} {'in PML':>7}  "
            + "".join(f"{name:>16}  " for name in extra)
            + "symmetry",
        ]
        for mode in self.modes:
            values = "".join(f"{_short(mode.diagnostics.get(name)):>16}  " for name in extra)
            lines.append(
                f"  {mode.number:>3} {mode.frequency.real / scale:>12.6g} {mode.Q:>10.4g} {mode.residual:>9.1e} "
                f"{'yes' if mode.converged else 'NO':>5} {mode.pml_share:>7.1%}  {values}{mode.symmetry_label}"
            )
        if self.dropped:
            reasons = sorted({d["reason"] for d in self.dropped})
            lines.append(f"  ({len(self.dropped)} modes dropped: {', '.join(reasons)})")
        return "\n".join(lines)

    def plot(
        self,
        which: int | Sequence[int] | None = None,
        quantity: str | None = None,
        planes: Sequence[tuple[str, float]] | None = None,
        unfold: bool = True,
        points: int = 400,
        outlines: bool = True,
        crop: float | None = 0.01,
        deform: float = 0.25,
        scale_bar: bool = True,
    ) -> Figure:
        """Cuts through the fields: one panel per mode and plane.

        The full structure is shown (mirrored with each mode's symmetry class) unless `unfold` is False, zoomed to
        where the field is above `crop` of its largest value. Mechanical cuts are drawn deformed (not with
        ``deform=0``).

        Parameters
        ----------
        which : int or sequence of int, optional
            ``modes[i]`` for i in `which`. Default: all.
        quantity : str, optional
            ``"|E|"`` (default), ``"Ex"``, ``"Ey"``, ``"Ez"`` for optics; ``"|u|"`` (default), ``"ux"``, ``"uy"``,
            ``"uz"`` for mechanics.
        planes : list of (str, float), optional
            The planes of the cuts, each (axis, value in µm). Default: as `phofo_sim.plotting.plot_modes`.
        unfold : bool, default True
            Show the full structure, mirrored with each mode's symmetry class.
        points : int, default 400
            Resolution of the cuts.
        outlines : bool, default True
            Draw the material boundaries and where the PML starts.
        crop : float or None, default 0.01
            Zoom each mode to where the field is above this fraction of its largest value. None or 0: the whole
            cut.
        deform : float, default 0.25
            Mechanics: how far the cuts are drawn displaced. 0: no deformation.
        scale_bar : bool, default True
            A scale bar in each panel.

        Returns
        -------
        matplotlib.figure.Figure
            The figure.

        See Also
        --------
        phofo_sim.plotting.plot_modes : The same figure, with every argument in detail.
        phofo_sim.plotting.field_cut : The data of one cut.
        """
        from ..plotting.modes import plot_modes

        return plot_modes(self, which, quantity, planes, unfold, points, outlines, crop, deform, scale_bar)

    def animate(
        self,
        path: str | Path,
        which: int | Sequence[int] = 0,
        quantity: str | None = None,
        planes: Sequence[tuple[str, float]] | None = None,
        unfold: bool = True,
        points: int = 400,
        outlines: bool = True,
        crop: float | None = 0.01,
        deform: float = 0.25,
        scale_bar: bool = True,
        frames: int = 24,
        fps: float = 12,
        dpi: float = 100,
    ) -> Path:
        """A mode going through one cycle in the cuts of `plot`, as a GIF that repeats.

        Mechanical cuts move; an optical component (``quantity="Ey"``; ``|E|`` does not change) fades and turns.
        ``IPython.display.Image(filename=path)`` shows the GIF in a notebook.

        Parameters
        ----------
        path : str or Path
            Where to write it, ending in .gif.
        which : int or sequence of int, default 0
            ``modes[which]``.
        quantity : str, optional
            As for `plot`; for an optical mode a component, ``"Ex"``, ``"Ey"`` or ``"Ez"``.
        planes : list of (str, float), optional
            As for `plot`.
        unfold : bool, default True
            As for `plot`.
        points : int, default 400
            As for `plot`.
        outlines : bool, default True
            As for `plot`.
        crop : float or None, default 0.01
            As for `plot`.
        deform : float, default 0.25
            As for `plot`.
        scale_bar : bool, default True
            As for `plot`.
        frames : int, default 24
            The number of pictures in the cycle.
        fps : float, default 12
            Pictures per second.
        dpi : float, default 100
            Pixels per inch of the figure.

        Returns
        -------
        pathlib.Path
            The path of the GIF.

        See Also
        --------
        phofo_sim.plotting.animate_modes : The same animation, with every argument in detail.
        phofo_sim.view3d.animate : The animation in 3D.
        """
        from ..plotting.modes import animate_modes

        return animate_modes(
            self, path, which, quantity, planes, unfold, points, outlines, crop, deform, scale_bar, frames, fps, dpi
        )


def _matches(value: Any, wanted: Any) -> bool:
    if callable(wanted):
        return bool(wanted(value))
    if isinstance(wanted, tuple) and len(wanted) == 2:
        return wanted[0] <= value <= wanted[1]
    return value == wanted


def _short(value: Any) -> str:
    if value is None:
        return "-"
    if isinstance(value, float):
        return f"{value:.3g}"
    return str(value)
