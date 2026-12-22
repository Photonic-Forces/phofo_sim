"""Result objects that show themselves: tables, plots, and the mesh status that comes with every number.

.. For readers of the code; the site lists these itself.

    Bands
        The bands of a periodic cell, per symmetry class (from ``bloch.solve``).
    band_gaps
        The gaps of a table of band frequencies (also for bands from elsewhere, such as another program).
    line_up
        The modes of a window that does not start at 0, lined up into bands from wavevector to wavevector.

Every table starts with the mesh status line, so a frequency is never shown
without the state of the mesh it came from. ModeSet (modes.py) and CouplingTable (coupling.py) do the same for
cavity modes and g0.

Frequencies in Hz, wavevectors in µm⁻¹.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import TYPE_CHECKING

import numpy as np

from ..messages import ShowsTable, mesh_status_line
from ..plotting.style import LEGEND_SIZE, inward_ticks, mesh_status
from ..units import FREQUENCY_UNITS, optical_frequency

if TYPE_CHECKING:
    from collections.abc import Sequence
    from typing import Any

    from matplotlib.axes import Axes
    from numpy.typing import ArrayLike, NDArray

    from ..mesh.report import MeshReport
    from ..model import Model
    from ..typehints import Physics, SymmetryClass


def band_gaps(
    table: ArrayLike,
    upper: float = np.inf,
    min_width: float = 0.0,
    lower: float | None = None,
    limit: ArrayLike | None = None,
) -> list[tuple[float, float]]:
    """Frequency ranges where no band is, at any k, below `upper`.

    A band passes through every frequency between its values at neighbouring wavevectors, so a gap is what no band
    reaches there, not only what no mode was found at.

    Parameters
    ----------
    table : array_like of float, shape (number of k, number of bands)
        The frequencies of the bands at each wavevector (NaN for none).
    upper : float, default inf
        The top of the window that was searched: a gap is cut off there.
    min_width : float, default 0.0
        A gap is wider than this.
    lower : float, optional
        The bottom of the window. Default (None): each column is one band (the j-th lowest mode at every k, as from
        a window that starts below every band, or columns of several symmetry classes side by side); NaN is above
        the window, so a band that is NaN at the next wavevector passes through everything above its last value.
        With a frequency: the window starts there and bands enter and leave through its bottom too: the modes of
        each wavevector are lined up with those of the next (`line_up`).
    limit : float or array_like of float, optional
        Per wavevector, the frequency above which modes were left out (the light line for guided optical modes).
        Default: `upper`.

    Returns
    -------
    list of (float, float)
        The gaps as (f_low, f_high), in the unit of `table`, from low to high.
    """
    table = np.asarray(table, dtype=float)
    limit = np.broadcast_to(np.asarray(upper if limit is None else limit, dtype=float), (len(table),))
    if lower is None:
        bands, below = table, np.zeros(table.shape, dtype=bool)
    else:
        bands, below = line_up(table, lower, limit)
    spans = sorted(_spans(bands, below, lower, limit))
    if not spans:
        return []
    gaps, top = [], spans[0][1]
    for low, high in spans[1:]:
        if low > top + min_width and top < upper:
            gaps.append((float(top), float(min(low, upper))))
        top = max(top, high)
    return gaps


def line_up(table: ArrayLike, lower: float, limit: ArrayLike) -> tuple[NDArray[np.floating], NDArray[np.bool_]]:
    """The modes of a window at each wavevector, lined up into bands.

    The modes at a wavevector are the bands numbered lo to hi, sorted (the n-th lowest mode is a continuous function
    of k); between wavevectors, bands enter and leave the window only through its edges. Of the ways to line up the
    sorted modes of neighbouring wavevectors (shifted by a number of bands that came in or went out at the bottom)
    the one in which the modes move least is taken, a mode that comes in or goes out moving to the edge it passes.
    With few wavevectors, bands that move more between two of them than they lie apart can be lined up wrongly.

    Parameters
    ----------
    table : array_like of float, shape (number of k, number of modes)
        The frequencies of the modes at each wavevector (NaN for none).
    lower : float
        The bottom of the window.
    limit : float or array_like of float
        The top of the window: one frequency, or one per wavevector.

    Returns
    -------
    bands : ndarray of float, shape (number of k, number of bands)
        The frequencies, a column per band, NaN where the band is outside the window.
    below : ndarray of bool, shape (number of k, number of bands)
        True where the band is below the window.
    """
    rows = [np.sort(row[np.isfinite(row)]) for row in np.asarray(table, dtype=float)]
    limit = np.broadcast_to(np.asarray(limit, dtype=float), (len(rows),))
    starts = [0]
    for i in range(len(rows) - 1):
        starts.append(starts[-1] - _shift(rows[i], rows[i + 1], lower, max(limit[i], limit[i + 1])))
    first = min(starts)
    width = max([s - first + len(row) for s, row in zip(starts, rows)] + [0])
    bands, below = np.full((len(rows), width), np.nan), np.zeros((len(rows), width), dtype=bool)
    for i, (s, row) in enumerate(zip(starts, rows)):
        bands[i, s - first : s - first + len(row)] = row
        below[i, : s - first] = True
    return bands, below


def _shift(a: NDArray[np.floating], b: NDArray[np.floating], lower: float | None, top: float) -> int:
    """How many bands more lie below the window at the next wavevector (modes b, sorted) than at this one (a): the
    shift d that lines up a[i] with b[i + d] with the least movement, the unmatched modes moving to the window's
    edge (`lower` or `top`). The smallest shift wins a tie."""
    best, least = 0, np.inf
    for d in sorted(range(-len(a), len(b) + 1), key=abs):
        lo, hi = max(0, -d), min(len(a), len(b) - d)  # a[lo:hi] meet b[lo + d:hi + d]
        bottom = np.concatenate([a[:lo], b[: lo + d]])
        if len(bottom) and lower is None:
            continue
        movement = (
            np.abs(a[lo:hi] - b[lo + d : hi + d]).sum()
            + (bottom - lower).sum()
            + (top - a[hi:]).sum()
            + (top - b[hi + d :]).sum()
        )
        if movement < least:
            best, least = d, movement
    return best


def _spans(
    bands: NDArray[np.floating], below: NDArray[np.bool_], lower: float | None, limit: NDArray[np.floating]
) -> list[tuple[float, float]]:
    """The frequency ranges the bands surely pass through: between their values at neighbouring wavevectors, and
    from a value to the window's edge where a band comes in or goes out: to `lower`, or up to the lower of the two
    wavevectors' `limit` (a band that crosses a light line that falls between them may do so below its value)."""
    spans = [(f, f) for f in bands[np.isfinite(bands)]]
    for i in range(len(bands) - 1):
        top = min(limit[i], limit[i + 1])
        for f0, f1, b0, b1 in zip(bands[i], bands[i + 1], below[i], below[i + 1]):
            if np.isfinite(f0) and np.isfinite(f1):
                spans.append((min(f0, f1), max(f0, f1)))
            elif np.isfinite(f0) or np.isfinite(f1):
                f, out = (f0, b1) if np.isfinite(f0) else (f1, b0)
                spans.append((lower, f) if out else (f, max(f, top)))
            elif b0 != b1:  # from below the window to above it
                spans.append((lower, top))
    return spans


@dataclass
class Bands(ShowsTable):
    """Bands of one physics, for one or more symmetry classes.

    Once made, `k` and `distance` are arrays, `lattice` is a list of 3-vectors and `window` a tuple.

    Parameters
    ----------
    physics : {"optics", "mechanics"}
        The physics that was solved.
    k : array_like of float, shape (N, 3)
        The wavevectors, one 3-vector per row (µm⁻¹).
    distance : array_like of float, shape (N,)
        The position of each wavevector along the path (µm⁻¹).
    ticks : list of float
        The positions along the path of the zone points (Γ, X, M, K).
    tick_labels : list of str
        The names of those zone points.
    lattice : list of array_like of float, or float
        The lattice vectors of the cell (µm), or its period along x.
    window : (float, float)
        (f_low, f_high) in Hz: every mode in it was found.
    mesh_report : MeshReport, optional
        The MeshReport of the cell.
    classes : dict, default {}
        ``{label: {"symmetry": ..., "frequencies": [array per k], "residuals": [...], ...}}``, as `add_class`
        fills it.
    model : Model, optional
        The Model they were solved on.
    parameters : dict, default {}
        How they were solved (order, n_modes, solver options).
    """

    physics: Physics
    k: np.ndarray
    distance: np.ndarray
    ticks: list[float]
    tick_labels: list[str]
    lattice: list
    window: tuple[float, float]
    mesh_report: MeshReport | None = None
    classes: dict[str, dict[str, Any]] = field(default_factory=dict)
    model: Model | None = field(default=None, repr=False)
    parameters: dict[str, Any] = field(default_factory=dict)

    def __post_init__(self) -> None:
        from ..solve.eigen.brillouin_zone import as_lattice

        self.lattice = as_lattice(self.lattice)
        self.k = np.asarray(self.k, dtype=float)
        self.distance = np.asarray(self.distance, dtype=float)
        self.window = tuple(self.window)

    @property
    def period(self) -> float:
        """The length of the first lattice vector (µm): the period of a nanobeam cell."""
        return float(np.linalg.norm(self.lattice[0]))

    def add_class(
        self,
        label: str,
        symmetry: SymmetryClass,
        frequencies: Sequence[np.ndarray],
        residuals: Sequence[np.ndarray],
        **info: Any,
    ) -> None:
        """Add the modes of one symmetry class.

        Parameters
        ----------
        label : str
            The name of the class, by which the other methods find it.
        symmetry : dict of str to str
            The symmetry class, e.g. ``{"y": "pec", "z": "pmc"}``.
        frequencies : list of ndarray
            The frequencies (Hz) of the modes at each wavevector: one array per wavevector.
        residuals : list of ndarray
            The residuals of those modes: one array per wavevector.
        **info
            Anything else to keep with the class. ``bloch.solve`` gives ``unknowns``, ``seconds`` and, when it was
            given measures, ``measures``: ``{name: [array per wavevector]}``, which `measured` reads.
        """
        self.classes[label] = {"symmetry": symmetry, "frequencies": frequencies, "residuals": residuals, **info}

    # --------------------------------------------------------------------------------------------- reading
    @property
    def labels(self) -> list[str]:
        """The labels of the symmetry classes, in the order they were added."""
        return list(self.classes)

    def _label(self, label: str | None) -> str:
        if label is None:
            if len(self.classes) != 1:
                raise ValueError(f"These bands have several symmetry classes; choose one of {self.labels}.")
            return self.labels[0]
        if label not in self.classes:
            raise ValueError(f"No symmetry class {label!r}; the classes are {self.labels}.")
        return label

    def all_frequencies(self) -> list[np.ndarray]:
        """The frequencies of every class at every wavevector.

        Returns
        -------
        list of ndarray
            One array of frequencies (Hz) per class and wavevector, class after class.
        """
        return [f for c in self.classes.values() for f in c["frequencies"]]

    def light_line(self) -> NDArray[np.floating]:
        """Light-line frequency at each wavevector.

        Optical modes above it radiate into the air; below it they are guided by the structure.

        Returns
        -------
        ndarray of float, shape (number of k,)
            The frequency (Hz) at each k: c times the smallest ``|k + G|`` over the reciprocal lattice, as
            ``f = c |k + G| / 2π``.
        """
        from itertools import product

        from ..model.symmetry import reciprocal_vectors

        b = np.array(reciprocal_vectors(self.lattice))
        folds = np.array([np.array(n) @ b for n in product(range(-3, 4), repeat=len(b))])  # nearby G
        nearest = np.min(np.linalg.norm(self.k[:, None, :] + folds[None, :, :], axis=2), axis=1)
        return optical_frequency(nearest**2).real  # f = c |k + G| / 2π

    def frequencies(self, label: str | None = None, guided: bool | None = None) -> NDArray[np.floating]:
        """The frequencies of one symmetry class, as a table.

        Parameters
        ----------
        label : str, optional
            The symmetry class. It may be left out when the bands have only one.
        guided : bool, optional
            For optics, keep only the modes below the light line (default True for optics). Above it, the modes of
            a unit cell with a metal lid are modes of the lid box, not of the open structure.

        Returns
        -------
        ndarray of float, shape (number of k, number of bands)
            The frequencies (Hz), sorted at each k, padded with NaN.
        """
        return self._table(label, guided)

    def measured(self, name: str, label: str | None = None, guided: bool | None = None) -> NDArray[np.floating]:
        """A per-mode measure of ``bloch.solve(measures=...)``, as a table beside that of `frequencies`.

        Parameters
        ----------
        name : str
            The name of the measure.
        label : str, optional
            The symmetry class. It may be left out when the bands have only one.
        guided : bool, optional
            As for `frequencies`.

        Returns
        -------
        ndarray of float, shape (number of k, number of bands)
            The measure of the modes of ``frequencies(label, guided)`` (the same modes, in the same order), padded
            with NaN.

        Raises
        ------
        ValueError
            If the bands have no measure of this name; if `label` is not one of the classes; or if no `label` is
            given and there are several classes.
        """
        measures = self.classes[self._label(label)].get("measures", {})
        if name not in measures:
            raise ValueError(f"No measure {name!r}; these bands have {sorted(measures)}.")
        return self._table(label, guided, measures[name])

    def _table(
        self, label: str | None, guided: bool | None, values: Sequence[ArrayLike] | None = None
    ) -> NDArray[np.floating]:
        """The table of frequencies(label, guided); or, with `values` (an array per wavevector, a value per mode),
        of those values for the same modes in the same order."""
        entry = self.classes[self._label(label)]
        guided = (self.physics == "optics") if guided is None else guided
        limit = self.light_line() if guided else np.full(len(self.k), np.inf)
        columns = max([np.sum(f < lim) for f, lim in zip(entry["frequencies"], limit)] + [0])
        table = np.full((len(self.k), columns), np.nan)
        for i, (f, lim) in enumerate(zip(entry["frequencies"], limit)):
            order = np.argsort(f)
            kept = order[np.asarray(f)[order] < lim]
            table[i, : len(kept)] = np.asarray(f if values is None else values[i])[kept]
        return table

    # ----------------------------------------------------------------------- characteristics, for design and sweeps
    def _kept(self, label: str | None, guided: bool | None, ignore: tuple[str, float] | None) -> NDArray[np.floating]:
        """frequencies(label, guided), with NaN where a mode's measure is above the threshold of ignore =
        (measure, threshold): the modes left out of a gap or a count, e.g. edge modes of a finite cell."""
        frequencies = self.frequencies(label, guided)
        if ignore is None:
            return frequencies
        name, threshold = ignore
        return np.where(self.measured(name, label, guided) > threshold, np.nan, frequencies)

    def _limit(self, guided: bool | None) -> NDArray[np.floating]:
        """Per wavevector, the frequency above which modes were left out: the window's top, and for guided optical
        modes the light line."""
        guided = (self.physics == "optics") if guided is None else guided
        top = np.full(len(self.k), float(self.window[1]))
        return np.minimum(top, self.light_line()) if guided else top

    def _lined_up(
        self, label: str | None = None, guided: bool | None = None, ignore: tuple[str, float] | None = None
    ) -> tuple[NDArray[np.floating], NDArray[np.bool_], NDArray[np.floating]]:
        """The kept modes lined up into bands (`line_up`): (bands, below, limit)."""
        limit = self._limit(guided)
        return (*line_up(self._kept(label, guided, ignore), self.window[0], limit), limit)

    def free_interval(
        self,
        around: float,
        label: str | None = None,
        guided: bool | None = None,
        ignore: tuple[str, float] | None = None,
    ) -> tuple[float, float] | None:
        """The interval around a frequency through which no band passes at any wavevector.

        A band gap read off the computed modes, which holds for a window that does not reach down to 0 too. The
        modes are lined up into bands from wavevector to wavevector (`line_up`), and a band passes through every
        frequency between its values at neighbouring ones, so a band that steps across `around` between two
        wavevectors closes the interval.

        Parameters
        ----------
        around : float
            The frequency, in Hz.
        label : str, optional
            The symmetry class. It may be left out when the bands have only one.
        guided : bool, optional
            As for `frequencies`.
        ignore : (str, float), optional
            (measure, threshold): modes whose measure is above the threshold do not count (the edge modes of a
            finite cell, by their share in its outermost row).

        Returns
        -------
        (float, float) or None
            The interval (f_low, f_high) in Hz. An edge is the window's own when no band lies beyond `around`. None
            if a band passes through `around` itself.
        """
        bands, below, limit = self._lined_up(label, guided, ignore)
        spans = _spans(bands, below, self.window[0], limit)
        if any(low <= around <= high for low, high in spans):
            return None
        under = [high for _, high in spans if high < around]
        over = [low for low, _ in spans if low > around]
        return (
            float(max(under)) if under else float(self.window[0]),
            float(min(over)) if over else float(self.window[1]),
        )

    def guided(self, measure: str, above: float = 0.5, label: str | None = None) -> NDArray[np.floating]:
        """The modes whose measure is above a threshold, e.g. the share in a C-hole line's strip.

        Parameters
        ----------
        measure : str
            The name of a measure of ``bloch.solve(measures=...)``.
        above : float, default 0.5
            The threshold.
        label : str, optional
            The symmetry class. It may be left out when the bands have only one.

        Returns
        -------
        ndarray of float, shape (number of k, number of bands)
            A frequency array (Hz) like that of `frequencies`, NaN for the other modes.
        """
        frequencies, values = self.frequencies(label), self.measured(measure, label)
        return np.where(values > above, frequencies, np.nan)

    def guided_range(self, measure: str, above: float = 0.5, label: str | None = None) -> tuple[float, float]:
        """The lowest and highest frequency of the guided modes over all wavevectors.

        Parameters
        ----------
        measure : str
            The name of a measure of ``bloch.solve(measures=...)``.
        above : float, default 0.5
            The threshold: the guided modes are those whose measure is above it (`guided`).
        label : str, optional
            The symmetry class. It may be left out when the bands have only one.

        Returns
        -------
        (float, float)
            (lowest, highest) frequency in Hz, or (NaN, NaN) without any guided mode.
        """
        selected = self.guided(measure, above, label)
        if not np.isfinite(selected).any():
            return (np.nan, np.nan)
        return (float(np.nanmin(selected)), float(np.nanmax(selected)))

    def track(
        self, measure: str, start: float, above: float = 0.3, label: str | None = None, max_jump: float = 0.04
    ) -> NDArray[np.floating]:
        """One band, followed through the wavevectors.

        It starts at the mode with measure above the threshold that lies nearest `start`, at whichever wavevector
        that is, and goes on to each neighbouring wavevector through the mode, again above the threshold, nearest
        in frequency, until no such mode lies within `max_jump` of the last. So a guided band is followed while
        other guided bands lie elsewhere in the window, which `guided` would mix.

        Parameters
        ----------
        measure : str
            The name of a measure of ``bloch.solve(measures=...)``.
        start : float
            The frequency (Hz) near which the band starts.
        above : float, default 0.3
            The threshold of the measure.
        label : str, optional
            The symmetry class. It may be left out when the bands have only one.
        max_jump : float, default 0.04
            The largest step in frequency from one wavevector to the next, relative to the frequency.

        Returns
        -------
        ndarray of float, shape (number of k,)
            The band's frequency (Hz) at each k, NaN where it was lost.
        """
        frequencies = self.frequencies(label)
        values = self.measured(measure, label)
        allowed = np.where(values > above, frequencies, np.nan)
        if not np.isfinite(allowed).any():
            return np.full(len(frequencies), np.nan)
        i, j = np.unravel_index(np.nanargmin(np.abs(allowed - start)), allowed.shape)
        band = np.full(len(frequencies), np.nan)
        band[i] = allowed[i, j]
        for step in (1, -1):
            last, k = band[i], i + step
            while 0 <= k < len(frequencies):
                row = allowed[k]
                if not np.isfinite(row).any():
                    break
                nearest = row[np.nanargmin(np.abs(row - last))]
                if abs(nearest / last - 1) > max_jump:
                    break
                band[k] = last = nearest
                k += step
        return band

    def crossings_of(self, band: Sequence[float] | NDArray[np.floating], frequency: float) -> list[dict[str, float]]:
        """Where one band crosses a frequency.

        Parameters
        ----------
        band : array of float, shape (number of k,)
            The band's frequency (Hz) at each k, as `track` gives.
        frequency : float
            The frequency, in Hz.

        Returns
        -------
        list of dict
            A list as `crossings` gives (wavevector, fraction of the path, group velocity in m/s).
        """
        found = [self._crossing(i, band[i], band[i + 1], frequency) for i in range(len(band) - 1)]
        return [crossing for crossing in found if crossing]

    def _crossing(self, i: int, f0: float, f1: float, frequency: float) -> dict[str, float] | None:
        """Where a band that goes from f0 at wavevector i to f1 at the next one crosses `frequency`: a dict with the
        wavevector k (interpolated), `fraction` and the group velocity (m/s); None if it does not cross there."""
        if not (np.isfinite(f0) and np.isfinite(f1)) or (f0 - frequency) * (f1 - frequency) > 0 or f0 == f1:
            return None
        dk = self.distance[i + 1] - self.distance[i]
        k = self.distance[i] + dk * (frequency - f0) / (f1 - f0)
        velocity = 2 * np.pi * (f1 - f0) / (dk * 1e6) if dk else np.nan  # Hz / µm⁻¹ -> m/s
        return {"k": float(k), "fraction": float(k / self.distance[-1]), "group_velocity": float(velocity)}

    def crossings(
        self,
        frequency: float,
        measure: str | None = None,
        above: float = 0.5,
        label: str | None = None,
        max_jump: float = 0.04,
        ignore: tuple[str, float] | None = None,
    ) -> list[dict[str, float]]:
        """Where bands cross a frequency (the guided ones only, with a measure).

        The modes at neighbouring wavevectors are matched to each other by frequency (an assignment that keeps the
        total shift least, each shift at most `max_jump`, relative); a matched pair on the two sides of the
        frequency is a crossing. A band that enters or leaves the window elsewhere is matched to nothing, so it
        does not count. The number of crossings says whether a waveguide is single-mode at that frequency.

        Parameters
        ----------
        frequency : float
            The frequency, in Hz.
        measure : str, optional
            The name of a measure of ``bloch.solve(measures=...)``: only the modes whose measure is above `above`
            count, the guided ones. Default: every mode counts.
        above : float, default 0.5
            The threshold of `measure`.
        label : str, optional
            The symmetry class. It may be left out when the bands have only one.
        max_jump : float, default 0.04
            The largest shift of a mode from one wavevector to the next, relative to `frequency`.
        ignore : (str, float), optional
            (measure, threshold): modes whose measure is above the threshold are left out (edge modes of a finite
            cell).

        Returns
        -------
        list of dict
            For each crossing: ``"k"``, the wavevector (µm⁻¹, along the path, interpolated); ``"fraction"``, k over
            the path's last wavevector (1 at X for Γ-X); and ``"group_velocity"``, dω/dk (m/s) of the band there.
        """
        from scipy.optimize import linear_sum_assignment

        table = self._kept(label, None, ignore)
        if measure is not None:  # the guided modes only
            table = np.where(self.measured(measure, label) > above, table, np.nan)
        found = []
        for i in range(len(table) - 1):
            now, nxt = table[i][np.isfinite(table[i])], table[i + 1][np.isfinite(table[i + 1])]
            if not len(now) or not len(nxt):
                continue
            shift = np.abs(now[:, None] - nxt[None, :])
            allowed = shift <= max_jump * frequency
            rows, columns = linear_sum_assignment(np.where(allowed, shift, 1e6 * frequency))
            for r, c in zip(rows, columns):
                crossing = self._crossing(i, now[r], nxt[c], frequency) if allowed[r, c] else None
                if crossing:
                    found.append(crossing)
        return found

    def nearest_k(self, k: str | ArrayLike) -> int:
        """Index of the wavevector nearest a given one.

        Parameters
        ----------
        k : str, float, or array_like of float, shape (3,)
            A zone point name (``"X"``, ``"K"``), a 3-vector, or a number (µm⁻¹, along the first lattice vector).

        Returns
        -------
        int
            The index of that wavevector: its row in ``Bands.k``.
        """
        if isinstance(k, str):
            from ..solve.eigen.brillouin_zone import point

            k = point(k, self.lattice)
        elif np.ndim(k) == 0:
            k = float(k) * self.lattice[0] / np.linalg.norm(self.lattice[0])
        return int(np.argmin(np.linalg.norm(self.k - np.asarray(k, dtype=float), axis=1)))

    def gap_at(self, k: str | ArrayLike, around: float, label: str | None = None) -> tuple[float | None, float | None]:
        """The band gap at one wavevector that contains a frequency.

        At that wavevector only: the gap at every wavevector is `gaps` or `free_interval`.

        Parameters
        ----------
        k : str, float, or array_like of float, shape (3,)
            The wavevector, as for `nearest_k`: the nearest one that was solved is taken.
        around : float
            A frequency in the gap, in Hz.
        label : str, optional
            The symmetry class. It may be left out when the bands have only one.

        Returns
        -------
        (float or None, float or None)
            (f_below, f_above) in Hz: the highest mode below `around` and the lowest above it (guided modes only,
            for optics). None for a missing side.
        """
        frequencies = self.frequencies(label)[self.nearest_k(k)]
        frequencies = frequencies[np.isfinite(frequencies)]
        below, above = frequencies[frequencies < around], frequencies[frequencies > around]
        return (float(below.max()) if len(below) else None, float(above.min()) if len(above) else None)

    def gaps(self, label: str | None = None, min_width: float = 0.0) -> list[tuple[float, float]]:
        """Frequency ranges inside the window where this class has no band at any k.

        The modes are lined up into bands from wavevector to wavevector (`line_up`), and a band passes through every
        frequency between its values at neighbouring ones (`band_gaps`), so a band that steps across a range
        between two wavevectors leaves no gap there. Bands that enter or leave through the bottom of a window that
        does not start at 0 are lined up by the least movement; the light line is the top for guided optical modes.

        Parameters
        ----------
        label : str, optional
            The symmetry class. It may be left out when the bands have only one.
        min_width : float, default 0.0
            A gap is wider than this, in Hz.

        Returns
        -------
        list of (float, float)
            The gaps as (f_low, f_high), in Hz.
        """
        return band_gaps(
            self.frequencies(label),
            upper=self.window[1],
            min_width=min_width,
            lower=self.window[0],
            limit=self._limit(None),
        )

    def gap_containing(self, frequency: float, label: str | None = None) -> tuple[float, float] | None:
        """The full gap of a class that contains a frequency.

        Parameters
        ----------
        frequency : float
            The frequency, in Hz.
        label : str, optional
            The symmetry class. It may be left out when the bands have only one.

        Returns
        -------
        (float, float) or None
            The gap (f_low, f_high) in Hz, or None if the frequency lies in no gap.
        """
        for low, high in self.gaps(label):
            if low < frequency < high:
                return low, high
        return None

    def full_gap(self, around: float) -> tuple[float, float]:
        """The gap that every symmetry class leaves open around a frequency: a complete gap over all of them.

        It is the overlap of each class's gap that contains the frequency (`gap_containing`).

        Parameters
        ----------
        around : float
            A frequency in the gap, in Hz.

        Returns
        -------
        (float, float)
            (f_low, f_high) in Hz; (nan, nan) where a class has no gap there, or where the classes' gaps do not
            overlap.
        """
        low, high = 0.0, np.inf
        for label in self.labels:
            gap = self.gap_containing(around, label)
            if gap is None:
                return np.nan, np.nan
            low, high = max(low, gap[0]), min(high, gap[1])
        return (low, high) if low < high else (np.nan, np.nan)

    def widest_gap(self, within: tuple[float, float], label: str | None = None) -> tuple[float, float]:
        """The widest gap of a class that lies inside a frequency range.

        Parameters
        ----------
        within : (float, float)
            The range, in Hz: the gap's both edges inside it.
        label : str, optional
            The symmetry class. It may be left out when the bands have only one.

        Returns
        -------
        (float, float)
            (f_low, f_high) in Hz; (nan, nan) if no gap lies inside the range.
        """
        inside = [(low, high) for low, high in self.gaps(label) if low >= within[0] and high <= within[1]]
        return max(inside, key=lambda gap: gap[1] - gap[0]) if inside else (np.nan, np.nan)

    # ------------------------------------------------------------------------------------------ showing
    def unit(self) -> str:
        """The unit the frequencies are shown in.

        Returns
        -------
        str
            "THz" for optics, "GHz" for mechanics.
        """
        return "THz" if self.physics == "optics" else "GHz"

    def table(self) -> str:
        """Gaps per class and the lowest modes at each zone point, as text.

        Returns
        -------
        str
            The mesh status line, a line with the physics, the number of wavevectors and the window, and for each
            class its full gaps and its lowest modes (at most six) at each zone point.
        """
        scale = FREQUENCY_UNITS[self.unit()]
        lines = [
            mesh_status_line(self.mesh_report),
            f"{self.physics} bands, {len(self.k)} wavevectors, window "
            f"{self.window[0] / scale:.4g}-{self.window[1] / scale:.4g} {self.unit()}"
            + (", guided modes only (below the light line)" if self.physics == "optics" else ""),
        ]
        for label in self.labels:
            gaps = ", ".join(f"{a / scale:.4g}-{b / scale:.4g}" for a, b in self.gaps(label)) or "none"
            lines.append(f"  {label}: full gaps {gaps} {self.unit()}")
            for tick, name in zip(self.ticks, self.tick_labels):
                index = int(np.argmin(np.abs(self.distance - tick)))
                values = self.frequencies(label)[index]
                values = values[np.isfinite(values)][:6]
                lines.append(
                    f"    at {name}: "
                    + (", ".join(f"{v / scale:.4g}" for v in values) or "no modes")
                    + f" {self.unit()}"
                )
        return "\n".join(lines)

    def plot(self, ax: Axes | None = None, labels: Sequence[str] | None = None, show_gaps: bool = True) -> Axes:
        """Band diagram: modes per class, the light line (optics), and the full gaps shaded.

        Parameters
        ----------
        ax : matplotlib.axes.Axes, optional
            The axes to draw on. Default: a new figure.
        labels : list of str, optional
            The symmetry classes to draw. Default: all.
        show_gaps : bool, default True
            Shade the full gaps of each class.

        Returns
        -------
        matplotlib.axes.Axes
            The axes.
        """
        import matplotlib.pyplot as plt

        if ax is None:
            _, ax = plt.subplots(figsize=(5, 4.5))
        scale = FREQUENCY_UNITS[self.unit()]
        # Position along the path in units of π/a (a: the first lattice vector), so a nanobeam's X is at 1.
        if self.ticks or len(self.lattice) > 1:
            x = self.distance * self.period / np.pi
        else:
            x = self.k @ self.lattice[0] / np.pi  # k a / π, with its sign
        labels = labels or self.labels
        colours = plt.rcParams["axes.prop_cycle"].by_key()["color"]
        for colour, label in zip(colours, labels):
            entry = self.classes[label]
            for xi, f in zip(x, entry["frequencies"]):
                ax.plot(np.full(len(f), xi), f / scale, "o", ms=3, color=colour, alpha=0.35)
            for column in self._lined_up(label)[0].T:  # the bands, followed from wavevector to wavevector
                ax.plot(x, column / scale, "-", color=colour, lw=1.2)
            ax.plot([], [], "-o", ms=3, color=colour, label=label)
            if show_gaps:
                for low, high in self.gaps(label):
                    ax.axhspan(low / scale, high / scale, color=colour, alpha=0.12)
        if self.physics == "optics":
            line = self.light_line() / scale
            ax.plot(x, line, "k-", lw=1, label="light line")
            ax.fill_between(x, line, self.window[1] / scale, color="0.85", zorder=0)
        ax.set_xlim(x.min(), x.max() if x.max() > x.min() else x.min() + 1)
        ax.set_ylim(self.window[0] / scale, self.window[1] / scale)
        if self.ticks:
            ax.set_xticks([t * self.period / np.pi for t in self.ticks], self.tick_labels)
        ax.set_xlabel("wavevector" + ("" if self.ticks else " (k a / π)"))
        ax.set_ylabel(f"frequency ({self.unit()})")
        mesh_status(ax, self.mesh_report, title=self.physics)
        ax.legend(fontsize=LEGEND_SIZE, loc="lower right")
        inward_ticks(ax)
        return ax
