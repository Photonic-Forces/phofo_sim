"""Nanobeam designs as data: the Chan taper, a beam given by its holes, and fabrication design files (JSON).

What a nanobeam is, in numbers (numpy only, no netgen): geom.nanobeam draws it, and has every name of this file,
so a design is made, read and written through it:

>>> design = nanobeam.published("Chan2012")               # a ChanDesign: the taper by its parameters
>>> design = design.replace(hole_halfwidth=0.090)
>>> beam = nanobeam.from_fab_json("design.json")          # a HoleList: the hole list of a design file
>>> nanobeam.to_fab_json(design, "new_design.json")       # and back: an nb_dict for the layout code
>>> beam, gap = nanobeam.zipper_from_fab_json("zipper.json", structure=3)   # a fabricated zipper
>>> parts = nanobeam.zipper_parts_from_fab_json("zipper.json", structure=3) # its gap, notch blocks and tethers

Designs use the parameter names of the layout code's nb_dict, with lengths in µm::

    period, cavity_period                                hole spacing a in the mirror and at the centre
    hole_halfwidth, hole_transhalfwidth                   semi-axes of a mirror hole, along x and along y
    cavity_hole_halfwidth, cavity_hole_transhalfwidth     semi-axes of the centre hole
    tapering_holes, total_holes                           holes per side in the taper, and in all (centre hole
                                                          not counted)
    eta                                                   shape of the taper (1: a plain smoothstep)
    width, thickness                                      of the beam

Note that "halfwidth" is a semi-axis: Chan et al. 2012 give full axes, (hx, hy) = (165, 366) nm in the mirror,
which is hole_halfwidth = 0.0825 and hole_transhalfwidth = 0.183.

The taper: `chan_holes` reconstructs the taper of Chan et al. 2012 as a smoothstep in the hole parameters.
"""

from __future__ import annotations

import json
from dataclasses import dataclass, replace
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np

from . import primitives as P
from . import registry

if TYPE_CHECKING:
    from collections.abc import Mapping
    from typing import Any, Literal

    from numpy.typing import ArrayLike, NDArray

# The parameters of an nb_dict that are lengths (the design files store them in m, a ChanDesign in µm).
_NB_LENGTHS = (
    "period",
    "cavity_period",
    "hole_halfwidth",
    "hole_transhalfwidth",
    "cavity_hole_halfwidth",
    "cavity_hole_transhalfwidth",
    "width",
)


@registry.design()
@dataclass(frozen=True)
class ChanDesign:
    """A nanobeam with the Chan taper (`chan_holes`).

    Lengths in µm; see the module docstring. The names are those of the nb_dict. Note that "halfwidth" is a
    semi-axis: Chan et al. 2012 give full axes, (hx, hy) = (165, 366) nm in the mirror, which is
    ``hole_halfwidth = 0.0825`` and ``hole_transhalfwidth = 0.183``.

    Parameters
    ----------
    period : float
        Hole spacing a in the mirror (µm).
    cavity_period : float
        Hole spacing a at the centre (µm).
    hole_halfwidth : float
        Semi-axis of a mirror hole along x (µm).
    hole_transhalfwidth : float
        Semi-axis of a mirror hole along y (µm).
    cavity_hole_halfwidth : float
        Semi-axis of the centre hole along x (µm).
    cavity_hole_transhalfwidth : float
        Semi-axis of the centre hole along y (µm).
    tapering_holes : int
        Holes per side in the taper (centre hole not counted).
    total_holes : int
        Holes per side in all (centre hole not counted).
    eta : float
        Shape of the taper (1: a plain smoothstep).
    width : float
        Width of the beam (µm).
    thickness : float, default 0.220
        Thickness of the beam (µm).
    name : str, default "chan"
        Name of the design, used in the names of the structures built from it.
    source : str, default ""
        Where the design comes from.
    """

    period: float
    cavity_period: float
    hole_halfwidth: float
    hole_transhalfwidth: float
    cavity_hole_halfwidth: float
    cavity_hole_transhalfwidth: float
    tapering_holes: int
    total_holes: int
    eta: float
    width: float
    thickness: float = 0.220
    name: str = "chan"
    source: str = ""

    def replace(self, **changes: Any) -> ChanDesign:
        """A copy with some parameters changed.

        Parameters
        ----------
        **changes
            The parameters to change and their new values, e.g. ``design.replace(hole_halfwidth=0.090)``.

        Returns
        -------
        ChanDesign
            The changed copy.
        """
        return replace(self, **changes)

    def holes(self) -> HoleList:
        """The holes of the whole beam.

        Returns
        -------
        HoleList
            The holes on both sides, sorted by x.
        """
        half = chan_holes(self)
        return HoleList.from_half(
            half["pos_list"],
            half["hx_list"],
            half["hy_list"],
            half["period_list"],
            width=self.width,
            thickness=self.thickness,
            name=self.name,
            source=self.source,
        )

    def mirror_cell(self) -> tuple[float, float, float]:
        """The period and the hole of a mirror cell.

        Returns
        -------
        period : float
            The period of the cell (µm).
        semi_x : float
            The hole's semi-axis along x (µm).
        semi_y : float
            The hole's semi-axis along y (µm).
        """
        return self.period, self.hole_halfwidth, self.hole_transhalfwidth

    def defect_cell(self) -> tuple[float, float, float]:
        """The period and the hole of the centre cell.

        Returns
        -------
        period : float
            The period of the cell (µm).
        semi_x : float
            The hole's semi-axis along x (µm).
        semi_y : float
            The hole's semi-axis along y (µm).
        """
        return self.cavity_period, self.cavity_hole_halfwidth, self.cavity_hole_transhalfwidth

    @classmethod
    def from_nb_dict(
        cls,
        nb_dict: Mapping[str, Any],
        unit: Literal["m", "um"] = "m",
        thickness: float = 0.220,
        name: str = "chan",
        source: str = "",
    ) -> ChanDesign:
        """A design from an nb_dict.

        Parameters
        ----------
        nb_dict : dict
            The nb_dict, with the parameters of a ChanDesign. Other keys are ignored.
        unit : {"m", "um"}, default "m"
            The unit of the lengths in `nb_dict`: ``"m"`` (as the design files store it) or ``"um"``.
        thickness : float, default 0.220
            Thickness of the beam (µm): an nb_dict has none.
        name : str, default "chan"
            Name of the design.
        source : str, default ""
            Where the design comes from.

        Returns
        -------
        ChanDesign
            The design, with lengths in µm.
        """
        scale = {"m": 1e6, "um": 1.0}[unit]
        values = {k: float(nb_dict[k]) * scale for k in _NB_LENGTHS}
        return cls(
            **values,
            tapering_holes=int(nb_dict["tapering_holes"]),
            total_holes=int(nb_dict["total_holes"]),
            eta=float(nb_dict["eta"]),
            thickness=thickness,
            name=name,
            source=source,
        )

    def to_nb_dict(self, unit: Literal["m", "um"] = "m") -> dict[str, float]:
        """The nb_dict of this design (the inverse of `from_nb_dict`), with scale = 1.

        Parameters
        ----------
        unit : {"m", "um"}, default "m"
            The unit of the lengths in the nb_dict.

        Returns
        -------
        dict of str to float
            The lengths in `unit`, ``tapering_holes``, ``total_holes``, ``eta`` and ``scale`` (1).
        """
        scale = {"m": 1e-6, "um": 1.0}[unit]
        return {
            **{k: getattr(self, k) * scale for k in _NB_LENGTHS},
            "tapering_holes": self.tapering_holes,
            "total_holes": self.total_holes,
            "eta": self.eta,
            "scale": 1,
        }


@registry.design(tuples=True)
@dataclass(frozen=True)
class HoleList:
    """A beam given by its holes, e.g. as a fabrication design wrote it. Lengths in µm.

    Parameters
    ----------
    x : tuple of float
        Hole centres along the beam, sorted (µm).
    semi_x : tuple of float
        Semi-axes of the holes along x (µm).
    semi_y : tuple of float
        Semi-axes of the holes along y (µm).
    period : tuple of float
        The cell length of each hole (µm).
    width : float
        Width of the beam (µm).
    thickness : float, default 0.220
        Thickness of the beam (µm).
    name : str, default "beam"
        Name of the beam, used in the names of the structures built from it.
    source : str, default ""
        Where the beam comes from.
    """

    x: tuple[float, ...]
    semi_x: tuple[float, ...]
    semi_y: tuple[float, ...]
    period: tuple[float, ...]
    width: float
    thickness: float = 0.220
    name: str = "beam"
    source: str = ""

    def holes(self) -> HoleList:
        """The holes of the whole beam: this HoleList itself, as a ChanDesign gives one.

        Returns
        -------
        HoleList
            The beam itself.
        """
        return self

    def __len__(self) -> int:
        return len(self.x)

    @classmethod
    def from_half(
        cls, x: ArrayLike, semi_x: ArrayLike, semi_y: ArrayLike, period: ArrayLike, **others: Any
    ) -> HoleList:
        """A beam from one side of a symmetric beam (centre hole first, at x = 0).

        Parameters
        ----------
        x : array_like of float
            Hole centres at x >= 0, the centre hole first (µm).
        semi_x : array_like of float
            Semi-axes of those holes along x (µm).
        semi_y : array_like of float
            Semi-axes of those holes along y (µm).
        period : array_like of float
            The cell length of each of those holes (µm).
        **others
            The other parameters of a HoleList: ``width``, ``thickness``, ``name``, ``source``.

        Returns
        -------
        HoleList
            The whole beam: the holes given and their mirror images at x < 0.

        Raises
        ------
        ValueError
            If the first hole is not at x = 0.
        """
        x, semi_x, semi_y, period = (np.asarray(v, float) for v in (x, semi_x, semi_y, period))
        if abs(x[0]) > 1e-12:
            raise ValueError("from_half expects the centre hole first, at x = 0.")

        def mirrored(v, sign=1):
            return tuple(np.concatenate([sign * v[:0:-1], v]))

        return cls(mirrored(x, -1), mirrored(semi_x), mirrored(semi_y), mirrored(period), **others)

    def is_symmetric(self, tolerance: float = 1e-9) -> bool:
        """Whether the beam is mirror symmetric about x = 0 (needed to model it as an octant).

        Parameters
        ----------
        tolerance : float, default 1e-9
            How far (µm) the holes at -x and +x may differ.

        Returns
        -------
        bool
            True if the hole centres, semi-axes and periods are the same at -x and +x.
        """
        x = np.asarray(self.x)
        others = (np.asarray(v) for v in (self.semi_x, self.semi_y, self.period))
        return bool(
            np.allclose(x, -x[::-1], atol=tolerance) and all(np.allclose(v, v[::-1], atol=tolerance) for v in others)
        )

    def positive_side(self) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """The holes with x >= 0, from the centre outwards.

        Returns
        -------
        x : ndarray of float
            Their centres (µm).
        semi_x : ndarray of float
            Their semi-axes along x (µm).
        semi_y : ndarray of float
            Their semi-axes along y (µm).
        period : ndarray of float
            Their cell lengths (µm).
        """
        x = np.asarray(self.x)
        keep = x >= -1e-12
        return tuple(np.asarray(v)[keep] for v in (self.x, self.semi_x, self.semi_y, self.period))

    def mirror_cell(self) -> tuple[float, float, float]:
        """The period and the hole of a mirror cell: those of the last hole.

        Returns
        -------
        period : float
            The cell length of the last hole (µm).
        semi_x : float
            Its semi-axis along x (µm).
        semi_y : float
            Its semi-axis along y (µm).
        """
        x, sx, sy, a = self.positive_side()
        return a[-1], sx[-1], sy[-1]

    def defect_cell(self) -> tuple[float, float, float]:
        """The period and the hole of the centre cell: those of the first hole at x >= 0.

        Returns
        -------
        period : float
            The cell length of that hole (µm).
        semi_x : float
            Its semi-axis along x (µm).
        semi_y : float
            Its semi-axis along y (µm).
        """
        x, sx, sy, a = self.positive_side()
        return a[0], sx[0], sy[0]


def chan_taper(s: ArrayLike, eta: float) -> NDArray[np.floating]:
    """The shape of Chan's lattice taper: 1 at the defect's centre (s = 0), 0 at the mirror (s = 1).

    A smoothstep made sharper or softer by `eta` (`chan_holes`, Notes)::

        y = (2s)^eta / 2  (s < 1/2),   1 - (2(1-s))^eta / 2  (otherwise)
        bump = 2y³ - 3y² + 1

    Parameters
    ----------
    s : float or array_like of float
        The place along the taper, from 0 (the centre) to 1 (its end).
    eta : float
        The shape: 1 a plain smoothstep.

    Returns
    -------
    ndarray of float
        The bump, of the shape of `s`: a cell's period is ``a_m - (a_m - a_0) bump``.
    """
    s = np.asarray(s, dtype=float)
    with np.errstate(invalid="ignore"):  # the branch not taken may raise a negative base to a fractional power
        y = np.where(s < 0.5, 0.5 * (2 * s) ** eta, 1 - 0.5 * (2 * (1 - s)) ** eta)
    return 2 * y**3 - 3 * y**2 + 1


def chan_holes(design: ChanDesign) -> dict[str, np.ndarray]:
    """The holes of one side of a Chan-taper beam, centre hole first.

    Parameters
    ----------
    design : ChanDesign
        The beam.

    Returns
    -------
    dict of str to ndarray
        A dict with the keys ``pos_list`` (hole centres), ``period_list``,
        ``a_list`` (period / mirror period), ``hx_list`` and ``hy_list`` (semi-axes). Lengths in µm.

    Notes
    -----
    The taper: for hole i of M = tapering_holes, with
    s = i / M and a smoothstep made sharper or softer by eta, ::

        y = (2s)^eta / 2  (s < 1/2),   1 - (2(1-s))^eta / 2  (otherwise)
        a_i = a_m - (a_m - a_0) (2y³ - 3y² + 1)

    The hole area grows linearly with a_i / a_m, and log(hy/hx) linearly with log(a_i / a_m), from the
    centre-hole values to the mirror values.
    """
    d = design
    M = d.tapering_holes
    periods, scalings = [], []
    for i in range(M + 1):
        bump = float(chan_taper(i / float(M), d.eta))  # 1 at the centre, 0 at the mirror
        periods.append(d.period - (d.period - d.cavity_period) * bump)
        scalings.append(1 - (1 - d.cavity_period / d.period) * bump)
    periods, scalings = np.array(periods), np.array(scalings)
    positions = np.array([0.5 * a - 0.5 * d.cavity_period + np.sum(periods[:j]) for j, a in enumerate(periods)])
    extra = d.total_holes - d.tapering_holes
    if extra > 0:
        positions = np.append(positions, positions[-1] + d.period * (1 + np.arange(extra)))
        periods = np.append(periods, np.full(extra, d.period))
        scalings = np.append(scalings, np.ones(extra))

    aspect_exponent = np.log(
        d.cavity_hole_transhalfwidth / d.cavity_hole_halfwidth * d.hole_halfwidth / d.hole_transhalfwidth
    ) / np.log(d.cavity_period / d.period)
    area_slope = (
        1 - (d.cavity_hole_halfwidth * d.cavity_hole_transhalfwidth) / (d.hole_halfwidth * d.hole_transhalfwidth)
    ) / (1 - d.cavity_period / d.period)
    area_factor = 1 - area_slope * (1 - scalings)
    aspect = np.power(scalings, aspect_exponent)
    hx = d.hole_halfwidth * np.sqrt(area_factor) * np.power(aspect, -0.5)
    hy = d.hole_transhalfwidth * np.sqrt(area_factor) * np.power(aspect, 0.5)
    return dict(pos_list=positions, period_list=periods, a_list=scalings, hx_list=hx, hy_list=hy)


PUBLISHED = {
    # Chan et al., APL 101, 081115 (2012). Unit cells: Fig. 1 caption (hx, hy full axes). The taper is only plotted
    # (Fig. 2a); tapering_holes = 8, eta = 1.08 fit it to rms 1.9 nm in a (BENCHMARK_DATA.md, "Defect tapers").
    # About 4 mirror cells per side (SEM, Fig. 3c), so 11 holes per side.
    "Chan2012": ChanDesign(
        period=0.436,
        cavity_period=0.327,
        hole_halfwidth=0.0825,
        hole_transhalfwidth=0.183,
        cavity_hole_halfwidth=0.0995,
        cavity_hole_transhalfwidth=0.085,
        tapering_holes=8,
        total_holes=11,
        eta=1.08,
        width=0.529,
        thickness=0.220,
        name="Chan2012",
        source="Chan et al., APL 101, 081115 (2012); taper reconstructed (a fit)",
    ),
}


def published(name: str) -> ChanDesign:
    """A published design by name: see ``PUBLISHED``.

    Parameters
    ----------
    name : str
        A key of ``PUBLISHED``, e.g. ``"Chan2012"``.

    Returns
    -------
    ChanDesign
        The design.

    Raises
    ------
    ValueError
        If no published nanobeam has this name.
    """
    if name not in PUBLISHED:
        raise ValueError(f"No published nanobeam {name!r}. Known: {sorted(PUBLISHED)}.")
    return PUBLISHED[name]


def from_fab_json(path: str | Path, structure: int | None = None, thickness: float | None = None) -> HoleList:
    """The beam a fabrication design file (JSON) describes (lengths converted from m to µm).

    A zipper's file (design_params.zipper) gives one of its two beams, with a warning: use `zipper_from_fab_json`.

    Parameters
    ----------
    path : str or Path
        The design file (.json) written next to the .gds.
    structure : int, optional
        Index (0-based) of one device of a parameter sweep; its swept beam parameters are applied. Only
        beam/width can be applied to the stored hole list; other swept beam parameters change the holes,
        which the JSON does not store per device, so they raise an error.
    thickness : float, optional
        Thickness of the beam (µm). Default: the one `to_fab_json` kept in the file, else 0.220 (an nb_dict has
        none).

    Returns
    -------
    HoleList
        The beam, by its holes.

    Warns
    -----
    SimulationWarning
        If the file describes a zipper cavity: the beam returned is one of the pair.
    """
    data = json.loads(Path(path).read_text())
    if "zipper" in data["design_params"]:
        from ..messages import warn

        warn(
            f"{Path(path).name} describes a zipper cavity: two of these beams side by side. from_fab_json gives one "
            f"beam of the pair, and a cavity built from it is a single nanobeam, not the fabricated device. For the "
            f"device: beam, gap = nanobeam.zipper_from_fab_json(path, structure), then nanobeam.zipper(beam, gap)."
        )
    return _fab_beam(data, path, structure, thickness)


def zipper_from_fab_json(
    path: str | Path, structure: int | None = None, thickness: float | None = None
) -> tuple[HoleList, float]:
    """The zipper a fabrication design file (JSON) describes: (beam, gap), for ``nanobeam.zipper(beam, gap)``.

    The file's notch blocks and tethers are not part of ``nanobeam.zipper``'s model; for them:
    `zipper_parts_from_fab_json` and ``nanobeam.tethered_zipper``.

    Parameters
    ----------
    path : str or Path
        The design file (.json), as for `from_fab_json`.
    structure : int, optional
        Index (0-based) of one device of a parameter sweep, as for `from_fab_json`.
    thickness : float, optional
        Thickness of the beams (µm), as for `from_fab_json`.

    Returns
    -------
    beam : HoleList
        One of the two identical beams (as `from_fab_json` gives it).
    gap : float
        Distance (µm) between them, from design_params.zipper.gap, or the file's fixed or swept zipper/gap for the
        device `structure`.

    Raises
    ------
    ValueError
        If the file has no design_params.zipper: it is a single beam.
    """
    data, values = _zipper_values(path, structure)
    return _fab_beam(data, path, structure, thickness), _um(values["zipper/gap"])


def zipper_parts_from_fab_json(path: str | Path, structure: int | None = None) -> dict[str, float]:
    """The parts of a fabricated zipper beyond its beams, for ``nanobeam.tethered_zipper(beam, **parts)``.

    Parameters
    ----------
    path : str or Path
        The design file (.json), as for `from_fab_json`.
    structure : int, optional
        Index (0-based) of one device of a parameter sweep: its swept values are used.

    Returns
    -------
    dict of str to float
        ``{"gap", "notch_length", "tether_length", "tether_width"}`` in µm, with the file's fixed or swept values
        for the device `structure`; for an offset zipper (miniteth_periods > 0) also
        ``"miniteth_length"`` (that many mirror periods), ``"miniteth_width"`` (µm) and ``"miniteth_disp"``.

    Raises
    ------
    ValueError
        If the file has no design_params.zipper: it is a single beam.
    """
    data, values = _zipper_values(path, structure)
    parts = {name: _um(values[f"zipper/{name}"]) for name in ("gap", "notch_length", "tether_length", "tether_width")}
    periods = values.get("zipper/miniteth_periods") or 0
    if periods:
        period = float(values.get("beam/period", data["design_params"]["beam"]["period"]))
        parts["miniteth_length"] = _um(periods * period)
        parts["miniteth_width"] = _um(values["zipper/miniteth_width"])
        parts["miniteth_disp"] = float(values.get("zipper/miniteth_disp") or 0.0)
    return parts


def _zipper_values(path: str | Path, structure: int | None) -> tuple[dict[str, Any], dict[str, Any]]:
    """A zipper's file and its values: (the JSON, {"zipper/name": value} from design_params.zipper, with the file's
    fixed parameters and the swept ones of device `structure` over them). Lengths in m, as the design files store them."""
    data = json.loads(Path(path).read_text())
    parts = data["design_params"].get("zipper")
    if parts is None:
        raise ValueError(f"{Path(path).name} has no design_params.zipper: it is a single beam; use from_fab_json.")
    return data, {**{f"zipper/{k}": v for k, v in parts.items()}, **_device_values(data, structure)}


def _um(metres: float) -> float:
    """A length from a design file (m) in µm, without the round-off of the conversion."""
    return round(float(metres) * 1e6, 9)


def device_values(data: Mapping[str, Any], structure: int | None) -> dict[str, Any]:
    """The parameters a design file (JSON) sets per device: its fixed ones, and the swept ones of device `structure`.

    Parameters
    ----------
    data : dict
        The file's JSON.
    structure : int or None
        Index (0-based) of one device of the sweep; None: the fixed parameters only.

    Returns
    -------
    dict of str to Any
        ``{"group/name": value}`` (array_params), lengths in m.

    Raises
    ------
    ValueError
        If the file has no device `structure`.
    """
    array = data.get("array_params", {})
    values = dict(array.get("fixed_param_values", {}))
    if structure is not None:
        swept = array.get("sweep_param_values", [])
        if not 0 <= structure < len(swept):
            raise ValueError(f"structure={structure}, but the file has {len(swept)} devices (0 to {len(swept) - 1}).")
        values.update(zip(array.get("sweep_param_names", []), swept[structure]))
    return values


_device_values = device_values  # the former private name


def _fab_beam(data: Mapping[str, Any], path: str | Path, structure: int | None, thickness: float | None) -> HoleList:
    beam = data["design_params"]["beam"]
    holes = beam.get("holes")
    if holes is None:
        raise ValueError(
            f"{path} has no design_params.beam.holes (hole lists). Newer versions of the layout code write "
            f"them; for this file, build the design with ChanDesign.from_nb_dict(design_params.beam)."
        )
    values = _device_values(data, structure)
    width = float(values.get("beam/width", beam["width"]))
    for key in values:
        if key.startswith("beam/") and key != "beam/width":
            raise NotImplementedError(
                f"The file sets {key}, which changes the holes; the JSON stores one hole list only. Rebuild with "
                f"ChanDesign.from_nb_dict and that value."
            )
    to_um = 1e6
    order = np.argsort(holes["pos_list"])
    x, sx, sy, a = (
        np.asarray(holes[k], float)[order] * to_um for k in ("pos_list", "hx_list", "hy_list", "period_list")
    )
    swept = {k: v for k, v in values.items() if k not in data.get("array_params", {}).get("fixed_param_values", {})}
    label = Path(path).stem + (f", device {structure}" if structure is not None else "")
    source = f"{path}" + (f", device {structure}: {swept}" if structure is not None else "")
    if thickness is None:  # the wafer's: not part of an nb_dict, but to_fab_json keeps it
        thickness = float(data.get("phofo_sim", {}).get("thickness_um", 0.220))
    return HoleList(
        tuple(x), tuple(sx), tuple(sy), tuple(a), width=width * to_um, thickness=thickness, name=label, source=source
    )


def to_fab_json(
    design: ChanDesign | HoleList,
    path: str | Path,
    gap: float | None = None,
    simulated: Mapping[str, Any] | None = None,
    notes: str = "",
) -> Path:
    """Write a design for the layout code: its nb_dict (lengths in m) as design_params.beam.

    The file has the layout of the JSON files the layout code's design notebooks export, so that `from_fab_json`
    reads it back. In a design notebook::

        design_params["beam"] = json.load(open(path))["design_params"]["beam"]
        nb, nb_dict, hole_dict = nanobeam_library.make_nanobeam(design_params["beam"])

    Both kinds of design also hold the full hole list as design_params.beam.holes (pos_list, hx_list, hy_list,
    period_list), as the layout code's own exports do. The beam must be mirror symmetric about its centre, as the
    layout code draws it.

    Parameters
    ----------
    design : ChanDesign or HoleList
        A ChanDesign: written as its Chan parameters (beam_type "single"), so the layout code builds the
        taper itself.
        A HoleList (any other beam, e.g. an optimized one): beam_type "custom". The layout code
        puts hole i at the sum of the periods before it, so custom_dict's period_list holds the spacing to
        the next hole, not the cell lengths; the holes then land where phofo_sim had them. Chan's own
        holes are spaced by the mean of neighbouring periods: written as cell lengths, the custom route
        would move them by up to 54 nm.
    path : str or Path
        The file to write.
    gap : float, optional
        For a zipper, the gap in µm: written as design_params.zipper.gap, where the layout code's zipper code reads it
        (the other zipper parameters, notches and tethers, stay the design notebook's); `zipper_from_fab_json`
        reads the file back as (beam, gap).
    simulated : dict, optional
        Numbers to keep with the design, e.g. ``{"f_o_THz": 193.5, "Q_o": 6.3e5, "g0_kHz": 1038}``; stored with
        the thickness, the design and the notes under "phofo_sim", which the layout code does not read.
    notes : str, default ""
        Text to keep with the design, stored under "phofo_sim" too.

    Returns
    -------
    Path
        The file written.

    Raises
    ------
    ValueError
        If the beam is not mirror symmetric about its centre.
    """
    import datetime

    from .. import __version__
    from ..environment import git_revision
    from ..io.runs import encode

    holes = design.holes()
    if not holes.is_symmetric():
        raise ValueError("Design files hold beams symmetric about their centre; this hole list is not.")
    to_m = 1e-6
    x, sx, sy, a = (np.asarray(v, float) for v in (holes.x, holes.semi_x, holes.semi_y, holes.period))
    hole_lists = {"pos_list": x * to_m, "hx_list": sx * to_m, "hy_list": sy * to_m, "period_list": a * to_m}
    if isinstance(design, ChanDesign):
        beam = {**design.to_nb_dict("m"), "cavity_type": "Chan", "beam_type": "single"}
    else:
        spacing = np.append(np.diff(x), a[-1])  # the last entry only sets where the beam ends
        beam = {
            "width": holes.width * to_m,
            "scale": 1,
            "cavity_type": "Chan",  # the layout code dispatches on it, also for custom beams
            "beam_type": "custom",
            "custom_dict": {"period_list": spacing * to_m, "hx_list": sx * to_m, "hy_list": sy * to_m},
        }
    beam["holes"] = hole_lists
    path = Path(path)
    content = {
        "design_params": {"beam": beam, **({"zipper": {"gap": gap * to_m}} if gap is not None else {})},
        "export_filename": path.stem,
        "timestamp": datetime.datetime.now().isoformat(timespec="seconds"),
        "generator_version": f"phofo_sim {__version__} ({git_revision()}), nanobeam.to_fab_json",
        "phofo_sim": {
            "design": P.recipe_of(design),
            "thickness_um": holes.thickness,
            "simulated": simulated or {},
            "notes": notes,
        },
    }
    path.write_text(json.dumps(encode(content), indent=1), encoding="utf-8")
    return path


__all__ = [
    "ChanDesign",
    "HoleList",
    "PUBLISHED",
    "chan_holes",
    "from_fab_json",
    "published",
    "to_fab_json",
    "zipper_from_fab_json",
    "zipper_parts_from_fab_json",
]
