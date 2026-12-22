"""Maps of the complex mode volume of an optical mode: Re(1/Ṽ) and Im(1/Ṽ) in planes (plot_mode_volume)."""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from ..mesh.measurements import element_geometry
from ..units import FREQUENCY_UNITS, other_axes
from .cuts import _default_planes, _interface_triangles
from .modes import _Cut, _draw_cut, _extent_along_axes
from .style import TITLE_SIZE, inward_ticks, mesh_status

if TYPE_CHECKING:
    from collections.abc import Sequence

    from matplotlib.figure import Figure
    from numpy.typing import ArrayLike

    from ..physics.optics import ModeVolume


def plot_mode_volume(
    volume: ModeVolume,
    planes: Sequence[tuple[str, float]] | None = None,
    polarization: ArrayLike | None = None,
    points: int = 400,
    outlines: bool = True,
    crop: float | None = 0.01,
    scale_bar: bool = True,
) -> Figure:
    """Re(1/Ṽ) and Im(1/Ṽ) of a mode in planes: one row per plane, the real part left, the imaginary part right.

    1/Ṽ is what a small particle's shift is proportional to (``ModeVolume.shift``): a dielectric particle lowers
    the frequency where Re(1/Ṽ) > 0 and broadens the resonance where Im(1/Ṽ) > Re(1/Ṽ) / (2Q). Each part has its own
    colour scale, symmetric about 0, as Im is much smaller than Re for a mode of high Q. The PML is left out.

    Parameters
    ----------
    volume : ModeVolume
        The mode volume of the mode (``optics.ModeVolume(model, mode)``).
    planes : list of (str, float), optional
        The cuts, each (axis, value in µm). Default: the structure's ``views``, else as ``show_mesh``.
    polarization : array_like of float, shape (3,), optional
        The direction u of the dipole. Default: an isotropic particle (``ModeVolume.inverse``).
    points : int, default 400
        Resolution of the cuts, as for ``field_cut``.
    outlines : bool, default True
        Draw the material boundaries (solid lines) and where the PML starts (dashed).
    crop : float or None, default 0.01
        Zoom to where ``|1/Ṽ|`` is above this fraction of its largest value in the cuts, with a margin. None or 0:
        the whole cut outside the PML.
    scale_bar : bool, default True
        A scale bar in each panel.

    Returns
    -------
    matplotlib.figure.Figure
        The figure.
    """
    import matplotlib.pyplot as plt

    model, mode = volume.model, volume.mode
    mesh = model.mesh
    coordinates = np.array(mesh.ngmesh.Coordinates())
    if planes is None:
        planes = model.structure.views or _default_planes(mesh, element_geometry(mesh), coordinates, model.structure)
    boundaries = [coordinates[t] for t in _interface_triangles(mesh, model.structure)] if outlines else []
    sampled = [volume.cut(plane, polarization, points) for plane in planes]
    largest = max(np.max(np.abs(values)) for _, _, values in sampled)
    shown = [xy[np.abs(values) > crop * largest] if crop else xy for xy, _, values in sampled]
    ranges = _extent_along_axes(planes, shown)
    limits = [max(np.max(np.abs(part(values))) for _, _, values in sampled) for part in (np.real, np.imag)]

    aspects = []
    for (axis, _), (xy, _, _) in zip(planes, sampled):
        extent = [ranges.get(c, (xy[:, k].min(), xy[:, k].max())) for k, c in enumerate(other_axes(axis))]
        aspects.append((extent[1][1] - extent[1][0]) / max(extent[0][1] - extent[0][0], 1e-12))
    heights = [min(5 * aspect, 4.0) + 1.0 for aspect in aspects]
    figure, axes = plt.subplots(
        len(planes),
        2,
        figsize=(11, sum(heights) + 0.8),
        squeeze=False,
        gridspec_kw=dict(height_ratios=heights),
        layout="constrained",
    )
    unit = "THz" if abs(volume.frequency.real) >= 1e12 else "GHz"
    title = (
        f"complex mode volume of mode {mode.number}: {volume.frequency.real / FREQUENCY_UNITS[unit]:.6g} {unit}, "
        f"Q {mode.Q:.3g}, {mode.symmetry_label}"
    )
    if polarization is None:
        direction = "isotropic"
    else:
        direction = "u = (" + ", ".join(f"{c:.3g}" for c in np.asarray(polarization, float).ravel()) + ")"
    for p, (plane, (xy, triangles, values)) in enumerate(zip(planes, sampled)):
        step = np.ptp(xy, axis=0).max() / points
        box = []
        for k, c in enumerate(other_axes(plane[0])):
            start, end = xy[:, k].min(), xy[:, k].max()
            low, high = ranges.get(c, (start, end))
            margin = 0.1 * (high - low) + 2 * step
            box.append((max(low - margin, start), min(high + margin, end)))
        for column, (name, part, limit) in enumerate(zip(("Re", "Im"), (np.real, np.imag), limits)):
            ax = axes[p, column]
            look = dict(cmap="RdBu_r", vmin=-limit or -1, vmax=limit or 1)
            cut = _Cut(xy, triangles, part(values), box)
            image = _draw_cut(ax, cut, plane, look, "black", boundaries, model.structure, True, scale_bar)
            text = f"{name}(1/Ṽ) at {plane[0]} = {plane[1] * 1e3:.3g} nm, {direction}"
            ax.set_title(text, fontsize=TITLE_SIZE, loc="left")
            ax.set_anchor("C")
            inward_ticks(ax)
            if p == len(planes) - 1:
                bar = figure.colorbar(image, ax=list(axes[:, column]), shrink=0.6, pad=0.02, aspect=30)
                bar.set_label(f"{name}(1/Ṽ) (µm⁻³)", fontsize=8)
                inward_ticks(bar.ax)
    mesh_status(figure, model.report, title=title)
    return figure
