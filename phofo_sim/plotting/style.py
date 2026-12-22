"""The common look of phofo_sim's plots (mesh cuts, band diagrams, mode fields): tick marks, font sizes, the scale
bar, and the mesh status that every plot of a result carries (no frequency or g0
without it)."""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from ..messages import mesh_status_line

if TYPE_CHECKING:
    from matplotlib.axes import Axes
    from matplotlib.figure import Figure
    from mpl_toolkits.axes_grid1.anchored_artists import AnchoredSizeBar

    from ..mesh.report import MeshReport

TITLE_SIZE = 9  # points: axes and figure titles
LEGEND_SIZE = 8  # points: legends


def inward_ticks(*axes: Axes) -> None:
    """Tick marks pointing into the plot, major and minor, on each matplotlib axes given.

    Parameters
    ----------
    *axes
        The matplotlib axes (those of colour bars too).
    """
    for ax in axes:
        ax.tick_params(direction="in", which="both")


def draw_scale_bar(ax: Axes, colour: str = "black", fraction: float = 0.2) -> AnchoredSizeBar | None:
    """A scale bar in the lower right corner of a panel in µm.

    Its length is the round length (1, 2 or 5 times a power of ten) nearest below `fraction` of the panel's width,
    labelled in nm below 1 µm, with a halo in the contrasting colour so that it reads on any background. A panel
    less than a tenth as high as it is wide gets none: the bar would cover its data, and its axis already gives the
    scale.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        The panel, with both its axes in µm.
    colour : str, default "black"
        The colour of the bar and its label. The halo is black for ``"white"``, white for any other colour.
    fraction : float, default 0.2
        The share of the panel's width that the bar stays below.

    Returns
    -------
    AnchoredSizeBar or None
        The bar (of ``mpl_toolkits.axes_grid1``), or None for a panel that gets none.
    """
    from matplotlib.font_manager import FontProperties
    from matplotlib.patheffects import Normal, Stroke
    from mpl_toolkits.axes_grid1.anchored_artists import AnchoredSizeBar

    low, high = ax.get_xlim()
    bottom, top = ax.get_ylim()
    target = fraction * abs(high - low)
    if target <= 0 or abs(top - bottom) < 0.1 * abs(high - low):
        return None
    power = 10 ** np.floor(np.log10(target))
    length = max(step * power for step in (1, 2, 5) if step * power <= target)
    label = f"{length * 1e3:g} nm" if length < 1 else f"{length:g} µm"
    bar = AnchoredSizeBar(
        ax.transData,
        length,
        label,
        loc="lower right",
        pad=0.4,
        borderpad=0.3,
        sep=3,
        frameon=False,
        color=colour,
        size_vertical=0,
        fontproperties=FontProperties(size=LEGEND_SIZE),
    )
    halo = "black" if colour == "white" else "white"
    for patch in bar.size_bar.get_children():  # a line 2 points thick, whatever the panel's height in µm
        patch.set_linewidth(2.0)
        patch.set_path_effects([Stroke(linewidth=4.0, foreground=halo), Normal()])
    bar.txt_label._text.set_path_effects([Stroke(linewidth=2.0, foreground=halo), Normal()])
    ax.add_artist(bar)
    return bar


def mesh_status(where: Axes | Figure, report: MeshReport | None, title: str = "") -> None:
    """Put the mesh status line under a title: on an axes (its title) or on a figure (above all its axes).

    Parameters
    ----------
    where : matplotlib.axes.Axes or matplotlib.figure.Figure
        The axes or the figure that gets the text.
    report : MeshReport or None
        The MeshReport of the result (None gives "mesh: unknown").
    title : str, default ""
        The title above the status line. Default: the status line alone.
    """
    status = mesh_status_line(report)
    text = f"{title}\n{status}" if title else status
    if hasattr(where, "suptitle"):  # a figure
        where.suptitle(text, fontsize=TITLE_SIZE)
    else:
        where.set_title(text, fontsize=TITLE_SIZE)
