"""show_mesh: cuts through a mesh, coloured by element size, with the material boundaries and the declared
features on top. show_geometry: the same cuts coloured by material, with the PML and the ports' slabs marked.
(Model.show_mesh and Model.show_geometry.)"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from ..mesh.measurements import element_geometry
from ..units import AXES, other_axes
from .cuts import _default_planes, _interface_triangles, _slice_elements, _slice_triangles
from .style import LEGEND_SIZE, TITLE_SIZE, draw_scale_bar, inward_ticks, mesh_status

if TYPE_CHECKING:
    from collections.abc import Iterable, Sequence
    from typing import Any, Literal

    from matplotlib.axes import Axes
    from matplotlib.collections import PolyCollection
    from matplotlib.figure import Figure
    from matplotlib.patches import Patch
    from numpy.typing import NDArray

    from ..materials import Material
    from ..model import Model
    from ..model.features import Feature

LIGHTER_OUTSIDE_SOLIDS = 0.45  # how far the colour of air (and air PML) moves towards white
PML_HATCH = ("\\\\", (0, 0, 0, 0.55), 1.3)  # (pattern, colour, line width): it must stand out from the wireframe


def _pml_hatch(artist: type[PolyCollection] | type[Patch], *args: Any) -> PolyCollection | Patch:
    """A PolyCollection or a Patch (the legend's) hatched as PML: no fill, no edges, the PML_HATCH lines."""
    pattern, colour, width = PML_HATCH
    item = artist(*args)
    item.set_facecolor("none")
    item.set_edgecolor(colour)  # the hatch colour follows the edge colour
    item.set_linewidth(0)
    item.set_hatch(pattern)
    if hasattr(item, "set_hatch_linewidth"):  # matplotlib 3.10 and later
        item.set_hatch_linewidth(width)
    return item


WIREFRAME = (0, 0, 0, 0.5)
COLOUR_MAP_START = 0.3  # viridis from here up: its darkest third would hide the dark wireframe


def feature_kinds(features: Iterable[Feature], tolerance: float = 0.05) -> list[list[Feature]]:
    """Features grouped into kinds.

    A kind is the features of the same group, region and kind ("across", "perimeter"), with lengths within
    `tolerance` of the shortest of the kind.

    Parameters
    ----------
    features : iterable of Feature
        The features to group.
    tolerance : float, default 0.05
        How much longer than the shortest of its kind a feature may be, as a fraction of that shortest length.

    Returns
    -------
    list of list of Feature
        The kinds, each sorted by length.
    """
    by_key = {}
    for feature in features:
        by_key.setdefault((feature.group, feature.region, feature.kind), []).append(feature)
    kinds = []
    for same in by_key.values():
        same = sorted(same, key=lambda f: f.length)
        current = [same[0]]
        for feature in same[1:]:
            if feature.length <= current[0].length * (1 + tolerance):
                current.append(feature)
            else:
                kinds.append(current)
                current = [feature]
        kinds.append(current)
    return kinds


def _drawn_features(model: Model, normal: int, value: float, centre: NDArray[np.floating]) -> list[Feature]:
    """One feature of each kind (feature_kinds) for the cut x[normal] = value: the one nearest the structure's core,
    then nearest the cut's centre and its plane. Features below target are all drawn."""
    report = model.report
    low = {id(m.feature) for m in report.below_target}
    drawn = [m.feature for m in report.features if id(m.feature) in low]
    for kind in feature_kinds([m.feature for m in report.features if id(m.feature) not in low]):
        middles = np.array([np.mean(np.concatenate(f.sample_lines(3)), axis=0) for f in kind])
        core = np.round(model.structure.core_distance(middles), 3)
        offset = middles - centre
        offset[:, normal] = middles[:, normal] - value
        drawn.append(kind[int(np.lexsort((np.linalg.norm(offset, axis=1), core))[0])])
    return drawn


def show_mesh(
    model: Model,
    planes: Sequence[tuple[str, float]] | None = None,
    wireframe: bool = True,
    axes: Axes | Sequence[Axes] | np.ndarray | None = None,
    scale_bar: bool = True,
    features: Literal["kinds", "all"] | None = "kinds",
) -> Figure:
    """Cuts through the mesh, coloured by element size, with material boundaries and declared features on top.

    The cuts are exact slices through the (straight-sided) tetrahedra and prisms. Solids are coloured in full,
    everything else lighter (the same colour scale, mixed with white); PML regions are hatched (``\\``). Black
    lines are boundaries between different materials (and free surfaces), dashed grey lines boundaries between
    regions of the same material (a PML), white lines the declared features, red ones features below target.

    Parameters
    ----------
    model : Model
        The meshed structure.
    planes : list of (str, float), optional
        The cuts, each (axis, value in µm), e.g. ``[("z", 0), ("y", 0)]``. Default: the structure's ``views``, or
        the mirror planes z = 0 and y = 0 where the structure has them, else a cut through the middle of the solid
        regions in z and one just above the lowest y.
    wireframe : bool, default True
        Draw the edges of the cut elements.
    axes : matplotlib.axes.Axes or sequence of Axes, optional
        The axes to draw the cuts on, one per plane. Default: a new figure.
    scale_bar : bool, default True
        A scale bar in each cut (`draw_scale_bar`, plotting/style.py).
    features : {"kinds", "all"} or None, default "kinds"
        Which declared features to draw. ``"kinds"``: one of each kind (`feature_kinds`: the same group, region
        and length within 5%), the one nearest the core, and every feature below target; ``"all"``; or None. A
        snowflake cavity has hundreds of features, most of them the same web or hole width repeated in every row.

    Returns
    -------
    matplotlib.figure.Figure
        The figure: a new one, or that of `axes`.
    """
    from matplotlib import colormaps
    from matplotlib.cm import ScalarMappable
    from matplotlib.collections import LineCollection, PolyCollection
    from matplotlib.colors import ListedColormap, LogNorm
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    from matplotlib.patheffects import Normal, Stroke

    colour_map = ListedColormap(colormaps["viridis"](np.linspace(COLOUR_MAP_START, 1, 256)))
    outline = [Stroke(linewidth=2.4, foreground=(0, 0, 0, 0.6)), Normal()]  # white feature lines on light colours
    mesh, report = model.mesh, model.report
    geometry = element_geometry(mesh)
    coordinates = np.array(mesh.ngmesh.Coordinates())
    low, high = coordinates.min(axis=0), coordinates.max(axis=0)
    planes = planes or model.structure.views or _default_planes(mesh, geometry, coordinates, model.structure)
    figure, axes = _cut_axes(planes, low, high, axes)
    size = geometry["size"]
    norm = LogNorm(vmin=max(size.min(), 1e-4), vmax=size.max())
    low_features = {id(m.feature) for m in report.below_target}
    material_faces, region_faces = _interface_triangles(mesh, model.structure)
    roles = model.structure.roles()
    solid = np.isin(geometry["region"], [r for r, role in roles.items() if role in ("solid", "pml_solid")])
    in_pml = np.isin(geometry["region"], [r for r, role in roles.items() if role.startswith("pml")])
    for ax, (axis, value) in zip(axes, planes):
        normal = AXES.index(axis)
        a, b = other_axes(normal)
        element, polygons = _slice_elements(mesh, coordinates, normal, value)
        cut = polygons[:, :, [a, b]]
        # Element size in full colour in the solids, lighter (mixed with white) elsewhere.
        colours = colour_map(norm(size[element]))
        not_solid = ~solid[element]
        colours[not_solid, :3] += LIGHTER_OUTSIDE_SOLIDS * (1 - colours[not_solid, :3])
        ax.add_collection(PolyCollection(cut, facecolors=colours, edgecolors=colours, linewidths=0.2))
        if wireframe:
            ax.add_collection(PolyCollection(cut, facecolors="none", edgecolors=WIREFRAME, linewidths=0.4))
        pml_cut = in_pml[element]
        if pml_cut.any():
            # Over the wireframe: below it, a fine mesh's lines hide the hatch. The hatch colour follows the edge
            # colour; linewidth 0 keeps the edges themselves hidden.
            ax.add_collection(_pml_hatch(PolyCollection, cut[pml_cut]))
        for triangles, style in (
            (region_faces, dict(colors="0.75", linewidths=0.9, linestyles=(0, (4, 3)))),
            (material_faces, dict(colors="black", linewidths=1.4)),
        ):
            segments = _slice_triangles(coordinates[triangles], normal, value)
            if len(segments):
                ax.add_collection(LineCollection(segments[:, :, [a, b]], **style))
        if features == "kinds":
            centre = (low + high) / 2
            drawn = _drawn_features(model, normal, value, centre)
        else:
            drawn = [m.feature for m in report.features] if features == "all" else []
        for feature in drawn:
            for line in feature.sample_lines(20):
                colour = "red" if id(feature) in low_features else "white"
                ax.plot(line[:, a], line[:, b], color=colour, linewidth=1.2, path_effects=outline)
        ax.set_xlim(low[a], high[a])
        ax.set_ylim(low[b], high[b])
        ax.set_aspect("equal")
        if scale_bar:
            draw_scale_bar(ax, "black")
        ax.set_xlabel(f"{AXES[a]} (µm)")
        ax.set_ylabel(f"{AXES[b]} (µm)")
        ax.set_title(f"cut at {axis} = {value * 1e3:.3g} nm", fontsize=TITLE_SIZE)
    colorbar = figure.colorbar(
        ScalarMappable(norm, colour_map), ax=list(axes), label="element size (µm)", shrink=0.6, aspect=30, pad=0.02
    )
    inward_ticks(*axes, colorbar.ax)
    swatch = np.array(colour_map(0.5))
    lighter = swatch.copy()
    lighter[:3] += LIGHTER_OUTSIDE_SOLIDS * (1 - lighter[:3])
    legend = []
    if solid.any():
        legend += [Patch(facecolor=swatch, label="solid"), Patch(facecolor=lighter, label="air (lighter)")]
    if in_pml.any():
        legend.append(_pml_hatch(Patch))
        legend[-1].set_label("PML")
    legend.append(Line2D([], [], color="black", linewidth=1.4, label="material boundary"))
    if len(region_faces):
        legend.append(Line2D([], [], color="0.75", linewidth=0.9, linestyle=(0, (4, 3)), label="region boundary"))
    if report.features and features:
        label = "feature"
        if features == "kinds" and len(drawn) < len(report.features):
            label = f"feature: one of each kind ({len(drawn)} of {len(report.features)})"
        legend.append(Line2D([], [], color="white", linewidth=1.2, path_effects=outline, label=label))
    if low_features:
        legend.append(Line2D([], [], color="red", linewidth=1.2, path_effects=outline, label="feature below target"))
    constrained = type(figure.get_layout_engine()).__name__ == "ConstrainedLayoutEngine"
    figure.legend(
        handles=legend,
        loc="outside lower center" if constrained else "lower center",
        ncol=len(legend),
        facecolor="0.6",  # grey, so that the white feature line shows
        edgecolor="none",
        fontsize=LEGEND_SIZE,
    )
    mesh_status(figure, report)
    return figure


AIR_COLOUR = "#eef3f8"
SOLID_COLOURS = ("#7f9cbf", "#c9a46b", "#8fb58a", "#b88aa8", "#9a9a9a")  # one per material but air, in order
AIR_NAMES = ("air", "vacuum")


def is_air(material: Material) -> bool:
    """Whether a material is drawn as air in the cuts.

    Parameters
    ----------
    material : Material
        The material of a region.

    Returns
    -------
    bool
        True if it is not a solid and is named air or vacuum (``Air()``, ``Vacuum()``).
    """
    return not material.is_solid and material.name.lower() in AIR_NAMES


PORT_COLOUR = "tab:orange"


def show_geometry(
    model: Model,
    planes: Sequence[tuple[str, float]] | None = None,
    axes: Axes | Sequence[Axes] | np.ndarray | None = None,
    scale_bar: bool = True,
    ports: bool = True,
) -> Figure:
    """Cuts through the model coloured by material: what is simulated, where `show_mesh` shows how it is meshed.

    Each material gets a colour, the solids first, then the others (a fluid, a substrate without elastic
    constants); air and vacuum are pale. PML regions are hatched (``\\``) over their material's colour. Black
    lines are boundaries between materials (and free surfaces), dashed grey ones between regions of the same
    material. Only the part of the structure in the model is drawn: an octant is an octant.

    Parameters
    ----------
    model : Model
        The meshed structure.
    planes : list of (str, float), optional
        As for `show_mesh` (default: the structure's ``views``, or its mirror planes z = 0 and y = 0).
    axes : matplotlib.axes.Axes or sequence of Axes, optional
        The axes to draw the cuts on, one per plane. Default: a new figure.
    scale_bar : bool, default True
        A scale bar in each cut.
    ports : bool, default True
        Mark each port of a driven problem (``Structure.ports``): its slab shaded (where its guided mode is found,
        as a Bloch mode of the slab), the cut where it launches (solid, named, with the way it launches) and the
        cut where it measures what leaves (dashed). Launching and measuring happen on those planes, within the
        port's window if it has one.

    Returns
    -------
    matplotlib.figure.Figure
        The figure; ``figure.axes[i]`` is the cut through ``planes[i]``, to draw on.
    """
    from matplotlib.collections import LineCollection, PolyCollection
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch

    mesh, structure = model.mesh, model.structure
    geometry = element_geometry(mesh)
    coordinates = np.array(mesh.ngmesh.Coordinates())
    low, high = coordinates.min(axis=0), coordinates.max(axis=0)
    planes = planes or structure.views or _default_planes(mesh, geometry, coordinates, structure)
    figure, axes = _cut_axes(planes, low, high, axes, colour_bar=False)
    roles = structure.roles()
    solid_names, medium_names = [], []
    for region, material in structure.materials.items():
        names = solid_names if material.is_solid else medium_names
        if not is_air(material) and material.name not in names:
            names.append(material.name)
    named = solid_names + medium_names
    colour_of = {name: SOLID_COLOURS[i % len(SOLID_COLOURS)] for i, name in enumerate(named)}
    region_colour = {
        region: colour_of.get(material.name, AIR_COLOUR) for region, material in structure.materials.items()
    }
    region = np.asarray(geometry["region"])
    in_pml = np.isin(region, [r for r, role in roles.items() if role.startswith("pml")])
    material_faces, region_faces = _interface_triangles(mesh, structure)
    for ax, (axis, value) in zip(axes, planes):
        normal = AXES.index(axis)
        a, b = other_axes(normal)
        element, polygons = _slice_elements(mesh, coordinates, normal, value)
        cut = polygons[:, :, [a, b]]
        colours = [region_colour.get(r, AIR_COLOUR) for r in region[element]]
        ax.add_collection(PolyCollection(cut, facecolors=colours, edgecolors=colours, linewidths=0.3))
        if in_pml[element].any():
            ax.add_collection(_pml_hatch(PolyCollection, cut[in_pml[element]]))
        for triangles, style in (
            (region_faces, dict(colors="0.6", linewidths=0.9, linestyles=(0, (4, 3)))),
            (material_faces, dict(colors="black", linewidths=1.2)),
        ):
            segments = _slice_triangles(coordinates[triangles], normal, value)
            if len(segments):
                ax.add_collection(LineCollection(segments[:, :, [a, b]], **style))
        ax.set_xlim(low[a], high[a])
        ax.set_ylim(low[b], high[b])
        if ports:
            for port in structure.ports:
                along = AXES.index(port.axis)
                if along not in (a, b):
                    continue
                port_low, port_high = port.box
                if not port_low[normal] <= value <= port_high[normal]:
                    continue
                span, line = (ax.axvspan, ax.axvline) if along == a else (ax.axhspan, ax.axhline)
                across = b if along == a else a  # the port's window across the waveguide, as shares of the axis
                ends = np.clip([port_low[across], port_high[across]], low[across], high[across])
                shares = (ends - low[across]) / (high[across] - low[across])
                span(*port.slab, *shares, color=PORT_COLOUR, alpha=0.15, linewidth=0)
                line(port.position, *shares, color=PORT_COLOUR, linewidth=1.8)
                line(port.measuring_cut, *shares, color=PORT_COLOUR, linewidth=1.2, linestyle=(0, (4, 2)))
                arrow = {(0, 1): "→", (0, -1): "←", (1, 1): "↑", (1, -1): "↓"}[(0 if along == a else 1, port.direction)]
                where = (port.position, ends[1]) if along == a else (ends[1], port.position)
                ax.annotate(
                    f"{port.name} {arrow}",
                    where,
                    xytext=(0, -3) if along == a else (-3, 0),
                    textcoords="offset points",
                    ha="center" if along == a else "right",
                    va="top" if along == a else "center",
                    fontsize=LEGEND_SIZE,
                    color="black",
                )
        ax.set_aspect("equal")
        if scale_bar:
            draw_scale_bar(ax, "black")
        ax.set_xlabel(f"{AXES[a]} (µm)")
        ax.set_ylabel(f"{AXES[b]} (µm)")
        ax.set_title(f"cut at {axis} = {value * 1e3:.3g} nm", fontsize=TITLE_SIZE)
    inward_ticks(*axes)
    legend = [Patch(facecolor=colour_of[name], label=name) for name in named]
    airs = sorted({m.name.lower() for m in structure.materials.values() if is_air(m)})
    if airs:
        legend.append(Patch(facecolor=AIR_COLOUR, edgecolor="0.6", label=" / ".join(airs)))
    if in_pml.any():
        legend.append(_pml_hatch(Patch))
        legend[-1].set_label("PML")
    if ports and structure.ports:
        legend += [
            Patch(facecolor=PORT_COLOUR, alpha=0.15, label="port slab: its mode is found here"),
            Line2D([], [], color=PORT_COLOUR, linewidth=1.8, label="launching cut (→ the way)"),
            Line2D([], [], color=PORT_COLOUR, linewidth=1.2, linestyle=(0, (4, 2)), label="measuring cut"),
        ]
    legend.append(Line2D([], [], color="black", linewidth=1.2, label="material boundary"))
    constrained = type(figure.get_layout_engine()).__name__ == "ConstrainedLayoutEngine"
    figure.legend(
        handles=legend,
        loc="outside lower center" if constrained else "lower center",
        ncol=min(len(legend), 4),
        frameon=False,
        fontsize=LEGEND_SIZE,
    )
    figure.suptitle(structure.name, fontsize=TITLE_SIZE)
    return figure


def _cut_axes(
    planes: Sequence[tuple[str, float]],
    low: NDArray[np.floating],
    high: NDArray[np.floating],
    axes: Axes | Sequence[Axes] | np.ndarray | None = None,
    colour_bar: bool = True,
) -> tuple[Figure, np.ndarray]:
    """(figure, axes) for one cut per plane: tall cuts (a unit cell) side by side, wide cuts (a cavity) above each
    other, sized to their aspect; or the figure of the given axes."""
    import matplotlib.pyplot as plt

    if axes is not None:
        axes = np.atleast_1d(axes)
        return axes[0].figure, axes
    aspects = []
    for axis, _ in planes:
        a, b = other_axes(axis)
        aspects.append((high[b] - low[b]) / max(high[a] - low[a], 1e-12))
    extra = 1.2 if colour_bar else 0.4
    if np.mean(aspects) > 1:
        height = 5.0
        widths = [height / aspect + 0.8 for aspect in aspects]
        figure, axes = plt.subplots(
            1,
            len(planes),
            figsize=(min(sum(widths) + extra, 14), height + 1.2),
            squeeze=False,
            gridspec_kw={"width_ratios": widths},
            layout="constrained",
        )
        return figure, axes[0]
    width = 10.0
    heights = [min(width * aspect, 6) + 0.8 for aspect in aspects]
    figure, axes = plt.subplots(
        len(planes),
        1,
        figsize=(width, sum(heights) + 1.0),
        squeeze=False,
        gridspec_kw={"height_ratios": heights},
        layout="constrained",
    )
    return figure, axes[:, 0]
