"""The field of a mode in a plane, on the slice of the mesh itself (field_cut), and the figures made of such cuts:
plot_modes (ModeSet.plot) and animate_modes (ModeSet.animate)."""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np

from ..mesh.measurements import _element_regions, element_geometry
from ..units import AXES, FREQUENCY_UNITS, other_axes
from .cuts import _default_planes, _interface_triangles, _slice_triangles, side_of_plane
from .style import TITLE_SIZE, draw_scale_bar, inward_ticks, mesh_status

if TYPE_CHECKING:
    from collections.abc import Sequence
    from pathlib import Path
    from typing import Any

    from matplotlib.axes import Axes
    from matplotlib.collections import Collection
    from matplotlib.figure import Figure
    from numpy.typing import NDArray

    from ..model import Model, Structure
    from ..results import Mode, ModeSet

FIELD_QUANTITIES = {"optics": ("|E|", "Ex", "Ey", "Ez"), "mechanics": ("|u|", "ux", "uy", "uz")}


def field_cut(
    model: Model, mode: Mode, plane: tuple[str, float], points: int = 400, unfold: bool = True
) -> tuple[NDArray[np.floating], NDArray[np.integer], np.ndarray]:
    """The complex field of a mode in one plane, on the slice of the mesh itself.

    Each element the plane crosses gives a triangle or quadrilateral; these are split into small triangles and the
    field is evaluated at their corners, inside that element. The cut follows the mesh's own material boundaries
    exactly (the outlines the plots draw are slices of the same faces), and a jump of the field between elements
    (the normal E at an interface) stays a jump: neighbouring elements do not share points.

    Parameters
    ----------
    model : Model
        The Model the mode was solved on.
    mode : Mode
        The mode.
    plane : (str, float)
        (axis, value in µm), e.g. ``("z", 0.055)``.
    points : int, default 400
        Resolution: the small triangles are at most about (longer side of the cut) / `points` across.
    unfold : bool, default True
        Mirror the cut across the model's mirror planes x = 0, y = 0, z = 0 that cross it, with the signs the
        mode's symmetry class gives each component, so that it shows the full structure.

    Returns
    -------
    xy : ndarray of float, shape (n, 2)
        The points (µm) along the plane's other two axes, in xyz order.
    triangles : ndarray of int, shape (m, 3)
        The triangles, as indices into ``xy``.
    field : ndarray of complex, shape (n, 3)
        The field at the points (E, or u for mechanics), as solved: same normalization and global phase. For
        mechanics the cut covers only the solids.

    Raises
    ------
    ValueError
        If the plane does not cut the part of the mesh that carries the mode (for mechanics: the solids).
    """
    xy, triangles, meshpoints, _, ends = _cut_points(model, mode, plane, points)
    field = _field_at_points(model, mode, meshpoints)
    if unfold:
        xy, triangles, field = _unfold(model.structure, mode, other_axes(plane[0]), ends, xy, triangles, field)
    return xy, triangles, field


def _field_at_points(model: Model, mode: Any, meshpoints: np.ndarray) -> np.ndarray:
    """The field of `mode` as it was solved, complex (n, 3), at NGSolve's mesh points (`_meshpoints`), whichever PML
    the mesh holds; the mesh is left as it was.

    An H(curl) field is mapped to the element through the PML's stretch r -> r'(r) too: E = J^-T E0, with J = dr'/dr
    and E0 the field mapped through the element's own shape alone. NGSolve 6.2.2608 applies J in integrals, but at a
    point in a PML it gives 0. So an optical mode is evaluated without a PML on the mesh, which gives E0, and J^-T is
    applied here. A displacement (H1) has no such map, and a Release has no physics: their fields are as they are.

    J is taken a hundredth of the way from the point to its element's centre. It jumps where the PML starts, and a
    point on that face can be on the wrong side of it: on a plane it counts as outside, and a curved face of the mesh
    crosses the cylinder it stands for. The normal component would then be |1 + strength| times too large there.
    Inside the PML J varies slowly: on the three-hole beam the shift moves it by 0.05% (median)."""
    from ..physics.problem import pml_set

    if getattr(mode, "physics", None) != "optics":
        return np.asarray(mode.vector()(meshpoints)).reshape(-1, 3)
    pml = model.pml("optics") or {}
    with pml_set(model.mesh, None):
        field = np.asarray(mode.vector()(meshpoints), dtype=complex).reshape(-1, 3)
        regions = _element_regions(model.mesh)[meshpoints["nr"]]
        vertex_count = np.where(element_geometry(model.mesh)["prism"][meshpoints["nr"]], 6, 4)
        for region, stretch in pml.items():
            for count, (vertices, _) in _REFERENCE_ELEMENTS.items():
                here = np.flatnonzero((regions == region) & (vertex_count == count))
                if not len(here):
                    continue
                inside = meshpoints[here]
                for name, centre in zip("xyz", np.mean(vertices, axis=0)):
                    inside[name] += 0.01 * (centre - inside[name])
                inverse = np.asarray(stretch.JacInv_CF(inside), dtype=complex).reshape(-1, 3, 3)
                field[here] = np.einsum("nji,nj->ni", inverse, field[here])
    return field


def _cut_points(
    model: Model, mode: Mode, plane: tuple[str, float], points: int
) -> tuple[NDArray[np.floating], NDArray[np.integer], np.ndarray, NDArray[np.integer], list[int]]:
    """The points of a field_cut, before any field is evaluated or the cut unfolded.

    Returns (xy (n, 2), triangles (m, 3), meshpoints (n,), the element number of each point (n,), the in-plane
    axes along which the mesh ends at 0, where field_cut may unfold the cut). The meshpoints are NGSolve's: any
    coefficient function evaluates at them inside the element the point was cut from (field_cut)."""
    axis, value = plane
    normal = AXES.index(axis)
    a, b = other_axes(normal)
    mesh, structure = model.mesh, model.structure
    coordinates = np.array(mesh.ngmesh.Coordinates())
    elements = np.asarray(mesh.ngmesh.Elements3D().NumPy()["nodes"]).astype(np.int64) - 1
    keep = np.ones(len(elements), bool)
    if mode.physics == "mechanics":
        keep = np.isin(_element_regions(mesh), structure.solid_regions())
    corners, reference, numbers = _slice_elements(coordinates, elements, keep, normal, value)
    in_plane = corners[:, :, [a, b]]
    # A plane through a vertex or an edge of the mesh cuts flat slivers off the elements that touch it there. They
    # cover nothing, but once drawn displaced (deformed) matplotlib's Gouraud shading can stretch them into streaks
    # across the figure (seen on arm64), so they are left out.
    sides = in_plane - np.roll(in_plane, 1, axis=1)
    area = 0.5 * np.abs(sides[:, 0, 0] * sides[:, 1, 1] - sides[:, 0, 1] * sides[:, 1, 0])
    longest = np.max(np.linalg.norm(sides, axis=2), axis=1)
    solid = area > 1e-6 * longest**2
    in_plane, reference, numbers = in_plane[solid], reference[solid], numbers[solid]
    if not len(in_plane):
        raise ValueError(f"The plane {axis} = {value:g} µm does not cut the {mode.physics} part of the mesh.")
    size = np.ptp(in_plane.reshape(-1, 2), axis=0).max()
    spacing = size / points
    xy, triangles, reference, numbers = _subdivide(in_plane, reference, numbers, spacing)
    point = coordinates[elements[numbers[0], 0]]
    meshpoints = _meshpoints(mesh, point, reference, numbers, (elements[numbers] >= 0).sum(axis=1))
    # Mirrored across a plane only where the mesh ends on it (the cut itself may not reach it: a hole).
    tolerance = 1e-6 * max(1.0, float(np.abs(coordinates).max()))
    ends = [c for c in (a, b) if abs(coordinates[:, c].min()) <= tolerance]
    return xy, triangles, meshpoints, numbers, ends


# The reference coordinates of the vertices of NGSolve's tetrahedra and prisms (swept PML layers), by number of
# vertices, in the order of netgen's nodes, and a split of each into tetrahedra.
_REFERENCE_ELEMENTS = {
    4: ([(1, 0, 0), (0, 1, 0), (0, 0, 1), (0, 0, 0)], [(0, 1, 2, 3)]),
    6: (
        [(1, 0, 0), (0, 1, 0), (0, 0, 0), (1, 0, 1), (0, 1, 1), (0, 0, 1)],
        [(0, 1, 2, 3), (1, 2, 3, 4), (2, 3, 4, 5)],
    ),
}


def _meshpoints(
    mesh: Any,
    point: NDArray[np.floating],
    reference: NDArray[np.floating],
    numbers: NDArray[np.integer],
    vertex_count: NDArray[np.integer],
) -> np.ndarray:
    """NGSolve's mesh points at reference coordinates (n, 3) of the elements `numbers` (tetrahedra or prisms:
    `vertex_count` 4 or 6): any coefficient function evaluates at them inside that element. `point`: any point of
    the mesh (x, y, z), for NGSolve's numpy type.

    Where the element's map is singular, the point is moved a millionth of the way toward the element's centre. A
    swept PML prism where the layers along x meet those around a beam can have five of its six corners in one plane:
    det J is then 0 on an edge, where NGSolve's H(curl) field is NaN or wrong (seen at the corner of the air box of
    Chiappina 2023's cavity), and right a millionth inside. Every other point stays put, so that a corner shared by
    two elements is evaluated at the same place in both."""
    from ngsolve import specialcf

    from ..physics.problem import pml_set

    meshpoints = np.repeat(mesh(*np.reshape(point, (3, 1))), len(numbers))
    meshpoints["x"], meshpoints["y"], meshpoints["z"] = reference.T
    meshpoints["nr"] = numbers
    with pml_set(mesh, None):  # with a PML set, NGSolve 6.2.2608 gives 0 in it
        jacobian = np.asarray(specialcf.JacobianMatrix(3)(meshpoints), dtype=complex).reshape(-1, 3, 3)
    scale = np.prod(np.linalg.norm(jacobian, axis=1), axis=1)  # |det J| at most this; equal for orthogonal columns
    singular = ~(np.abs(np.linalg.det(jacobian)) > 1e-6 * scale)  # NaN included
    if singular.any():
        centre = np.empty((int(singular.sum()), 3))
        for count, (vertices, _) in _REFERENCE_ELEMENTS.items():
            centre[vertex_count[singular] == count] = np.mean(vertices, axis=0)
        moved = reference[singular] + 1e-6 * (centre - reference[singular])
        for k, name in enumerate("xyz"):
            meshpoints[name][singular] = moved[:, k]
    return meshpoints


def _slice_elements(
    coordinates: NDArray[np.floating], elements: NDArray[np.integer], keep: NDArray[np.bool_], normal: int, value: float
) -> tuple[NDArray[np.floating], NDArray[np.floating], NDArray[np.integer]]:
    """Intersect the volume elements (netgen nodes, 0-based, -1 unused) marked `keep` with the plane
    x[normal] = value. Returns (corners (m, 3, 3), reference (m, 3, 3), numbers (m,)): triangles in space, the same
    corners in the reference coordinates of their element, and the element number. A plane on the bottom face of
    these elements (a mirror plane of an octant) cuts the elements on it, as in show_mesh (side_of_plane)."""

    tetrahedra, references, numbers = [], [], []
    vertex_count = (elements >= 0).sum(axis=1)
    unknown = set(vertex_count[keep].tolist()) - set(_REFERENCE_ELEMENTS)
    if unknown:
        raise ValueError(f"Cannot cut volume elements with {sorted(unknown)} nodes.")
    for count, (vertices, split) in _REFERENCE_ELEMENTS.items():
        chosen = np.flatnonzero(keep & (vertex_count == count))
        if not len(chosen):
            continue
        for tet in split:
            tetrahedra.append(coordinates[elements[chosen][:, tet]])
            references.append(np.broadcast_to(np.array(vertices, float)[list(tet)], (len(chosen), 4, 3)))
            numbers.append(chosen)
    nothing = np.zeros((0, 3, 3)), np.zeros((0, 3, 3)), np.zeros(0, int)
    if not tetrahedra:
        return nothing
    space, reference, numbers = np.concatenate(tetrahedra), np.concatenate(references), np.concatenate(numbers)
    distance, above = side_of_plane(space[:, :, normal], value)
    count = above.sum(axis=1)
    cut = (count > 0) & (count < 4)
    space, reference, numbers, distance, above, count = (
        x[cut] for x in (space, reference, numbers, distance, above, count)
    )
    order = np.argsort(~above, axis=1, kind="stable")  # the vertices above the plane first

    def crossing(rows, i, j):  # where edge (i, j) (columns of `order`) of the tetrahedra `rows` meets the plane
        p, q = order[rows, i], order[rows, j]
        t = (distance[rows, p] / (distance[rows, p] - distance[rows, q]))[:, None]
        return [x[rows, p] + t * (x[rows, q] - x[rows, p]) for x in (space, reference)]

    triangles = []  # (space, reference, numbers) per kind of cut
    one = count == 1  # one vertex above: a triangle on its three edges
    three = count == 3  # one below
    two = count == 2  # a quadrilateral, edges (i k), (i l), (j l), (j k) in turn, with i, j above
    for mask, edges in (
        (one, [(0, 1), (0, 2), (0, 3)]),
        (three, [(3, 0), (3, 1), (3, 2)]),
        (two, [(0, 2), (0, 3), (1, 3)]),
        (two, [(0, 2), (1, 3), (1, 2)]),
    ):
        if not mask.any():
            continue
        points = [crossing(np.flatnonzero(mask), i, j) for i, j in edges]
        triangles.append((np.stack([p[0] for p in points], 1), np.stack([p[1] for p in points], 1), numbers[mask]))
    if not triangles:  # the plane misses these elements
        return nothing
    return tuple(np.concatenate(parts) for parts in zip(*triangles))


def _subdivide(
    corners: NDArray[np.floating],
    reference: NDArray[np.floating],
    numbers: NDArray[np.integer],
    spacing: float,
    most: int = 8,
) -> tuple[NDArray[np.floating], NDArray[np.integer], NDArray[np.floating], NDArray[np.integer]]:
    """Split each triangle (corners (m, 3, 2)) into n² triangles about `spacing` across (n at most `most`).
    Returns (points (k, 2), triangles (l, 3), reference coordinates (k, 3), element numbers (k,))."""
    longest = np.max(np.linalg.norm(corners - np.roll(corners, 1, axis=1), axis=2), axis=1)
    level = np.clip(np.ceil(longest / spacing), 1, most).astype(int)
    points, triangles, references, elements, offset = [], [], [], [], 0
    for n in np.unique(level):
        chosen = level == n
        lattice = [(i, j) for j in range(n + 1) for i in range(n + 1 - j)]
        index = {ij: k for k, ij in enumerate(lattice)}
        weights = np.array([(1 - (i + j) / n, i / n, j / n) for i, j in lattice])  # of corners 0, 1, 2
        small = [(index[i, j], index[i + 1, j], index[i, j + 1]) for i, j in lattice if i + j < n]
        small += [(index[i + 1, j], index[i + 1, j + 1], index[i, j + 1]) for i, j in lattice if i + j < n - 1]
        count = int(chosen.sum())
        points.append(np.einsum("pc,tcd->tpd", weights, corners[chosen]).reshape(-1, 2))
        references.append(np.einsum("pc,tcd->tpd", weights, reference[chosen]).reshape(-1, 3))
        elements.append(np.repeat(numbers[chosen], len(lattice)))
        triangles.append(
            (np.array(small)[None] + (offset + len(lattice) * np.arange(count))[:, None, None]).reshape(-1, 3)
        )
        offset += count * len(lattice)
    return np.concatenate(points), np.concatenate(triangles), np.concatenate(references), np.concatenate(elements)


def _unfold(
    structure: Structure,
    mode: Mode,
    in_plane: Sequence[int],
    ends: Sequence[int],
    xy: np.ndarray,
    triangles: np.ndarray,
    field: np.ndarray,
    scalars: np.ndarray | None = None,
) -> tuple[np.ndarray, ...]:
    """Mirror a cut across the mirror planes x = 0, y = 0, z = 0 (those of the structure, along the axes `ends` where
    the mesh ends at 0).

    Even classes (pmc, symmetric): the field is its own mirror image, so the component normal to the plane is an
    odd function across it and the others even; odd classes (pec, antisymmetric) the other way round.
    `scalars`, values (n, ...) at the points that are their own mirror images (ε, an element number), are mirrored
    with the points and returned fourth; without them three arrays are returned."""
    try:
        parsed = structure.parse_symmetry(mode.symmetry, mode.physics)
    except ValueError:
        return (xy, triangles, field) if scalars is None else (xy, triangles, field, scalars)
    for k, c in enumerate(in_plane):
        name = AXES[c]
        if name not in structure.mirrors or c not in ends:
            continue
        even = parsed[name] in ("pmc", "symmetric")
        signs = np.array([(-1 if i == c else 1) * (1 if even else -1) for i in range(3)])
        mirrored = xy.copy()
        mirrored[:, k] *= -1
        triangles = np.concatenate([triangles, triangles + len(xy)])
        xy, field = np.concatenate([xy, mirrored]), np.concatenate([field, field * signs])
        if scalars is not None:
            scalars = np.concatenate([scalars, scalars])
    return (xy, triangles, field) if scalars is None else (xy, triangles, field, scalars)


def plot_modes(
    modes: ModeSet,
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
    """Cuts through the field of modes of a ModeSet: one panel per mode and plane.

    Parameters
    ----------
    modes : ModeSet
        The modes, with the Model they were solved on.
    which : int or sequence of int, optional
        A mode's place in the set (``modes[i]``), or a list of them. Default: all.
    quantity : str, optional
        Optics ``"|E|"`` (default), ``"Ex"``, ``"Ey"``, ``"Ez"``; mechanics ``"|u|"`` (default), ``"ux"``,
        ``"uy"``, ``"uz"``. A component is shown as its real part, after turning the global phase so that the field
        is as real as it can be (the phase of a mode is arbitrary). Each mode is scaled to its largest ``|E|`` (or
        ``|u|``) in the cuts shown.
    planes : list of (str, float), optional
        The cuts, each (axis, value in µm). Default: the structure's ``views``, else as `show_mesh`.
    unfold : bool, default True
        Show the full structure, mirrored with the mode's symmetry class (`field_cut`).
    points : int, default 400
        Resolution of the cuts: the field is drawn on triangles about (longer side) / `points` across.
    outlines : bool, default True
        Draw the material boundaries (solid lines) and where the PML starts (dashed).
    crop : float or None, default 0.01
        Zoom each mode to where ``|E|`` (or ``|u|``) is above this fraction of its largest value, with a margin;
        the same range along an axis in every cut of the mode. None or 0: the whole cut.
    deform : float, default 0.25
        Mechanics: draw each cut displaced by its in-plane displacement, scaled so that the largest ``|u|`` is this
        fraction of the cut's shorter side, and no gap or web the structure declares is drawn more than 40% closed
        (so that no part is drawn through another); the undeformed outline stays as a thin grey line. 0: no
        deformation. The sign of a mode is arbitrary: the half of the cycle in which the solids expand is shown, or
        for a mode without net expansion the half that closes the gaps and webs least.
    scale_bar : bool, default True
        A scale bar in each panel (`draw_scale_bar`).

    Returns
    -------
    matplotlib.figure.Figure
        The figure.

    Raises
    ------
    ValueError
        If the ModeSet has no model; if `quantity` is not a quantity of its physics; or if there are no modes to
        plot.
    """
    return _mode_figure(modes, which, quantity, planes, unfold, points, outlines, crop, deform, scale_bar)[0]


def _mode_figure(
    modes: ModeSet,
    which: int | Sequence[int] | None,
    quantity: str | None,
    planes: Sequence[tuple[str, float]] | None,
    unfold: bool,
    points: int,
    outlines: bool,
    crop: float | None,
    deform: float,
    scale_bar: bool,
    whole_cycle: bool = False,
    close: bool = False,
) -> tuple[Figure, list[tuple[Axes, _Cut, Collection]], dict[str, Any]]:
    """plot_modes. Returns (figure, panels, look): panels a list of (axes, _Cut, image) for every panel, look the
    colour map and limits the field is drawn with (for _shade).
    whole_cycle: the deformation is capped, and room made around it, for the whole cycle (animate_modes).
    close: the figure is closed from pyplot once made (it is drawn, but not shown in a notebook)."""
    import matplotlib.pyplot as plt

    if modes.model is None:
        raise ValueError("This ModeSet has no model, so its fields cannot be plotted.")
    physics = modes.physics
    quantity = quantity or FIELD_QUANTITIES[physics][0]
    if quantity not in FIELD_QUANTITIES[physics]:
        raise ValueError(f"Unknown quantity {quantity!r} for {physics}; use one of {FIELD_QUANTITIES[physics]}.")
    component = FIELD_QUANTITIES[physics].index(quantity) - 1  # -1: the norm
    indices = range(len(modes)) if which is None else np.atleast_1d(which)
    selected = [modes[int(i)] for i in indices]
    if not selected:
        raise ValueError("No modes to plot.")
    model = modes.model
    mesh = model.mesh
    coordinates = np.array(mesh.ngmesh.Coordinates())
    if planes is None:
        planes = model.structure.views or _default_planes(mesh, element_geometry(mesh), coordinates, model.structure)
    # the corners of the triangles between materials, and of those where a PML starts: their cuts are the outlines
    boundaries = [coordinates[t] for t in _interface_triangles(mesh, model.structure)] if outlines else []
    cuts = [_mode_cuts(model, mode, planes, component, points, unfold, crop, deform, whole_cycle) for mode in selected]

    # Wide cuts (a cavity) above each other, tall ones (a unit cell) side by side, as in show_mesh.
    aspects = [(bv[1] - bv[0]) / max(bu[1] - bu[0], 1e-12) for bu, bv in (cut.box for cut in cuts[0])]
    wide = np.mean(aspects) <= 1
    rows, columns = (len(selected) * len(planes), 1) if wide else (len(selected), len(planes))
    if wide:
        # a nearly square cut (a cross-section) gets no more height than it needs to read: at most 1.6 inches
        heights = [min(9 * aspect, 1.6) + 0.9 for aspect in aspects] * len(selected)
        figsize, ratios = (10, sum(heights) + 1.0), dict(height_ratios=heights)
    else:
        widths = [4.5 / aspect + 1.2 for aspect in aspects]
        # at least 6.5 inches, room for the title of a narrow cut: without it the layout leaves the panel no width
        figsize, ratios = (min(max(sum(widths), 6.5), 14), 5.2 * len(selected) + 1.0), dict(width_ratios=widths)
    figure, axes = plt.subplots(rows, columns, figsize=figsize, squeeze=False, gridspec_kw=ratios, layout="constrained")
    if close:
        plt.close(figure)
    panels = axes.ravel()
    drawn = []
    # the norm from dark to bright on a scale 0 to 1, a component in blue and red on a scale -1 to 1
    look = dict(cmap="inferno", vmin=0, vmax=1) if component < 0 else dict(cmap="RdBu_r", vmin=-1, vmax=1)
    line_colour = "white" if component < 0 else "black"
    unit = modes.unit()
    for m, (mode, mode_cuts) in enumerate(zip(selected, cuts)):
        for p, (plane, cut) in enumerate(zip(planes, mode_cuts)):
            ax = panels[m * len(planes) + p]
            image = _draw_cut(ax, cut, plane, look, line_colour, boundaries, model.structure, unfold, scale_bar)
            drawn.append((ax, cut, image))
            frequency = mode.frequency.real / FREQUENCY_UNITS[unit]
            deformed = ", deformed" if cut.shift is not None else ""
            text = f"{quantity} at {plane[0]} = {plane[1] * 1e3:.3g} nm{deformed}"
            # the mode in the first of its cuts, only the cut in the others; the panels in one column, centred
            mode_text = f"mode {mode.number}: {frequency:.6g} {unit}, Q {mode.Q:.3g}, {mode.symmetry_label}; "
            ax.set_title((mode_text if p == 0 else "") + text, fontsize=TITLE_SIZE, loc="left")
            ax.set_anchor("C")
            inward_ticks(ax)
    # Every panel shows the same quantity on the same scale (each mode over its own largest value): one colour bar.
    bar = figure.colorbar(image, ax=list(panels), shrink=0.6, pad=0.02, aspect=30, panchor=False)  # keep "C"
    norm_name = "|E|" if physics == "optics" else "|u|"
    bar.set_label(f"{quantity} / max {norm_name}" if component >= 0 else f"{quantity} / max", fontsize=8)
    inward_ticks(bar.ax)
    mesh_status(figure, modes.mesh_report, title=f"{physics} modes")
    return figure, drawn, look


def animate_modes(
    modes: ModeSet,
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
    """A mode going through one cycle in its cuts, as a GIF that repeats: `plot_modes`, drawn `frames` times.

    Mechanics: the cuts move, Re(u exp(-iωt)) in their plane, starting from the picture of `plot_modes`. Optics: a
    component of the field, Re(E exp(-iωt)), changes in the cuts. A mode with a high Q is a standing wave, whose
    component only fades and comes back with the other sign; in a mode that leaks, the wave is seen to travel.

    ``ModeSet.animate`` calls this. In a notebook, ``IPython.display.Image(filename=path)`` shows the GIF.

    Parameters
    ----------
    modes : ModeSet
        The modes, with the Model they were solved on.
    path : str or Path
        Where to write it, ending in .gif.
    which : int or sequence of int, default 0
        A mode's place in the set, or a list of them: one panel per mode and plane, as `plot_modes`, each mode
        through its own cycle in the same pictures.
    quantity : str, optional
        As `plot_modes`. For an optical mode a component (``"Ex"``, ``"Ey"``, ``"Ez"``): ``|E|`` is the same all
        through the cycle, so there is nothing to animate.
    planes : list of (str, float), optional
        As `plot_modes`.
    unfold : bool, default True
        As `plot_modes`.
    points : int, default 400
        As `plot_modes`.
    outlines : bool, default True
        As `plot_modes`.
    crop : float or None, default 0.01
        As `plot_modes`.
    deform : float, default 0.25
        As `plot_modes`, but capped for both halves of the cycle, so a mode may move less here than `plot_modes`
        draws it.
    scale_bar : bool, default True
        As `plot_modes`.
    frames : int, default 24
        The number of pictures in the cycle.
    fps : float, default 12
        Pictures per second: `frames` / `fps` is how long one cycle takes.
    dpi : float, default 100
        Pixels per inch of the figure: 100 gives about 1000 pixels across a cavity.

    Returns
    -------
    pathlib.Path
        The path of the GIF.

    Raises
    ------
    ValueError
        If `path` does not end in .gif; if `deform` is 0 for a mechanical mode (at rest nothing moves); if
        `quantity` is not a component for an optical mode; or as `plot_modes`.
    """
    from matplotlib.backends.backend_agg import FigureCanvasAgg

    path = _animation_path(modes, path, quantity, deform)
    figure, panels, look = _mode_figure(
        modes, which, quantity, planes, unfold, points, outlines, crop, deform, scale_bar, whole_cycle=True, close=True
    )
    canvas = FigureCanvasAgg(figure)  # pictures in memory, whatever the backend
    figure.set_dpi(dpi)
    canvas.draw()
    figure.set_layout_engine("none")  # the panels where the first picture put them: nothing jumps between pictures
    pictures = []
    for angle in 2 * np.pi * np.arange(int(frames)) / int(frames):
        for k, (ax, cut, image) in enumerate(panels):
            if cut.turning is None and cut.motion is None:
                continue  # nothing changes in this cut
            cut.at(angle)
            image.remove()
            panels[k] = (ax, cut, _shade(ax, cut, look))
        canvas.draw()
        pictures.append(np.asarray(canvas.buffer_rgba())[:, :, :3].copy())
    return write_gif(pictures, path, fps)


def _animation_path(modes: ModeSet, path: str | Path, quantity: str | None, deform: float) -> Path:
    """The path of an animation (animate_modes, view3d.animate) as a Path, once it is clear that the mode can be
    animated as asked: a GIF, a component of an optical mode, a mechanical mode deformed."""
    from pathlib import Path

    path = Path(path)
    if path.suffix.lower() != ".gif":
        raise ValueError(f"animate writes a GIF: give a path that ends in .gif, not {path.name!r}.")
    if modes.physics == "mechanics":
        if not deform:
            raise ValueError("animate needs deform > 0 for a mechanical mode: at rest nothing moves.")
    elif quantity not in FIELD_QUANTITIES[modes.physics][1:]:
        components = ", ".join(f'"{name}"' for name in FIELD_QUANTITIES[modes.physics][1:])
        raise ValueError(
            f"animate needs a component of an optical mode: quantity is one of {components}, not {quantity!r}. "
            f"{FIELD_QUANTITIES[modes.physics][0]} is the same all through the cycle."
        )
    return path


def write_gif(pictures: Sequence[NDArray[np.uint8]], path: str | Path, fps: float) -> str | Path:
    """Pictures as a GIF that repeats.

    Parameters
    ----------
    pictures : sequence of ndarray of uint8, shape (height, width, 3)
        The pictures, all the same size.
    path : str or Path
        Where to write the GIF.
    fps : float
        Pictures a second.

    Returns
    -------
    str or Path
        The path, as it was given.
    """
    from PIL import Image  # Pillow: pyvista and matplotlib need it, so it is there

    # A GIF has 256 colours. The pictures get them as one tall picture: one palette for all, so that a colour is
    # the same in every picture (palettes per picture made the background flicker).
    height = pictures[0].shape[0]
    film = Image.fromarray(np.concatenate(pictures)).quantize(256)
    cycle = [film.crop((0, k * height, film.width, (k + 1) * height)) for k in range(len(pictures))]
    cycle[0].save(path, save_all=True, append_images=cycle[1:], duration=round(1000 / fps), loop=0)
    return path


@dataclass
class _Cut:
    """One panel of plot_modes: the field of a mode in one plane, ready to draw.

    xy:        (n, 2): the points of the cut (µm), at rest
    triangles: (m, 3): the triangles between them
    values:    (n,): the quantity shown, over the mode's largest |E| or |u| in its cuts
    box:       [(low, high), (low, high)]: the part of the plane that is shown
    shift:     (n, 2): the displacement a mechanical cut is drawn with (deformed); None: at rest
    turning:   (n,) complex: a component, values = Re(turning · exp(-i angle)); None: the norm
    motion:    (n, 2) complex: shift = Re(motion · exp(-i angle)); None: not deformed
    """

    xy: np.ndarray
    triangles: np.ndarray
    values: np.ndarray
    box: list[tuple[float, float]]
    shift: np.ndarray | None = None
    turning: np.ndarray | None = None
    motion: np.ndarray | None = None

    @property
    def drawn(self) -> np.ndarray:
        """Where the points are drawn: displaced by `shift`, if any."""
        return self.xy if self.shift is None else self.xy + self.shift

    def at(self, angle: float) -> None:
        """The cut as it is `angle` (radians) into the cycle (0: as plot_modes draws it)."""
        turn = np.exp(-1j * angle)
        if self.turning is not None:
            self.values = np.real(self.turning * turn)
        if self.motion is not None:
            self.shift = np.real(self.motion * turn)


def _mode_cuts(
    model: Model,
    mode: Mode,
    planes: Sequence[tuple[str, float]],
    component: int,
    points: int,
    unfold: bool,
    crop: float | None,
    deform: float,
    whole_cycle: bool = False,
) -> list[_Cut]:
    """The cuts of one mode, one _Cut per plane (the arguments are plot_modes'; component: 0, 1, 2 for x, y, z, or
    -1 for the norm).

    The field is sampled in every plane (field_cut), its global phase turned so that it is as real as it can be,
    and scaled to its largest norm in these cuts. Each cut is cropped to where the field is above `crop`, with a
    margin. A mechanical cut gets the displacement it is drawn with, and room around what is drawn.
    whole_cycle: the deformation is capped for both halves of the cycle, and the room is around where the cut is
    drawn at any time in it, so that the box stays the same while the cut moves.
    """
    sampled = [field_cut(model, mode, plane, points, unfold) for plane in planes]
    squares = sum(np.sum(f**2) for _, _, f in sampled)
    phase = np.exp(-0.5j * np.angle(squares))  # makes Σ field² real: the field as real as it can be
    largest = max(np.max(np.sqrt(np.sum(np.abs(f) ** 2, axis=1))) for _, _, f in sampled)
    closing = []
    if mode.physics == "mechanics":  # deformed or not: a component (uy) has the same sign either way
        phase, closing = _drawn_phase(model, mode, phase, largest)
    norms = [np.sqrt(np.sum(np.abs(f) ** 2, axis=1)) / largest for _, _, f in sampled]
    # where the field is above `crop`: the same range along an axis in every cut of the mode
    ranges = _extent_along_axes(planes, [xy[norm > crop] if crop else xy for (xy, _, _), norm in zip(sampled, norms)])
    cuts = []
    for (axis, _), (xy, triangles, f), norm in zip(planes, sampled, norms):
        turning = None if component < 0 else phase * f[:, component] / largest
        values = norm if component < 0 else np.real(turning)
        step = np.ptp(xy, axis=0).max() / points
        box = []
        for k, c in enumerate(other_axes(axis)):
            start, end = xy[:, k].min(), xy[:, k].max()
            low, high = ranges.get(c, (start, end))
            margin = 0.1 * (high - low) + 2 * step
            box.append((max(low - margin, start), min(high + margin, end)))
        cuts.append(_Cut(xy, triangles, values, box, turning=turning))
    if mode.physics == "mechanics":
        shortest = min(min(high - low for low, high in cut.box) for cut in cuts)
        if deform:
            # no gap or web drawn more than 40% closed, so that the drawing never moves one part through another
            # (the beams of a zipper across their gap)
            halves = (1, -1) if whole_cycle else (1,)  # -1: the half of the cycle that plot_modes does not draw
            scale = min(deform * shortest / largest, *(_allowed(closing, half) for half in halves))
            for cut, (axis, _), (_, _, f) in zip(cuts, planes, sampled):
                cut.motion = phase * f[:, other_axes(axis)] * scale
                cut.shift = np.real(cut.motion)
        # The cut covers only the solids, so the box ends at their edge: widen it to what is drawn (deformed),
        # the same along an axis in every cut, with room around: a fifth of the cut's shorter side, the most any
        # cut along that axis asks for.
        shown = []
        for cut in cuts:
            inside = np.all([(cut.xy[:, k] >= cut.box[k][0]) & (cut.xy[:, k] <= cut.box[k][1]) for k in (0, 1)], axis=0)
            drawn = cut.drawn[inside]
            if whole_cycle and cut.motion is not None:
                # Re(z exp(-i angle)) along an axis is never further than |z| from rest, and gets there
                swing = np.abs(cut.motion[inside])
                drawn = np.vstack([cut.xy[inside] - swing, cut.xy[inside] + swing])
            shown.append(np.vstack([drawn, np.transpose(cut.box)]))  # and the box's own corners
        reach = _extent_along_axes(planes, shown)
        room = {}
        for axis, _ in planes:
            sides = [reach[c][1] - reach[c][0] for c in other_axes(axis)]
            for c in other_axes(axis):
                room[c] = max(room.get(c, 0.0), 0.2 * min(sides))
        for cut, (axis, _) in zip(cuts, planes):
            cut.box = [(reach[c][0] - room[c], reach[c][1] + room[c]) for c in other_axes(axis)]
            # A strip (a long beam seen from above, or from the side) at least an eighth as high as it is long, so
            # that its motion and the ticks of its short axis can be read: only empty room is added, so this cut
            # alone, about its middle.
            sides = [high - low for low, high in cut.box]
            short = int(np.argmin(sides))
            if sides[short] < max(sides) / 8:
                middle = sum(cut.box[short]) / 2
                cut.box[short] = (middle - max(sides) / 16, middle + max(sides) / 16)
    return cuts


def _drawn_phase(
    model: Model, mode: Mode, phase: complex, largest: float
) -> tuple[complex, list[NDArray[np.floating]]]:
    """The phase a mechanical mode is drawn with, phase or -phase, and its gaps and webs (_closing) at that phase.

    The sign of a mode is arbitrary (it differs between computers): the half of the cycle in which the structure
    extends (its volume grows), the same everywhere. Where that is not defined (an odd class, or no net change), the
    half in which the gaps and webs close least, so that it can be drawn largest."""
    closing = _closing(model, mode, phase, largest)
    growth = _volume_change(model, mode, phase)
    if growth is not None:
        other_half = growth < 0  # the structure shrinks at this phase
    else:
        other_half = _allowed(closing, -1) > _allowed(closing, 1)  # the gaps and webs close less at -phase
    if other_half:
        return -phase, [-rates for rates in closing]
    return phase, closing


def _volume_change(model: Model, mode: Mode, phase: complex) -> float | None:
    """∫ div Re(phase · u) dV over the solids outside the PML: positive when the drawn half of the cycle extends
    the structure. None when that does not say: in a class odd in some mirror plane the full structure's volume does
    not change (the part modelled says nothing about it), and a change below 1e-3 of ∫ |div u| is none."""
    from ngsolve import CF, Grad, Integrate, Norm

    structure = model.structure
    try:
        symmetry = structure.parse_symmetry(mode.symmetry, mode.physics)
    except ValueError:
        return None
    if any(condition != "symmetric" for condition in symmetry.values()):
        return None
    solids = [region for region, role in structure.roles().items() if role == "solid"]
    if not solids:
        return None
    divergence = sum(Grad(component)[k] for k, component in enumerate(mode.field.components))
    where = model.mesh.Materials("|".join(solids))
    change, size = Integrate(CF((divergence, Norm(divergence))), model.mesh, definedon=where)
    change = float(np.real(phase * change))
    return change if abs(change) > 1e-3 * abs(size) else None


# How far a gap or web may be drawn closed: so that no part of a deformed mechanical mode is drawn through another.
_MOST_CLOSED = 0.4


def _closing(model: Model, mode: Mode, phase: complex, largest: float) -> list[NDArray[np.floating]]:
    """How the gaps and webs the structure declares change as a mechanical mode is drawn (plot_modes, deform): for
    each, an array with the relative change in length of each of its segments per unit of drawn scale (the drawn
    displacement is Re(phase · u) · scale, in µm); negative: it closes.

    Each segment's ends are probed just inside the solid on either side (a gap's ends: just outside the segment, a
    web's: just inside it). An end on a mirror plane across which the segment runs stands for the full feature,
    mirrored: it does not move along the segment in an even class (symmetric), and the feature keeps its length in
    an odd one. A segment that cannot be probed counts as closing by the largest |u| (as if the whole motion went
    into it), whichever the sign."""

    mesh, structure = model.mesh, model.structure
    solids = set(structure.solid_regions())
    regions = _element_regions(mesh)
    try:
        symmetry = structure.parse_symmetry(mode.symmetry, mode.physics)
    except ValueError:
        symmetry = {}
    field = mode.vector()

    def displacement(point):  # Re(phase u) at a point in a solid, or None
        located = mesh(*point)
        if located.nr < 0 or regions[located.nr] not in solids:
            return None
        return np.real(phase * np.asarray(field(located), dtype=complex))

    closing = []
    for feature in structure.features:
        if feature.kind != "across" or feature.group not in ("gap", "web"):
            continue
        rates = []
        for start, end in feature.segments:
            start, end = np.asarray(start, float), np.asarray(end, float)
            length = np.linalg.norm(end - start)
            along = (end - start) / length
            step = (1 if feature.region in solids else -1) * 1e-3 * length  # into the solid at each end
            moves, mirrored_odd = [], False
            for point, inward in ((start, along), (end, -along)):
                plane = [c for c in range(3) if AXES[c] in structure.mirrors and abs(point[c]) < 1e-9 * length]
                plane = [c for c in plane if abs(along[c]) > 0.99]
                if plane:  # on a mirror plane, across it
                    mirrored_odd |= symmetry.get(AXES[plane[0]]) not in ("symmetric", None)
                    moves.append(np.zeros(3))
                else:
                    moves.append(displacement(point + step * inward))
            if mirrored_odd:
                rates.append(0.0)
            elif any(move is None for move in moves):
                rates += [-largest / length, largest / length]
            else:
                rates.append((moves[1] - moves[0]) @ along / length)
        closing.append(np.array(rates))
    return closing


def _allowed(closing: Sequence[NDArray[np.floating]], sign: int) -> float:
    """The largest drawn scale at which no gap or web is more than _MOST_CLOSED closed (_closing), with the
    displacement drawn with this sign."""
    most = [-(sign * rates).min() for rates in closing if len(rates)]
    return min([np.inf] + [_MOST_CLOSED / rate for rate in most if rate > 0])


def _extent_along_axes(
    planes: Sequence[tuple[str, float]], point_sets: Sequence[np.ndarray]
) -> dict[int, tuple[float, float]]:
    """{axis index: (low, high)} of points given per plane, each set (n, 2) along its plane's two axes: the extent
    along x, y and z over all the planes that hold that axis. A plane without points does not count."""
    extent = {}
    for (axis, _), points in zip(planes, point_sets):
        if len(points) == 0:
            continue
        for k, c in enumerate(other_axes(axis)):
            low, high = points[:, k].min(), points[:, k].max()
            old = extent.get(c, (low, high))
            extent[c] = (min(old[0], low), max(old[1], high))
    return extent


def _draw_cut(
    ax: Axes,
    cut: _Cut,
    plane: tuple[str, float],
    look: dict[str, Any],
    line_colour: str,
    boundaries: Sequence[np.ndarray],
    structure: Structure,
    unfold: bool,
    scale_bar: bool,
) -> Collection:
    """Draw one _Cut on an axes: the field, smoothly shaded, the outlines on top, labels and scale bar. Returns
    the image, for the colour bar.

    look: colour map and limits, for tripcolor; boundaries: the corners (n, 3, 3) of the triangles between
    materials (their cut is drawn solid) and of those where a PML starts (dashed); none: no outlines.
    """
    from matplotlib.collections import LineCollection

    axis, value = plane
    a, b = other_axes(axis)
    image = _shade(ax, cut, look)
    styles = (dict(linewidths=0.8), dict(linewidths=0.6, linestyles="--"))
    if cut.shift is not None:  # the outline at rest, as a reference
        styles = (dict(linewidths=0.5, colors="0.6"), dict(linewidths=0.5, colors="0.6", linestyles="--"))
    for corners, style in zip(boundaries, styles):
        segments = _slice_triangles(corners, AXES.index(axis), value)[:, :, [a, b]] if len(corners) else []
        if not len(segments):
            continue
        if unfold:
            segments = _mirror_segments(segments, (a, b), cut.xy, structure)
        ax.add_collection(LineCollection(segments, **{"colors": line_colour, **style}))
    ax.set_xlim(*cut.box[0])
    ax.set_ylim(*cut.box[1])
    ax.set_aspect("equal")
    if scale_bar:
        draw_scale_bar(ax, line_colour)
    ax.set_xlabel(f"{AXES[a]} (µm)")
    ax.set_ylabel(f"{AXES[b]} (µm)")
    return image


def _shade(ax: Axes, cut: _Cut, look: dict[str, Any]) -> Collection:
    """The field of a cut on an axes, smoothly shaded where its points are drawn. Returns the image. (Under the
    outlines whenever it is drawn: a collection of lines has a higher zorder.)"""
    from matplotlib.tri import Triangulation

    return ax.tripcolor(
        Triangulation(cut.drawn[:, 0], cut.drawn[:, 1], cut.triangles),
        cut.values,
        shading="gouraud",
        rasterized=True,
        **look,
    )


def _mirror_segments(segments: np.ndarray, in_plane: Sequence[int], xy: np.ndarray, structure: Structure) -> np.ndarray:
    """The boundary segments of a cut, mirrored like the cut (field_cut, unfold)."""
    for k, c in enumerate(in_plane):
        if AXES[c] in structure.mirrors and xy[:, k].min() < 0:
            mirrored = segments.copy()
            mirrored[:, :, k] *= -1
            segments = np.concatenate([segments, mirrored])
    return segments
