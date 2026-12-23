"""3D views of a mesh and of a mode, to rotate and zoom (a prototype, with PyVista).

The cuts of show_mesh and plot_modes stay the record of a result; these views are for looking around. They need
the optional package pyvista: ``pip install pyvista``, or ``pip install "pyvista[jupyter]"`` for a view inside a
notebook.

>>> from phofo_sim import view3d
>>> view3d.show_mesh(model).show()
>>> view3d.plot_mode(mechanical, which=0).show()
>>> view3d.animate(mechanical, "mode.gif", which=0)
>>> view3d.plot_release(released, colour="uz").show()  # the shape a mechanics.release leaves
>>> view3d.plot_release(released, colour="von Mises", before=True)  # the stress before it
>>> view3d.save_html(view3d.plot_release(released), "release.html")  # any view as a page for a browser

show_mesh, plot_mode and plot_release return a pyvista.Plotter: ``.show()`` opens the view (in a notebook: in the
cell's output; from a script: in a window of its own), ``.screenshot("mode.png")`` writes a picture, and
``view3d.save_html(plotter, "mode.html")`` a page that any browser opens, to rotate and zoom without Python.
animate writes a mode going through its cycle: a mechanical mode moving, or a component of an optical field
changing on its cuts.

What is drawn is the straight-sided mesh, with the field sampled at its vertices and linear in between: coarser
than the cuts, which sample inside each curved element.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from types import SimpleNamespace
from typing import TYPE_CHECKING

import numpy as np

from ..mesh.measurements import _element_regions, element_geometry
from ..messages import mesh_status_line
from ..units import AXES, FREQUENCY_UNITS
from .cuts import _default_planes
from .mesh import AIR_COLOUR, COLOUR_MAP_START, LIGHTER_OUTSIDE_SOLIDS, SOLID_COLOURS
from .modes import (
    _REFERENCE_ELEMENTS,
    FIELD_QUANTITIES,
    _allowed,
    _animation_path,
    _drawn_phase,
    _field_at_points,
    _meshpoints,
    write_gif,
)

if TYPE_CHECKING:
    from collections.abc import Callable, Mapping, Sequence
    from types import ModuleType
    from typing import Any, Literal

    from ngsolve import CoefficientFunction, Mesh
    from numpy.typing import ArrayLike, NDArray
    from pyvista import Plotter, PolyData, UnstructuredGrid

    from ..model import Model, Structure
    from ..physics.mechanics.release import Release
    from ..results import Mode, ModeSet

BACKGROUND = "white"
REST_COLOUR = (0.45, 0.45, 0.45)  # the outline of the structure at rest, and of the solids around an optical field
EDGE_COLOUR = (0.15, 0.15, 0.15)  # the element edges
FONT_SIZE = 9


def _pyvista() -> ModuleType:
    try:
        import pyvista
    except ImportError as error:
        raise ImportError(
            'The 3D views need the package pyvista: pip install pyvista (in a notebook: pip install "pyvista[jupyter]").'
        ) from error
    return pyvista


# ------------------------------------------------------------------------------------- from the mesh to a grid


@dataclass
class _Part:
    """Some of the volume elements of a mesh, with points of their own (so a field may jump between two parts)."""

    points: np.ndarray  # (n, 3), µm
    tetrahedra: np.ndarray  # (t, 4): indices into points
    prisms: np.ndarray  # (p, 6)
    tetrahedron_data: dict[str, np.ndarray] = field(default_factory=dict)  # {name: (t,)}
    prism_data: dict[str, np.ndarray] = field(default_factory=dict)  # {name: (p,)}
    vector: np.ndarray | None = None  # (n, 3) complex: a field at the points
    tensor: np.ndarray | None = None  # (n, 6): a symmetric tensor at the points, Voigt (xx, yy, zz, yz, xz, xy)


VOIGT_PAIRS = ((0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1))  # the axes of each Voigt component


def _mesh_arrays(mesh: Mesh) -> tuple[NDArray[np.floating], NDArray[np.integer]]:
    """(coordinates (n, 3), nodes (m, k) 0-based with -1 where unused) of the volume elements."""
    coordinates = np.array([p.p for p in mesh.ngmesh.Points()])
    nodes = np.asarray(mesh.ngmesh.Elements3D().NumPy()["nodes"]).astype(np.int64) - 1
    return coordinates, nodes


def _part(
    coordinates: NDArray[np.floating],
    nodes: NDArray[np.integer],
    chosen: NDArray[np.integer],
    cell_data: Mapping[str, np.ndarray] | None = None,
) -> tuple[_Part, NDArray[np.integer], NDArray[np.integer]]:
    """The elements numbered `chosen` as a _Part, with cell_data ({name: one value per element of the mesh}).
    Also returns, for each of its points, one of the chosen elements that has it as a corner and which corner it
    is there: where to evaluate a field at that point (_field_at)."""
    count = (nodes[chosen] >= 0).sum(axis=1)
    unknown = set(count.tolist()) - set(_REFERENCE_ELEMENTS)
    if unknown:
        raise ValueError(f"Cannot draw volume elements with {sorted(unknown)} nodes.")
    tetrahedra, prisms = chosen[count == 4], chosen[count == 6]
    vertex = np.concatenate([nodes[tetrahedra, :4].ravel(), nodes[prisms, :6].ravel()])
    element = np.concatenate([np.repeat(tetrahedra, 4), np.repeat(prisms, 6)])
    corner = np.concatenate([np.tile(np.arange(4), len(tetrahedra)), np.tile(np.arange(6), len(prisms))])
    vertices, first, index = np.unique(vertex, return_index=True, return_inverse=True)
    split = 4 * len(tetrahedra)
    part = _Part(coordinates[vertices], index[:split].reshape(-1, 4), index[split:].reshape(-1, 6))
    for name, values in (cell_data or {}).items():
        part.tetrahedron_data[name], part.prism_data[name] = values[tetrahedra], values[prisms]
    return part, element[first], corner[first]


def _field_at(
    model: Model,
    mode: Mode | Release,
    coordinates: NDArray[np.floating],
    nodes: NDArray[np.integer],
    elements: NDArray[np.integer],
    corners: NDArray[np.integer],
) -> np.ndarray:
    """The field of a mode (complex, (n, 3)) at corner `corners[i]` of element `elements[i]`, evaluated inside
    that element, in a PML too (as plotting.field_cut does)."""
    return _field_at_points(model, mode, _corner_points(model, coordinates, nodes, elements, corners))


def _averaged_at(
    model: Model,
    function: CoefficientFunction,
    coordinates: NDArray[np.floating],
    nodes: NDArray[np.integer],
    chosen: NDArray[np.integer],
    components: int,
) -> NDArray[np.floating]:
    """A coefficient function of `components` values at the points of _part(coordinates, nodes, chosen), (n,
    components): at each point the mean over the chosen elements that have it as a corner. For a field that jumps
    from element to element, as the stress of a release (discontinuous elements)."""
    count = (nodes[chosen] >= 0).sum(axis=1)
    elements, corners, vertices = [], [], []
    for vertices_of in _REFERENCE_ELEMENTS:
        these = chosen[count == vertices_of]
        elements.append(np.repeat(these, vertices_of))
        corners.append(np.tile(np.arange(vertices_of), len(these)))
        vertices.append(nodes[these, :vertices_of].ravel())
    elements, corners, vertices = (np.concatenate(a) for a in (elements, corners, vertices))
    values = _evaluated_at(model, function, coordinates, nodes, elements, corners).real.reshape(-1, components)
    _, index, counted = np.unique(vertices, return_inverse=True, return_counts=True)  # the points of _part, in order
    total = np.zeros((len(counted), components))
    np.add.at(total, index, values)
    return total / counted[:, None]


def _evaluated_at(
    model: Model,
    function: CoefficientFunction,
    coordinates: NDArray[np.floating],
    nodes: NDArray[np.integer],
    elements: NDArray[np.integer],
    corners: NDArray[np.integer],
) -> np.ndarray:
    """A coefficient function at corner `corners[i]` of element `elements[i]`, evaluated inside that element."""
    return np.asarray(function(_corner_points(model, coordinates, nodes, elements, corners)))


def _corner_points(
    model: Model,
    coordinates: NDArray[np.floating],
    nodes: NDArray[np.integer],
    elements: NDArray[np.integer],
    corners: NDArray[np.integer],
) -> np.ndarray:
    """NGSolve's mesh points at corner `corners[i]` of element `elements[i]`, inside that element."""
    count = (nodes[elements] >= 0).sum(axis=1)
    reference = np.empty((len(elements), 3))
    for vertices_of, (vertices, _) in _REFERENCE_ELEMENTS.items():
        chosen = count == vertices_of
        reference[chosen] = np.array(vertices, float)[corners[chosen]]
    return _meshpoints(model.mesh, coordinates[nodes[elements[0], 0]], reference, elements, count)


def _mirrored_axes(structure: Structure, coordinates: NDArray[np.floating]) -> tuple[list[int], float]:
    """(axes, tolerance): the axes (0, 1, 2) of the structure's mirror planes x = 0, y = 0, z = 0 on which the mesh
    ends (coordinates: its points), across which a view is unfolded, and how far from such a plane a point still
    counts as on it."""
    tolerance = 1e-6 * max(1.0, float(np.abs(coordinates).max()))
    low = coordinates.min(axis=0)
    return [c for c, name in enumerate(AXES) if name in structure.mirrors and abs(low[c]) <= tolerance], tolerance


def _unfold(
    part: _Part,
    structure: Structure,
    coordinates: NDArray[np.floating],
    mode: Mode | SimpleNamespace | None = None,
    only: Sequence[str] | None = None,
) -> _Part:
    """Mirror a part across the structure's mirror planes on which the mesh ends (_mirrored_axes; coordinates: the
    points of the mesh), in place; only=("x",): across those of them only. Points on a plane are shared by both
    halves, so that the plane is inside the unfolded part, not a surface of it. The field gets the signs of the mode's
    symmetry class, as in plotting._unfold."""
    parsed = {}
    if mode is not None:
        try:
            parsed = structure.parse_symmetry(mode.symmetry, mode.physics)
        except ValueError:
            return part
    axes, tolerance = _mirrored_axes(structure, coordinates)
    for c in axes:
        name = AXES[c]
        if only is not None and name not in only:
            continue
        on_plane = np.abs(part.points[:, c]) <= tolerance
        index = np.arange(len(part.points))
        index[~on_plane] = len(part.points) + np.arange(np.sum(~on_plane))
        mirrored = part.points[~on_plane].copy()
        mirrored[:, c] *= -1
        part.points = np.concatenate([part.points, mirrored])
        # the mirror image of an element is inside out: renumbered so that it is not
        part.tetrahedra = np.concatenate([part.tetrahedra, index[part.tetrahedra][:, [1, 0, 2, 3]]])
        part.prisms = np.concatenate([part.prisms, index[part.prisms][:, [3, 4, 5, 0, 1, 2]]])
        for data in (part.tetrahedron_data, part.prism_data):
            for key, values in data.items():
                data[key] = np.concatenate([values, values])
        if part.vector is not None:
            even = parsed[name] in ("pmc", "symmetric")
            signs = np.array([(-1 if i == c else 1) * (1 if even else -1) for i in range(3)])
            part.vector = np.concatenate([part.vector, part.vector[~on_plane] * signs])
        if part.tensor is not None:  # a component changes sign once for each of its axes that is mirrored
            even = parsed.get(name, "symmetric") in ("pmc", "symmetric")
            signs = np.array([(-1) ** ((i == c) + (j == c)) * (1 if even else -1) for i, j in VOIGT_PAIRS])
            part.tensor = np.concatenate([part.tensor, part.tensor[~on_plane] * signs])
    return part


def _grid(part: _Part) -> UnstructuredGrid:
    """A _Part as a pyvista.UnstructuredGrid: the tetrahedra first, then the prisms."""
    pv = _pyvista()
    t, p = len(part.tetrahedra), len(part.prisms)
    cells = np.concatenate(
        [
            np.column_stack([np.full(t, 4), part.tetrahedra]).ravel(),
            np.column_stack([np.full(p, 6), part.prisms]).ravel(),
        ]
    )
    types = np.concatenate([np.full(t, int(pv.CellType.TETRA)), np.full(p, int(pv.CellType.WEDGE))]).astype(np.uint8)
    grid = pv.UnstructuredGrid(cells, types, part.points)
    for name in part.tetrahedron_data:
        grid.cell_data[name] = np.concatenate([part.tetrahedron_data[name], part.prism_data[name]])
    return grid


def _plotter(plotter: Plotter | None) -> Plotter:
    pv = _pyvista()
    plotter = plotter or pv.Plotter()
    # VTK decides per text how to draw it, and reads a | as the column separator of a table: "|u| / max" then loses
    # its bars. Drawing every text plainly keeps them. This holds for the whole Python session: VTK texts with
    # $...$ formulas are then drawn as typed. (After the plotter is made: VTK's text renderer exists only once its
    # FreeType module is loaded.)
    import vtkmodules.vtkRenderingFreeType  # noqa: F401
    from vtkmodules.vtkRenderingCore import vtkTextRenderer

    text_renderer = vtkTextRenderer.GetInstance()
    if text_renderer is not None:
        text_renderer.SetDefaultBackend(vtkTextRenderer.FreeType)
    plotter.set_background(BACKGROUND)
    plotter.add_axes(color="black")
    return plotter


def _surface(grid: UnstructuredGrid) -> PolyData:
    """The outside faces of a grid, with its point and cell data."""
    return grid.extract_surface(algorithm="dataset_surface")


def save_html(plotter: Plotter, path: str | Path, views: bool = True) -> None:
    """Write a view as one HTML page that any browser opens, to rotate and zoom without Python.

    The page has the geometry, the colours and the colour bar, but not the title text. In the page: drag to rotate,
    Shift + drag to move, the wheel to zoom, Ctrl + drag to spin. Needs ``pip install "pyvista[jupyter]"``.

    Parameters
    ----------
    plotter : pyvista.Plotter
        The view: the Plotter of `show_mesh`, `plot_mode` or `plot_release`.
    path : str or Path
        Where to write the page.
    views : bool, default True
        Add buttons for the view as it opened and from the top (along z), the side (along y) and the end (along
        x), and the mouse controls above. A page shown in a frame of another page (an index of several) has no
        buttons of its own, and takes messages from that page instead (``_VIEW_SCRIPT``).

    Raises
    ------
    ValueError
        If, with `views`, the exported page has no ``</body>`` to put the view buttons before.
    """
    try:
        export = plotter.trame.export_html  # pyvista 0.49 on
    except (AttributeError, ImportError):
        export = plotter.export_html
    export(str(path))
    if views:
        page = Path(path).read_text(encoding="utf-8")
        cut = page.rfind("</body>")
        if cut < 0:
            raise ValueError(f"{path}: the exported page has no </body> to put the view buttons before.")
        Path(path).write_text(page[:cut] + _VIEW_SCRIPT + page[cut:], encoding="utf-8")


_VIEW_SCRIPT = """
<script>
// View buttons (phofo_sim view3d.save_html). The vtk.js page keeps its render window in window.global. In a frame,
// the page that holds it sends {phofo: "view", view} or {phofo: "camera", camera}, and hears {phofo: "ready"} and
// {phofo: "camera", camera} after every move, so that it can show several pages with one camera.
(function () {
  const DIRECTIONS = { top: [[0, 0, 1], [0, 1, 0]], side: [[0, -1, 0], [0, 0, 1]], end: [[-1, 0, 0], [0, 0, 1]] };
  const framed = window.parent !== window;
  let window_, renderer, camera, home, applying = false, pending = false;
  function state() {
    return { position: camera.getPosition(), focalPoint: camera.getFocalPoint(), viewUp: camera.getViewUp(),
             viewAngle: camera.getViewAngle(), parallelScale: camera.getParallelScale(),
             parallelProjection: camera.getParallelProjection() };
  }
  function post() { if (framed) window.parent.postMessage({ phofo: "camera", camera: state() }, "*"); }
  function apply(s) {
    applying = true;
    camera.setPosition(...s.position); camera.setFocalPoint(...s.focalPoint); camera.setViewUp(...s.viewUp);
    camera.setViewAngle(s.viewAngle); camera.setParallelScale(s.parallelScale);
    camera.setParallelProjection(s.parallelProjection);
    renderer.resetCameraClippingRange(); window_.render();
    applying = false;
  }
  function look(name) {
    if (name === "default") { apply(home); post(); return; }
    const [d, up] = DIRECTIONS[name], b = renderer.computeVisiblePropBounds();
    const c = [(b[0] + b[1]) / 2, (b[2] + b[3]) / 2, (b[4] + b[5]) / 2];
    applying = true;
    camera.setFocalPoint(...c); camera.setPosition(c[0] + d[0], c[1] + d[1], c[2] + d[2]); camera.setViewUp(...up);
    renderer.resetCamera(); window_.render();
    applying = false;
    post();
  }
  function start() {
    // the renderer with the scene: not the empty background one, not the one of the axes in the corner
    renderer = window_.getRenderers().reduce((a, r) => (r.getViewProps().length > a.getViewProps().length ? r : a));
    camera = renderer.getActiveCamera();
    window_.render();  // again: the colour bar takes its range from the first render, and shows 0 to 255 before it
    home = state();
    camera.onModified(() => {
      if (applying || pending) return;
      pending = true;
      requestAnimationFrame(() => { pending = false; post(); });
    });
    if (framed) { window.parent.postMessage({ phofo: "ready" }, "*"); return; }
    // made here, with their style: the vtk.js page replaces what the page held before it loaded
    const style = document.createElement("style");
    style.textContent = "#phofo-views { position: fixed; top: 8px; left: 8px; z-index: 10;"
      + " font: 12px system-ui, sans-serif; background: rgba(255, 255, 255, .85); border: 1px solid #ccc;"
      + " border-radius: 5px; padding: 5px 7px; }"
      + " #phofo-views button { font: inherit; margin-right: 3px; padding: 2px 8px; cursor: pointer; }"
      + " #phofo-views div { color: #555; margin-top: 4px; }";
    document.head.appendChild(style);
    const box = document.createElement("div");
    box.id = "phofo-views";
    box.innerHTML = '<button data-view="default">Default</button><button data-view="top">Top</button>'
      + '<button data-view="side">Side</button><button data-view="end">End</button>'
      + "<div>drag: rotate · Shift + drag: move · wheel: zoom · Ctrl + drag: spin</div>";
    box.querySelectorAll("button").forEach(b => (b.onclick = () => look(b.dataset.view)));
    document.body.appendChild(box);
  }
  window.addEventListener("message", e => {
    if (e.source !== window.parent || !camera || !e.data) return;
    if (e.data.phofo === "view") look(e.data.view);
    else if (e.data.phofo === "camera") apply(e.data.camera);
  });
  const waiting = setInterval(() => {
    window_ = window.global && window.global.renderWindow;
    if (!window_ || !window_.getRenderers().some(r => r.getViewProps().length > 1)) return;
    clearInterval(waiting);
    requestAnimationFrame(() => requestAnimationFrame(start));  // after the page's own first render
  }, 100);
})();
</script>
"""


def _polylines(lines: Sequence[np.ndarray]) -> PolyData:
    """Several lines (each an (n, 3) array of points) as one pyvista.PolyData: one mesh to draw, not one per line."""
    cells, start = [], 0
    for line in lines:
        cells.append(np.concatenate([[len(line)], start + np.arange(len(line))]))
        start += len(line)
    return _pyvista().PolyData(np.concatenate(lines), lines=np.concatenate(cells))


def _outline(surface: PolyData) -> PolyData:
    """The sharp edges of a surface: the outline of the structure, without its triangles."""
    return surface.extract_feature_edges(
        feature_angle=40, boundary_edges=True, feature_edges=True, manifold_edges=False, non_manifold_edges=False
    )


# ------------------------------------------------------------------------------------------------- the mesh

SIZE = "element size (µm)"


def _material_colours(structure: Structure) -> tuple[list[str], dict[str, str]]:
    """(names, {name: colour}): the solid materials in order of their first region, coloured as in
    model.show_geometry."""
    names = []
    for region, role in structure.roles().items():
        name = structure.materials[region].name
        if role in ("solid", "pml_solid") and name not in names:
            names.append(name)
    return names, {name: SOLID_COLOURS[i % len(SOLID_COLOURS)] for i, name in enumerate(names)}


def show_mesh(
    model: Model,
    parts: str | Sequence[str] = "solid",
    clip: tuple[str, float] | None = None,
    unfold: bool | str | Sequence[str] = False,
    edges: bool = True,
    widget: bool = False,
    plotter: Plotter | None = None,
    colour: Literal["size", "material"] = "size",
) -> Plotter:
    """The mesh in 3D, coloured by element size, with the declared features; or the geometry, coloured by material.

    The declared features are drawn white, red if below target.

    Parameters
    ----------
    model : Model
        The meshed structure.
    parts : str or list of str, default "solid"
        ``"solid"``: the solids only; ``"all"``: every region, air and PML lighter (the same colours mixed with
        white, as in the cuts of ``model.show_mesh()``). With ``"all"``, clip the mesh to see inside. Or a list of
        region names: those only (e.g. a device without the substrate it stands on).
    clip : (str, float), optional
        (axis, value in µm), e.g. ``("y", 0.1)``: only the elements below that plane are drawn, whole (the cut
        face shows the elements as they are, not sliced).
    unfold : bool, str or sequence of str, default False
        True: mirror the model across its mirror planes: the full structure. Or an axis, or several, e.g. ``"x"``:
        across those mirror planes only, which leaves the model cut open on the others (a quarter cut along a
        beam's axis by y = 0 then shows the half of the beam on one side of its axis).
    edges : bool, default True
        Draw the element edges.
    widget : bool, default False
        A clip plane to drag through the mesh (only in a window of its own, not in a page). It starts at `clip`,
        or across y through the middle of the mesh.
    plotter : pyvista.Plotter, optional
        A Plotter to draw in. Default: a new one.
    colour : {"size", "material"}, default "size"
        ``"size"``: the element size, with a colour bar, the features and the mesh's status line; ``"material"``:
        a colour per material, as in ``model.show_geometry()``, with a legend.

    Returns
    -------
    pyvista.Plotter
        The view: ``.show()`` opens it, ``view3d.save_html(plotter, "mesh.html")`` writes it as a page.

    Raises
    ------
    ValueError
        If `parts` is a word other than ``"solid"`` or ``"all"``, or names a region the model does not have; or if
        `colour` is neither ``"size"`` nor ``"material"``.
    """
    from matplotlib import colormaps
    from matplotlib.colors import ListedColormap

    mesh, structure, report = model.mesh, model.structure, model.report
    coordinates, nodes = _mesh_arrays(mesh)
    geometry = element_geometry(mesh)
    roles = structure.roles()
    solid = np.isin(geometry["region"], [r for r, role in roles.items() if role in ("solid", "pml_solid")])
    if isinstance(parts, str) and parts not in ("solid", "all"):
        raise ValueError(f'parts is "solid", "all" or a list of region names, not {parts!r}.')
    if colour not in ("size", "material"):
        raise ValueError(f'colour is "size" or "material", not {colour!r}.')
    names, colour_of = _material_colours(structure)
    material = np.array([names.index(structure.materials[r].name) if solid[i] else -1
                         for i, r in enumerate(geometry["region"])])  # fmt: skip
    if not isinstance(parts, str):
        unknown = sorted(set(parts) - set(roles))
        if unknown:
            raise ValueError(f"parts: no region {unknown} in this model; its regions are {sorted(roles)}.")
        chosen = np.flatnonzero(np.isin(geometry["region"], list(parts)))
    else:
        chosen = np.flatnonzero(solid) if parts == "solid" and solid.any() else np.arange(len(nodes))
    part, _, _ = _part(coordinates, nodes, chosen, {SIZE: geometry["size"], "solid": solid, "material": material})
    if unfold:
        only = None if unfold is True else (unfold,) if isinstance(unfold, str) else tuple(unfold)
        _unfold(part, structure, coordinates, only=only)
    grid = _grid(part)

    colours = colormaps["viridis"](np.linspace(COLOUR_MAP_START, 1, 256))
    lighter = colours.copy()
    lighter[:, :3] += LIGHTER_OUTSIDE_SOLIDS * (1 - lighter[:, :3])
    limits = (max(float(geometry["size"].min()), 1e-4), float(geometry["size"].max()))
    look = dict(scalars=SIZE, clim=limits, log_scale=True, show_edges=edges, edge_color=EDGE_COLOUR, line_width=0.5)
    look.update(ambient=0.45, diffuse=0.6)  # so that a colour reads whichever way its face points
    bar = dict(title=SIZE, color="black", vertical=True, title_font_size=16, label_font_size=14)

    plotter = _plotter(plotter)

    def draw(normal=None, origin=None):  # the elements below a plane, whole; without a plane: all of them
        shown = grid if normal is None else grid.clip(normal=normal, origin=origin, crinkle=True)
        if colour == "material":
            index = shown.cell_data["material"]
            for i, name in [*enumerate(names), (-1, "outside the solids")]:
                if not np.any(index == i):
                    plotter.remove_actor(name)  # the plane was dragged to where there is none of it
                    continue
                plotter.add_mesh(
                    _surface(shown.extract_cells(np.flatnonzero(index == i))),
                    name=name,
                    color=colour_of.get(name, AIR_COLOUR),
                    show_edges=edges,
                    edge_color=EDGE_COLOUR,
                    line_width=0.5,
                    ambient=0.3,
                    diffuse=0.75,
                    reset_camera=False if widget else None,
                )
            return
        in_solid = shown.cell_data["solid"].astype(bool)
        for name, chosen, colour_map in (("solids", in_solid, colours), ("outside the solids", ~in_solid, lighter)):
            if not chosen.any():
                plotter.remove_actor(name)  # the plane was dragged to where there are none of these
                continue
            plotter.add_mesh(
                _surface(shown.extract_cells(np.flatnonzero(chosen))),
                name=name,  # drawn again after the plane is dragged: in the place of what was there
                cmap=ListedColormap(colour_map),
                show_scalar_bar=name == "solids",
                scalar_bar_args=bar,
                reset_camera=False if widget else None,
                **look,
            )

    axis, value = clip or ("y", None)
    origin = np.array(grid.center)
    if value is not None:
        origin[AXES.index(axis)] = value
    if widget:
        plotter.add_plane_widget(draw, normal=axis, origin=origin, bounds=grid.bounds)  # draws once, and on a drag
    elif clip:
        draw(axis, origin)
    else:
        draw()
    if colour == "material":
        drawn = set(np.unique(grid.cell_data["material"]).tolist())
        legend = [[name, colour_of[name]] for i, name in enumerate(names) if i in drawn]
        if legend:
            plotter.add_legend(
                legend, bcolor="white", face="rectangle", loc="upper left", size=(0.55, 0.03 * len(legend))
            )
        return plotter
    below = {id(m.feature) for m in report.below_target}
    mirrored_axes = _mirrored_axes(structure, coordinates)[0] if unfold else []
    for colour, wanted in (("white", False), ("red", True)):
        lines = [
            np.asarray(line, float)
            for m in report.features
            if (id(m.feature) in below) == wanted
            for line in m.feature.sample_lines(20)
        ]
        for c in mirrored_axes:
            lines += [line * np.where(np.arange(3) == c, -1, 1) for line in lines]
        if lines:
            plotter.add_mesh(_polylines(lines), color=colour, line_width=3)
    plotter.add_text(report.status_line(), font_size=FONT_SIZE, color="black")
    return plotter


# ------------------------------------------------------------------------------------------------- a mode


def plot_mode(
    modes: ModeSet,
    which: int = 0,
    quantity: str | None = None,
    deform: float = 0.25,
    unfold: bool = True,
    planes: Sequence[tuple[str, float]] | None = None,
    isosurface: float | None = None,
    crop: float | None = 0.01,
    plotter: Plotter | None = None,
) -> Plotter:
    """One mode of a ModeSet in 3D.

    Mechanics: the surface of the solids, coloured by the quantity and drawn deformed, with the outline at rest in
    grey. Optics: the cuts of `plot_modes`, standing in space, inside the outline of the solids.

    Parameters
    ----------
    modes : ModeSet
        The modes, with the Model they were solved on.
    which : int, default 0
        The mode's place in the set (``modes[which]``).
    quantity : str, optional
        As `plot_modes`, scaled to the largest ``|E|`` (or ``|u|``) at a vertex of the mesh.
    deform : float, default 0.25
        Mechanics: the largest displacement drawn, as a fraction of the shortest side of the solids' box, capped
        and in the half of the cycle as in `plot_modes`. 0: at rest.
    unfold : bool, default True
        The full structure, mirrored with the mode's symmetry class.
    planes : list of (str, float), optional
        Optics: the planes of the cuts, ``[(axis, value), ...]``. Default: as `plot_modes`.
    isosurface : float, optional
        Optics: also draw the surface where ``|E|`` is this fraction of its largest value, e.g. 0.5.
    crop : float or None, default 0.01
        The view starts zoomed to where the field is above this fraction of its largest value. None or 0: no zoom.
    plotter : pyvista.Plotter, optional
        A Plotter to draw in. Default: a new one.

    Returns
    -------
    pyvista.Plotter
        The view: ``.show()`` opens it, ``view3d.save_html(plotter, "mode.html")`` writes it as a page.

    Raises
    ------
    ValueError
        If the ModeSet has no model; if `quantity` is not a quantity of its physics; or if the mesh has no elements
        that carry the physics.
    ImportError
        If the package pyvista is not installed.
    """
    return _draw_mode(modes, which, quantity, deform, unfold, planes, isosurface, crop, plotter)[0]


# ------------------------------------------------------------------------------------------------- a release

RELEASE_COLOURS = ("|u|", "ux", "uy", "uz", "material", "von Mises", "sxx", "syy", "szz", "syz", "sxz", "sxy")
STRESS_COLOURS = {"von Mises": None, "sxx": 0, "syy": 1, "szz": 2, "syz": 3, "sxz": 4, "sxy": 5}  # Voigt index


def von_mises(stress: ArrayLike) -> NDArray[np.floating]:
    """The von Mises stress of Voigt stresses: sqrt(3 J2).

    Parameters
    ----------
    stress : array_like of float, shape (..., 6)
        Stresses as their Voigt components (xx, yy, zz, yz, xz, xy).

    Returns
    -------
    ndarray of float, shape (...)
        The von Mises stress, in the unit of the stresses.
    """
    xx, yy, zz, yz, xz, xy = np.moveaxis(np.asarray(stress, dtype=float), -1, 0)
    return np.sqrt(0.5 * ((xx - yy) ** 2 + (yy - zz) ** 2 + (zz - xx) ** 2) + 3 * (yz**2 + xz**2 + xy**2))


def plot_release(
    released: Release,
    colour: str = "|u|",
    scale: float = 1.0,
    parts: str | Sequence[str] = "solid",
    unfold: bool | str | Sequence[str] = True,
    rest: bool = True,
    before: bool = False,
    clim: tuple[float, float] | None = None,
    plotter: Plotter | None = None,
) -> Plotter:
    """The shape a release (``mechanics.release``) leaves, in 3D.

    The solids are drawn displaced by u_s, with their outline before release in grey. Or, with `before`, the
    structure before release with the stress it carried then.

    Parameters
    ----------
    released : Release
        The result of ``mechanics.release``.
    colour : str
        ``"|u|"`` (default), ``"ux"``, ``"uy"`` or ``"uz"``: that displacement in nm (a component red where it is
        positive, blue where negative); ``"material"``, a colour per material as ``show_mesh(colour="material")``;
        or a stress in MPa: ``"von Mises"``, or a component ``"sxx"``, ``"syy"``, ``"szz"``, ``"syz"``, ``"sxz"``,
        ``"sxy"`` (tensile red, compressive blue). The stress is the relaxed stress of the release
        (``Release.stress_field``: for a nonlinear release the second Piola-Kirchhoff stress), averaged at each
        vertex over the elements of one material around it; before release it is the film stress (and the thermal
        stress of a thermal release; for a release made on a prestress, that thermal stress alone).
    scale : float, default 1.0
        The displacement is drawn this many times as large: 1 is the shape as it is; a release of a few nm needs
        some hundreds to be seen.
    parts : str or list of str, default "solid"
        ``"solid"``: every solid; or a list of region names (e.g. without the handle a device stands on).
    unfold : bool, str or sequence of str, default True
        Mirror the model across its mirror planes, or across those of the axes given (``"x"``), as `show_mesh`.
    rest : bool, default True
        Draw the outline before release (grey); coloured by u or a stress, the shape drawn has an outline of its
        own too (dark), so that it stays seen where the colour is white.
    before : bool, default False
        The structure before release: not displaced, its stress the film stress (the u colours are 0 then).
    clim : (float, float), optional
        (low, high) of the colour bar, e.g. the same for the stress before and after. Default: the range drawn
        (symmetric about 0 for a component).
    plotter : pyvista.Plotter, optional
        A Plotter to draw in. Default: a new one.

    Returns
    -------
    pyvista.Plotter
        The view: ``.show()`` opens it, ``view3d.save_html(plotter, "release.html")`` writes it as a page that any
        browser opens.

    Raises
    ------
    ValueError
        If `colour` is not one of ``RELEASE_COLOURS``; if `before` is asked with a displacement as `colour`
        (nothing has moved then); if `parts` names regions that are not solids of the model; or if the parts asked
        for have no elements.
    """
    if colour not in RELEASE_COLOURS:
        raise ValueError(f"colour is one of {RELEASE_COLOURS}, not {colour!r}.")
    if before and colour in ("|u|", "ux", "uy", "uz"):
        raise ValueError(f"Before release nothing has moved: colour {colour!r} is 0 everywhere. Colour by a stress.")
    model = released.model
    mesh, structure = model.mesh, model.structure
    coordinates, nodes = _mesh_arrays(mesh)
    regions = _element_regions(mesh)
    solids = structure.solid_regions()
    chosen_regions = solids if isinstance(parts, str) and parts == "solid" else list(parts)
    unknown = sorted(set(chosen_regions) - set(solids))
    if unknown:
        raise ValueError(f"parts: {unknown} are not solid regions of this model; its solids are {solids}.")
    names, colour_of = _material_colours(structure)
    whole = SimpleNamespace(symmetry={axis: "symmetric" for axis in structure.mirrors}, physics="mechanics")
    only = None if unfold is True else (unfold,) if isinstance(unfold, str) else tuple(unfold) if unfold else None
    stress = colour in STRESS_COLOURS
    if stress:
        stress_cf = _film_stress(released, solids) if before else released.stress()

    # One part per material, as plot_mode: the displacement is continuous over the solids, so they stay joined.
    drawn = []  # (material name, part)
    for name in names:
        chosen = np.flatnonzero(np.isin(regions, [r for r in chosen_regions if structure.materials[r].name == name]))
        if not len(chosen):
            continue
        part, elements, corners = _part(coordinates, nodes, chosen)
        part.vector = _field_at(model, released, coordinates, nodes, elements, corners).real
        if before:
            part.vector = np.zeros_like(part.vector)
        if stress:
            part.tensor = _averaged_at(model, stress_cf, coordinates, nodes, chosen, 6) * 1e-6  # MPa
        if unfold:
            _unfold(part, structure, coordinates, whole, only=only)
        drawn.append((name, part))
    if not drawn:
        raise ValueError("Nothing to draw: no elements in the parts asked for.")

    def values(part):
        if colour == "|u|":
            return np.linalg.norm(part.vector, axis=1) * 1e3
        if colour in ("ux", "uy", "uz"):
            return part.vector[:, AXES.index(colour[1])] * 1e3
        if colour == "von Mises":
            return von_mises(part.tensor)
        return part.tensor[:, STRESS_COLOURS[colour]]

    largest = float(max(np.linalg.norm(part.vector, axis=1).max() for _, part in drawn)) * 1e3  # nm
    if colour != "material":
        extent = max(float(np.abs(values(part)).max()) for _, part in drawn) or 1.0
        signed = colour not in ("|u|", "von Mises")
        default = (-extent, extent) if signed else (0, extent)
        look = dict(cmap="RdBu_r" if signed else "inferno", clim=tuple(clim) if clim is not None else default)
    label = f"{colour} ({'MPa' if stress else 'nm'})"
    plotter = _plotter(plotter)
    for name, part in drawn:
        grid = _grid(part)
        if colour != "material":
            grid.point_data[label] = values(part)
        grid.point_data["u"] = part.vector  # carried to the surface's points
        if stress:
            grid.point_data["stress (MPa)"] = part.tensor
        surface = _surface(grid)
        if rest and not before:
            plotter.add_mesh(_outline(surface), color=REST_COLOUR, line_width=1)
        moved = surface.copy()
        moved.points = surface.points + scale * surface.point_data["u"]
        if colour == "material":
            plotter.add_mesh(moved, color=colour_of[name], ambient=0.3, diffuse=0.75, label=name)
        else:
            bar = dict(title=label, color="black", vertical=True, title_font_size=16, label_font_size=14)
            plotter.add_mesh(moved, scalars=label, scalar_bar_args=bar, ambient=0.3, **look)
            # its own outline: where the colour map is white (0) the surface would vanish against the background
            plotter.add_mesh(_outline(moved), color=EDGE_COLOUR, line_width=1)
    if colour == "material":
        legend = [[name, colour_of[name]] for name, _ in drawn]
        plotter.add_legend(legend, bcolor="white", face="rectangle", loc="upper left", size=(0.55, 0.03 * len(legend)))
    kind = "geometrically nonlinear " if released.nonlinear else ""
    if before:
        text = f"before the {kind}release" + (": the film stress" if stress else "")
    else:
        drawn_as = "as it is" if scale == 1 else f"drawn {scale:g} times as large"
        text = f"after the {kind}release: largest |u| {largest:.4g} nm, {drawn_as}"
        text += "; outline before release in grey" if rest and colour == "material" else ""
        text += "; outline before release in grey, after in black" if rest and colour != "material" else ""
        text += "; second Piola-Kirchhoff stress" if stress and released.nonlinear else ""
    plotter.add_text(text, font_size=FONT_SIZE, color="black")
    return plotter


def _film_stress(released: Release, solids: Sequence[str]) -> CoefficientFunction:
    """The stress before a release, in Pa, as a coefficient function of six Voigt components (0 outside the solids
    that carry one): the film stress, scaled as the release was, and the thermal stress of a thermal release (its
    temperature is scaled already, Release.scaled). A release made on a prestress released no film stress: only
    its thermal stress then."""
    from ngsolve import CF

    from ..physics.mechanics.release import eigenstresses

    model = released.model
    film = {} if released.info.get("on_prestress") else eigenstresses(model.materials, solids)
    thermal = eigenstresses(model.materials, solids, released.temperature, film=False)
    initial = {region: released.scale * stress for region, stress in film.items()}
    for region, stress in thermal.items():
        initial[region] = initial[region] + stress if region in initial else stress
    if not initial:
        return CF((0.0,) * 6)
    return CF(tuple(model.mesh.MaterialCF({r: s[i] for r, s in initial.items()}, default=0) for i in range(6)))


QUARTER = " a quarter cycle later"  # after the name of a point array: the same quantity a quarter of a cycle on


@dataclass
class _Moving:
    """What is drawn of a mode and changes through the cycle: a surface of a mechanical mode, which moves, or a cut
    of an optical one, which only changes colour."""

    surface: PolyData  # the pyvista.PolyData that is drawn
    label: str  # the point array that colours it
    value: np.ndarray = None  # (n,) complex: a component, Re(value · exp(-i angle)); None: the norm, which stays
    rest: np.ndarray = None  # (n, 3): the points at rest
    shift: np.ndarray = None  # (n, 3) complex: the drawn displacement is Re(shift · exp(-i angle)); None: none

    def at(self, angle: float) -> None:
        """Draw it as it is `angle` (radians) into the cycle."""
        turn = np.exp(-1j * angle)
        if self.shift is not None:
            self.surface.points = self.rest + np.real(self.shift * turn)
        if self.value is not None:
            self.surface.point_data[self.label] = np.real(self.value * turn)


def _draw_mode(
    modes: ModeSet,
    which: int,
    quantity: str | None,
    deform: float,
    unfold: bool,
    planes: Sequence[tuple[str, float]] | None,
    isosurface: float | None,
    crop: float | None,
    plotter: Plotter | None,
    whole_cycle: bool = False,
) -> tuple[Plotter, list[_Moving]]:
    """plot_mode. Returns (plotter, moving): moving has a _Moving for every surface of a mechanical mode and for
    every cut of an optical one.
    whole_cycle: the deformation is capped for both halves of the cycle, not only for the one that is drawn."""
    if modes.model is None:
        raise ValueError("This ModeSet has no model, so its fields cannot be drawn.")
    _pyvista()  # before any work: say so now if pyvista is missing
    model, mode, physics = modes.model, modes[int(which)], modes.physics
    quantity = quantity or FIELD_QUANTITIES[physics][0]
    if quantity not in FIELD_QUANTITIES[physics]:
        raise ValueError(f"Unknown quantity {quantity!r} for {physics}; use one of {FIELD_QUANTITIES[physics]}.")
    component = FIELD_QUANTITIES[physics].index(quantity) - 1  # -1: the norm
    mesh, structure = model.mesh, model.structure
    coordinates, nodes = _mesh_arrays(mesh)
    regions = _element_regions(mesh)
    solid_regions = structure.solid_regions(held=True)

    # One part per material: the displacement is continuous over the solids, but E jumps between materials.
    groups = {}
    for region in structure.carriers(physics):
        groups.setdefault(structure.materials[region].name, []).append(region)
    parts = []  # (part, whether it is solid)
    for names in groups.values():
        chosen = np.flatnonzero(np.isin(regions, names))
        if len(chosen):
            part, elements, corners = _part(coordinates, nodes, chosen)
            part.vector = _field_at(model, mode, coordinates, nodes, elements, corners)
            parts.append((part, names[0] in solid_regions))
    if not parts:
        raise ValueError(f"The mesh has no elements that carry the {physics}.")
    fields = np.concatenate([part.vector for part, _ in parts])
    phase = np.exp(-0.5j * np.angle(np.sum(fields**2)))  # makes Σ field² real: the field as real as it can be
    largest = float(np.sqrt(np.sum(np.abs(fields) ** 2, axis=1)).max())
    closing = []
    if physics == "mechanics":
        phase, closing = _drawn_phase(model, mode, phase, largest)
    if unfold:
        for part, _ in parts:
            _unfold(part, structure, coordinates, mode)

    norm_name = FIELD_QUANTITIES[physics][0]
    label = f"{quantity} / max" if component < 0 else f"{quantity} / max {norm_name}"
    grids = []
    for part, is_solid in parts:
        grid = _grid(part)
        norm = np.sqrt(np.sum(np.abs(part.vector) ** 2, axis=1)) / largest
        grid.point_data[label] = norm if component < 0 else np.real(phase * part.vector[:, component]) / largest
        grid.point_data["norm"] = norm
        grids.append((grid, part, is_solid))
    look = dict(cmap="inferno", clim=(0, 1)) if component < 0 else dict(cmap="RdBu_r", clim=(-1, 1))
    bar = dict(title=label, color="black", vertical=True, title_font_size=16, label_font_size=14)
    look.update(scalars=label, scalar_bar_args=bar)

    plotter = _plotter(plotter)
    moving = []
    if physics == "mechanics":
        scale = 0.0
        if deform:  # one scale for all the solids: parts of two materials stay joined where they meet
            box = np.ptp(np.concatenate([part.points for part, _ in parts]), axis=0)
            halves = (1, -1) if whole_cycle else (1,)  # -1: the half of the cycle that is not drawn
            scale = min(deform * float(box.min()) / largest, *(_allowed(closing, half) for half in halves))
        for grid, part, _ in grids:
            # A point array is real: the complex displacement and component go as two, now and a quarter cycle on
            # (exp(-iωt): what is the imaginary part now is the real part then).
            drawn = {"shift": phase * part.vector * scale}
            if component >= 0:
                drawn[label] = phase * part.vector[:, component] / largest
            for name, values in drawn.items():
                grid.point_data[name], grid.point_data[name + QUARTER] = values.real, values.imag
            surface = _surface(grid)
            shift, value = (
                surface.point_data[name] + 1j * surface.point_data[name + QUARTER] if name in drawn else None
                for name in ("shift", label)
            )
            if deform:
                plotter.add_mesh(_outline(surface), color=REST_COLOUR, line_width=1)
            moving.append(_Moving(surface, label, value, surface.points.copy(), shift))
            moving[-1].at(0)
            plotter.add_mesh(surface, ambient=0.3, **look)
    else:
        if planes is None:
            planes = structure.views or _default_planes(mesh, element_geometry(mesh), coordinates, structure)
        for grid, part, is_solid in grids:
            if component >= 0:  # the component a quarter cycle on, as for a mechanical mode: for animate
                grid.point_data[label + QUARTER] = np.imag(phase * part.vector[:, component]) / largest
            for axis, value in planes:
                origin = np.zeros(3)
                origin[AXES.index(axis)] = value
                cut = grid.slice(normal=axis, origin=origin)
                if crop and cut.n_points:  # only where there is field: the rest of the plane would hide the view
                    cut = cut.clip_scalar(scalars="norm", value=crop, invert=False)
                if cut.n_points:
                    # the norm fades out towards zero (as the square root): its dark low end would hide the view
                    fade = dict(opacity=np.sqrt(np.linspace(0, 1, 64))) if component < 0 else {}
                    plotter.add_mesh(cut, lighting=False, **fade, **look)
                    turning = cut.point_data[label] + 1j * cut.point_data[label + QUARTER] if component >= 0 else None
                    moving.append(_Moving(cut, label, turning))
            if is_solid:
                surface = _surface(grid)
                plotter.add_mesh(surface, color="white", opacity=0.12, show_scalar_bar=False)
                plotter.add_mesh(_outline(surface), color=REST_COLOUR, line_width=1)
            if isosurface and component < 0:
                shell = grid.contour([isosurface], scalars="norm")
                if shell.n_points:
                    plotter.add_mesh(shell, color="orange", opacity=0.35, show_scalar_bar=False)

    unit = modes.unit()
    frequency = mode.frequency.real / FREQUENCY_UNITS[unit]
    deformed = ", deformed" if physics == "mechanics" and deform else ""
    plotter.add_text(
        f"mode {mode.number}: {frequency:.6g} {unit}, Q {mode.Q:.3g}, {mode.symmetry_label}; {quantity}{deformed}\n"
        f"{mesh_status_line(modes.mesh_report)}",
        font_size=FONT_SIZE,
        color="black",
    )
    # Start zoomed to where the field is: the whole model is mostly air and PML, or a long beam at rest.
    if crop:
        shown = np.concatenate([grid.points[grid.point_data["norm"] > crop] for grid, _, _ in grids])
        if len(shown):
            low, high = shown.min(axis=0), shown.max(axis=0)
            margin = 0.1 * (high - low).max()
            plotter.view_isometric(bounds=np.column_stack([low - margin, high + margin]).ravel())
            plotter.camera_set = True  # or the first show() would go back to the whole model
    return plotter, moving


def animate(
    modes: ModeSet,
    path: str | Path,
    which: int = 0,
    quantity: str | None = None,
    deform: float = 0.25,
    unfold: bool = True,
    planes: Sequence[tuple[str, float]] | None = None,
    crop: float | None = 0.01,
    frames: int = 24,
    fps: float = 12,
    camera: Callable[[Plotter], Any] | None = None,
    plotter: Plotter | None = None,
) -> Path:
    """A mode going through one cycle, as a GIF that repeats: `plot_mode`, drawn `frames` times.

    Mechanics: the solids move, Re(u exp(-iωt)), starting from the view of `plot_mode`. Optics: a component of the
    field, Re(E exp(-iωt)), changes on its cuts (what is seen, and what can be animated:
    ``plotting.animate_modes``). In a notebook, ``IPython.display.Image(filename=path)`` shows the GIF.

    Parameters
    ----------
    modes : ModeSet
        The modes, with the Model they were solved on.
    path : str or Path
        Where to write it, ending in .gif.
    which : int, default 0
        As `plot_mode`.
    quantity : str, optional
        As `plot_mode`, with the limits of ``plotting.animate_modes``.
    deform : float, default 0.25
        As `plot_mode`, with the limits of ``plotting.animate_modes``.
    unfold : bool, default True
        As `plot_mode`.
    planes : list of (str, float), optional
        As `plot_mode`.
    crop : float or None, default 0.01
        As `plot_mode`.
    frames : int, default 24
        As ``plotting.animate_modes``.
    fps : float, default 12
        As ``plotting.animate_modes``.
    camera : callable, optional
        A function that places the camera, called with the plotter once the mode is drawn and before the first
        picture: ``lambda plotter: plotter.view_xy()`` looks down the z axis. Default: the view of `plot_mode`.
    plotter : pyvista.Plotter, optional
        A Plotter of your own, made with ``off_screen=True``: for another ``window_size`` than 800 × 600.

    Returns
    -------
    pathlib.Path
        The path of the GIF.

    Raises
    ------
    ValueError
        If `path` does not end in .gif; if `deform` is 0 for a mechanical mode; if `quantity` is not a component
        for an optical mode; or as `plot_mode`.
    ImportError
        If the package pyvista is not installed.
    """
    path = _animation_path(modes, path, quantity, deform)
    pv = _pyvista()
    own = plotter is None
    plotter = plotter or pv.Plotter(off_screen=True, window_size=(800, 600))
    plotter, moving = _draw_mode(modes, which, quantity, deform, unfold, planes, None, crop, plotter, whole_cycle=True)
    if camera is not None:
        camera(plotter)
    pictures = []
    for angle in 2 * np.pi * np.arange(int(frames)) / int(frames):
        for drawn in moving:
            drawn.at(angle)
        plotter.render()  # screenshot draws only the first time: after that it copies what was drawn last
        pictures.append(plotter.screenshot(return_img=True))
    if own:
        plotter.close()
    return write_gif(pictures, path, fps)
