"""Periodic cells lit by a plane wave: metasurfaces, photonic-crystal slabs and gratings.

A cell is planar layers along z between a substrate (below) and a superstrate (above), periodic in the plane, with
a pattern (inclusions of other materials) in some layers. Above and below the layers it has a homogeneous region
where the diffraction orders are measured, then a PML; its four side faces are periodic. The planar layers without
the pattern are the cell's `Stack` (``Structure.stack``), the background of ``driven.incidence``::

    from phofo_sim import driven
    from phofo_sim.geom import metasurface
    from phofo_sim.geom import primitives as P
    from phofo_sim.materials import Isotropic, Vacuum

    disks = metasurface.Layer(0.22, Vacuum(), "layer", [metasurface.Inclusion([P.circle(0, 0, 0.24)], Silicon(), "si")])
    cell = metasurface.cell({"x": 0.666, "y": 0.666}, [disks], wavelength=1.3, substrate=Isotropic(n=1.45))
    model = cell.mesh("smoke")
    response = driven.solve(model, driven.incidence(theta=10, polarization="s"), frequencies)

A 1D grating (`grating`) is the same cell, one period long along x and a thin slice along y, periodic in both:
its grooves run along y. ``metasurface.bar(centre, width)`` is a groove's outline. Light in the xz plane (φ = 0)
then gives the TE (s, E along y) and TM (p) problems of the grating; any other φ is conical incidence.

Lengths in µm. z = 0 is the bottom of the first layer.

Inclusions are drawn in the plane, centred on the cell (x and y from −a/2 to a/2 for a rectangular lattice). One
that reaches past the cell's edge is wrapped: the part beyond appears on the opposite side, as the lattice repeats
it. The inclusions of one layer must not overlap each other.

The regions: ``substrate``, ``superstrate`` (where the orders are measured), ``pml_substrate`` and
``pml_superstrate``, one per layer (its name, the layer's own medium) and one per inclusion (its name).
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import TYPE_CHECKING

import numpy as np

from ..materials import Vacuum
from ..model import PMLSpec, Structure
from ..model import features as F
from ..model.symmetry import lattice_vectors
from ..solve.driven.layers import Stack
from ..units import SPEED_OF_LIGHT
from . import primitives as P

if TYPE_CHECKING:
    from collections.abc import Mapping, Sequence

    from netgen.occ import TopoDS_Shape
    from numpy.typing import ArrayLike

    from ..materials import Material

RESERVED = ("substrate", "superstrate", "pml_substrate", "pml_superstrate")
"""Region names the cell uses itself."""


@dataclass
class Inclusion:
    """Shapes of one material in a layer: the pattern.

    Parameters
    ----------
    shapes : sequence of Ellipse or Polygon
        The outlines in the plane, in µm, on the cell centred on the origin (``P.circle``, ``P.ellipse``,
        ``P.polygon``, ``P.rectangle``, `bar`). Parts beyond the cell are wrapped back into it.
    material : Material
        Their material.
    name : str
        The region's name.
    """

    shapes: Sequence[P.Ellipse | P.Polygon]
    material: Material
    name: str


@dataclass
class Layer:
    """One planar layer: its thickness, its own medium, and the inclusions in it.

    Parameters
    ----------
    thickness : float
        In µm.
    material : Material
        The medium of the layer where there is no inclusion: what the background field sees.
    name : str
        The region's name.
    inclusions : sequence of Inclusion, default ()
        The pattern in this layer; none for a uniform film (a spacer, a membrane, a mirror coating).
    """

    thickness: float
    material: Material
    name: str
    inclusions: Sequence[Inclusion] = field(default_factory=tuple)


def bar(centre: float, width: float, length: float = 1e3) -> P.Polygon:
    """The outline of a grating's groove or ridge: a strip along y, centred at x = `centre`.

    Parameters
    ----------
    centre : float
        Its x, in µm.
    width : float
        Its width along x, in µm.
    length : float, default 1e3
        Its length along y, in µm: longer than any cell, which cuts it to the slice.

    Returns
    -------
    Polygon
        The strip.
    """
    return P.rectangle(width, length, (centre, 0.0))


def cell(
    lattice: Mapping[str, float | ArrayLike],
    layers: Sequence[Layer],
    wavelength: float,
    substrate: Material | None = None,
    superstrate: Material | None = None,
    below: float | None = None,
    above: float | None = None,
    pml: float | None = None,
    pml_strength: complex = 2j,
    name: str = "",
) -> Structure:
    """A periodic cell of planar layers with a pattern, lit from above or below, as a Structure.

    Parameters
    ----------
    lattice : dict
        ``{"x": a_x, "y": a_y}`` for a rectangular lattice, or ``{"a1": (x, y, 0), "a2": (x, y, 0)}`` for any
        other (a hexagonal one: a1 = (a, 0, 0), a2 = (a/2, a√3/2, 0)), in µm. The cell is the parallelogram the two
        vectors span, centred on the origin.
    layers : sequence of Layer
        The layers from the bottom up; the first starts at z = 0.
    wavelength : float
        The shortest vacuum wavelength the cell will be solved at, in µm: it sizes the elements and, by default,
        the regions above and below.
    substrate : Material, optional
        The bottom half-space. Default: vacuum.
    superstrate : Material, optional
        The top half-space. Default: vacuum.
    below : float, optional
        The thickness of the substrate region between the layers and the PML, in µm. Default: half a wavelength
        in it.
    above : float, optional
        The same for the superstrate.
    pml : float, optional
        The thickness of each PML, in µm. Default: the vacuum wavelength (thinner PMLs reflect orders that leave
        at large angles).
    pml_strength : complex, default 2j
        The PML's stretching α.
    name : str, default ""
        For reports.

    Returns
    -------
    Structure
        The cell, periodic along the two lattice vectors, with a PML above and below and its `Stack`.

    Raises
    ------
    ValueError
        If the lattice is not two vectors in the plane; if there is no layer, a thickness or distance is not
        positive, a region name is used twice or is one of `RESERVED`; or if an inclusion lies outside its cell
        after wrapping, or reaches further than the neighbouring cells.
    """
    from netgen.occ import Glue

    substrate = substrate or Vacuum()
    superstrate = superstrate or Vacuum()
    vectors = list(lattice_vectors(lattice).values())
    if len(vectors) != 2 or any(abs(v[2]) > 1e-12 for v in vectors):
        raise ValueError(f"A metasurface cell needs two lattice vectors in the xy plane, not {lattice}.")
    _check_layers(layers)
    n_sub, n_sup = (float(abs(np.sqrt(complex(m.permittivity)))) for m in (substrate, superstrate))
    below = wavelength / (2 * n_sub) if below is None else below
    above = wavelength / (2 * n_sup) if above is None else above
    pml = wavelength if pml is None else pml
    if min(below, above, pml) <= 0:
        raise ValueError(f"below, above and pml must be positive, not {below}, {above} and {pml} µm.")

    outline = _cell_outline(vectors)
    tops = np.cumsum([layer.thickness for layer in layers])
    bottoms = np.concatenate([[0.0], tops[:-1]])
    z_low, z_high = -below, float(tops[-1]) + above
    solids = _Solids()
    cell_face = P.polygon(outline).face()
    solids.add(cell_face, z_low - pml, z_low, "pml_substrate", substrate)
    solids.add(cell_face, z_low, 0.0, "substrate", substrate)
    for layer, low, high in zip(layers, bottoms, tops):
        solids.add_layer(layer, low, high, vectors, cell_face, outline)
    solids.add(cell_face, float(tops[-1]), z_high, "superstrate", superstrate)
    solids.add(cell_face, z_high, z_high + pml, "pml_superstrate", superstrate)

    shape = Glue(solids.solids)
    periodic = {f"a{i + 1}": tuple(v) for i, v in enumerate(vectors)} if not _axes(lattice) else dict(lattice)
    P.name_outside_faces(shape, periodic=periodic, outer={"z": (z_low - pml, z_high + pml)})
    stack = Stack(
        interfaces=(0.0, *map(float, tops)),
        permittivities=(
            complex(substrate.permittivity),
            *(complex(layer.material.permittivity) for layer in layers),
            complex(superstrate.permittivity),
        ),
        optical_data=tuple(m.optical_data for m in (substrate, *(layer.material for layer in layers), superstrate)),
    )
    recipe = _recipe(lattice, layers, wavelength, below=below, above=above, pml=pml, pml_strength=pml_strength)
    return Structure(
        geometry=shape,
        materials=solids.materials,
        periodic=periodic,
        pml=PMLSpec(
            regions=("pml_substrate", "pml_superstrate"),
            thickness=pml,
            start=(None, None, z_high),
            start_low=(None, None, z_low),
            optical_strength=pml_strength,
        ),
        features=solids.features,
        nominal={"optics": SPEED_OF_LIGHT / (wavelength * 1e-6)},
        views=[("z", float((bottoms[0] + tops[0]) / 2)), ("y", 0.0), ("x", 0.0)],
        stack=stack,
        recipe=recipe,
        name=name or "metasurface.cell",
    )


def _check_layers(layers: Sequence[Layer]) -> None:
    """Raise if there is no layer, a region name is used twice or reserved, or a thickness is not positive."""
    if not layers:
        raise ValueError("A cell needs at least one layer.")
    names = [layer.name for layer in layers] + [i.name for layer in layers for i in layer.inclusions]
    clashes = sorted({n for n in names if names.count(n) > 1 or n in RESERVED})
    if clashes:
        raise ValueError(f"The region names {clashes} are used twice or are reserved ({', '.join(RESERVED)}).")
    if any(layer.thickness <= 0 for layer in layers):
        raise ValueError(f"Every layer needs a positive thickness, not {[layer.thickness for layer in layers]}.")


@dataclass
class _Solids:
    """The solids of a cell as they are added, bottom up, with each region's material and the features."""

    solids: list = field(default_factory=list)
    materials: dict = field(default_factory=dict)
    features: list = field(default_factory=list)

    def add(self, face: TopoDS_Shape, low: float, high: float, region: str, material: Material) -> None:
        """The face extruded from z = low to high, as the region."""
        solid = P.extrude(face, low, high)
        solid.mat(region)
        self.solids.append(solid)
        self.materials[region] = material

    def add_layer(
        self,
        layer: Layer,
        low: float,
        high: float,
        vectors: Sequence[np.ndarray],
        cell_face: TopoDS_Shape,
        outline: Sequence[tuple[float, float]],
    ) -> None:
        """A layer: each inclusion, wrapped into the cell, then the rest of the cell in the layer's medium."""
        rest, rest_region = cell_face, _shapely_cell(outline)
        for inclusion in layer.inclusions:
            face, region = _wrapped(inclusion, vectors, cell_face, outline)
            self.add(face, low, high, inclusion.name, inclusion.material)
            rest = rest - face
            rest_region = rest_region.difference(region)
            self.features.append(_thickness(inclusion.name, region, low, high))
        if rest_region.area > 1e-12:  # an inclusion may fill the layer
            self.add(rest, low, high, layer.name, layer.material)
            self.features.append(_thickness(layer.name, rest_region, low, high))


def _recipe(lattice: Mapping[str, float | ArrayLike], layers: Sequence[Layer], wavelength: float, **sizes) -> dict:
    """What a run keeps of a cell (io/runs.py): its lattice, its layers and the shapes of their inclusions."""
    return {
        "made_by": "metasurface.cell",  # not "builder": ps.load cannot rebuild it (its materials are objects)
        "lattice": {k: np.asarray(v, dtype=float).tolist() for k, v in lattice.items()},
        "layers": [
            {
                "thickness": layer.thickness,
                "name": layer.name,
                "inclusions": [
                    {"name": i.name, "shapes": [P.recipe_of(s) for s in i.shapes]} for i in layer.inclusions
                ],
            }
            for layer in layers
        ],
        "wavelength": wavelength,
        **sizes,
    }


def grating(
    period: float,
    layers: Sequence[Layer],
    wavelength: float,
    slice_width: float | None = None,
    **options: object,
) -> Structure:
    """A 1D grating: a cell one period long along x and a thin slice along y, its grooves along y.

    Draw the grooves and ridges with `bar`. Light with φ = 0 travels in the xz plane: s is TE (E along the
    grooves), p is TM. The slice is periodic too, so any φ (conical incidence) works as well.

    Parameters
    ----------
    period : float
        The period along x, in µm.
    layers : sequence of Layer
        The layers from the bottom up, as for `cell`.
    wavelength : float
        The shortest vacuum wavelength of the solves, in µm.
    slice_width : float, optional
        The thickness of the slice along y, in µm: small enough that no order along y travels. Default: a tenth
        of the wavelength in the densest medium, at most a quarter of the period.
    **options
        For `cell`: ``substrate``, ``superstrate``, ``below``, ``above``, ``pml``, ``pml_strength``, ``name``.

    Returns
    -------
    Structure
        The cell, with the lattice ``{"x": period, "y": slice_width}``.
    """
    if slice_width is None:
        media = [layer.material for layer in layers] + [i.material for layer in layers for i in layer.inclusions]
        media += [options.get("substrate") or Vacuum(), options.get("superstrate") or Vacuum()]
        n_max = max(abs(np.sqrt(complex(m.permittivity))) for m in media)
        slice_width = min(wavelength / (10 * n_max), period / 4)
    options.setdefault("name", f"metasurface.grating({period:g} µm)")
    structure = cell({"x": period, "y": slice_width}, layers, wavelength, **options)
    structure.recipe["made_by"] = "metasurface.grating"
    structure.views = [("y", 0.0)]
    return structure


def _axes(lattice: Mapping[str, object]) -> bool:
    """Whether the lattice is given along the axes, ``{"x": a_x, "y": a_y}``."""
    return set(lattice) <= {"x", "y"}


def _cell_outline(vectors: Sequence[np.ndarray]) -> list[tuple[float, float]]:
    """The corners of the parallelogram the two vectors span, centred on the origin, counter-clockwise."""
    a1, a2 = (np.asarray(v[:2], dtype=float) for v in vectors)
    corners = [(-a1 - a2) / 2, (a1 - a2) / 2, (a1 + a2) / 2, (a2 - a1) / 2]
    if a1[0] * a2[1] - a1[1] * a2[0] < 0:
        corners = corners[::-1]
    return [(float(c[0]), float(c[1])) for c in corners]


def _shapely_cell(outline: Sequence[tuple[float, float]]) -> object:
    import shapely

    return shapely.Polygon(outline)


def _wrapped(
    inclusion: Inclusion, vectors: Sequence[np.ndarray], cell_face: TopoDS_Shape, outline: Sequence[tuple[float, float]]
) -> tuple[TopoDS_Shape, object]:
    """An inclusion's face in the cell, with what reaches beyond an edge brought back from the other side.

    The pieces come from the neighbouring cells (shifts of −1, 0 and 1 lattice vectors). A shape that reaches
    further, so that a shift of 2 would bring a part not already there, is an error: its far parts would be lost.

    Returns the OCC face and its shapely region (for the features).
    """
    import shapely

    cell_region = _shapely_cell(outline)
    a1, a2 = (np.asarray(v[:2], dtype=float) for v in vectors)
    pieces, regions = [], []
    for shape in inclusion.shapes:
        own = []
        for m in (-1, 0, 1):
            for n in (-1, 0, 1):
                moved = shape.moved(*map(float, m * a1 + n * a2))
                region = moved.region().intersection(cell_region)
                if region.area < 1e-12:
                    continue
                pieces.append(moved.face() * cell_face)
                own.append(region)
        _check_reach(inclusion.name, shape, shapely.union_all(own), cell_region, a1, a2)
        regions += own
    if not pieces:
        raise ValueError(f"The inclusion {inclusion.name!r} does not reach into its cell.")
    face = pieces[0]
    for piece in pieces[1:]:
        face = face + piece
    return face, shapely.union_all(regions)


def _check_reach(
    name: str, shape: P.Ellipse | P.Polygon, wrapped: object, cell_region: object, a1: np.ndarray, a2: np.ndarray
) -> None:
    """Raise if a shift of the shape by two lattice vectors brings a part into the cell that `wrapped` lacks."""
    for m in range(-2, 3):
        for n in range(-2, 3):
            if max(abs(m), abs(n)) < 2:
                continue
            region = shape.moved(*map(float, m * a1 + n * a2)).region().intersection(cell_region)
            if region.difference(wrapped).area > 1e-12:
                raise ValueError(
                    f"A shape of the inclusion {name!r} reaches further than the neighbouring cells (its copy "
                    f"shifted by {m} a1 + {n} a2 still reaches into the cell): split it into parts that each lie "
                    "within one period of the cell."
                )


def _thickness(region_name: str, region: object, low: float, high: float) -> F.Feature:
    """The thickness of a layer's region, through a point inside it, for the whole region."""
    point = region.representative_point()
    return F.across(
        f"thickness, {region_name}",
        [((point.x, point.y, low), (point.x, point.y, high))],
        group="thickness",
        region=region_name,
        whole_region=True,
    )
