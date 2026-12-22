"""Meshing a Structure: the targets (MeshSettings, presets), element sizes and the netgen call. What the targets
mean, and how element size is measured: see phofo_sim/mesh. What a mesh has is measured in measurements.py and
set against the targets in report.py; plotting/mesh.py draws it."""

from __future__ import annotations

import math
import re
from contextlib import contextmanager, nullcontext
from dataclasses import dataclass, replace
from typing import TYPE_CHECKING

import numpy as np

from ..materials import wavelength
from ..messages import warn
from ..units import AXES, other_axes
from .measurements import NETGEN_PRISM, _folded

if TYPE_CHECKING:
    from collections.abc import Iterable, Iterator, Mapping, Sequence
    from typing import Any

    from netgen.meshing import BoundaryLayerParameters, MeshingParameters
    from netgen.meshing import Mesh as NetgenMesh
    from netgen.occ import Face, TopoDS_Shape, gp_Pnt
    from ngsolve import Mesh
    from numpy.typing import ArrayLike

    from ..messages import Status
    from ..model import PMLSpec, Structure
    from ..model.features import Feature

# --------------------------------------------------------------------------------------------------------- settings


PHYSICS = ("optics", "mechanics")


@dataclass
class MeshSettings:
    """The resolution targets of one mesh.

    A preset ("smoke", "medium", "fine") is a set of targets, not element sizes; the mesher turns the targets into
    local element sizes for the design at hand. Make settings with `preset`, or with ``Structure.mesh_settings``,
    which adds the structure's own defaults.

    Parameters
    ----------
    name : str
        The preset this came from, for reports.
    order : int
        The finite-element order the targets assume (points per wavelength depend on it); the elements are curved
        to the same order.
    across : dict of str to float
        ``{feature group: elements across}``, e.g. ``{"thickness": 3, "web": 3}``; "default" for groups not
        listed.
    perimeter : float
        Elements around the full outline of each hole.
    points_per_wavelength : dict of str to float
        ``{"optics": ..., "mechanics": ...}``: order · wavelength / element size, per material.
    pml_layers : int
        Elements through the thickness of a perfectly matched layer.
    grading : float, default 0.3
        How fast the element size may grow away from a fine region (netgen; 0.3 is gentle).
    curvature_safety : float, default 2.0
        Netgen's own refinement along curved edges: elements about radius / `curvature_safety` (netgen's default
        2). It refines small fillets far beyond the targets, see VALIDATION.md, "Rounded snowflake corners".
    coarsening : Coarsening, bool or dict, optional
        A Coarsening: the mesh grows coarser away from the structure's core (``Structure.core``), in its element
        sizes and in the targets of its features. None or False: the same everywhere. True: ``Coarsening()``. A
        dict: ``Coarsening(**dict)``, as a saved run gives it back. Kept as a Coarsening or None.

    Raises
    ------
    ValueError
        If `coarsening` is none of these.

    See Also
    --------
    preset : The settings of a named preset, with overrides.
    Coarsening : How a mesh grows coarser away from the core.
    """

    name: str
    order: int
    across: dict[str, float]
    perimeter: float
    points_per_wavelength: dict[str, float]
    pml_layers: int
    grading: float = 0.3
    curvature_safety: float = 2.0
    coarsening: Coarsening | dict[str, Any] | bool | None = None

    def __post_init__(self) -> None:
        if self.coarsening is True:
            self.coarsening = Coarsening()
        elif self.coarsening is False:
            self.coarsening = None
        elif isinstance(self.coarsening, dict):
            self.coarsening = Coarsening(**self.coarsening)
        elif self.coarsening is not None and not isinstance(self.coarsening, Coarsening):
            raise ValueError(f"coarsening must be None, True, a dict or a Coarsening, not {self.coarsening!r}.")

    def target(self, feature: Feature) -> float:
        """The target for one feature: its group's, else the default.

        Parameters
        ----------
        feature : Feature
            The feature.

        Returns
        -------
        float
            `perimeter` for the outline of a hole, `pml_layers` for the group "pml", otherwise the entry of
            `across` for the feature's group, or its "default" (3 if `across` has neither).
        """
        if feature.kind == "perimeter":
            return self.perimeter
        if feature.group == "pml":
            return self.pml_layers
        return self.across.get(feature.group, self.across.get("default", 3))


# The fewest elements a coarsened mesh gives a feature away from the core, however far (Coarsening.target):
FEWEST_ACROSS = 1.0  # across a feature (a web, an arm, a gap)
FEWEST_AROUND = 8.0  # around the full outline of a hole


@dataclass(frozen=True)
class Coarsening:
    """How a mesh grows coarser away from the core of a structure, where its modes live.

    The core is ``Structure.core``.

    At a distance d (µm) from the core, the elements may be f(d) = min(1 + d / length, max_factor) times their size
    in the core: the sizes from points per wavelength and from whole-region features (a slab thickness). The
    features there (thin webs and arms, hole outlines) get target / f(d) elements, but no fewer than FEWEST_ACROSS
    (across a feature) or FEWEST_AROUND (around an outline), and never more than their target. A feature's distance
    is that of its point nearest the core. The PML keeps its layers.

    The refinement along curved edges (`curvature_points`: radius / curvature_safety, times f) can get a floor
    beyond the core. In a snowflake cavity (geom.snowflake) fillets of 25 nm far from the modes then get elements
    of 40 to 100 nm instead of 25 / curvature_safety × f.

    Parameters
    ----------
    length : float, default 1.0
        The distance in µm over which f grows by 1.
    max_factor : float, default 3.0
        The largest f.
    curvature_floor : tuple of (float or None, float), default ()
        Bands of the floor beyond the core, ``((distance, size), ...)`` in µm: elements along curved edges no
        smaller than size, from the previous band's distance (the core's edge for the first) to this one; None as
        the last distance: beyond. ``()``: no floor.

    Raises
    ------
    ValueError
        If the distances of `curvature_floor` do not grow, or None is not the last one.
    """

    length: float = 1.0
    max_factor: float = 3.0
    curvature_floor: tuple[tuple[float | None, float], ...] = ()

    def __post_init__(self) -> None:  # a saved run gives the bands back as lists
        bands = tuple((None if d is None else float(d), float(s)) for d, s in self.curvature_floor)
        ends = [d for d, _ in bands]
        if None in ends[:-1] or any(b <= a for a, b in zip(ends[:-1], ends[1:]) if b is not None):
            raise ValueError(
                f"curvature_floor needs bands of growing distance, None (beyond) only as the last: {bands!r}."
            )
        object.__setattr__(self, "curvature_floor", bands)

    def factor(self, distance: ArrayLike) -> np.ndarray | np.floating:
        """The size factor f at each distance from the core.

        Parameters
        ----------
        distance : array_like of float
            The distances from the core, in µm.

        Returns
        -------
        ndarray of float
            The factor f = min(1 + distance / `length`, `max_factor`) for each distance; a single number for a
            single distance.
        """
        return np.minimum(1.0 + np.asarray(distance, dtype=float) / self.length, self.max_factor)

    def floor(self, distance: ArrayLike) -> np.ndarray:
        """The smallest element along a curved edge at each distance from the core.

        Parameters
        ----------
        distance : array_like of float
            The distances from the core, in µm.

        Returns
        -------
        ndarray of float
            The size in µm for each distance: 0 in the core and where `curvature_floor` has no band.
        """
        distance = np.asarray(distance, dtype=float)
        floor = np.zeros(distance.shape)
        start = 0.0
        for end, size in self.curvature_floor:
            end = np.inf if end is None else end
            floor[(distance > start) & (distance <= end)] = size
            start = end
        return floor

    def reach(self) -> float:
        """The distance from the core beyond which f is `max_factor`.

        Returns
        -------
        float
            The distance in µm.
        """
        return (self.max_factor - 1.0) * self.length

    def target(self, target: float, kind: str, factor: float) -> float:
        """A feature's target at size factor f.

        Parameters
        ----------
        target : float
            The feature's target in the core.
        kind : {"across", "perimeter"}
            The kind of feature, which sets the floor: FEWEST_AROUND for a perimeter, FEWEST_ACROSS otherwise.
        factor : float
            The size factor f where the feature lies.

        Returns
        -------
        float
            `target` / f, but no fewer than the floor for its kind, and never more than the target.
        """
        floor = FEWEST_AROUND if kind == "perimeter" else FEWEST_ACROSS
        return min(target, max(floor, target / factor))


PRESETS = {
    # The test suite, quick looks and most cavity runs: on Chan 2012, Chen 2026 and a fabricated snowflake cavity within 0.1% in the
    # frequencies and about 0.5% in g0 of finer meshes (VALIDATION.md, "The mesh targets, calibrated").
    "smoke": MeshSettings(
        "smoke",
        order=2,
        across={"default": 2},
        perimeter=16,
        points_per_wavelength={"optics": 5, "mechanics": 5},
        pml_layers=3,
    ),
    # When f_m is needed to 5e-4: medium's sizes at order 3 for 1e-4 or better.
    "medium": MeshSettings(
        "medium",
        order=2,
        across={"default": 3},
        perimeter=24,
        points_per_wavelength={"optics": 8, "mechanics": 8},
        pml_layers=5,
    ),
    # For convergence checks and final numbers: on a simulation computer.
    "fine": MeshSettings(
        "fine",
        order=3,
        across={"default": 4},
        perimeter=32,
        points_per_wavelength={"optics": 12, "mechanics": 10},
        pml_layers=6,
    ),
}


def preset(name: str, **overrides: Any) -> MeshSettings:
    """The MeshSettings of a named preset, with overrides.

    Parameters
    ----------
    name : {"smoke", "medium", "fine"}
        The name of the preset (``PRESETS``).
    **overrides
        Values of `MeshSettings` by name. The dictionaries (``across``, ``points_per_wavelength``) are merged
        with the preset's; every other override replaces the preset's value. ``coarsening=True`` gives the default
        ``Coarsening()``, a dict a Coarsening with those parameters.

    Returns
    -------
    MeshSettings
        The settings. They have dictionaries of their own, so changing them leaves the preset as it is.

    Raises
    ------
    ValueError
        If there is no preset of this name.

    Examples
    --------
    >>> preset("medium", across={"web": 4}, perimeter=32)
    """
    if name not in PRESETS:
        raise ValueError(f"Unknown mesh preset {name!r}. The presets are {sorted(PRESETS)}.")
    base = PRESETS[name]
    across = {**base.across, **(overrides.pop("across", None) or {})}
    points_per_wavelength = {**base.points_per_wavelength, **(overrides.pop("points_per_wavelength", None) or {})}
    return replace(base, across=across, points_per_wavelength=points_per_wavelength, **overrides)


# ---------------------------------------------------------------------------------------------------------- meshing


# Netgen's elements come out larger than the size asked for, so the mesher asks for a fraction of the size the
# targets imply. The fraction differs between the two ways a size is given (VALIDATION.md, "Mesh targets"):
# - a region's maximum size (solid.maxh): elements about 1.4 times the size asked for;
# - a size at points along a feature (RestrictH): elements 1.6 to 1.9 times the size asked for.
# Calibrated with the targets (VALIDATION.md, "The mesh targets, calibrated").
MESHER_SIZE_FACTOR = 0.7
WHOLE_REGION_WARNING = 200_000  # elements: a whole-region feature that alone asks for more than this is warned about
TETS_PER_CUBE = 6 * 2**0.5  # regular tetrahedra of edge h per h³
FEATURE_SIZE_FACTOR = 0.5

# netgen's passes of optimization over the surface mesh (its optsteps2d; 3 is netgen's own default). They run on
# one thread and take about a third of the meshing time of a large snowflake cavity; fewer passes give another
# mesh (with 1 pass the Chan 2012 cavity at smoke moves by 0.2% in the effective mass and 0.1% in g_MB).
SURFACE_PASSES = 3


def region_sizes(structure: Structure, settings: MeshSettings, factor: float = 1.0) -> dict[str, float]:
    """The element size of each region that the targets ask for.

    Parameters
    ----------
    structure : Structure
        The structure to mesh.
    settings : MeshSettings
        The targets.
    factor : float, default 1.0
        The size factor f of a Coarsening (``settings.coarsening``), for the sizes at that distance from the
        core: the points-per-wavelength sizes are f times larger, a whole-region feature gets its coarsened target
        (`Coarsening.target`). The PML regions and ``Structure.zones`` are not coarsened.

    Returns
    -------
    dict of str to float
        ``{region: element size (µm)}``, the smallest of the sizes from points per wavelength at the nominal
        frequencies, the PML layers, ``Structure.zones``, and the features that hold throughout a region (a slab
        thickness). A region that none of these gives a size is left out.
    """
    coarsening = settings.coarsening if factor != 1.0 else None
    roles = structure.roles()
    sizes = {}
    for region, role in roles.items():
        material = structure.materials[region]
        pml = role.startswith("pml")
        f = 1.0 if (pml or coarsening is None) else factor
        candidates = []
        for physics in PHYSICS:
            frequency = structure.nominal.get(physics)
            if frequency and region in structure.carriers(physics):
                candidates.append(
                    f
                    * settings.order
                    * wavelength(physics, material, frequency)
                    / settings.points_per_wavelength[physics]
                )
        if pml and structure.pml is not None:
            candidates.append(structure.pml.thickness / settings.pml_layers)
        if region in structure.zones:
            candidates.append(structure.zones[region])
        for feature in structure.features:
            if feature.whole_region and region in structure.region_family(feature.region):
                candidates.append(whole_region_size(settings, feature, f))
        if candidates:
            sizes[region] = min(candidates)
    return sizes


def whole_region_size(settings: MeshSettings, feature: Feature, factor: float = 1.0) -> float:
    """The element size a whole-region feature asks for in its regions (µm, before `MESHER_SIZE_FACTOR`): its
    length over its target, the target coarsened by the size factor `factor` of ``settings.coarsening`` if that
    is not 1 (`region_sizes`)."""
    target = settings.target(feature)
    if factor != 1.0 and settings.coarsening is not None:
        target = settings.coarsening.target(target, feature.kind, factor)
    return feature.length / target


def whole_region_costs(
    structure: Structure, settings: MeshSettings, sizes: Mapping[str, float], factor: float = 1.0
) -> list[str]:
    """Warnings for the whole-region features that set their region's element size and fill it with too many
    elements (more than `WHOLE_REGION_WARNING`, counted as regular tetrahedra of that size).

    A thin film declared with ``whole_region=True`` (a 40 nm electrode, 2 elements across) asks for elements of
    20 nm all over it, isotropic as tetrahedra are: hundreds of thousands in a few µm². As prism layers
    (``model.Film``) it is a few layers over the triangles of its face; declared without whole_region, its
    elements across are kept near the probe line only, and about one across elsewhere.

    Parameters
    ----------
    structure : Structure
        The structure.
    settings : MeshSettings
        The mesh settings.
    sizes : dict of str to float
        The element size of each region, in µm, as the mesher gets it.
    factor : float, default 1.0
        The size factor `sizes` were coarsened by (`region_sizes`): the features' sizes are coarsened alike.

    Returns
    -------
    list of str
        One message per such feature; empty if none.
    """
    messages = []
    volumes: dict[str, float] = {}
    for solid in structure.geometry.solids:
        volumes[solid.name] = volumes.get(solid.name, 0.0) + float(solid.mass)
    for feature in structure.features:
        if not feature.whole_region:
            continue
        size = MESHER_SIZE_FACTOR * whole_region_size(settings, feature, factor)
        regions = [r for r in structure.region_family(feature.region) if r in volumes]
        if not regions or min(sizes.get(r, np.inf) for r in regions) < 0.999 * size:
            continue  # another target sets these regions' size
        count = TETS_PER_CUBE * sum(volumes[r] for r in regions) / size**3
        if count > WHOLE_REGION_WARNING:
            messages.append(
                f"Feature {feature.name!r} (whole_region=True) sets the element size in {', '.join(regions)} to "
                f"{size * 1e3:.0f} nm: about {count:.1e} elements there. For a thin film (an electrode) leave it out "
                f"of the geometry and grow it as prism layers (model.Film), or declare it without "
                f"whole_region=True: it then gets its elements across near its probe line only."
            )
    return messages


def coarsened(structure: Structure, settings: MeshSettings) -> bool:
    """Whether a mesh of this structure with these settings coarsens away from a core.

    Parameters
    ----------
    structure : Structure
        The structure.
    settings : MeshSettings
        The mesh settings.

    Returns
    -------
    bool
        True if the settings have a Coarsening and the structure declares a core.
    """
    return settings.coarsening is not None and bool(structure.core)


def local_target(structure: Structure, settings: MeshSettings, feature: Feature) -> float:
    """A feature's target where it lies.

    Parameters
    ----------
    structure : Structure
        The structure the feature belongs to.
    settings : MeshSettings
        The mesh settings.
    feature : Feature
        The feature.

    Returns
    -------
    float
        The preset's target (`MeshSettings.target`), coarsened by the distance of the feature's point nearest
        the core when the settings coarsen (`Coarsening`). A whole-region feature and the PML keep theirs.
    """
    target = settings.target(feature)
    if not coarsened(structure, settings) or feature.group == "pml" or feature.whole_region:
        return target
    points = np.concatenate(feature.sample_lines(points_per_segment=20))
    factor = float(settings.coarsening.factor(structure.core_distance(points).min()))
    return settings.coarsening.target(target, feature.kind, factor)


# How finely the graded sizes are sampled for netgen (RestrictH): this many steps of the factor f per unit, and
# lattice points this share of the core's element size apart.
FACTOR_STEPS = 20
LATTICE_SPACING = 1.0


def graded_points(structure: Structure, settings: MeshSettings) -> np.ndarray:
    """The points at which a coarsened mesh limits the element size.

    Parameters
    ----------
    structure : Structure
        The structure to mesh, with a core.
    settings : MeshSettings
        The mesh settings, with a Coarsening.

    Returns
    -------
    ndarray of float, shape (n, 4)
        The x, y, z and size of each point (µm, the size asked of netgen): a lattice over each region that is not
        a PML, as far from the core as the size still grows (`Coarsening.reach`), at the size for its distance.
        Beyond that, the region's maximum size holds (`generate`).
    """
    coarsening = settings.coarsening
    core = region_sizes(structure, settings)
    pml = structure.pml_regions
    reach = coarsening.reach()
    steps = np.unique(np.round(coarsening.factor(np.linspace(0, reach, 400)) * FACTOR_STEPS) / FACTOR_STEPS)
    by_factor = {f: region_sizes(structure, settings, factor=f) for f in steps}
    chunks = []
    for region, size in core.items():
        if region in pml:
            continue
        solids = [solid for solid in structure.geometry.solids if solid.name == region]
        if not solids:
            continue
        low, high = _bounding_box(solids)
        low, high = _clip_to_reach(structure.core, low, high, reach)
        if np.any(high < low):
            continue
        spacing = LATTICE_SPACING * MESHER_SIZE_FACTOR * size
        axes = [np.linspace(a, b, max(2, int(np.ceil((b - a) / spacing)) + 1)) for a, b in zip(low, high)]
        points = np.stack(np.meshgrid(*axes, indexing="ij"), axis=-1).reshape(-1, 3)
        factors = np.round(coarsening.factor(structure.core_distance(points)) * FACTOR_STEPS) / FACTOR_STEPS
        for f in set(factors) - set(by_factor):
            by_factor[f] = region_sizes(structure, settings, factor=f)
        sizes = np.array([by_factor[f][region] for f in factors])
        chunks.append(np.column_stack([points, MESHER_SIZE_FACTOR * sizes]))
    return np.concatenate(chunks) if chunks else np.zeros((0, 4))


# netgen refines along every curved edge and face to about radius / curvature_safety, everywhere, which is most of
# the elements of a snowflake with rounded corners. A coarsened mesh turns that off (netgen gets this
# curvature_safety instead) and refines the curved edges itself, at radius / curvature_safety times the size
# factor f there (curvature_points).
OFF_CURVATURE_SAFETY = 0.01
STRAIGHT = 1e-10  # µm²: three points of an edge that span less area than this lie on a straight line


def curvature_points(structure: Structure, settings: MeshSettings) -> np.ndarray:
    """Where a coarsened mesh refines for curvature.

    netgen's own curvature refinement, which a coarsened mesh turns off, would refine the same edges and faces
    everywhere. A curved face that is not an extrusion (a sphere) is refined along its edges only.

    Parameters
    ----------
    structure : Structure
        The structure to mesh.
    settings : MeshSettings
        The mesh settings, with a Coarsening.

    Returns
    -------
    ndarray of float, shape (n, 4)
        The x, y, z and size of each point (µm): points along every curved edge of the geometry (an arc: its
        radius from three of its points), at radius / curvature_safety times the size factor f there (but no
        smaller than ``Coarsening.curvature_floor`` beyond the core), and over the face between each curved edge
        and its copy at another z, as an extrusion makes them (the wall of a rounded corner).
    """
    coarsening = settings.coarsening
    curved = []
    for edge in structure.geometry.edges:
        low, high = edge.parameter_interval
        ends = [_xyz(edge.Value(s)) for s in (low, (low + high) / 2, high)]
        radius = _circumradius(*ends)
        if np.isfinite(radius):
            curved.append((edge, low, high, radius, ends))
    chunks = []
    by_outline = {}
    for edge, low, high, radius, ends in curved:
        size = radius / settings.curvature_safety
        length = sum(np.linalg.norm(b - a) for a, b in zip(ends[:-1], ends[1:])) * 1.1  # the two chords, plus 10%
        n = max(3, int(np.ceil(length / size)) + 1)
        points = np.array([_xyz(edge.Value(s)) for s in np.linspace(low, high, n)])
        chunks.append((points, size))
        # The same arc at another z has the same two end points in the plane (in either order) and the same radius.
        first, last = sorted([tuple(np.round(ends[0][:2], 6)), tuple(np.round(ends[2][:2], 6))])
        key = (*first, *last, round(radius, 6))
        by_outline.setdefault(key, []).append(points)
    for edges in by_outline.values():  # the wall between an arc and its copy at another z
        edges.sort(key=lambda p: p[0, 2])
        for a, b in zip(edges[:-1], edges[1:]):
            if len(a) != len(b):
                continue
            if np.linalg.norm(a[0, :2] - b[0, :2]) > np.linalg.norm(a[0, :2] - b[-1, :2]):
                b = b[::-1]
            if np.abs(a[:, :2] - b[:, :2]).max() > 1e-6:
                continue
            size = next(s for p, s in chunks if p is a)
            layers = max(3, int(np.ceil((b[0, 2] - a[0, 2]) / size)) + 1)
            wall = np.concatenate([a + t * (b - a) for t in np.linspace(0, 1, layers)[1:-1]])
            chunks.append((wall, size))
    if not chunks:
        return np.zeros((0, 4))
    points = np.concatenate([p for p, _ in chunks])
    sizes = np.concatenate([np.full(len(p), s) for p, s in chunks])
    distance = structure.core_distance(points)
    sizes = np.maximum(sizes * coarsening.factor(distance), coarsening.floor(distance))
    return np.column_stack([points, sizes])


def _xyz(point: gp_Pnt) -> np.ndarray:
    return np.array([point.x, point.y, point.z])


def _circumradius(a: np.ndarray, b: np.ndarray, c: np.ndarray) -> float:
    area = np.linalg.norm(np.cross(b - a, c - a)) / 2
    if area < STRAIGHT:
        return np.inf
    return np.linalg.norm(b - c) * np.linalg.norm(a - c) * np.linalg.norm(a - b) / (4 * area)


def _bounding_box(solids: Iterable[TopoDS_Shape]) -> tuple[np.ndarray, np.ndarray]:
    lows, highs = [], []
    for solid in solids:
        low, high = solid.bounding_box
        lows.append([low.x, low.y, low.z])
        highs.append([high.x, high.y, high.z])
    return np.min(lows, axis=0), np.max(highs, axis=0)


def _clip_to_reach(
    core: Iterable[tuple[Sequence[float | None], Sequence[float | None]]],
    low: np.ndarray,
    high: np.ndarray,
    reach: float,
) -> tuple[np.ndarray, np.ndarray]:
    """The part of the box (low, high) within `reach` of the core's boxes, as one box around all of them."""
    lows, highs = [], []
    for box_low, box_high in core:
        box_low = np.array([-np.inf if v is None else v - reach for v in box_low])
        box_high = np.array([np.inf if v is None else v + reach for v in box_high])
        lows.append(np.maximum(low, box_low))
        highs.append(np.minimum(high, box_high))
    return np.min(lows, axis=0), np.max(highs, axis=0)


def generate(structure: Structure, settings: MeshSettings, status: Status | None = None) -> Mesh:
    """Mesh a Structure with the given settings.

    Element sizes: per region from `region_sizes`, and near every feature of the structure (feature size /
    target). When the settings coarsen away from the structure's core (`Coarsening`), each region's maximum size
    is the coarsest one, and the sizes nearer the core are given at points (`graded_points`); the feature targets
    are coarsened too (`local_target`).

    Parameters
    ----------
    structure : Structure
        The structure to mesh. Its geometry gets the element sizes (the ``maxh`` of its solids) and a
        triangulation.
    settings : MeshSettings
        The resolution targets.
    status : Status, optional
        A ``messages.Status``, for the progress line.

    Returns
    -------
    ngsolve.Mesh
        The mesh, curved to ``settings.order`` (`curve`).
    """
    from netgen.meshing import MeshingParameters
    from ngsolve import Mesh

    from ..environment import mesh_threads

    graded = coarsened(structure, settings)
    factor = settings.coarsening.max_factor if graded else 1.0
    sizes = {region: MESHER_SIZE_FACTOR * size for region, size in region_sizes(structure, settings, factor).items()}
    for solid in structure.geometry.solids:
        if solid.name in sizes:
            solid.maxh = sizes[solid.name]
    for message in whole_region_costs(structure, settings, sizes, factor):
        warn(message)
    overall = max(sizes.values()) if sizes else 1.0
    parameters = MeshingParameters(
        maxh=overall,
        grading=settings.grading,
        curvaturesafety=OFF_CURVATURE_SAFETY if graded else settings.curvature_safety,
        optsteps2d=SURFACE_PASSES,
        parallel_meshing=True,
        nthreads=mesh_threads(),
    )
    if graded:
        for x, y, z, size in np.concatenate(
            [graded_points(structure, settings), curvature_points(structure, settings)]
        ):
            parameters.RestrictH(x, y, z, size)
    for feature in structure.features:
        if feature.group == "pml":
            continue  # the PML regions have their size already
        size = FEATURE_SIZE_FACTOR * feature.length / local_target(structure, settings, feature)
        for x, y, z in periodic_images(structure, feature.refinement_points(size)):
            parameters.RestrictH(x, y, z, size)
    if status:
        status("netgen: meshing")
    layers = swept_layers(structure, settings)
    boundary_layers = [_pml_layers(structure.pml, layers)] if layers else []
    with films_grown(structure) as (film, renamed):
        if film is not None:
            boundary_layers.append(film)
        ngmesh = _mesh_volume(structure, parameters, boundary_layers)
    if film is not None:
        _name_film_boundaries(ngmesh, structure, renamed)
    if layers:
        _name_swept_pml_boundaries(ngmesh, structure.pml.grown_from)
        if structure.pml.radius is not None and structure.pml.axis is not None:
            _sweep_radially(ngmesh, structure.pml, layers)
    if structure.held:
        _name_held_boundaries(ngmesh, structure)
    mesh = Mesh(ngmesh)
    if status:
        status(f"curving {mesh.ne:,} elements to order {settings.order}")
    return curve(mesh, structure, settings)


def _mesh_volume(
    structure: Structure, parameters: MeshingParameters, boundary_layers: list[BoundaryLayerParameters]
) -> NetgenMesh:
    """netgen's mesh of the structure's geometry: its surface, then its volume (with the boundary layers)."""
    from netgen.meshing import MeshingStep
    from netgen.occ import OCCGeometry
    from ngsolve import TaskManager

    from ..environment import mesh_threads

    options = {"boundary_layers": boundary_layers} if boundary_layers else {}
    # netgen reuses an OpenCASCADE triangulation of the shape if there is one, and makes one if not: without this
    # line the first mesh of a new shape differs from every later one (VALIDATION.md, "The first mesh of a structure
    # differed from every later one"). Triangulating first gives the same mesh for the same structure and settings,
    # whatever was meshed before.
    structure.geometry.MakeTriangulation()
    # The volume in a TaskManager: netgen starts its own threads (nthreads) only to optimize the volume mesh. Inside
    # one, the volume meshing of the regions runs on the threads of ps.limit_threads as well, and gives the same mesh.
    # The surface outside it, in a call of its own: it gains little there, and with exactly 2 threads its
    # optimization is a hundred times slower (VALIDATION.md).
    # Not with 2 threads, for the volume either: with one worker the TaskManager's waits in netgen's mesher last
    # Windows' timer tick of 15.6 ms, and a box of 30 elements took 6.7 s instead of 0.014 (VALIDATION.md, "NGSolve's
    # TaskManager with 2 threads on Windows"). The 2 threads gained nothing on the meshes that are not slow.
    # netgen's steps are numbered 1 to 6 (analysis, edges, surface, surface optimization, volume, volume
    # optimization); Python names four of them, MESHSURFACE being 4 and MESHVOLUME 6.
    geometry = OCCGeometry(structure.geometry)
    ngmesh = geometry.GenerateMesh(mp=parameters, perfstepsend=MeshingStep.MESHSURFACE, **options)
    with TaskManager() if mesh_threads() > 2 else nullcontext():
        return geometry.GenerateMesh(mp=parameters, mesh=ngmesh, perfstepsstart=MeshingStep(5), **options)


STRAIGHTEN_ROUNDS = 5  # straightening an element can fold a neighbour; it is straightened in the next round


def curve(mesh: Mesh, structure: Structure, settings: MeshSettings) -> Mesh:
    """Curve a mesh to ``settings.order`` (`generate`, and a saved run when it loads).

    Some elements fold over when curved, where an element is large against the radius of a rounded corner: on a
    coarsened mesh (`Coarsening`) far from the core, and now and then on a uniform mesh too. Those are straightened
    on every mesh: the curving is then a deformation of the straight-sided mesh (``mesh.SetDeformation``) that is zero
    on the degrees of freedom of the folded elements, and on those of a neighbour that folds in turn. Every other
    element keeps its curved shape exactly.
    The number straightened is ``mesh.straightened`` (the report shows it). A mesh with no folded element is left
    as curved. The number that still fold afterwards is ``mesh.folded`` (None if curve did not look: order 1); the
    report takes it from there, as counting them again on a mesh with a deformation is slow
    (``measurements._folded``).

    Parameters
    ----------
    mesh : ngsolve.Mesh
        The mesh, with its geometry. It is curved in place.
    structure : Structure
        The structure the mesh is of. Not used.
    settings : MeshSettings
        The mesh settings; their ``order`` is the order of the curving.

    Returns
    -------
    ngsolve.Mesh
        The same mesh, curved, with three attributes of phofo_sim: ``straightened`` (int), ``folded`` (int or None)
        and ``deformation_field`` (the ngsolve.GridFunction of the curving as a deformation, which the mesh only
        refers to; None when no element was straightened). A mesh that did not come through `curve` has none of
        them: read them with ``getattr``.

    Warns
    -----
    SimulationWarning
        If curved elements still fold after straightening `STRAIGHTEN_ROUNDS` times.
    """
    from ngsolve import CF, VOL, ElementId, GridFunction, TaskManager, VectorH1, x, y, z

    order = settings.order
    mesh.Curve(order)
    mesh.straightened = 0
    mesh.folded = None
    mesh.deformation_field = None
    if order < 2:
        return mesh
    bad = _folded(mesh)
    mesh.folded = 0
    if not bad.any():
        return mesh
    space = VectorH1(mesh, order=order)
    curved, straight, deformation = GridFunction(space), GridFunction(space), GridFunction(space)
    with TaskManager():  # Set runs on one thread outside it
        curved.Set(CF((x, y, z)))  # exact: the curved map is a polynomial of this order on each element
        mesh.Curve(1)
        straight.Set(CF((x, y, z)))
    deformation.vec.data = curved.vec - straight.vec
    nodes = np.asarray(mesh.ngmesh.Elements3D().NumPy()["nodes"])  # vertex numbers from 1; 0 where there is none
    for round_number in range(1, STRAIGHTEN_ROUNDS + 1):
        for element in np.flatnonzero(bad):
            for dof in space.GetDofNrs(ElementId(VOL, int(element))):
                deformation.vec[dof] = 0.0
        mesh.SetDeformation(deformation)
        # Only an element that shares a vertex with a straightened one has changed shape (its degrees of freedom
        # are on its vertices, edges and faces): the others are as curved, and did not fold.
        moved = np.zeros(int(nodes.max()) + 1, dtype=bool)
        moved[nodes[bad].ravel()] = True
        moved[0] = False
        again = _folded(mesh, elements=moved[nodes].any(axis=1))
        if not again.any() or round_number == STRAIGHTEN_ROUNDS:
            break  # none folds any more, or this was the last round: the mesh keeps this deformation
        bad |= again
        mesh.UnsetDeformation()
    if again.any():
        warn(f"{int(again.sum())} curved elements still fold after straightening {STRAIGHTEN_ROUNDS} times.")
    mesh.straightened = int(bad.sum())
    mesh.folded = int(again.sum())
    mesh.deformation_field = deformation
    return mesh


def periodic_images(structure: Structure, points: ArrayLike) -> np.ndarray:
    """The points, and their copies in the neighbouring cells that land inside the bounding box of the geometry.

    Why: a feature cut by a periodic face has a part on each side of the cell, and netgen meshes one face of a
    periodic pair and copies it to the other, so the refinement must reach both. In a rhombic cell of a hexagonal
    crystal a web at the corner is split over all four corners, which are the same lattice point. Points of a
    cell without features on its periodic faces (a nanobeam cell) have no images inside the box, so its mesh is
    unchanged.

    Parameters
    ----------
    structure : Structure
        The structure, with its lattice and geometry.
    points : array_like of float, shape (n, 3)
        The points, in µm.

    Returns
    -------
    ndarray of float, shape (m, 3)
        The points, and their copies shifted by one lattice vector (or a sum or difference of two) that land
        inside the bounding box of the geometry. The points alone for a structure without a lattice or without a
        geometry.
    """
    from ..model.symmetry import lattice_shifts

    points = np.asarray(points, dtype=float)
    shifts = lattice_shifts(structure.lattice.values())
    if not shifts or structure.geometry is None:
        return points
    low, high = structure.geometry.bounding_box
    low, high = np.array([low.x, low.y, low.z]), np.array([high.x, high.y, high.z])
    images = [points]
    for shift in shifts:
        shifted = points + shift
        inside = np.all((shifted >= low - 1e-9) & (shifted <= high + 1e-9), axis=1)
        images.append(shifted[inside])
    return np.concatenate(images)


def swept_layers(structure: Structure, settings: MeshSettings) -> int | None:
    """How many prism layers a swept PML gets.

    The layer height is exact, so the size factors (MESHER_SIZE_FACTOR, FEATURE_SIZE_FACTOR) do not apply.

    Parameters
    ----------
    structure : Structure
        The structure, with its PML.
    settings : MeshSettings
        The mesh settings.

    Returns
    -------
    int or None
        ``PMLSpec.layers``, or more where the preset's element size in the PML regions (`region_sizes`: points
        per wavelength and ``pml_layers``) asks for thinner layers. None without swept layers.
    """
    pml = structure.pml
    if pml is None or not pml.layers:
        return None
    sizes = region_sizes(structure, settings)
    size = min(sizes[region] for region in pml.regions if region in sizes)
    return max(pml.layers, math.ceil(pml.thickness / size - 1e-9))


def _pml_layers(pml: PMLSpec, layers: int) -> BoundaryLayerParameters:
    """netgen's boundary-layer settings for a swept PML: `layers` equal layers, grown outward from the faces in
    pml.grown_from into the regions named there, with the mirror planes kept on their sides."""
    from netgen.meshing import BoundaryLayerParameters

    return BoundaryLayerParameters(
        boundary="|".join(pml.grown_from),
        thickness=[pml.thickness / layers] * layers,
        new_material=dict(pml.grown_from),
        outside=True,
        project_boundaries="sym_.*",
        disable_curving=False,  # curved like the surface they grow from, so the two match
    )


def _sweep_radially(ngmesh: NetgenMesh, pml: PMLSpec, layers: int) -> int:
    """Repair the swept layers of a cylindrical PML, so that the PML has its full thickness everywhere.

    Why: where the air's curved outer face meets a mirror plane, netgen barely moves the vertices of the layers it
    grows, and the PML is then thin in a wedge along the plane, which reflects (VALIDATION.md, "Swept PML layers
    around a cylinder").

    What: every PML vertex grown from the curved face is put where an ideal radial sweep would put it: layer k at
    radius + k * thickness / layers, straight out from its starting point (same x, same angle).

    How: the three side edges of a prism each link a vertex to the one a layer further out; following these links
    from the curved face gives a column of vertices for each starting point. A column that starts on the edge
    where the curved face meets the flat end (x = start) moves diagonally, so the PML's corner there is square.
    Columns that start on the flat end itself stay as netgen made them.

    Returns the number of vertices moved.
    """
    from netgen.meshing import MeshPoint, Pnt, PointId

    along = AXES.index(pml.axis)
    across = other_axes(along)
    end = pml.start[along] if pml.start[along] is not None else np.inf
    elements = ngmesh.Elements3D().NumPy()
    prisms = np.asarray(elements["nodes"])[np.asarray(elements["type"]) == NETGEN_PRISM][:, :6]
    coordinates = np.array(ngmesh.Coordinates())

    def depth(vertices):  # how far into the PML: past the radius, or past the start along the axis
        points = coordinates[np.asarray(vertices) - 1]
        return np.maximum(np.linalg.norm(points[:, across], axis=1) - pml.radius, points[:, along] - end)

    # the inner triangle is the shallower one (netgen's node order is not relied on)
    inner_first = depth(prisms[:, 0]) <= depth(prisms[:, 3])
    up = {}
    for prism, first in zip(prisms, inner_first):
        for low, high in ((0, 3), (1, 4), (2, 5)):
            a, b = (prism[low], prism[high]) if first else (prism[high], prism[low])
            up[int(a)] = int(b)
    step = pml.thickness / layers
    moved = 0
    for start in set(up) - set(up.values()):
        point = coordinates[start - 1]
        r = float(np.linalg.norm(point[across]))
        if abs(r - pml.radius) > 1e-3 * pml.radius:
            continue  # on the flat end, inside the radius
        on_edge = abs(point[along] - end) < 1e-6 * max(1.0, abs(end))
        direction = point[across] / r
        vertex, layer = start, 0
        while vertex in up:
            vertex, layer = up[vertex], layer + 1
            moved_point = point.copy()
            moved_point[across] = (pml.radius + layer * step) * direction
            if on_edge:
                moved_point[along] = end + layer * step
            ngmesh[PointId(vertex)] = MeshPoint(Pnt(*map(float, moved_point)))
            moved += 1
    return moved


def _name_held_boundaries(ngmesh: NetgenMesh, structure: Structure) -> None:
    """Name the faces where a moving solid touches a held region (``Structure.held``) "held": the mechanics clamps
    them. A face of netgen's lies between two regions (``domin``, ``domout``; 0 outside the mesh)."""
    from ..model import HELD_BOUNDARY

    moving, held = set(structure.solid_regions()), set(structure.held)
    for index, face in enumerate(ngmesh.FaceDescriptors()):
        sides = {ngmesh.GetMaterial(d) if d else None for d in (face.domin, face.domout)}
        if sides & moving and sides & held:
            ngmesh.SetBCName(index, HELD_BOUNDARY)


FILM_BARE = "film_bare_"  # the temporary name of a face the films grow over as more of the region beside it
FILM_LAYER = "film_layer"  # the far side of those prisms: a face inside that region


def _face_key(face: Face) -> tuple[float, ...]:
    """A face by its centre and area: the same face seen from the two solids it lies between."""
    centre = face.center
    return (round(centre.x, 7), round(centre.y, 7), round(centre.z, 7), round(float(face.mass), 9))


@contextmanager
def films_grown(structure: Structure) -> Iterator[tuple[BoundaryLayerParameters | None, dict[str, str | None]]]:
    """netgen's boundary layers for the structure's films (model.Film), with the faces renamed for them while the
    ``with`` block meshes.

    One layer is grown over every face between the films' solids and the region they grow into: from each
    film's face as the film's region, from the rest as more of that region (netgen ends a layer only on mirror
    planes and outer walls, so it cannot end where a film does). Those other faces get a temporary name
    (``film_bare_<n>``) for the meshing, and their own names back when the block ends, by an error too.

    Parameters
    ----------
    structure : Structure
        The structure; its geometry's faces are renamed in place inside the block.

    Yields
    ------
    BoundaryLayerParameters or None
        None without films.
    dict of str to str or None
        The temporary name of each renamed face and its own name (`_name_film_boundaries` names the mesh's faces
        by it).

    Raises
    ------
    ValueError
        If no face of a film's name lies between a solid and the region the film grows into.
    """
    layer, renamed = _film_layers(structure)
    try:
        yield layer, renamed
    finally:
        for face in structure.geometry.faces:
            if face.name in renamed:
                face.name = renamed[face.name]


def _film_layers(structure: Structure) -> tuple[BoundaryLayerParameters | None, dict[str, str | None]]:
    """`films_grown`'s boundary layers, and the faces it renames (renamed here)."""
    from netgen.meshing import BoundaryLayerParameters

    films = structure.films
    if not films:
        return None, {}
    into = films[0].into
    faces_of: dict[str, set] = {}  # each region's faces, by `_face_key`
    for solid in structure.geometry.solids:
        faces_of.setdefault(solid.name, set()).update(_face_key(face) for face in solid.faces)
    into_faces = faces_of.get(into, set())
    footprints = {film.face for film in films}
    faces = list(structure.geometry.faces)
    on_into = [f for f in faces if f.name in footprints and _face_key(f) in into_faces]  # footprints on `into`
    under = {region for region, own in faces_of.items() if region != into and any(_face_key(f) in own for f in on_into)}
    placed = {f.name for f in on_into}
    if footprints - placed or not under:
        raise ValueError(
            f"The films' faces {sorted(footprints - placed) or sorted(footprints)} lie between no solid and the "
            f"region {into!r} they grow into. Name the face each film lies on (its footprint on the crystal)."
        )
    solid_faces = set().union(*(faces_of[region] for region in under))
    renamed: dict[str, str | None] = {}
    temporary: dict[str | None, str] = {}
    for face in faces:
        key = _face_key(face)
        if face.name in footprints or face.name in renamed or key not in solid_faces or key not in into_faces:
            continue  # a face shared by two solids comes twice: renamed already the first time
        name = temporary.setdefault(face.name, f"{FILM_BARE}{len(temporary)}")
        renamed[name] = face.name
        face.name = name
    first = films[0]
    layer = BoundaryLayerParameters(
        boundary="|".join(re.escape(name) for name in sorted(footprints) + sorted(renamed)),
        thickness=[first.thickness / first.layers] * first.layers,
        new_material={**{film.face: film.region for film in films}, **dict.fromkeys(renamed, into)},
        domain=re.escape(into),
        outside=False,
        project_boundaries="sym_.*|outer",
        limit_growth_vectors=True,  # shorter where layers from facing faces would meet (a narrow gap)
        disable_curving=False,  # curved like the surface they grow from
    )
    return layer, renamed


def _name_film_boundaries(ngmesh: NetgenMesh, structure: Structure, renamed: Mapping[str, str | None]) -> None:
    """After the films' layers: each film's top ("mapped_<face>") and its edges (the faces between the film and the
    prisms beside it) are named its ``top_name``; the faces renamed for the meshing get their names back, and the
    far side of the prisms of the region beside the films is ``film_layer``.

    A film is told by its domain (the one beyond its own face), not by its region: two films of one region (an
    electrode and the pads, both of the same metal) keep their own names.

    Raises
    ------
    ValueError
        If netgen grew two films of different names as one domain.
    """
    films = {film.face: film for film in structure.films}
    descriptors = list(ngmesh.FaceDescriptors())
    regions = {i: ngmesh.GetMaterial(i) for i in range(1, ngmesh.GetNDomains() + 1)}
    top_of: dict[int, str] = {}  # film domain: the name of its top and edges
    for index, descriptor in enumerate(descriptors):
        film = films.get(ngmesh.GetBCName(index))
        if film is None:
            continue
        for domain in (descriptor.domin, descriptor.domout):
            if regions.get(domain) == film.region:
                if top_of.setdefault(domain, film.top_name) != film.top_name:
                    raise ValueError(
                        f"netgen grew the films {top_of[domain]!r} and {film.top_name!r} as one domain: give them "
                        "regions of their own."
                    )
    for index, descriptor in enumerate(descriptors):
        name = ngmesh.GetBCName(index)
        mapped = name[len("mapped_") :] if name.startswith("mapped_") else None
        if name in renamed:
            ngmesh.SetBCName(index, renamed[name] or "default")
        elif mapped in renamed:
            ngmesh.SetBCName(index, FILM_LAYER)
        elif mapped in films:
            ngmesh.SetBCName(index, films[mapped].top_name)
        elif name not in films and descriptor.domin > 0 and descriptor.domout > 0:
            domain = descriptor.domin if descriptor.domin in top_of else descriptor.domout
            if domain in top_of:
                ngmesh.SetBCName(index, top_of[domain])  # an edge of the film


def _name_swept_pml_boundaries(ngmesh: NetgenMesh, grown_from: Mapping[str, str]) -> None:
    """After the layers: the faces they grew from are inside the mesh now ("pml_start"), and netgen's new outside
    faces ("mapped_<name>") are the canonical "outer"."""
    for index in range(len(ngmesh.FaceDescriptors())):
        name = ngmesh.GetBCName(index)
        if name in grown_from:
            ngmesh.SetBCName(index, "pml_start")
        elif name.startswith("mapped_") and name[len("mapped_") :] in grown_from:
            ngmesh.SetBCName(index, "outer")
