"""What a mesh has, measured: element sizes and shapes, folded elements, the boundaries on its outside, the normal
of a flat boundary, the periodic identifications, the elements across each declared feature, and how much the PML
attenuates and how finely its mesh follows the decay. How element size
is defined: see phofo_sim/mesh. The physics uses these too (boundary conditions, Bloch phases)."""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np

if TYPE_CHECKING:
    from collections.abc import Iterable, Sequence

    from ngsolve import Mesh
    from numpy.typing import ArrayLike

    from ..model import Model
    from ..model.features import Feature
    from ..typehints import Physics


def element_geometry(mesh: Mesh) -> dict[str, np.ndarray]:
    """The size and shape of every volume element of a mesh.

    From the straight-sided elements; curving changes these little. Quality q = 12 (3V)^(2/3) / Σ edge²,
    a standard measure that is 1 for a regular tetrahedron and goes to 0 for a flat one; it is not defined for
    prisms (nan). A prism's size is that of the three tetrahedra that fill it, so a third of its volume: a prism
    as tall as its triangles are wide then has 1.07 times their edge, like a tetrahedron.

    Parameters
    ----------
    mesh : ngsolve.Mesh
        The mesh.

    Returns
    -------
    dict of str to ndarray
        Per volume element, indexed by element number: "region", its region name; "size" (µm, as defined in
        phofo_sim/mesh); "volume" (µm³); "quality", its shape quality (1 = regular tetrahedron); "prism", whether
        it is a prism (a swept PML layer); "height", a prism's height (µm, nan for other elements); and "centre",
        the element's centre (the mean of its vertices), shape (n, 3).
    """
    ngmesh = mesh.ngmesh
    elements = ngmesh.Elements3D().NumPy()
    coordinates = np.array(ngmesh.Coordinates())
    nodes = np.asarray(elements["nodes"])
    prism = np.asarray(elements["type"]) == NETGEN_PRISM
    volume, quality = np.zeros(len(nodes)), np.full(len(nodes), np.nan)
    height = np.full(len(nodes), np.nan)  # of a prism: its layer thickness, volume / mean triangle area
    tets = ~prism
    corners = coordinates[nodes[tets, :4] - 1]  # (n, 4, 3)
    edges = np.stack([corners[:, j] - corners[:, i] for i in range(4) for j in range(i + 1, 4)], axis=1)
    lengths = np.linalg.norm(edges, axis=2)
    volume[tets] = _tetrahedron_volume(corners)
    quality[tets] = 12 * (3 * volume[tets]) ** (2 / 3) / np.sum(lengths**2, axis=1)
    if prism.any():  # nodes 0-2 one triangle, 3-5 the other; three tetrahedra fill it
        corners = coordinates[nodes[prism, :6] - 1]
        volume[prism] = sum(
            _tetrahedron_volume(corners[:, list(c)]) for c in ((0, 1, 2, 3), (1, 2, 3, 4), (2, 3, 4, 5))
        )
        areas = [
            np.linalg.norm(np.cross(corners[:, b + 1] - corners[:, b], corners[:, b + 2] - corners[:, b]), axis=1) / 2
            for b in (0, 3)
        ]
        height[prism] = volume[prism] / ((areas[0] + areas[1]) / 2)  # true thickness also when sheared
    regions = _element_regions(mesh)
    size = (6 * np.sqrt(2) * np.where(prism, volume / 3, volume)) ** (1 / 3)
    centre = np.zeros((len(nodes), 3))
    centre[tets] = coordinates[nodes[tets, :4] - 1].mean(axis=1)
    if prism.any():
        centre[prism] = coordinates[nodes[prism, :6] - 1].mean(axis=1)
    return dict(
        region=regions,
        size=size,
        volume=volume,
        quality=quality,
        prism=prism,
        height=height,
        centre=centre,
    )


NETGEN_PRISM = 23  # netgen's element type numbers: 20 tetrahedron, 23 prism


def _tetrahedron_volume(corners: np.ndarray) -> np.ndarray:
    a, b, c = (corners[:, i] - corners[:, 0] for i in (1, 2, 3))
    return np.abs(np.einsum("ij,ij->i", a, np.cross(b, c))) / 6


FOLD_ORDER = 10  # integration order of the fold check


def _folded(mesh: Mesh, elements: ArrayLike | None = None) -> np.ndarray:
    """Per element: whether its curved mapping folds over (folded_elements).

    elements: a boolean array, to look at those elements only (False for the others). On a mesh with a deformation
    (meshing.curve) the check costs 12 times as much per element as on a plain curved mesh, so meshing.curve asks
    only about the elements that its straightening changed."""
    from ngsolve import ET, BitArray, Det, IfPos, Integrate, IntegrationRule, TaskManager, dx, specialcf

    det = Det(specialcf.JacobianMatrix(3))
    # One integral per element: its real part is the volume where det J > 0, its imaginary part where det J < 0
    # (NGSolve integrates element-wise only a single function). In a TaskManager: on the threads of ps.limit_threads.
    with TaskManager():
        if elements is None:
            volume = Integrate(IfPos(det, 1.0, 1j), mesh, element_wise=True, order=FOLD_ORDER)
        else:
            rules = {shape: IntegrationRule(shape, FOLD_ORDER) for shape in (ET.TET, ET.PRISM, ET.PYRAMID, ET.HEX)}
            only = dx(definedonelements=BitArray([bool(e) for e in elements]), intrules=rules)
            volume = Integrate(IfPos(det, 1.0, 1j) * only, mesh, element_wise=True)
    volume = np.asarray(volume.NumPy())
    return (volume.real > 0) & (volume.imag > 0)


def folded_elements(mesh: Mesh) -> int:
    """Number of curved elements whose mapping folds over.

    In such an element det J changes sign inside the element, so integrals on it are wrong. (A mirrored element,
    det J < 0 throughout, maps fine: netgen makes swept prisms that way. In a PML the forms correct the sign of
    its contribution: physics/problem.py, pml_orientation.)

    Parameters
    ----------
    mesh : ngsolve.Mesh
        The curved mesh.

    Returns
    -------
    int
        The number of folded elements.
    """
    return int(np.sum(_folded(mesh)))


def pml_attenuation(model: Model, physics: Physics, frequency: float) -> float | None:
    """How much the model's PML weakens the wave it lets through least, over a round trip: 2 k Im(α) d.

    A wave that crosses the PML at normal incidence and comes back from its outer wall is weakened by exp of minus
    this; at oblique incidence by less. k is the wavenumber of the wave the PML attenuates least: light in the PML
    region of the lowest refractive index (the air, around a structure), or the fastest sound wave in its solid. On
    the Mie sphere the reflection moved the dissipative coupling by 40 to 130 times exp(-A) (VALIDATION.md, "Complex
    coupling: what g_κ needs").

    Parameters
    ----------
    model : Model
        The model.
    physics : {"optics", "mechanics"}
        Whose PML: its strength (``PMLSpec.optical_strength`` or ``mechanical_strength``) and its regions
        (`Model.pml`).
    frequency : float
        The frequency, in Hz.

    Returns
    -------
    float or None
        2 k Im(α) d, with k in µm⁻¹ and the PML's thickness d in µm; None when this physics has no PML.
    """
    from ..materials.waves import fastest_sound_speed, optical_wavelength

    regions = model.pml(physics)
    if regions is None:
        return None
    spec = model.structure.pml
    strength = complex(spec.optical_strength if physics == "optics" else spec.mechanical_strength)
    materials = [model.structure.materials[region] for region in regions]
    if physics == "optics":
        wavelength = max(optical_wavelength(material, frequency) for material in materials)
    else:
        wavelength = max(fastest_sound_speed(material) for material in materials) / frequency * 1e6
    return float(2 * (2 * np.pi / wavelength) * strength.imag * spec.thickness)


def pml_resolution(model: Model, physics: Physics, frequency: float) -> float | None:
    """How much the field in the model's PML decays across one of its elements, k Im(α) h.

    The largest over the PML's regions. Inside the PML a wave decays as exp(-k Im(α) s), s the depth into it; the mesh
    must follow that. h is the mean depth of the region's elements: a prism's height for a swept layer, else the element
    size (phofo_sim/mesh), whose mean is close to the size the mesh asked for. k is the wavenumber of the shortest wave
    there: light in the region's material, or the slowest sound wave in its solid (for light guided by a solid running
    into the PML an upper bound: its effective index is below the material's). On the Mie sphere a PML with k Im(α) h up
    to 1.5 left the dissipative coupling at its mesh's floor, and from 2.4 up moved it by 4e-3 to 0.6 (VALIDATION.md,
    "Complex coupling: what g_κ needs"); Q took far less of it.

    Parameters
    ----------
    model : Model
        The meshed model.
    physics : {"optics", "mechanics"}
        Whose PML: its strength and its regions (`Model.pml`).
    frequency : float
        The frequency, in Hz.

    Returns
    -------
    float or None
        The largest k Im(α) h over the PML regions that have elements; None when this physics has no PML.
    """
    from ..materials.waves import wavelength

    regions = model.pml(physics)
    if regions is None:
        return None
    spec = model.structure.pml
    strength = complex(spec.optical_strength if physics == "optics" else spec.mechanical_strength)
    geometry = element_geometry(model.mesh)
    depth = np.where(geometry["prism"], geometry["height"], geometry["size"])
    values = []
    for region in regions:
        inside = geometry["region"] == region
        if inside.any():
            k = 2 * np.pi / wavelength(physics, model.structure.materials[region], frequency)
            values.append(k * strength.imag * float(depth[inside].mean()))
    return float(max(values)) if values else None


def outside_boundaries(mesh: Mesh) -> dict[str, set[str]]:
    """The boundaries on the outside of the mesh, with the regions each one touches.

    Interfaces between two regions inside the mesh (for example silicon against air) are not included.

    Parameters
    ----------
    mesh : ngsolve.Mesh
        The mesh.

    Returns
    -------
    dict of str to set of str
        ``{boundary name: {regions}}``.
    """
    regions = mesh.GetMaterials()  # regions[i - 1] is the region with netgen domain number i
    touching = {}
    for face in mesh.ngmesh.FaceDescriptors():
        if face.domin == 0 or face.domout == 0:  # domain number 0 means "outside the mesh"
            inside = face.domin or face.domout
            touching.setdefault(face.bcname, set()).add(regions[inside - 1])
    return touching


def plane_normal(mesh: Mesh, boundary: str, tolerance: float = 1e-6) -> np.ndarray:
    """The unit normal of a flat boundary.

    The boundary may consist of several parallel faces (for example both x faces of a box). The area average of
    n nᵀ over the boundary is n nᵀ itself for parallel faces: one eigenvalue 1, the normal its eigenvector.

    Parameters
    ----------
    mesh : ngsolve.Mesh
        The mesh.
    boundary : str
        The name of the boundary.
    tolerance : float, default 1e-6
        The boundary is flat when the largest eigenvalue of the average n nᵀ is within this of 1.

    Returns
    -------
    ndarray of float, shape (3,)
        The unit normal, with its first non-zero component positive.

    Raises
    ------
    ValueError
        If the boundary is not flat.
    """
    from ngsolve import CF, Integrate, ds, specialcf

    normal = specialcf.normal(3)
    area = Integrate(CF(1) * ds(boundary), mesh)
    average = np.array(
        [[Integrate(normal[i] * normal[j] * ds(boundary), mesh) / area for j in range(3)] for i in range(3)]
    )
    values, vectors = np.linalg.eigh(average)
    if values[-1] < 1 - tolerance:
        raise ValueError(
            f"The boundary {boundary!r} is not flat (its normal varies; the largest eigenvalue of "
            f"the average n nᵀ is {values[-1]:.4f}, not 1). Symmetry and antisymmetry conditions need "
            f"a flat plane."
        )
    n = vectors[:, -1]
    n[np.abs(n) < 1e-12] = 0.0
    return n * np.sign(n[np.flatnonzero(np.abs(n) > 1e-9)[0]])


def identification_translations(mesh: Mesh) -> list[np.ndarray]:
    """The translation of each periodic identification of a mesh, in NGSolve's numbering.

    NGSolve's Periodic space takes one phase per identification, in this order, so the Bloch phases come from
    these vectors. Every vertex pair is checked, which also confirms that both sides were meshed as copies.

    Parameters
    ----------
    mesh : ngsolve.Mesh
        A mesh with periodic faces.

    Returns
    -------
    list of ndarray
        The translation of each identification, three numbers in µm.

    Raises
    ------
    ValueError
        If the vertex pairs of an identification are not all shifted by the same vector: the two sides were not
        meshed as copies.
    """
    ngmesh = mesh.ngmesh
    coordinates = np.array(ngmesh.Coordinates())
    pairs = np.array([(p.nr, q.nr, n) for p, q, n in ngmesh.GetIdentifications()])
    translations = []
    for number in range(1, ngmesh.GetNrIdentifications() + 1):
        selected = pairs[pairs[:, 2] == number]
        shifts = coordinates[selected[:, 1] - 1] - coordinates[selected[:, 0] - 1]
        if np.ptp(shifts, axis=0).max() > 1e-6:
            raise ValueError(
                f"Periodic identification {number} is not one translation: the two sides were not meshed as copies."
            )
        translations.append(shifts[0])
    return translations


# Features: how many elements each declared feature got.


@dataclass
class FeatureMeasurement:
    """What the mesh report found for one feature.

    Parameters
    ----------
    feature : Feature
        The Feature (phofo_sim/model/features.py).
    elements : float
        Elements across (or around the full outline): the feature's length divided by the mean size of the
        elements along it.
    target : float
        The number of elements the feature should have.
    found : bool
        The probe points lie in the declared region (the feature exists in the mesh).
    region_share : float
        Share of the probe points inside the declared region.
    """

    feature: Feature  # the Feature (phofo_sim/model/features.py)
    elements: float  # elements across (or around the full outline): the feature's length divided by the
    # mean size of the elements along it
    target: float
    found: bool  # the probe points lie in the declared region (the feature exists in the mesh)
    region_share: float  # share of the probe points inside the declared region

    @property
    def ratio(self) -> float:
        """The elements the feature has, divided by its target; infinite without a target."""
        return self.elements / self.target if self.target else np.inf

    @property
    def low(self) -> bool:
        """Whether the feature is found in the mesh and has fewer elements than its target."""
        return self.found and self.elements < self.target - 1e-9


def elements_along(
    mesh: Mesh, points: ArrayLike, region: str | Iterable[str] | None = None, lattice: Sequence[ArrayLike] = ()
) -> tuple[np.ndarray, float]:
    """The elements a line of points runs through.

    Uses NGSolve's point location, which works on curved elements. Points outside the mesh are ignored, unless a
    lattice shift (one lattice vector, or a sum or difference of two) moves them into it.

    Parameters
    ----------
    mesh : ngsolve.Mesh
        The mesh.
    points : array_like of float, shape (n, 3)
        The points of the line, in µm.
    region : str or iterable of str, optional
        A name, or a collection of names (a region and its copies in port slabs, `Structure.region_family`):
        only elements of these regions count. Default: every element.
    lattice : sequence of array_like of float, shape (3,), default ()
        The lattice vectors of a periodic cell, in µm.

    Returns
    -------
    numbers : ndarray of int
        The distinct numbers of the elements.
    share : float
        The share of the points in `region`; without a region, the share inside the mesh.
    """
    points = np.asarray(points, dtype=float)
    located = mesh(points[:, 0], points[:, 1], points[:, 2])
    numbers = np.asarray(located["nr"]).copy()
    if len(lattice) and (numbers < 0).any():
        from ..model.symmetry import lattice_shifts

        for shift in lattice_shifts(lattice):
            outside = numbers < 0
            if not outside.any():
                break
            moved = points[outside] + shift
            numbers[outside] = np.asarray(mesh(moved[:, 0], moved[:, 1], moved[:, 2])["nr"])
    inside = numbers >= 0
    if region is not None:
        region_of_element = _element_regions(mesh)
        in_region = np.zeros(len(numbers), dtype=bool)
        names = [region] if isinstance(region, str) else list(region)
        in_region[inside] = np.isin(region_of_element[numbers[inside]], names)
        share = float(in_region.mean())
        numbers = numbers[in_region]
    else:
        share = float(inside.mean())
        numbers = numbers[inside]
    return np.unique(numbers), share


def measure(
    mesh: Mesh,
    feature: Feature,
    target: float,
    element_size: np.ndarray,
    prism_height: np.ndarray | None = None,
    lattice: Sequence[ArrayLike] = (),
    regions: Iterable[str] | None = None,
) -> FeatureMeasurement:
    """How many elements one feature has in a mesh.

    "Elements across" is the length of the feature divided by the mean size of the elements its probe line runs
    through. (Simply counting those elements would overstate it about twofold: a straight line through a
    tetrahedral mesh crosses roughly twice as many elements as fit across it.) Through swept prism layers the
    line runs through each layer once: there it is the length over the layers' height, rounded to whole layers.

    Parameters
    ----------
    mesh : ngsolve.Mesh
        The mesh.
    feature : Feature
        The feature to measure.
    target : float
        The number of elements the feature should have; kept in the measurement.
    element_size : ndarray of float
        The size of every element (µm), indexed by element number (`element_geometry`, "size").
    prism_height : ndarray of float, optional
        The height of every prism of a swept layer (µm), nan for other elements (`element_geometry`, "height").
    lattice : sequence of array_like of float, shape (3,), default ()
        The lattice vectors of a periodic cell; a probe point beyond a periodic face is moved back into the cell
        (a detected web runs across the face).
    regions : iterable of str, optional
        The regions the feature may lie in (default its own): with port slabs, its copies there too.

    Returns
    -------
    FeatureMeasurement
        The elements of the segment that has the fewest, and whether the feature was found: more than 90% of the
        probe points of every segment lie in its regions.
    """
    values, shares = [], []
    for line in feature.sample_lines():
        numbers, share = elements_along(mesh, line, regions or feature.region, lattice)
        shares.append(share)
        if len(numbers) == 0:
            values.append(0.0)
            continue
        length = np.sum(np.linalg.norm(np.diff(line, axis=0), axis=1)) * feature.scale
        if prism_height is not None and np.isfinite(prism_height[numbers]).all():
            values.append(float(max(1, round(length / float(np.mean(prism_height[numbers]))))))
            continue
        values.append(length / float(np.mean(element_size[numbers])))
    share = float(min(shares))
    return FeatureMeasurement(feature, float(min(values)), float(target), share > 0.9, share)


def _element_regions(mesh: Mesh) -> np.ndarray:
    """Region name of every volume element, as an array indexed by element number (cached on the mesh)."""
    cached = getattr(mesh, "_phofo_element_regions", None)
    if cached is not None and len(cached) == mesh.ne:
        return cached
    names = np.array(mesh.GetMaterials())
    index = mesh.ngmesh.Elements3D().NumPy()["index"]
    regions = names[np.asarray(index) - 1]
    try:
        mesh._phofo_element_regions = regions
    except AttributeError:
        pass
    return regions
