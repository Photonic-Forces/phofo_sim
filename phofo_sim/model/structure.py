"""Structure: a device before it is meshed, with everything the physics and the mesher need.

A `phofo_sim.Structure` describes one device: its shape, the material of each region, the mirror planes that cut
it, the lattice of a unit cell, the perfectly matched layers (`phofo_sim.PMLSpec`) and the critical dimensions
that a mesh must resolve (`phofo_sim.features`). It has no mesh yet, so making one costs almost nothing.

A geometry builder makes it from a design, and `phofo_sim.Structure.mesh` turns it into a `phofo_sim.Model`,
the input of every solver::

    from phofo_sim.geom import nanobeam

    design = nanobeam.published("Chan2012")
    structure = nanobeam.cavity(design)            # a Structure: no mesh yet
    model = structure.mesh("medium")               # a Model: meshes, and prints the mesh report

For a shape of your own, make the geometry with netgen.occ and call ``ps.Structure(geometry, materials, ...)``
yourself (examples/05_your_own_shape.ipynb); `phofo_sim.check_structure` then tests that it keeps the rules.

What a Structure is used for:

* `phofo_sim.Structure.mesh` meshes it. One Structure gives many Models: ``structure.mesh("smoke")`` for a first
  look, ``structure.mesh("medium", across={"web": 4})`` with one target changed.
* `phofo_sim.Structure.mesh_settings` gives the settings that such a mesh would use, without meshing.
* `phofo_sim.Structure.symmetry_classes` lists the symmetry classes that its mirror planes allow: the choices for
  the ``symmetry`` of a solve.
* `phofo_sim.convergence` refines it from a preset, and records whether a quantity has converged there.

The rules that every Structure follows (the names of its regions and boundaries, and what each boundary means for
the optics and the mechanics) are in the docstring of `phofo_sim.model`.
"""

from __future__ import annotations

import time
from dataclasses import dataclass, field
from itertools import product
from typing import TYPE_CHECKING

import numpy as np

from .. import mesh as meshing
from ..mesh.film import check_layers
from ..messages import Status, warn
from ..units import AXES, other_axes
from . import symmetry as symmetry_module
from .model import Model, check_mesh_against_structure

if TYPE_CHECKING:
    from collections.abc import Callable, Sequence
    from typing import Any

    from netgen.occ import TopoDS_Shape
    from ngsolve.comp.pml import PML
    from numpy.typing import ArrayLike

    from ..materials import Material
    from ..mesh import Coarsening, MeshSettings
    from ..solve.driven.layers import Stack
    from ..solve.driven.ports import Port
    from ..typehints import Physics, SymmetryClass
    from .features import Feature
    from .symmetry import MirrorPlane

OPTICAL_CLASS = {"pec": "pec", "pmc": "pmc", "odd": "pec", "even": "pmc"}
MECHANICAL_CLASS = {
    "symmetric": "symmetric",
    "antisymmetric": "antisymmetric",
    "even": "symmetric",
    "odd": "antisymmetric",
}


@dataclass
class PMLSpec:
    """Perfectly matched layers: which regions, where they start, how thick, how strong.

    Parameters
    ----------
    regions : tuple of str
        The region names that are PML, e.g. ``("pml", "si_pml")``; each must be in ``Structure.materials``.
    thickness : float, default 0.5
        In µm, the same on every side that has a PML.
    start : tuple of 3 float or None, default (None, None, None)
        (x, y, z): the PML stretches the coordinates beyond these values; None for an axis without one.
    optical_strength : complex, default 2j
        The (imaginary) stretching strength α of NGSolve's Cartesian PML, for the optics. Calibrated with the
        cavity benchmarks (VALIDATION.md, "Meshing and PML").
    mechanical_strength : complex, default 1j
        The same strength, for the mechanics. With 0 the mechanics has no PML: a solid in the PML regions is
        then ordinary material for it (`Model.pml`).
    radius : float, optional
        In µm: a radial PML instead, stretching beyond this distance from the origin (a spherical shell).
    axis : {"x", "y", "z"}, optional
        With `radius`: a cylinder around this axis: radial in the other two coordinates, and along the axis
        beyond ``start[axis]`` (if given), e.g. a beam along x running into the PML.
    layers : int, optional
        Mesh the PML as at least this many prism layers of equal thickness, swept outward from the surface where
        it starts (netgen boundary layers), instead of tetrahedra; more if the mesh preset asks for thinner ones
        (``meshing.swept_layers``). The geometry then holds no PML solids.
    grown_from : dict of str to str, optional
        With `layers`: ``{boundary name: PML region}`` for the faces the layers grow from, e.g.
        ``{"outer": "pml", "outer_solid": "si_pml"}``. After meshing those faces are named "pml_start" and the
        new outside faces "outer".
    start_low : tuple of 3 float or None, default (None, None, None)
        (x, y, z): and below these values, for a model that has a PML on its low side too (one that no mirror
        plane cuts there, e.g. a beam with both its ends in the model).
    """

    regions: tuple[str, ...]
    thickness: float = 0.5
    start: tuple[float | None, float | None, float | None] = (None, None, None)
    optical_strength: complex = 2j
    mechanical_strength: complex = 1j
    radius: float | None = None
    axis: str | None = None
    layers: int | None = None
    grown_from: dict[str, str] | None = None
    start_low: tuple[float | None, float | None, float | None] = (None, None, None)

    def transformation(self, physics: Physics) -> PML:
        """The NGSolve pml transformation for one physics.

        Parameters
        ----------
        physics : {"optics", "mechanics"}
            Whose strength to use: `optical_strength` or `mechanical_strength`.

        Returns
        -------
        ngsolve.comp.pml.PML
            Cartesian, beyond `start` and below `start_low`; radial with a `radius`; a cylinder with a `radius`
            and an `axis`.
        """
        from ngsolve import pml

        strength = self.optical_strength if physics == "optics" else self.mechanical_strength
        far = 1e3  # no PML on a side without a start value: a point that is never reached
        if self.radius is not None and self.axis is not None:
            along = AXES.index(self.axis)
            across = other_axes(along)
            start = self.start[along] if self.start[along] is not None else far
            if self.start_low[along] is None:
                along_axis = pml.HalfSpace(point=(start,), normal=(1.0,), alpha=strength)
            else:  # both ends of the axis
                along_axis = pml.Cartesian(mins=(self.start_low[along],), maxs=(start,), alpha=strength)
            return pml.Compound(
                along_axis,
                pml.Radial(origin=(0, 0), rad=self.radius, alpha=strength),
                dims1=(along + 1,),
                dims2=tuple(i + 1 for i in across),
            )
        if self.radius is not None:
            return pml.Radial(origin=(0, 0, 0), rad=self.radius, alpha=strength)
        mins = tuple(-far if s is None else s for s in self.start_low)
        maxs = tuple(far if s is None else s for s in self.start)
        return pml.Cartesian(mins=mins, maxs=maxs, alpha=strength)


@dataclass(frozen=True)
class Film:
    """A thin film meshed as prism layers, grown from a face of the geometry into the region beside it.

    A film of a few tens of nm (an electrode) meshed as tetrahedra needs elements as small as its thickness all
    over it. As prisms it is `layers` layers over the triangles of the face it lies on: the mesher grows it with
    netgen's boundary layers, as it grows a swept PML (``mesh.meshing.films_grown``). Leave the film out of the
    geometry: draw the face it lies on (its footprint, imprinted on the crystal's surface, e.g. by gluing a
    ``WorkPlane...Face()`` to the shape) and name it `face`; the film takes `thickness` from the region `into`
    beside it (the vacuum), which must have elements thicker than the film there.

    netgen can end a grown layer only on mirror planes and outer walls. So the mesher grows a layer over every face
    between the film's solid and `into`: the footprint as the film, the rest as more of `into` (thin prisms of
    vacuum). That surface must end on mirror planes and outer walls only (not on a PML, nor on a periodic face).

    After meshing, the footprint keeps its name (now the face between the crystal and the film), and the film's
    other faces, its top and its edges, are named `top`: an electrode film is ``Film("electrode_top", 0.04,
    "more")``, both its faces ``electrode_top``.

    A film on a 3D model of tetrahedra, then. When the whole model is a film or a stack of them on one outline (a
    string, a drum, a column of layers), `mesh.film.extrude_film` and `extrude_stack` mesh all of it in prisms
    instead, without a Structure. Not to be confused with ``physics.mechanics.film.Plate``, a stressed membrane as
    a 2D plate (its thickness a number, no prisms).

    Parameters
    ----------
    face : str
        The name of the face(s) the film lies on, between a solid region and `into`.
    thickness : float
        In µm.
    region : str
        The film's region; it needs a material in ``Structure.materials``.
    into : str, default "vacuum"
        The region the film grows into.
    layers : int, default 2
        Prism layers through the thickness.
    top : str, optional
        The name of the film's top and edges; default `face`.

    Raises
    ------
    ValueError
        If `thickness` is not positive or `layers` is below 1.
    """

    face: str
    thickness: float
    region: str
    into: str = "vacuum"
    layers: int = 2
    top: str | None = None

    def __post_init__(self) -> None:
        check_layers(self.thickness, self.layers, self)

    @property
    def top_name(self) -> str:
        """The name of the film's top and edges after meshing."""
        return self.top or self.face


@dataclass
class Structure:
    """A geometry with everything the physics and the mesher need. Cheap: no mesh yet.

    A geometry builder (``geom.nanobeam``, or your own netgen.occ code) makes one; `mesh` turns it into a `Model`.
    The rules it follows (region and boundary names, what the boundaries mean) are in the docstring of
    phofo_sim/model.

    Parameters
    ----------
    geometry : netgen.occ shape or None
        The shape of the modelled part (e.g. one octant), regions named with ``.mat(...)``, outside faces with
        the canonical names (the docstring of phofo_sim/model). None for a model made from a mesh
        (`Model.from_mesh`).
    materials : dict of str to Material
        ``{region name: Material}``.
    mirrors : tuple of str, or dict, default ()
        The mirror planes that cut the model: axes, ``("x", "y", "z")``, for the planes through 0, or
        ``{name: plane}`` for any plane, e.g. ``{"y": "y", "m60": ps.plane(normal=(-0.866, 0.5, 0))}`` or
        ``ps.plane(normal, point=(0.2, 0, 0))`` for a plane that misses the origin. Kept as
        ``{name: MirrorPlane}``.
    periodic : dict of str to float or array_like, optional
        The lattice of a unit cell: ``{axis: period in µm}``, e.g. ``{"x": 0.436}``, or
        ``{name: lattice vector}``, e.g. ``{"a1": (0.5, 0, 0), "a2": (0.25, 0.433, 0)}`` for a hexagonal cell.
        The attribute ``lattice`` gives the vectors.
    pml : PMLSpec, optional
        The perfectly matched layers. None: no PML.
    features : list of Feature, optional
        Critical dimensions the mesh must resolve (``ps.features``).
    nominal : dict of str to float, optional
        Expected frequencies in Hz, ``{"optics": 194e12, "mechanics": 5.1e9}``: they set the element sizes
        before a solve.
    zones : dict of str to float, optional
        ``{region: maximum element size (µm)}``, extra limits on top of the targets.
    selectors : dict of str to callable, optional
        Mode selectors that make sense for this structure: ``{name: function(model, mode) -> value}``, for
        ``ModeSet.select``.
    recipe : dict, optional
        Builder name and parameters, so that a saved run can rebuild the geometry.
    views : list of (str, float), optional
        Planes for ``show_mesh``, ``[(axis, value), ...]``; empty: automatic.
    mechanics_only : tuple of str, default ()
        Solid regions that carry only the mechanics: beyond the air and the optical PML, where the light has
        died out (a beam's supports). The optical field is not defined there, and the mesher sizes them for sound
        only.
    held : tuple of str, default ()
        Regions that do not move: a solid the light sees but the mechanics leaves out (the half of a split beam
        that is held still while the other moves), or a box of air that holds a solid's face still. A moving solid
        is clamped where it touches one: the mesher names those faces ``held`` (``model.HELD_BOUNDARY``). They carry no
        displacement (`solid_regions` leaves them out), and g0 does not move their surfaces. Not in the PML.
    core : list of (low, high), optional
        Where the modes live, as boxes ``[(low, high), ...]`` of (x, y, z) corners in µm, None for an axis
        without a bound: e.g. ``[((None, -0.36, None), (None, 0.36, None))]`` for the strip ``|y| < 0.36``. A mesh
        with ``MeshSettings.coarsening`` grows its elements and lowers its targets with the distance from these
        boxes (`core_distance`); without it, or with no core, the mesh is the same everywhere.
    coarsening : Coarsening, optional
        The Coarsening its meshes use unless told otherwise (a builder with a core sets it, e.g.
        ``snowflake.cavity``): ``structure.mesh("medium")`` is graded then, ``mesh("medium", coarsening=False)``
        uniform. None: uniform unless asked.
    name : str, default ""
        For reports.
    mesh_defaults : dict, optional
        MeshSettings values its meshes use unless told otherwise, on top of the preset's, e.g.
        ``{"grading": 0.6, "curvature_safety": 3.0}`` (``snowflake.cavity``); an override of the same name wins.
    films : tuple of Film, default ()
        Thin films meshed as prism layers (`Film`): an electrode of tens of nm without tetrahedra that small. Those
        grown together share their thickness, layers and `into`.
    ports : tuple of Port, default ()
        The ports of a driven problem (``driven.ports.add`` puts them in): slabs of a waveguide whose regions are
        copies named ``<region>_<port>``, with their two faces identified (``periodic_<port>``).
    stack : Stack, optional
        For a periodic cell lit by a plane wave (a grating, a metasurface): its planar layers along z without the
        pattern, which give the background field (``driven.layers.Stack``; ``geom.metasurface`` sets it).

    Attributes
    ----------
    lattice : dict of str to ndarray
        ``{name: lattice vector}`` from `periodic`, each three numbers in µm; empty without a lattice.
    symmetry_group : list of ndarray
        The 3 x 3 matrices of the group that the reflections of the mirror planes generate, the identity first.

    Raises
    ------
    ValueError
        If a region of `pml`, `mechanics_only` or `held` has no material, or a region is both held and in the
        PML or carries only the mechanics.

    Warns
    -----
    SimulationWarning
        If two mirror planes are not perpendicular: the model then misses some modes.

    See Also
    --------
    Model : A meshed Structure, the input of every solver.
    PMLSpec : The perfectly matched layers of a Structure.

    Examples
    --------
    A builder makes the structure, and `mesh` gives a model of it:

    >>> from phofo_sim.geom import nanobeam
    >>> structure = nanobeam.cavity(nanobeam.published("Chan2012"))
    >>> model = structure.mesh("medium")                       # prints the mesh report
    >>> coarse = structure.mesh("smoke", quiet=True)           # another Model of the same structure
    >>> classes = structure.symmetry_classes("optics")         # the choices for the `symmetry` of a solve
    """

    geometry: TopoDS_Shape | None
    materials: dict[str, Material]
    mirrors: tuple[str, ...] | dict[str, str | MirrorPlane | ArrayLike] = ()
    periodic: dict[str, float | ArrayLike] = field(default_factory=dict)
    pml: PMLSpec | None = None
    features: list[Feature] = field(default_factory=list)
    nominal: dict[str, float] = field(default_factory=dict)
    zones: dict[str, float] = field(default_factory=dict)
    selectors: dict[str, Callable[..., Any]] = field(default_factory=dict)
    recipe: dict[str, Any] = field(default_factory=dict)
    views: list[tuple[str, float]] = field(default_factory=list)
    mechanics_only: tuple[str, ...] = ()
    held: tuple[str, ...] = ()
    core: list[tuple[Sequence[float | None], Sequence[float | None]]] = field(default_factory=list)
    coarsening: Coarsening | None = None
    name: str = ""
    mesh_defaults: dict[str, Any] = field(default_factory=dict)
    ports: tuple[Port, ...] = ()
    films: tuple[Film, ...] = ()
    stack: Stack | None = None

    def __post_init__(self) -> None:
        self.mirrors = symmetry_module.mirror_planes(self.mirrors)
        self.lattice = symmetry_module.lattice_vectors(self.periodic)
        self.symmetry_group = symmetry_module.symmetry_group(self.mirrors.values())
        if self.pml is not None:
            unknown = sorted(set(self.pml.regions) - set(self.materials))
            if unknown:
                raise ValueError(
                    f"The PML regions {unknown} have no material. The regions are {sorted(self.materials)}; "
                    f"give PMLSpec(regions=...) the names of the PML regions among them."
                )
        self.mechanics_only = tuple(self.mechanics_only)
        unknown = sorted(set(self.mechanics_only) - set(self.materials))
        if unknown:
            raise ValueError(f"mechanics_only names regions {unknown} that have no material.")
        self.held = (self.held,) if isinstance(self.held, str) else tuple(self.held)
        unknown = sorted(set(self.held) - set(self.materials))
        if unknown:
            raise ValueError(f"held names regions {unknown} that have no material.")
        both = sorted(set(self.held) & (set(self.pml_regions) | set(self.mechanics_only)))
        if both:
            raise ValueError(
                f"The regions {both} are held, and in the PML or mechanics_only: a held region is neither."
            )
        self.films = tuple(self.films)
        unknown = sorted({r for f in self.films for r in (f.region, f.into)} - set(self.materials))
        if unknown:
            raise ValueError(f"The films name regions {unknown} that have no material.")
        if len({(f.thickness, f.layers, f.into) for f in self.films}) > 1:
            raise ValueError(
                "The films of a structure are grown together and must share their thickness, layers and the region "
                f"they grow into; these differ: {self.films}."
            )
        oblique = symmetry_module.not_perpendicular(self.mirrors)
        if oblique:
            warn(symmetry_module.not_perpendicular_message(oblique))

    def core_distance(self, points: ArrayLike) -> np.ndarray:
        """The distance of each point from the nearest box of the core.

        Parameters
        ----------
        points : array_like of float, shape (n, 3)
            The points, in µm.

        Returns
        -------
        ndarray of float, shape (n,)
            The distances in µm: 0 inside the core. Zeros when the structure declares no core.
        """
        points = np.atleast_2d(np.asarray(points, dtype=float))
        if not self.core:
            return np.zeros(len(points))
        distances = []
        for low, high in self.core:
            low = np.array([-np.inf if v is None else v for v in low])
            high = np.array([np.inf if v is None else v for v in high])
            outside = np.maximum(low - points, 0.0) + np.maximum(points - high, 0.0)
            distances.append(np.linalg.norm(outside, axis=1))
        return np.min(distances, axis=0)

    def region_family(self, region: str | None) -> set[str | None]:
        """The region and its copies in the port slabs: what a feature declared in `region` lies in.

        Parameters
        ----------
        region : str or None
            The name of a region, e.g. ``Feature.region``.

        Returns
        -------
        set of str
            The region itself and ``<region>_<port>`` for each port of the structure.
        """
        return {region} | {f"{region}_{port.name}" for port in self.ports}

    @property
    def pml_regions(self) -> set[str]:
        """The names of the PML regions, as a set: empty without a PML."""
        return set(self.pml.regions) if self.pml else set()

    def roles(self) -> dict[str, str]:
        """The role of each region.

        Returns
        -------
        dict of str to str
            ``{region: role}``, the role being "solid", "air", "pml_solid" or "pml_air".
        """
        roles = {}
        for region, material in self.materials.items():
            kind = "solid" if material.is_solid else "air"
            roles[region] = f"pml_{kind}" if region in self.pml_regions else kind
        return roles

    def solid_regions(self, held: bool = False) -> list[str]:
        """The regions that carry the displacement: solids, inside a PML or not, except the `held` ones.

        Parameters
        ----------
        held : bool, default False
            Also the held solids: every region of a solid material, for what asks where the solid is (a picture,
            a port's cross-section) and not what moves.

        Returns
        -------
        list of str
            The names of the regions with the role "solid" or "pml_solid" that are not held, or all of them.
        """
        return [
            region
            for region, role in self.roles().items()
            if role in ("solid", "pml_solid") and (held or region not in self.held)
        ]

    def carriers(self, physics: Physics) -> list[str]:
        """The regions that carry the unknowns of one physics.

        Parameters
        ----------
        physics : {"optics", "mechanics"}
            The physics.

        Returns
        -------
        list of str
            For optics every region except the `mechanics_only` ones, for mechanics the solid regions.
        """
        if physics == "optics":
            return [region for region in self.materials if region not in self.mechanics_only]
        return self.solid_regions()

    def boundary_names(self) -> set[str]:
        """The canonical names of the outside boundaries this structure must have.

        Returns
        -------
        set of str
            ``sym_<name>`` for each mirror plane, ``periodic_<name>`` for each lattice vector, and "outer".
        """
        names = {f"sym_{name}" for name in self.mirrors} | {f"periodic_{name}" for name in self.lattice}
        return names | {"outer"}

    # ------------------------------------------------------------------------------- symmetry classes
    @property
    def mass_factor(self) -> int:
        """How many copies of the model make the full structure.

        It is the number of operations of the symmetry group the mirror planes generate: 2 to the number of planes
        when they are perpendicular; 6 for a 60° wedge.
        """
        return len(self.symmetry_group)

    def symmetry_classes(self, physics: Physics) -> list[dict[str, str]]:
        """Every symmetry class of this structure, for one physics.

        Parameters
        ----------
        physics : {"optics", "mechanics"}
            Optics has the conditions "pec" and "pmc", mechanics "symmetric" and "antisymmetric".

        Returns
        -------
        list of dict of str to str
            One ``{mirror name: condition}`` for each combination of conditions on the mirror planes.
        """
        options = ("pec", "pmc") if physics == "optics" else ("symmetric", "antisymmetric")
        return [dict(zip(self.mirrors, choice)) for choice in product(options, repeat=len(self.mirrors))]

    def parse_symmetry(self, symmetry: SymmetryClass | None, physics: Physics) -> dict[str, str]:
        """A symmetry class in the canonical words, with one condition for every mirror plane.

        Parameters
        ----------
        symmetry : dict of str to str, or None
            The condition on each mirror plane, e.g. ``{"y": "pec", "z": "pmc"}``. A condition may also be "even"
            or "odd" (the docstring of phofo_sim/model). None is ``{}``, for a structure without mirror planes.
        physics : {"optics", "mechanics"}
            Whose conditions these are.

        Returns
        -------
        dict of str to str
            The class with the conditions as "pec" or "pmc" (optics), "symmetric" or "antisymmetric" (mechanics):
            ``{"y": "pec"}`` for ``{"y": "odd"}``.

        Raises
        ------
        ValueError
            If `symmetry` names a plane the structure does not have, misses one of its mirror planes, or gives a
            condition that is not known for this physics.
        """
        table = OPTICAL_CLASS if physics == "optics" else MECHANICAL_CLASS
        symmetry = dict(symmetry or {})
        unknown = sorted(set(symmetry) - set(self.mirrors))
        missing = [axis for axis in self.mirrors if axis not in symmetry]
        if unknown:
            raise ValueError(
                f"The model has no mirror plane for {unknown}; its mirror planes are {list(self.mirrors)}."
            )
        if missing:
            example = ", ".join(f'"{a}": "{next(iter(table))}"' for a in self.mirrors)
            raise ValueError(
                f"Give the {physics} symmetry class of every mirror plane; missing: {missing}. "
                f"For example symmetry={{{example}}}."
            )
        parsed = {}
        for axis, value in symmetry.items():
            if value not in table:
                raise ValueError(f"Unknown {physics} symmetry {value!r} for {axis}; use one of {sorted(table)}.")
            parsed[axis] = table[value]
        return parsed

    def mesh_settings(self, preset: str = "medium", **overrides: Any) -> MeshSettings:
        """The MeshSettings of a preset with overrides, as a mesh of this structure uses them.

        Parameters
        ----------
        preset : {"smoke", "medium", "fine"}, default "medium"
            The name of the preset (``phofo_sim.mesh.PRESETS``).
        **overrides
            Values of MeshSettings that replace the preset's, as for ``phofo_sim.mesh.preset``.

        Returns
        -------
        MeshSettings
            The settings, coarsened as this structure's `coarsening` and with its `mesh_defaults` unless the
            overrides say otherwise (``coarsening=False``: uniform).
        """
        overrides = {**self.mesh_defaults, **overrides}
        if "coarsening" not in overrides and self.coarsening is not None:
            overrides["coarsening"] = self.coarsening
        return meshing.preset(preset, **overrides)

    def mesh(
        self, preset: str = "medium", quiet: bool = False, settings: MeshSettings | None = None, **overrides: Any
    ) -> Model:
        """Mesh the structure with its features, and print the mesh report.

        Parameters
        ----------
        preset : {"smoke", "medium", "fine"}, default "medium"
            The resolution targets (see ``phofo_sim.mesh.PRESETS``).
        quiet : bool, default False
            No progress line, and the mesh report is not printed.
        settings : MeshSettings, optional
            A full MeshSettings instead of a preset, used as it is.
        **overrides
            Change targets, e.g. ``across={"web": 4}``, ``perimeter=32``,
            ``points_per_wavelength={"optics": 10}``; ``coarsening=False`` for a uniform mesh of a structure that
            is graded by default (`coarsening`).

        Returns
        -------
        Model
            The meshed structure, with its mesh report.

        Raises
        ------
        ValueError
            If the mesh breaks the rules of phofo_sim/model (`check_mesh_against_structure`): an outside boundary
            without a canonical name, a mirror or periodic face that is missing, regions that differ from the
            materials, or no periodic identification.

        Warns
        -----
        SimulationWarning
            If a declared feature is not found in the mesh: its probe lines do not run through its region.
        """
        from ..mesh.convergence import recorded

        settings = settings or self.mesh_settings(preset, **overrides)
        started = time.perf_counter()
        with Status(quiet) as status:
            ngsolve_mesh = meshing.generate(self, settings, status)
            status("checking the boundary names")
            check_mesh_against_structure(ngsolve_mesh, self)
            status("measuring the features")
            report = meshing.build_report(ngsolve_mesh, self, settings, title=self.name)
            report.convergence = recorded(self, settings)
            model = Model(ngsolve_mesh, self, settings, report)
            status.done(f"meshed {self.name}: {ngsolve_mesh.ne:,} elements in {time.perf_counter() - started:.0f} s")
        if not quiet:
            print(report.table())
        if report.not_found:
            names = ", ".join(m.feature.name for m in report.not_found)
            warn(
                f"Declared features not found in the mesh: {names}. Their probe lines do not run through the "
                f"declared region, so the declaration (or the geometry) is wrong. The report cannot check them."
            )
        return model


def symmetry_label(symmetry: SymmetryClass) -> str:
    """A short label for a symmetry class, e.g. "y pec, z pmc".

    Parameters
    ----------
    symmetry : dict of str to str
        The condition on each mirror plane, e.g. ``{"y": "pec", "z": "pmc"}``.

    Returns
    -------
    str
        The planes in alphabetical order, each with its condition; "no mirrors" for an empty class.
    """
    return ", ".join(f"{axis} {value}" for axis, value in sorted(symmetry.items())) or "no mirrors"
