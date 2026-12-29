"""Model: a meshed Structure, the input of every solver; and the check that a mesh keeps the rules.

A `phofo_sim.Model` is one mesh of a `phofo_sim.Structure`. It holds the NGSolve mesh, the structure it was made
from, the settings of the mesh and the mesh report: ``model.mesh``, ``model.structure``, ``model.settings`` and
``model.report``. You do not call ``Model(...)`` yourself; a model comes from one of::

    model = structure.mesh("medium")                       # the usual way: meshes, and prints the mesh report
    model = ps.Model.from_mesh(mesh, materials)            # a mesh made elsewhere

(`phofo_sim.Structure.mesh`, `phofo_sim.Model.from_mesh`), and is the first argument of every solver::

    optical = ps.optics.solve(model, near=194e12, symmetry={"x": "pmc", "y": "pec", "z": "pmc"})
    mechanical = ps.mechanics.solve(model, window=(4.5e9, 5.7e9))
    bands = ps.bloch.solve(model, k=ps.bloch.path("Γ", "X", n=20), physics="optics")

A result keeps the model it was computed on, and so its mesh report.

To look at a model before a solve:

* `phofo_sim.Model.summary` prints the regions, their elements, the unknowns of each physics and the state of the
  mesh.
* `phofo_sim.Model.show_mesh` and `phofo_sim.Model.show_geometry` draw cuts, coloured by element size and by
  material.
* `phofo_sim.Model.degrees_of_freedom` counts the unknowns of each physics, which set the memory of a solve.
* ``model.report`` is the mesh report: what the mesh has at each feature, against the targets.

`phofo_sim.model.check_mesh_against_structure` is the check that a mesh keeps the rules of `phofo_sim.model`
(canonical boundary names, regions, periodic identification). Both ways to a model run it.
"""

from __future__ import annotations

import copy
from typing import TYPE_CHECKING

from ..mesh import outside_boundaries

if TYPE_CHECKING:
    from collections.abc import Mapping, Sequence
    from typing import Any

    from matplotlib.figure import Figure
    from ngsolve import Mesh
    from ngsolve.comp.pml import PML
    from ngsolve.webgui import WebGLScene
    from numpy.typing import ArrayLike

    from ..materials import Material
    from ..mesh import MeshSettings
    from ..mesh.report import MeshReport
    from ..physics.problem import BlochCondition
    from ..results import Mode
    from ..solve.driven.layers import Stack
    from ..typehints import Physics, SymmetryClass
    from .structure import PMLSpec, Structure
    from .symmetry import MirrorPlane

ELECTRODE_PREFIX = "electrode"  # outside faces named electrode...: free for the mechanics, PEC for the optics
LOAD_PREFIX = "load"  # outside faces named load...: free for the mechanics (a static load acts there), PEC for optics
FREE_PREFIXES = (ELECTRODE_PREFIX, LOAD_PREFIX)
HELD_BOUNDARY = "held"  # the faces where a moving solid touches a held region (Structure.held): clamped


class Model:
    """A meshed Structure: the input of every solver.

    A Structure holds what is known without a mesh; a Model is one mesh of it, and holds what needs the mesh. One
    Structure gives many Models (``structure.mesh("medium")``), and each result keeps its own. The physics modules
    accept any Model, whichever builder made its structure. The four arguments are kept as attributes of the same
    names.

    Parameters
    ----------
    mesh : ngsolve.Mesh
        The NGSolve mesh (curved).
    structure : Structure
        The Structure it was made from.
    settings : MeshSettings
        The mesh settings (preset and targets).
    report : MeshReport
        The mesh report; also kept with every result.

    Attributes
    ----------
    released_shape : dict or None
        ``{"release": Release, "scale": float}`` inside ``Release.shape()`` (``mechanics.shape``), where every solve
        runs on the released shape; None on the drawn shape.

    See Also
    --------
    Structure.mesh : Meshes a Structure, and gives its Model.
    Model.from_mesh : A Model of a mesh made elsewhere.

    Examples
    --------
    Mesh a structure, look at the model, and give it to a solver:

    >>> import phofo_sim as ps
    >>> from phofo_sim.geom import nanobeam
    >>> model = nanobeam.cavity(nanobeam.published("Chan2012")).mesh("medium")
    >>> model.summary()                                        # regions, elements, unknowns, state of the mesh
    >>> figure = model.show_mesh()                             # cuts coloured by element size
    >>> optical = ps.optics.solve(model, near=194e12, symmetry={"x": "pmc", "y": "pec", "z": "pmc"})
    """

    def __init__(self, mesh: Mesh, structure: Structure, settings: MeshSettings, report: MeshReport) -> None:
        self.mesh = mesh
        self.structure = structure
        self.settings = settings
        self.report = report
        self.released_shape: dict[str, Any] | None = None

    def __repr__(self) -> str:
        return f"<Model {self.structure.name!r}: {self.mesh.ne:,} elements, {self.report.status_line()}>"

    @classmethod
    def from_mesh(
        cls,
        mesh: Mesh,
        materials: Mapping[str, Material],
        mirrors: Sequence[str] | dict[str, str | MirrorPlane | ArrayLike] = (),
        pml: PMLSpec | None = None,
        nominal: Mapping[str, float] | None = None,
        rename: Mapping[str, str] | None = None,
        settings: MeshSettings | None = None,
        name: str = "from_mesh",
    ) -> Model:
        """A Model of a mesh made elsewhere: by omc_ngs, by hand with netgen, or read from a file.

        The mesh is checked against the rules of phofo_sim/model, as a builder's would be. Such a model has no
        geometry: a run folder (io.runs) keeps its mesh as it is and reloads it without curving it again, so results
        on a mesh curved before cannot be checked on reload.

        Parameters
        ----------
        mesh : ngsolve.Mesh
            An NGSolve mesh, already curved if it should be (curve it with its geometry before: the Model cannot,
            since it has no geometry).
        materials : dict of str to Material
            ``{region: Material}`` for every region of the mesh (after renaming).
        mirrors : sequence of str, or dict, default ()
            The mirror planes that cut the model, as for a `Structure`.
        pml : PMLSpec, optional
            The perfectly matched layers, as for a `Structure`.
        nominal : dict of str to float, optional
            As for a `Structure`: the frequencies in Hz that the mesh report checks points per wavelength at.
        rename : dict of str to str, optional
            ``{old name: new name}`` for regions and boundaries, applied to the mesh in place, to reach the
            canonical names: e.g. ``{"xsym": "sym_x", "ysym": "sym_y", "zsym": "sym_z"}``.
        settings : MeshSettings, optional
            The MeshSettings the report measures against. Default: the "medium" preset.
        name : str, default "from_mesh"
            The name of the model's structure, for reports.

        Returns
        -------
        Model
            The model of this mesh; its structure has no geometry.

        Raises
        ------
        ValueError
            If `rename` names a region or boundary that the mesh does not have, or if the mesh breaks the rules of
            phofo_sim/model (`check_mesh_against_structure`).
        """
        from .. import mesh as meshing
        from .structure import Structure

        ngmesh = mesh.ngmesh
        for old, new in (rename or {}).items():
            regions = list(mesh.GetMaterials())
            boundaries = list(mesh.GetBoundaries())
            if old not in regions and old not in boundaries:
                raise ValueError(
                    f"rename: the mesh has no region or boundary {old!r}. Regions: {sorted(set(regions))}; "
                    f"boundaries: {sorted(set(boundaries))}."
                )
            for number, region in enumerate(regions, start=1):
                if region == old:
                    ngmesh.SetMaterial(number, new)
            for number, boundary in enumerate(boundaries, start=1):
                if boundary == old:
                    ngmesh.SetBCName(number - 1, new)
        structure = Structure(
            geometry=None,
            materials=dict(materials),
            mirrors=mirrors,
            pml=pml,
            nominal=dict(nominal or {}),
            name=name,
        )
        check_mesh_against_structure(mesh, structure)
        settings = settings or meshing.preset("medium")
        report = meshing.build_report(mesh, structure, settings, title=name)
        return cls(mesh, structure, settings, report)

    # -------------------------------------------------------------------------------------- facts
    @property
    def materials(self) -> dict[str, Material]:
        """The material of each region, ``{region: Material}`` (``Structure.materials``)."""
        return self.structure.materials

    @property
    def mirrors(self) -> dict[str, MirrorPlane]:
        """The mirror planes that cut the model, ``{name: MirrorPlane}`` (``Structure.mirrors``)."""
        return self.structure.mirrors

    @property
    def mass_factor(self) -> int:
        """How many copies of the model make the full structure (``Structure.mass_factor``)."""
        return self.structure.mass_factor

    # ------------------------------------------------------------------------- ε that follows the frequency
    def dispersive_regions(self) -> list[str]:
        """The regions with light whose ε follows the frequency: those of a material with ``optical_data``.

        Returns
        -------
        list of str
            The names of the regions.
        """
        return [r for r in self.optical_regions() if self.materials[r].optical_data is not None]

    def at(self, frequency: complex) -> Model:
        """This model with the ε of its materials' optical data at a frequency (``Material.at``), on the same mesh.

        Parameters
        ----------
        frequency : complex
            The optical frequency, in Hz.

        Returns
        -------
        Model
            A copy that shares the mesh and the mesh report. A material without optical data stays as it is.

        Raises
        ------
        ValueError
            If the frequency is outside the data of a material.
        """
        moved: dict[int, Material] = {}  # a material of several regions stays one object
        for region in self.dispersive_regions():
            material = self.materials[region]
            if id(material) not in moved:
                moved[id(material)] = material.at(frequency=frequency)
        stack = self.structure.stack
        return self._with_materials(
            {r: moved.get(id(m), m) for r, m in self.materials.items()}, None if stack is None else stack.at(frequency)
        )

    def for_mode(self, mode: Mode) -> Model:
        """This model with the ε that an optical mode was solved with.

        Parameters
        ----------
        mode : Mode
            A mode of this model.

        Returns
        -------
        Model
            For a mode of ``optics.solve(..., dispersive=True)`` a copy on the same mesh, with the ε and ω ∂ε/∂ω at the
            mode's frequency (``Mode.permittivities``); for any other mode this same object.
        """
        permittivities = getattr(mode, "permittivities", None)  # any object with a field and a frequency will do
        if not permittivities:
            return self
        changed = {r: self.materials[r].with_permittivity(*values) for r, values in permittivities.items()}
        return self._with_materials({**self.materials, **changed}, self.structure.stack)

    def _with_materials(self, materials: dict[str, Material], stack: Stack | None) -> Model:
        """A copy with other materials, which shares everything else (the structure is not checked again)."""
        new, new.structure = copy.copy(self), copy.copy(self.structure)
        new.structure.materials, new.structure.stack = materials, stack
        return new

    def regions(self, *roles: str) -> list[str]:
        """Region names with the given roles.

        Parameters
        ----------
        *roles
            The roles to keep: "solid", "air", "pml_solid" or "pml_air" (`Structure.roles`). All regions if none
            is given.

        Returns
        -------
        list of str
            The names of the regions.
        """
        return [r for r, role in self.structure.roles().items() if not roles or role in roles]

    def optical_regions(self) -> list[str]:
        """The regions that carry the optical field.

        Returns
        -------
        list of str
            All regions, except the structure's ``mechanics_only`` regions.
        """
        return self.structure.carriers("optics")

    def moving_regions(self) -> list[str]:
        """The solid regions whose displacement is physical.

        Returns
        -------
        list of str
            Every solid, except those in an active mechanical PML (with ``mechanical_strength`` 0 the solid in the
            PML regions is real silicon for the mechanics).
        """
        pml = self.pml("mechanics") or {}
        return [r for r in self.structure.solid_regions() if r not in pml]

    def pml(self, physics: Physics) -> dict[str, PML] | None:
        """The pml transformation of each PML region, for one physics.

        Parameters
        ----------
        physics : {"optics", "mechanics"}
            The physics. For mechanics only the solid PML regions count.

        Returns
        -------
        dict of str to ngsolve.comp.pml.PML, or None
            ``{region: NGSolve pml transformation}``. None when the structure has no PML, when this physics has no
            PML region, or, for mechanics, when ``mechanical_strength`` is 0.
        """
        if self.structure.pml is None:
            return None
        if physics == "mechanics" and self.structure.pml.mechanical_strength == 0:
            return None  # no mechanical PML: a solid in the PML regions is ordinary silicon for the mechanics
        roles = ("pml_air", "pml_solid") if physics == "optics" else ("pml_solid",)
        regions = self.regions(*roles)
        if not regions:
            return None
        transformation = self.structure.pml.transformation(physics)
        return {region: transformation for region in regions}

    # ------------------------------------------------------------------------------- symmetry classes
    def symmetry_classes(self, physics: Physics) -> list[dict[str, str]]:
        """Every symmetry class of this model, for one physics (`Structure.symmetry_classes`).

        Parameters
        ----------
        physics : {"optics", "mechanics"}
            Optics has the conditions "pec" and "pmc", mechanics "symmetric" and "antisymmetric".

        Returns
        -------
        list of dict of str to str
            One ``{mirror name: condition}`` for each combination of conditions on the mirror planes.
        """
        return self.structure.symmetry_classes(physics)

    def optical_conditions(self, symmetry: SymmetryClass | None) -> dict[str, list[str]]:
        """The optical boundary conditions of a symmetry class, for ``optics.forms``.

        Parameters
        ----------
        symmetry : dict of str to str, or None
            The condition on each mirror plane, e.g. ``{"y": "pec", "z": "pmc"}``; "even" and "odd" are read too
            (`Structure.parse_symmetry`). None for a model without mirror planes.

        Returns
        -------
        dict of str to list of str
            ``{"pec": [...], "pmc": [...]}``, the boundary names under each condition: "pec" has "outer", "free"
            if the mesh has it, and the mirror planes with that condition; "pmc" the other mirror planes.

        Raises
        ------
        ValueError
            If `symmetry` is not a class of this model (`Structure.parse_symmetry`).
        """
        parsed = self.structure.parse_symmetry(symmetry, "optics")
        outside = outside_boundaries(self.mesh)
        free = ["free"] if "free" in outside else []
        free += sorted(name for name in outside if name.startswith(FREE_PREFIXES))
        pec = ["outer", *free] + [f"sym_{a}" for a, c in parsed.items() if c == "pec"]
        pmc = [f"sym_{a}" for a, c in parsed.items() if c == "pmc"]
        return {"pec": pec, "pmc": pmc}

    def mechanical_conditions(self, symmetry: SymmetryClass | None) -> dict[str, list[str]]:
        """The mechanical boundary conditions of a symmetry class, for ``mechanics.forms``.

        Parameters
        ----------
        symmetry : dict of str to str, or None
            The condition on each mirror plane, e.g. ``{"y": "symmetric", "z": "antisymmetric"}``; "even" and
            "odd" are read too (`Structure.parse_symmetry`). None for a model without mirror planes.

        Returns
        -------
        dict of str to list of str
            ``{"symmetric": [...], "antisymmetric": [...], "clamped": [...], "free": [...]}``, the boundary names
            under each condition: the mirror planes by their condition; "outer" is clamped where it touches a
            solid, and "held" where a moving solid touches a held region (`Structure.held`); "free" if the mesh
            has it.

        Raises
        ------
        ValueError
            If `symmetry` is not a class of this model (`Structure.parse_symmetry`).
        """
        parsed = self.structure.parse_symmetry(symmetry, "mechanics")
        solids = set(self.structure.solid_regions())
        touching = outside_boundaries(self.mesh)
        clamped = ["outer"] if solids & touching.get("outer", set()) else []
        if HELD_BOUNDARY in self.mesh.GetBoundaries():
            clamped.append(HELD_BOUNDARY)  # where a moving solid touches a held region (Structure.held)
        return {
            "symmetric": [f"sym_{a}" for a, c in parsed.items() if c == "symmetric"],
            "antisymmetric": [f"sym_{a}" for a, c in parsed.items() if c == "antisymmetric"],
            "clamped": clamped,
            "free": (["free"] if "free" in touching else [])
            + sorted(name for name in touching if name.startswith(FREE_PREFIXES)),
        }

    def periodic_boundaries(self) -> list[str]:
        """The names of the periodic boundaries of the model.

        Returns
        -------
        list of str
            ``periodic_<name>`` for each lattice vector of the structure; empty without a lattice.
        """
        return [f"periodic_{name}" for name in self.structure.lattice]

    def bloch_condition(self, k_vector: ArrayLike) -> BlochCondition:
        """The Bloch condition of the model's periodic faces at one wavevector.

        Parameters
        ----------
        k_vector : array_like of float, shape (3,)
            The wavevector, in µm⁻¹; (k_x, k_y) for a cell periodic in the plane is padded with k_z = 0.

        Returns
        -------
        BlochCondition
            The periodic boundaries and the phase exp(i k·T) of each periodic identification of the mesh.
        """
        import numpy as np

        from ..physics.problem import BlochCondition
        from ..solve.eigen.bloch import phases  # here: the solvers import this module

        k = np.zeros(3)
        given = np.asarray(k_vector, dtype=float).ravel()
        k[: len(given)] = given
        return BlochCondition(self.periodic_boundaries(), phases(self.mesh, k))

    # ------------------------------------------------------------------------------------- inspection
    def degrees_of_freedom(self, order: int | None = None) -> dict[str, int]:
        """Unknowns of each physics at an element order, before symmetry conditions.

        Parameters
        ----------
        order : int, optional
            The element order. Default: the mesh settings'.

        Returns
        -------
        dict of str to int
            ``{"optics": n, "mechanics": n}``; no "mechanics" for a structure without solid regions.
        """
        from ngsolve import H1, HCurl

        order = order or self.settings.order
        optical = self.mesh.Materials("|".join(self.optical_regions()))
        counts = {"optics": HCurl(self.mesh, order=order, definedon=optical).ndof}
        solids = self.structure.solid_regions()
        if solids:
            counts["mechanics"] = 3 * H1(self.mesh, order=order, definedon=self.mesh.Materials("|".join(solids))).ndof
        return counts

    def summary(self) -> None:
        """Print the regions, elements, unknowns per physics and the mesh status."""
        roles = self.structure.roles()
        planes = ", ".join(f"{name} ({plane.describe()})" for name, plane in self.mirrors.items()) or "none"
        lines = [
            f"{self.structure.name}: {self.mesh.ne:,} elements, mirror planes {planes}"
            + (f", periodic {self.structure.periodic}" if self.structure.periodic else "")
        ]
        lines.append(f"  {'region':<10} {'role':<10} {'material':<34} {'elements':>9} {'size (µm)':>10}")
        for region, role in roles.items():
            size = self.report.region_size.get(region, float("nan"))
            lines.append(
                f"  {region:<10} {role:<10} {self.materials[region].name[:34]:<34} "
                f"{self.report.elements_per_region.get(region, 0):>9,} {size:>10.3f}"
            )
        dofs = self.degrees_of_freedom()
        lines.append(
            "  unknowns at order {}: ".format(self.settings.order) + ", ".join(f"{p} {n:,}" for p, n in dofs.items())
        )
        lines.append(f"  {self.report.status_line()}")
        print("\n".join(lines))

    def show(self) -> WebGLScene:
        """The mesh in the notebook (NGSolve's webgui).

        Returns
        -------
        ngsolve.webgui.WebGLScene
            The scene that NGSolve's ``Draw`` gives.
        """
        from ngsolve.webgui import Draw

        return Draw(self.mesh)

    def show_mesh(self, planes: Sequence[tuple[str, float]] | None = None, **options: Any) -> Figure:
        """Cuts coloured by element size, with the declared features drawn (``phofo_sim.plotting.show_mesh``).

        Parameters
        ----------
        planes : list of (str, float), optional
            The cuts, as (axis, value), e.g. ``[("z", 0), ("y", 0)]``. Default: chosen by
            ``phofo_sim.plotting.show_mesh``.
        **options
            For ``phofo_sim.plotting.show_mesh``.

        Returns
        -------
        matplotlib.figure.Figure
            The figure.
        """
        from ..plotting import show_mesh

        return show_mesh(self, planes=planes, **options)

    def show_geometry(self, planes: Sequence[tuple[str, float]] | None = None, **options: Any) -> Figure:
        """Cuts coloured by material, with the PML and the ports' slabs marked (``phofo_sim.plotting.show_geometry``).

        Parameters
        ----------
        planes : list of (str, float), optional
            The cuts, as (axis, value), e.g. ``[("z", 0), ("y", 0)]``. Default: chosen by
            ``phofo_sim.plotting.show_geometry``.
        **options
            For ``phofo_sim.plotting.show_geometry``.

        Returns
        -------
        matplotlib.figure.Figure
            The figure.
        """
        from ..plotting import show_geometry

        return show_geometry(self, planes=planes, **options)


def check_mesh_against_structure(mesh: Mesh, structure: Structure) -> bool:
    """The contract: the outside boundaries have the canonical names, and the mirror and periodic faces exist.

    Parameters
    ----------
    mesh : ngsolve.Mesh
        The mesh.
    structure : Structure
        The structure the mesh is of.

    Returns
    -------
    bool
        True; a mesh that breaks the contract raises.

    Raises
    ------
    ValueError
        If a boundary on the outside has no canonical name; if a mirror or periodic face that the structure
        declares is not on the outside of the mesh; if the regions of the mesh differ from the materials; or if
        the structure is periodic and the mesh has no periodic identification.
    """
    outside = set(outside_boundaries(mesh))
    allowed = structure.boundary_names() | {"free"}  # "free" may be there, need not
    unexpected = sorted(name for name in outside - allowed if not name.startswith(FREE_PREFIXES))
    if unexpected:
        hint = (
            " In a periodic cell this is often a face on one side whose copy on the other side, shifted by a "
            "lattice vector, is missing or cut differently."
            if structure.lattice
            else ""
        )
        raise ValueError(
            f"The boundaries {unexpected} lie on the outside of the model but have no canonical name. "
            f"Outside faces must be named {sorted(allowed)} (see phofo_sim/model).{hint}"
        )
    missing = sorted((allowed - {"outer", "free"}) - outside)
    if missing:
        raise ValueError(
            f"The structure declares the mirror or periodic faces {missing}, but the mesh has no such "
            f"boundary on its outside. Check the face names of the geometry."
        )
    regions = set(mesh.GetMaterials())
    if regions != set(structure.materials):
        raise ValueError(
            f"The mesh regions {sorted(regions)} differ from the materials given {sorted(structure.materials)}."
        )
    if structure.lattice and mesh.ngmesh.GetNrIdentifications() < len(structure.lattice):
        raise ValueError(
            "The structure is periodic, but the mesh has no periodic identification. Identify the "
            "periodic faces in the geometry (geom.primitives.identify_periodic)."
        )
    return True
