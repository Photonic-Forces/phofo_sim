"""Run folders: save the results of a model, and load them back with the model rebuilt and each result checked.

>>> ps.save("runs/chan_smoke", optical=optical_mode, mechanical=mechanical, coupling=coupling, notes="smoke")
>>> run = ps.load("runs/chan_smoke")      # rebuilds the model, checks every result against it
>>> run["optical"], run["coupling"], run.model
>>> print(ps.runs.table("runs"))

A run is one Model and any number of named results on it. The model part is the same for every kind of result: the
*recipe* of the structure (its builder and parameters) and the mesh. The mesh alone is not enough: its elements are
curved to the geometry, and on a mesh reloaded without it the residuals of the modes were 0.5 instead of 1e-11.
So load rebuilds the geometry from the recipe and curves the saved mesh with it.

The results part differs per kind of result (see "Kinds of result" below). On load each result is checked against
the rebuilt model in the way of its kind, and says how: eigenmodes recompute their residuals, bands re-solve one
wavevector, a table that cannot be checked says so.

A structure that no builder made (``ps.Structure(geometry=...)``, in a project or a notebook) has no recipe: the
run then keeps its geometry itself, as an OCC BREP file, and what it declares (mirror planes, features, zones, the
core, ...) in the manifest. The mesh is curved with that geometry on load, which gives back the curved mesh to
round-off. Not kept of such a structure: its mode selectors (functions) and its driven ports. A model made from a
mesh (``Model.from_mesh``) has no geometry at all: its mesh is reloaded as saved, without its curving, and results
solved on a curved mesh then fail their checks.

The folder::

    manifest.json   what was run, readable as text: date, versions and git commit, the recipe, the materials with
                    their sources and thermal constants, the mesh settings and report, each result's record and
                    table, and the CHANGELOG entries marked "changes results" that the code had
    mesh.vol.gz     the netgen mesh the results were computed on (gzip)
    geometry.brep   the geometry, for a structure that no builder made
    fields.npz      the arrays of the results, e.g. the field of each mode (compressed)

load warns when the current code has a "changes results" entry that the run's code did not have: the run may then
differ from what the code gives now.

Kinds of result
---------------
A run takes Releases, ModeSets, CouplingTables and Bands ("release", "modes", "coupling" and "bands" in the
manifest), a film's releases and modes, temperature fields and photothermal tables. What is kept of each kind,
and how it is restored and checked, is in io/kinds.py: two functions per kind (its record, and the result again
from that record) and one line in the table KINDS there. This file calls them through that table, so a new kind
of result is added in kinds.py alone.
"""

from __future__ import annotations

import datetime
import json
import platform
import re
from dataclasses import asdict, fields
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np

from ..messages import warn
from .kinds import KINDS, kind_of

if TYPE_CHECKING:
    from collections.abc import Callable
    from typing import Any

    from ngsolve import Mesh
    from numpy.typing import ArrayLike

    from ..materials.base import Material, ThermalConstants
    from ..mesh import MeshSettings
    from ..model import Model, Structure
    from ..physics.mechanics.film.model import Plate
    from ..solve.driven.layers import Stack

MANIFEST, MESH, FIELDS = "manifest.json", "mesh.vol.gz", "fields.npz"
GEOMETRY = "geometry.brep"  # the geometry of a structure that no builder made (an OCC BREP file)
FORMAT = 3  # of the run folder; raise it when the layout changes. 2: named results of any kind; 3: the geometry
# of a structure that no builder made, and the materials' thermal constants
READS = (2, 3)  # the formats load reads: a format-2 run is a format-3 run without either
# The first of these that exists: an installed package has its own copy (setup.py), a clone the one in its root.
CHANGELOGS = [folder / "CHANGELOG.md" for folder in Path(__file__).resolve().parents[1:3]]


def _builders() -> dict[str, Callable[..., Structure]]:
    """The geometry builders a recipe can name: {recipe "builder": function} (geom/registry.py)."""
    from ..geom import registry

    return registry.BUILDERS


class FieldStore:
    """The arrays of a run's results (fields.npz), each result under its own name.

    ``store.put("mode0", array)`` in the result "optical" is kept as "optical.mode0".

    Parameters
    ----------
    arrays : dict of str to ndarray, optional
        The arrays by their full names, shared with the stores that `scoped` gives. Default: a new, empty dict.
    prefix : str, default ""
        What stands before every key of this store: the name of a result and a period.
    """

    def __init__(self, arrays: dict[str, np.ndarray] | None = None, prefix: str = "") -> None:
        self.arrays = {} if arrays is None else arrays
        self.prefix = prefix

    def scoped(self, name: str) -> FieldStore:
        """The store of one result: the same arrays, with the name and a period before every key.

        Parameters
        ----------
        name : str
            The name of the result.

        Returns
        -------
        FieldStore
            A store that shares the arrays of this one.
        """
        return FieldStore(self.arrays, f"{self.prefix}{name}.")

    def put(self, key: str, array: ArrayLike) -> None:
        """Keep an array under a key.

        Parameters
        ----------
        key : str
            The key, e.g. ``"mode0"``; the prefix of this store is put before it.
        array : array_like
            The values; kept as a numpy array.
        """
        self.arrays[self.prefix + key] = np.asarray(array)

    def get(self, key: str) -> np.ndarray:
        """The array kept under a key.

        Parameters
        ----------
        key : str
            The key it was put under, without the prefix of this store.

        Returns
        -------
        ndarray
            The array.
        """
        return self.arrays[self.prefix + key]


# ----------------------------------------------------------------------------------------------------- saving


def save(path: str | Path, notes: str = "", overwrite: bool = False, **results: Any) -> Path:
    """Save named results of one Model, or of one film (mechanics.film), in a run folder.

    Parameters
    ----------
    path : str or pathlib.Path
        The run folder; it is made if it does not exist.
    notes : str, default ""
        Free text, kept in the manifest and shown by ``runs.table``.
    overwrite : bool, default False
        Replace an existing run in that folder.
    **results
        ``name=result``, e.g. ``optical=modes, coupling=table``: the kinds in io/kinds.py (Releases, ModeSets or a
        selection of them, CouplingTables, Bands, ...), all computed on the same Model or the same Plate. Tables
        that hold no model (a thermo-optic curve, a scan) are saved beside results that do. Only the modes given
        are saved, so save a selection to keep the folder small.

    Returns
    -------
    pathlib.Path
        The run folder.

    Raises
    ------
    ValueError
        If no result is given; if none of the results carries its Model or film; or if the results were not all
        computed on the same Model or the same film.
    TypeError
        If a result is not of a kind that run folders take.
    FileExistsError
        If the folder already holds a run and `overwrite` is not set.

    Warns
    -----
    SimulationWarning
        If the run cannot record which commit of phofo_sim made it: the package is not in a git checkout, or git
        is not installed.
    """
    if not results:
        raise ValueError("Give the results to save by name, e.g. ps.save(folder, optical=modes, coupling=table).")
    unknown = [f"{name} ({type(r).__name__})" for name, r in results.items() if kind_of(r) is None]
    if unknown:
        raise TypeError(
            f"Cannot save {', '.join(unknown)}: run folders take "
            f"{', '.join(sorted(cls.__name__ for cls, _, _ in KINDS.values()))} (the kinds in phofo_sim/io/kinds.py)."
        )
    models = {id(m): m for m in map(_model_of, results.values()) if m is not None}
    films = {id(f): f for f in (getattr(r, "film", None) for r in results.values()) if f is not None}
    if not models and not films:
        raise ValueError(
            "None of the results carries its Model or film; save them together with the modes they came from."
        )
    if len(models) + len(films) > 1:
        raise ValueError(
            "All results of a run must be computed on the same Model (one mesh) or the same film; save the "
            "others apart."
        )

    folder = Path(path)
    if (folder / MANIFEST).exists() and not overwrite:
        raise FileExistsError(f"{folder} already holds a run. Choose another name, or pass overwrite=True.")
    folder.mkdir(parents=True, exist_ok=True)
    (folder / GEOMETRY).unlink(missing_ok=True)  # an older run in this folder may have left one
    if models:
        structure, mesh = _model_part(next(iter(models.values())), folder)
    else:
        structure, mesh = _film_part(next(iter(films.values())), folder)

    results = _with_prestress(results)
    store, records = FieldStore(), {}
    for name, result in sorted(results.items(), key=lambda item: list(KINDS).index(kind_of(item[1]))):
        kind = kind_of(result)  # in the order of KINDS: a release before the modes solved on it
        _, make_record, _ = KINDS[kind]
        record = {"kind": kind, **make_record(result, store.scoped(name))}
        prestress = getattr(result, "prestress", None)
        if prestress is not None:
            record["prestress_result"] = next((n for n, r in results.items() if r is prestress), None)
        if hasattr(result, "table"):
            record["table"] = result.table().splitlines()
        records[name] = record
    np.savez_compressed(folder / FIELDS, **store.arrays)  # 15% smaller: the fields are dense complex numbers

    code = _code_versions()
    if code["git"] is None:
        warn(
            "This run does not record which commit of phofo_sim made it: the package is not in a git checkout here, "
            "or git is not installed. Install phofo_sim from a clone of its repository (README, Install), so that a "
            "run can be traced to its code."
        )
    manifest = dict(
        format=FORMAT,
        name=folder.name,
        date=datetime.datetime.now().isoformat(timespec="seconds"),
        host=platform.node(),
        notes=notes,
        code=code,
        changes_results=_changes_results(),
        structure=structure,
        mesh=mesh,
        results=records,
    )
    (folder / MANIFEST).write_text(json.dumps(encode(manifest), indent=1, ensure_ascii=False), encoding="utf-8")
    return folder


def _model_of(result: Any) -> Model | None:
    """The Model a result was computed on, or None (a table, a film's result)."""
    model = getattr(result, "model", None)
    if model is None and getattr(result, "source", None) is not None:  # a photothermal table: through its source
        model = getattr(result.source, "model", None)
    return model


def _model_part(model: Model, folder: Path) -> tuple[dict[str, Any], dict[str, Any]]:
    """(structure record, mesh record) of a run on a Model; writes its mesh, and its geometry when no builder made
    it."""
    recipe = model.structure.recipe
    built = recipe.get("builder") in _builders()  # else the geometry itself is kept (GEOMETRY)
    model.mesh.ngmesh.Save(str(folder / MESH))  # gzip, from the extension
    geometry = None if built or model.structure.geometry is None else GEOMETRY
    if geometry is not None:
        model.structure.geometry.WriteBrep(str(folder / GEOMETRY))
    structure = dict(
        name=model.structure.name,
        recipe=recipe,
        materials={region: _material_record(m) for region, m in model.structure.materials.items()},
        nominal=model.structure.nominal,
        pml=asdict(model.structure.pml) if model.structure.pml is not None else None,
        stack=_stack_record(model.structure.stack),
        **({} if built else {"geometry": geometry, "declared": _declarations(model.structure)}),
    )
    mesh = dict(
        settings=asdict(model.settings),
        elements=model.mesh.ne,
        status=model.report.status_line(),
        report=model.report.table().splitlines(),
    )
    return structure, mesh


def _film_part(film: Plate, folder: Path) -> tuple[dict[str, Any], dict[str, Any]]:
    """(structure record, mesh record) of a run on a film (mechanics.film): its two-dimensional mesh, and the face
    it was meshed from (to curve the mesh again on load), if the Plate kept it."""
    film.mesh.ngmesh.Save(str(folder / MESH))
    geometry = None
    if film.face is not None:
        film.face.WriteBrep(str(folder / GEOMETRY))
        geometry = GEOMETRY
    structure = dict(
        name=film.name,
        film=dict(thickness=film.thickness, mirrors=list(film.mirrors), curve=film.curve, geometry=geometry),
        materials={"film": _material_record(film.material)},
    )
    status = f"film mesh: {film.mesh.ne:,} triangles" + ("" if geometry else ", without its face: not curved on load")
    mesh = dict(settings={"name": "film"}, elements=film.mesh.ne, status=status)
    return structure, mesh


def _with_prestress(results: dict[str, Any]) -> dict[str, Any]:
    """The results, with the Release (or FilmRelease) any of them was solved on added as "<name>_prestress" when
    it is not among them: the modes then load with it, without releasing the model again."""
    from ..physics.mechanics.film.release import FilmRelease
    from ..physics.mechanics.release import Release

    added = dict(results)
    for name, result in results.items():
        prestress = getattr(result, "prestress", None)
        if isinstance(prestress, (Release, FilmRelease)) and not any(r is prestress for r in added.values()):
            added[f"{name}_prestress"] = prestress
    return added


def _material_record(material: Material) -> dict[str, Any]:
    """What the solvers use of a material, and every constant with its source; α(T) by its name or as samples
    (``mechanics.cooldown.expansion_record``)."""
    from ..physics.mechanics.cooldown import expansion_record

    return dict(
        name=material.name,
        type=type(material).__name__,
        permittivity=material.permittivity,
        density=material.density,
        stiffness=material.stiffness,
        photoelastic=material.photoelastic,
        dispersion=material.dispersion,
        photoelastic_frame=material.photoelastic_frame,
        film_stress="a function of z" if callable(material.film_stress) else material.film_stress,
        constants=[[c.name, c.value, c.unit, c.source] for c in material.constants],
        thermal=_thermal_record(material.thermal),
        piezoelectric=material.piezoelectric,
        dielectric=material.dielectric,
        electro_optic=material.electro_optic,
        thermal_expansion=expansion_record(material.thermal_expansion),
        optical_data=None if material.optical_data is None else material.optical_data.record(),
    )


def _stack_record(stack: Stack | None) -> dict[str, Any] | None:
    """The planar layers of a periodic cell; each medium's optical data as `_material_record` keeps a material's."""
    if stack is None:
        return None
    record = {f.name: getattr(stack, f.name) for f in fields(stack)}
    record["optical_data"] = [None if data is None else data.record() for data in stack.optical_data]
    return record


def _thermal_record(thermal: ThermalConstants | None) -> dict[str, Any] | None:
    """A material's thermal constants at the temperature they hold at; a curve (a function of T) is not kept."""
    if thermal is None:
        return None
    record = {f.name: getattr(thermal, f.name) for f in fields(thermal) if f.name != "curve"}
    record["curve"] = "a function of T, not kept" if thermal.curve is not None else None
    return record


# What a run keeps of a structure that no builder made, beside its geometry (GEOMETRY) and what every run keeps
# (name, materials, nominal frequencies, PML). Selectors (functions) and driven ports are not kept.
DECLARED = (
    "mirrors",
    "periodic",
    "features",
    "zones",
    "views",
    "mechanics_only",
    "held",
    "core",
    "coarsening",
    "mesh_defaults",
)


def _declarations(structure: Structure) -> dict[str, Any]:
    """The declarations of a structure that no builder made, as JSON-able values (_rebuild_from_geometry reverses
    it)."""
    if structure.ports:
        warn(
            f"The run does not keep the {len(structure.ports)} driven port(s) of {structure.name or 'this structure'}"
            ": its model is rebuilt without them."
        )
    coarsening = structure.coarsening
    return dict(
        mirrors={name: {"normal": p.normal, "point": p.point} for name, p in structure.mirrors.items()},
        periodic={name: np.asarray(value, float).tolist() for name, value in structure.periodic.items()},
        features=[asdict(f) for f in structure.features],
        zones=structure.zones,
        views=structure.views,
        mechanics_only=list(structure.mechanics_only),
        held=list(structure.held),
        core=structure.core,
        coarsening=asdict(coarsening) if coarsening is not None else None,
        mesh_defaults={
            k: asdict(v) if hasattr(v, "__dataclass_fields__") else v for k, v in structure.mesh_defaults.items()
        },  # fmt: skip
        selectors_not_kept=sorted(structure.selectors),
    )


def _code_versions() -> dict[str, str | None]:
    from .. import __version__
    from ..environment import git_revision, package_version

    return {
        "phofo_sim": __version__,
        "git": git_revision(),
        "ngsolve": package_version("ngsolve"),
        "netgen-mesher": package_version("netgen-mesher"),
        "python": platform.python_version(),
    }


def _changes_results() -> list[str] | None:
    """The CHANGELOG entries marked "changes results", each by its first 100 characters; None without a CHANGELOG."""
    changelog = next((path for path in CHANGELOGS if path.exists()), None)
    if changelog is None:
        return None
    entries, current = [], None
    for line in changelog.read_text(encoding="utf-8").splitlines():
        if line.startswith("- "):
            current = [line[2:]]
            entries.append(current)
        elif line.startswith("  ") and current is not None:
            current.append(line.strip())
        else:
            current = None
    texts = (re.sub(r"\s+", " ", " ".join(entry)) for entry in entries)
    return [text[:100] for text in texts if "**changes results**" in text]


# ---------------------------------------------------------------------------------------------------- loading


class Run:
    """A loaded run: its model, its results by name, and how each was checked.

    ``run["optical"]`` is a result by the name it was saved under; ``run.names`` lists them. The arguments below
    are kept as attributes of the same names.

    Parameters
    ----------
    path : str or pathlib.Path
        The run folder.
    manifest : dict
        Everything the manifest holds.
    model : Model or Plate
        The model, rebuilt, the mesh curved again; for a run on a film, the Plate.
    results : dict
        The results, by the names they were saved under.
    checks : dict of str to str
        ``{name: how the result was checked against the rebuilt model}``.
    """

    def __init__(
        self,
        path: str | Path,
        manifest: dict[str, Any],
        model: Model | Plate,
        results: dict[str, Any],
        checks: dict[str, str],
    ) -> None:
        self.path = Path(path)
        self.manifest = manifest
        self.model = model
        self.results = results
        self.checks = checks

    @property
    def names(self) -> list[str]:
        """The names the results were saved under."""
        return list(self.results)

    def __getitem__(self, name: str) -> Any:
        if name not in self.results:
            raise KeyError(f"The run has no result {name!r}; it has {self.names}.")
        return self.results[name]

    def __contains__(self, name: object) -> bool:
        return name in self.results

    def summary(self) -> str:
        """What the run is: when and with which code it was made, the structure and mesh, and each result.

        Returns
        -------
        str
            The text, a few lines, with one line for each result that says what it holds and how it was checked.
        """
        m = self.manifest
        lines = [
            f"run {m['name']} ({self.path}): saved {m['date']} on {m['host']}",
            f"  code: phofo_sim {m['code']['phofo_sim']} ({m['code']['git']}), ngsolve {m['code']['ngsolve']}",
            f"  structure: {m['structure']['name']}",
            f"  {m['mesh']['status']}, {m['mesh']['elements']:,} elements",
        ]
        for name, record in m["results"].items():
            check = self.checks.get(name, "not loaded")
            lines.append(f"  {name}: {record.get('contents', record['kind'])}; {check}")
        if m.get("notes"):
            lines.append(f"  notes: {m['notes']}")
        return "\n".join(lines)

    def __repr__(self) -> str:
        return self.summary()


def load(path: str | Path, quiet: bool = False) -> Run:
    """Load a run folder: the structure rebuilt, the saved mesh curved again, and each result restored and checked.

    The structure is rebuilt from the recipe, the saved mesh is curved with that geometry, and each result is
    restored on that model. Each result is verified against the rebuilt model (its kind decides how: residuals, a
    re-solve).

    Parameters
    ----------
    path : str or pathlib.Path
        The run folder.
    quiet : bool, default False
        Do not print the summary of the run.

    Returns
    -------
    Run
        The rebuilt model, the results by name, and how each was checked.

    Raises
    ------
    FileNotFoundError
        If the folder has no manifest.
    ValueError
        If the run folder is of a format that this code does not read.

    Warns
    -----
    SimulationWarning
        If a result does not belong to the rebuilt model; if the code has changed results since the run was saved
        (CHANGELOG); or if a result is of a kind this code does not know (it is not loaded).
    """
    from ..mesh.report import build_report
    from ..model import Model

    folder = Path(path)
    if not (folder / MANIFEST).exists():
        raise FileNotFoundError(f"No run in {folder}: it has no {MANIFEST}.")
    manifest = decode(json.loads((folder / MANIFEST).read_text(encoding="utf-8")))
    if manifest.get("format") not in READS:
        raise ValueError(
            f"{folder} is a run folder of format {manifest.get('format')}; this code reads formats {READS}. "
            f"Rerun it, or load it with the phofo_sim version that saved it ({manifest.get('code', {}).get('git')})."
        )
    _warn_about_changes(manifest)

    if "film" in manifest["structure"]:  # a run on a film: its restore functions get the Plate as the model
        model = _load_film(folder, manifest["structure"])
    else:
        structure = _rebuild(manifest["structure"], folder)
        settings = _mesh_settings(manifest["mesh"]["settings"])
        mesh = _load_mesh(folder / MESH, structure, settings)
        model = Model(mesh, structure, settings, build_report(mesh, structure, settings, title=structure.name))

    with np.load(folder / FIELDS) as arrays:
        store = FieldStore(dict(arrays))
    results, checks = {}, {}
    for name, record in manifest["results"].items():
        if record["kind"] not in KINDS:
            warn(f"Result {name!r} is of a kind this code does not know ({record['kind']!r}); it is not loaded.")
            continue
        _, _, restore = KINDS[record["kind"]]
        results[name], checks[name] = restore(record, store.scoped(name), model, dict(results))
    run = Run(folder, manifest, model, results, checks)
    if not quiet:
        print(run.summary())
    return run


def _load_film(folder: Path, record: dict[str, Any]) -> Plate:
    """The Plate of a saved run: its mesh, curved again with the face it was meshed from (as from_face curves it),
    and its material, thickness and mirror lines."""
    from netgen.meshing import Mesh as NetgenMesh
    from netgen.occ import OCCGeometry
    from ngsolve import Mesh

    from ..physics.mechanics.film.model import Plate

    film = record["film"]
    ngmesh = NetgenMesh(dim=2)
    ngmesh.Load(str(folder / MESH))
    face = None
    if film["geometry"] is not None:
        face = OCCGeometry(str(folder / film["geometry"]), dim=2).shape
        ngmesh.SetGeometry(OCCGeometry(face, dim=2))
    mesh = Mesh(ngmesh)
    if face is not None and film["curve"]:
        mesh.Curve(film["curve"])
    material = _material(record["materials"]["film"])
    return Plate(
        mesh, material, film["thickness"], tuple(film["mirrors"]), record["name"], face=face, curve=film["curve"]
    )


def _warn_about_changes(manifest: dict[str, Any]) -> None:
    saved, current = manifest.get("changes_results"), _changes_results()
    if saved is None or current is None:
        return
    new = [entry for entry in current if entry not in saved]
    if new:
        listed = "\n".join(f"  - {entry}..." for entry in new)
        warn(
            f"Run {manifest['name']} was saved before {len(new)} change(s) that alter results (CHANGELOG.md):\n"
            f"{listed}\nIts numbers may differ from what the code gives now; rerun it to compare."
        )


def _rebuild(record: dict[str, Any], folder: Path) -> Structure:
    """The Structure of a saved run: its builder called with the recipe, or for a structure that no builder made its
    saved geometry and declarations (_rebuild_from_geometry); then the saved materials and nominal frequencies (the
    solvers use exactly those, whatever the builder's defaults are now), and its planar layers (a periodic cell lit
    by a plane wave, ``driven.incidence``)."""
    if "geometry" in record:
        structure = _rebuild_from_geometry(record, folder)
    else:
        structure = _rebuild_from_recipe(record)
    structure.materials = {region: _material(m) for region, m in record["materials"].items()}
    structure.nominal = record["nominal"]
    if record.get("stack") is not None:  # runs saved before 18 December 2026 have none
        from ..materials.optical_data import optical_data_from_record
        from ..solve.driven.layers import Stack

        stack = dict(record["stack"])  # runs saved before 29 December 2026 have no optical data
        stack["optical_data"] = tuple(optical_data_from_record(data) for data in stack.get("optical_data", ()))
        structure.stack = Stack(**stack)
    return structure


def _material(record: dict[str, Any]) -> Material:
    """A material as a run saved it: what the solvers use, its constants and its thermal constants (without a
    curve in temperature, which is not kept). Runs saved before 18 December 2026 keep neither the piezoelectric,
    dielectric and electro-optic matrices nor α(T): None then."""
    from ..materials.base import Constant, Material, ThermalConstants
    from ..materials.optical_data import optical_data_from_record
    from ..physics.mechanics.cooldown import expansion_from_record

    material = Material(
        record["name"],
        record["permittivity"],
        density=record["density"],
        stiffness=record["stiffness"],
        photoelastic=record["photoelastic"],
        dispersion=record.get("dispersion", 0.0),  # runs saved before 12 December 2026 have none
        photoelastic_frame=record.get("photoelastic_frame", "fixed"),
        constants=[Constant(*c) for c in record["constants"]],
        # a film stress given as a function of z is not kept (its record is a text): None then
        film_stress=None if isinstance(record.get("film_stress"), str) else record.get("film_stress"),
        piezoelectric=record.get("piezoelectric"),
        dielectric=record.get("dielectric"),
        electro_optic=record.get("electro_optic"),
        thermal_expansion=expansion_from_record(record.get("thermal_expansion")),
        optical_data=optical_data_from_record(record.get("optical_data")),  # none before 29 December 2026
    )
    thermal = record.get("thermal")  # runs saved before 1 December 2026 have none
    if thermal is not None:  # set after: the constants above already hold its values
        material.thermal = ThermalConstants(**{k: v for k, v in thermal.items() if k != "curve"})
    return material


def _rebuild_from_geometry(record: dict[str, Any], folder: Path) -> Structure:
    """A structure that no builder made: its geometry read back from the run's BREP file, with the names of its
    solids and faces taken from the saved mesh (netgen numbers a mesh's regions and boundaries in the order of the
    geometry's solids and faces, and BREP keeps neither name), and its declarations from the manifest."""
    from netgen.meshing import Mesh as NetgenMesh
    from netgen.occ import OCCGeometry

    from ..mesh import Coarsening
    from ..model import Structure
    from ..model.features import Feature
    from ..model.structure import PMLSpec
    from ..model.symmetry import plane

    shape = None  # a model made from a mesh (Model.from_mesh) has no geometry
    if record["geometry"] is not None:
        shape = OCCGeometry(str(folder / record["geometry"])).shape
        ngmesh = NetgenMesh()
        ngmesh.Load(str(folder / MESH))
        for i, solid in enumerate(shape.solids):
            solid.name = ngmesh.GetMaterial(i + 1)
        for i, face in enumerate(shape.faces):
            face.name = ngmesh.GetBCName(i)
    declared = record["declared"]

    def feature(saved):
        segments = saved["segments"]
        if saved["kind"] == "perimeter":
            segments = [np.asarray(segments[0], float)]
        else:
            segments = [(tuple(start), tuple(end)) for start, end in segments]
        return Feature(**{**saved, "segments": segments})

    defaults = dict(declared["mesh_defaults"])
    if isinstance(defaults.get("coarsening"), dict):
        defaults["coarsening"] = Coarsening(**defaults["coarsening"])
    return Structure(
        geometry=shape,
        materials={name: None for name in record["materials"]},  # replaced by _rebuild
        mirrors={name: plane(p["normal"], p["point"]) for name, p in declared["mirrors"].items()},
        periodic=declared["periodic"],
        pml=PMLSpec(**record["pml"]) if record.get("pml") else None,
        features=[feature(f) for f in declared["features"]],
        zones=declared["zones"],
        views=[tuple(v) for v in declared["views"]],
        mechanics_only=tuple(declared["mechanics_only"]),
        held=tuple(declared.get("held", ())),  # runs saved before held regions have none
        core=declared["core"],
        coarsening=Coarsening(**declared["coarsening"]) if declared["coarsening"] else None,
        name=record["name"],
        mesh_defaults=defaults,
        recipe=dict(record.get("recipe", {})),
    )


def _rebuild_from_recipe(record: dict[str, Any]) -> Structure:
    """A structure that a geometry builder made, built again from its recipe, with its driven ports."""
    recipe = dict(record["recipe"])
    ports = recipe.pop("ports", None)  # written by driven.ports.add, which no builder takes
    structure = _built_from(recipe, record)
    built = {port.name for port in structure.ports}  # in_line adds its own
    added = [p for p in ports or [] if p["name"] not in built]  # added to the builder's structure afterwards
    if added:
        from ..solve.driven.ports import add

        windows = [p.get("window") and dict(zip("yz", p["window"])) for p in added]  # none in older runs
        positions, lengths, names, directions = (
            [p[key] for p in added] for key in ("position", "length", "name", "direction")
        )
        solvers = [p.get("solver", "slab") for p in added]
        structure = add(structure, positions, lengths, names, windows, directions, solvers)
    return structure


def _built_from(recipe: dict[str, Any], record: dict[str, Any]) -> Structure:
    """The structure of a recipe (without its ports), from its builder (geom/registry.py)."""
    from ..geom import registry

    if recipe["builder"] == "disk.pedestal_wedge":  # its two materials have no default: those of the run (set again)
        saved = record["materials"]
        recipe.update(material=_material(saved[recipe["region"]]), pedestal_material=_material(saved["pedestal"]))
    if recipe["builder"] == "ring.absorber_wedge":  # the same: the ring's and the absorber's
        saved = record["materials"]
        recipe.update(material=_material(saved["ring"]), absorber=_material(saved["absorber"]))
    return registry.structure_from(recipe)


def _mesh_settings(saved: dict[str, Any]) -> MeshSettings:
    """The MeshSettings of a saved run, from the settings that exist today: a run saved when the mesh had more
    settings (ones since removed) then still loads, and the mesh itself is the saved one whatever they were."""
    from ..mesh import Coarsening, MeshSettings

    kept = {key: value for key, value in saved.items() if key in {f.name for f in fields(MeshSettings)}}
    if isinstance(kept.get("coarsening"), dict):
        names = {f.name for f in fields(Coarsening)}
        kept["coarsening"] = {key: value for key, value in kept["coarsening"].items() if key in names}
    return MeshSettings(**kept)


def _load_mesh(path: Path, structure: Structure, settings: MeshSettings) -> Mesh:
    """The saved netgen mesh, given the rebuilt geometry and curved with it, as when it was made."""
    from netgen.meshing import Mesh as NetgenMesh
    from netgen.occ import OCCGeometry
    from ngsolve import Mesh

    ngmesh = NetgenMesh()
    ngmesh.Load(str(path))
    if structure.geometry is None:  # a model made from a mesh: nothing to curve it with, so it stays as saved
        mesh = Mesh(ngmesh)
        mesh.straightened, mesh.folded, mesh.deformation_field = 0, None, None
        return mesh
    ngmesh.SetGeometry(OCCGeometry(structure.geometry))
    from ..mesh.meshing import curve

    return curve(Mesh(ngmesh), structure, settings)  # straightens the same elements as when it was made


# ------------------------------------------------------------------------------------------------ listing


def table(folder: str | Path = "runs") -> str:
    """The runs in a folder (each subfolder with a manifest), one line each, newest first, as text.

    Parameters
    ----------
    folder : str or pathlib.Path, default "runs"
        The folder that holds the run folders.

    Returns
    -------
    str
        A header and a line for each run: when it was saved, its name, structure and mesh, what it holds, the git
        commit of its code, and its notes. A run whose manifest cannot be read gets a line that says so. Without
        runs, a text that says so.
    """
    rows = []
    for manifest_path in sorted(Path(folder).glob(f"*/{MANIFEST}")):
        try:
            m = json.loads(manifest_path.read_text(encoding="utf-8"))
            contents = ", ".join(f"{name}: {r.get('contents', r.get('kind'))}" for name, r in m["results"].items())
            rows.append(
                (
                    m.get("date", ""),
                    m.get("name", manifest_path.parent.name),
                    m["structure"]["name"],
                    m["mesh"]["settings"]["name"],
                    contents,
                    str(m["code"].get("git")),
                    m.get("notes", ""),
                )
            )
        except (OSError, ValueError, KeyError, AttributeError) as error:
            rows.append(("", manifest_path.parent.name, f"unreadable: {error}", "", "", "", ""))
    if not rows:
        return f"no runs in {folder}"
    rows.sort(key=lambda row: row[0], reverse=True)
    header = ("saved", "run", "structure", "mesh", "holds", "git", "notes")
    widths = [max(len(str(row[i])) for row in [header, *rows]) for i in range(len(header) - 1)]
    return "\n".join(
        "  ".join(f"{str(v):<{w}}" for v, w in zip(row, widths)) + "  " + str(row[-1]) for row in [header, *rows]
    )


# ------------------------------------------------------------------------------------------ JSON with complex


def encode(value: Any) -> Any:
    """A value made JSON-ready.

    Complex numbers become ``{"complex": [re, im]}``, numpy values and arrays plain numbers and lists, and anything
    else JSON cannot hold its repr (kept for reading, not restored).

    Parameters
    ----------
    value : object
        The value; dicts, lists and tuples are encoded item by item, to any depth.

    Returns
    -------
    object
        The value as JSON can hold it; a tuple comes back as a list, the keys of a dict as str.
    """
    if isinstance(value, (complex, np.complexfloating)):
        return {"complex": [float(value.real), float(value.imag)]}
    if isinstance(value, dict):
        return {str(k): encode(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [encode(v) for v in value]
    if isinstance(value, np.ndarray):
        return encode(value.tolist())
    if isinstance(value, np.generic):  # a numpy number or truth value: as the Python one
        return encode(value.item())
    if value is None or isinstance(value, (str, int, float, bool)):
        return value
    return repr(value)


def decode(value: Any) -> Any:
    """The inverse of `encode`, for what it can restore (complex numbers).

    Parameters
    ----------
    value : object
        A value read from JSON; dicts and lists are decoded item by item, to any depth.

    Returns
    -------
    object
        The value, with each ``{"complex": [re, im]}`` a complex number again.
    """
    if isinstance(value, dict):
        if set(value) == {"complex"}:
            return complex(*value["complex"])
        return {k: decode(v) for k, v in value.items()}
    if isinstance(value, list):
        return [decode(v) for v in value]
    return value
