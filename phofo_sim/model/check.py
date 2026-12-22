"""check_structure: the builder contract tests, on any Structure.

The prebuilt builders pass these tests in the test suite; a colleague who writes a builder, or a structure from
their own netgen.occ code, puts one line in their own test::

    ps.check_structure(my_structure)        # raises StructureError listing every problem; returns the Model

What is checked, on a smoke mesh:

* the outside faces have the canonical names (``sym_<mirror>``, ``periodic_<vector>``, outer, free), and every
  region of the mesh has a material
* every face named ``sym_<name>`` lies in its mirror plane, and every mirror plane has a face
* each periodic identification is one lattice vector (or a sum or difference of two), and there are no more
  pairs of periodic faces than independent lattice vectors (bloch.solve cannot use a hexagonal cell)
* the PML regions are in the mesh
* features are declared, and every one is found in the mesh: its probe line runs through its region
* nominal frequencies are given, so that the mesher can size the elements for the waves

The first problem a mesh meets (a boundary without a canonical name, say) stops meshing, so it is reported
alone; fix it and run again.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from ..messages import SimulationWarning

if TYPE_CHECKING:
    from collections.abc import Iterable
    from typing import Any

    from ngsolve import Mesh

    from .model import Model
    from .structure import Structure


class StructureError(ValueError):
    """A structure that breaks the contract of phofo_sim/model.

    The attribute ``problems`` lists each problem in a sentence, and the message shows them all.

    Parameters
    ----------
    name : str
        The name of the structure, for the message; "The structure" if it is empty.
    problems : iterable of str
        The problems, each in a sentence.
    """

    def __init__(self, name: str, problems: Iterable[str]) -> None:
        self.problems = list(problems)
        lines = "\n".join(f"  - {problem}" for problem in self.problems)
        super().__init__(f"{name or 'The structure'} breaks the contract of phofo_sim/model:\n{lines}")


def check_structure(structure: Structure, preset: str = "smoke", **mesh_options: Any) -> Model:
    """Mesh `structure` and run the builder contract tests on it (module docstring).

    Parameters
    ----------
    structure : Structure
        The structure to test.
    preset : {"smoke", "medium", "fine"}, default "smoke"
        The mesh preset, passed on to `Structure.mesh`. The smoke preset is fast.
    **mesh_options
        Passed on to `Structure.mesh`.

    Returns
    -------
    Model
        The meshed structure, when every test passes.

    Raises
    ------
    StructureError
        If a test fails, with the list of problems.
    """
    import warnings

    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", SimulationWarning)  # reported below as problems instead
            model = structure.mesh(preset, quiet=True, **mesh_options)
    except ValueError as error:  # the mesh's own checks: names, regions, periodic identification
        raise StructureError(structure.name, [str(error)]) from error
    problems = (
        _mirror_problems(model)
        + _periodic_problems(model)
        + _pml_problems(model)
        + _feature_problems(model)
        + _nominal_problems(model)
    )
    if problems:
        raise StructureError(structure.name, problems)
    return model


def _boundary_points(mesh: Mesh, name: str) -> np.ndarray:
    """The vertex coordinates (µm) of the boundary elements named `name`."""
    ngmesh = mesh.ngmesh
    numbers = {i + 1 for i, face in enumerate(ngmesh.FaceDescriptors()) if face.bcname == name}
    points = ngmesh.Points()
    vertices = {v.nr for element in ngmesh.Elements2D() if element.index in numbers for v in element.vertices}
    return np.array([points[v].p for v in sorted(vertices)]) if vertices else np.empty((0, 3))


def _mirror_problems(model: Model) -> list[str]:
    problems = []
    for name, plane in model.mirrors.items():
        points = _boundary_points(model.mesh, f"sym_{name}")
        if not len(points):
            problems.append(f"The mirror plane {name!r} has no face sym_{name} in the mesh.")
            continue
        distance = np.abs(plane.distance(points))
        if distance.max() > 1e-6:
            problems.append(
                f"The faces sym_{name} do not lie in their mirror plane ({plane.describe()}): a vertex is "
                f"{distance.max():.3g} µm from it. Name only the faces in that plane sym_{name}."
            )
    return problems


def _periodic_problems(model: Model) -> list[str]:
    from ..mesh import identification_translations
    from .symmetry import independent_vectors, lattice_shifts

    allowed = lattice_shifts(model.structure.lattice.values())
    if not allowed:
        return []
    try:
        translations = identification_translations(model.mesh)
    except ValueError as error:
        return [str(error)]
    problems = []
    for number, translation in enumerate(translations, start=1):
        if min(np.linalg.norm(translation - vector) for vector in allowed) > 1e-6:
            text = ", ".join(f"{c:.4g}" for c in translation)
            problems.append(
                f"Periodic identification {number} shifts by ({text}) µm, which is not a lattice vector of "
                f"Structure.periodic {model.structure.periodic}."
            )
    vectors = len(independent_vectors(list(model.structure.lattice.values())))
    if len(translations) > vectors:
        problems.append(
            f"The cell has {len(translations)} pairs of periodic faces for {vectors} lattice vectors (a "
            f"hexagonal cell, say). bloch.solve cannot use it away from Γ; use the cell spanned by the lattice "
            f"vectors (a rhombus for a hexagonal lattice)."
        )
    return problems


def _pml_problems(model: Model) -> list[str]:
    pml = model.structure.pml
    if pml is None:
        return []
    present = set(model.mesh.GetMaterials())
    return [f"The PML region {r!r} is not in the mesh." for r in pml.regions if r not in present]


def _feature_problems(model: Model) -> list[str]:
    report = model.report
    if not model.structure.features:
        return [
            "No features are declared, so the mesh report cannot check the critical dimensions (webs, gaps, "
            "thicknesses, hole outlines). Declare them with ps.features.across and ps.features.perimeter."
        ]
    problems = []
    for measurement in report.features:
        feature = measurement.feature
        if not measurement.found:
            problems.append(
                f"The feature {feature.name!r} is not found in the mesh: only {measurement.region_share:.0%} of its "
                f"probe points lie in the region {feature.region!r}. The declaration (or the geometry) is wrong."
            )
        elif not measurement.elements > 0:
            problems.append(f"The feature {feature.name!r} crosses no elements.")
    return problems


def _nominal_problems(model: Model) -> list[str]:
    structure = model.structure
    needed = ["optics"] if any(not m.is_solid for m in structure.materials.values()) else []
    if structure.solid_regions():
        needed.append("mechanics")
    return [
        f"No nominal {physics} frequency (Structure.nominal), so the mesher cannot size the elements for the "
        f"{physics} wavelength."
        for physics in needed
        if not structure.nominal.get(physics)
    ]
