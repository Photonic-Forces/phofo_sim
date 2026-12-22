r"""Benchmark: vibration modes of a silicon box with mirror-plane conditions, against the exact solution.

A rectangular box Lx x Ly x Lz of a cubic crystal (crystal axes along the box edges), with the same condition on
all six faces, either ::

    "symmetric":      normal displacement = 0, tangential traction = 0 (a "roller" face), or
    "antisymmetric":  tangential displacement = 0, normal traction = 0.

These are the two mirror-plane conditions of physics/mechanics. In both cases the modes are exact standing
waves, with p = i π / Lx,  q = j π / Ly,  r = l π / Lz  (i, j, l = 0, 1, 2, ...)::

    symmetric                                  antisymmetric
    u_x = A sin(p x) cos(q y) cos(r z)         u_x = A cos(p x) sin(q y) sin(r z)
    u_y = B cos(p x) sin(q y) cos(r z)         u_y = B sin(p x) cos(q y) sin(r z)
    u_z = C cos(p x) cos(q y) sin(r z)         u_z = C sin(p x) sin(q y) cos(r z)

Putting either into ρ ω² u = -div σ gives the same 3 x 3 eigenproblem for (A, B, C), the Christoffel matrix of
the wavevector (p, q, r)::

    ρ ω² A = [C11 p² + C44 (q² + r²)] A + (C12 + C44) p q B + (C12 + C44) p r C,   and cyclically.

The two cases differ in which components vanish identically (sin 0 = 0), and are left out of the 3 x 3 system:
symmetric, a component vanishes when its own index is 0 (u_x when i = 0); antisymmetric, when one of the other
two indices is 0 (u_x when j = 0 or l = 0).

What this tests: the anisotropic stiffness, both mirror-plane conditions, the eigensolver and the frequency
units. It is used instead of beam or disk modes: those are only exact in thin-beam or plate
approximations, while these are exact for the full 3D equations.
"""

from __future__ import annotations

import itertools
from typing import TYPE_CHECKING

import numpy as np

from ..materials import Silicon, christoffel_matrix, cubic_voigt_matrix
from . import BenchmarkReport, Comparison, references

if TYPE_CHECKING:
    from collections.abc import Sequence

    from ngsolve import Mesh
    from numpy.typing import NDArray

    from ..materials import Material

BOX_SIZE = (1.0, 0.77, 0.53)  # µm; incommensurate sides avoid accidental degeneracies

LEVELS = {
    #         element order, element size (µm), number of modes compared
    "smoke": dict(order=4, element_size=0.2, n_modes=12),  # about 8k unknowns, seconds
    "full": dict(order=4, element_size=0.12, n_modes=20),  # about 45k unknowns
}


FACE_CONDITIONS = ("symmetric", "antisymmetric")


def exact_frequencies(
    material: Material,
    box_size: Sequence[float] = BOX_SIZE,
    n_modes: int = 12,
    max_index: int = 6,
    faces: str = "symmetric",
) -> NDArray[np.floating]:
    """The lowest exact frequencies of the box with the condition `faces` on all faces, sorted.

    Parameters
    ----------
    material : Material
        A cubic material with its crystal axes along the box edges.
    box_size : sequence of 3 float, default BOX_SIZE
        The sides (Lx, Ly, Lz) of the box, in µm.
    n_modes : int, default 12
        How many frequencies to return.
    max_index : int, default 6
        The largest i, j and l of the standing waves that are tried.
    faces : {"symmetric", "antisymmetric"}, default "symmetric"
        The condition on all six faces.

    Returns
    -------
    ndarray of float
        The `n_modes` lowest frequencies in Hz, in rising order.

    Raises
    ------
    ValueError
        If `faces` is neither of the two conditions, or if the stiffness of `material` is not that of a cubic crystal
        with its axes along the box edges.
    """
    if faces not in FACE_CONDITIONS:
        raise ValueError(f"faces must be one of {FACE_CONDITIONS}, not {faces!r}.")
    c11, c12, c44 = material.stiffness[0, 0], material.stiffness[0, 1], material.stiffness[3, 3]
    if not np.allclose(material.stiffness, cubic_voigt_matrix(c11, c12, c44), rtol=1e-12, atol=1e-3):
        raise ValueError("The exact box modes need a cubic material with its axes along the box edges.")
    frequencies = []
    for indices in itertools.product(range(max_index + 1), repeat=3):
        if not any(indices):
            continue
        wavevector = np.array([i * np.pi / (L * 1e-6) for i, L in zip(indices, box_size)])  # in 1/m
        christoffel = christoffel_matrix(material, wavevector)  # for a cubic crystal: the matrix of the docstring
        if faces == "symmetric":  # components that do not vanish identically
            present = [a for a in range(3) if indices[a] != 0]
        else:
            present = [a for a in range(3) if all(indices[b] != 0 for b in range(3) if b != a)]
        if not present:
            continue
        rho_omega_squared = np.linalg.eigvalsh(christoffel[np.ix_(present, present)])
        frequencies += list(np.sqrt(rho_omega_squared / material.density) / (2 * np.pi))
    return np.sort(frequencies)[:n_modes]


def build_mesh(
    element_size: float, curve_order: int, box_size: Sequence[float] = BOX_SIZE, turned: float = 0.0
) -> Mesh:
    """The mesh of the box, region "si", with faces "x_faces", "y_faces", "z_faces".

    Each name is that of the two faces normal to that axis.

    Parameters
    ----------
    element_size : float
        The largest element size, in µm.
    curve_order : int
        The order of the curved elements.
    box_size : sequence of 3 float, default BOX_SIZE
        The sides (Lx, Ly, Lz) of the box, in µm.
    turned : float, default 0.0
        Degrees by which the box is turned about z afterwards (its faces keep their names).

    Returns
    -------
    ngsolve.Mesh
        The mesh of the box.
    """
    from netgen.occ import Axis, OCCGeometry, Pnt, Z
    from ngsolve import Mesh

    from ..geom import primitives as P

    box = P.box((0, 0, 0), box_size).mat("si")
    for face in box.faces:
        for axis, name in enumerate(("x_faces", "y_faces", "z_faces")):
            if P.on_plane(face, axis, 0.0) or P.on_plane(face, axis, box_size[axis]):
                face.name = name
    if turned:
        box = box.Rotate(Axis(Pnt(0, 0, 0), Z), turned)
    mesh = Mesh(OCCGeometry(box).GenerateMesh(maxh=element_size))
    mesh.Curve(curve_order)
    return mesh


def run(
    level: str = "smoke", material: Material | None = None, backend: str = "auto", faces: str = "symmetric"
) -> BenchmarkReport:
    """Solve the box and compare the lowest frequencies with the exact ones.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        Element order, element size and the number of modes compared: order 4, 0.2 µm and 12 modes at ``"smoke"``
        (about 8k unknowns, seconds); order 4, 0.12 µm and 20 modes at ``"full"`` (about 45k unknowns). Also the
        tolerance.
    material : Material, optional
        A cubic material with its crystal axes along the box edges. Default: ``Silicon()``.
    backend : str, default "auto"
        The direct solver: ``"auto"`` or one of ``linalg.direct.BACKENDS``.
    faces : {"symmetric", "antisymmetric"}, default "symmetric"
        The condition on all six faces.

    Returns
    -------
    BenchmarkReport
        The frequency of each mode against the exact one, with the number of unknowns, the largest residual and the
        solver as notes.
    """
    from ..physics import mechanics

    settings = LEVELS[level]
    tolerance = references("elastic_box")[level]["frequency_rel_tol"]
    material = material or Silicon()
    exact = exact_frequencies(material, n_modes=settings["n_modes"], faces=faces)

    mesh = build_mesh(settings["element_size"], settings["order"])
    all_faces = ["x_faces", "y_faces", "z_faces"]
    problem = mechanics.forms(mesh, {"si": material}, order=settings["order"], **{faces: all_faces})
    # Shift below the lowest mode, and ask for a few extra modes so that the lowest ones are all found.
    modes = problem.solve(near=0.5 * exact[0], n_modes=settings["n_modes"] + 6, backend=backend)
    computed = np.sort(modes.frequencies.real)[: settings["n_modes"]]

    report = BenchmarkReport("elastic_box", level)
    report.comparisons = [
        Comparison(f"mode {i} frequency (Hz)", float(ours), float(ref), tolerance, "exact")
        for i, (ours, ref) in enumerate(zip(computed, exact))
    ]
    report.notes = {
        "faces": faces,
        "material": material.name,
        "free DOF": problem.free_dofs,
        "largest residual": f"{modes.residuals.max():.1e}",
        "solver": modes.info["factorization"]["backend"],
        "symmetry test": f"{modes.info['factorization'].get('symmetry_error', float('nan')):.1e}",
    }
    return report
