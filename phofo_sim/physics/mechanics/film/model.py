"""Plate: a thin film as a 2D plate, the mesh of its outline, its material and its thickness.

The edges of the mesh carry the conditions, with the names the solid models use: "outer" (the film is held:
clamped), "free" (an etched edge), "sym_x" and "sym_y" (mirror lines at x = 0 and y = 0).

A 2D plate, its thickness a number. Not ``ps.Film`` (``model.Film``), a film of prisms grown on a face of a 3D
model; nor ``mesh.film.extrude_film``, a film meshed whole in prisms (its in-plane and through-thickness fields
too). Their outlines follow the same naming rules (``mesh.film.edge_name``).
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import TYPE_CHECKING

import numpy as np
from ngsolve import CF, Integrate, Mesh

from ....mesh.film import edge_name

if TYPE_CHECKING:
    from collections.abc import Sequence

    from netgen.occ import TopoDS_Shape
    from numpy.typing import ArrayLike, NDArray

    from ....materials import Material

EDGE_NAMES = ("outer", "free", "sym_x", "sym_y")
MIRROR_TOLERANCE = 1e-6  # µm: an edge whose ends and middle are this close to a mirror line lies on it
IN_PLANE = [0, 1, 5]  # the Voigt components xx, yy, xy
OUT_OF_PLANE = [2, 3, 4]  # zz, yz, xz: zero in a thin film


def plane_stress_stiffness(stiffness: ArrayLike) -> NDArray[np.floating]:
    """The reduced stiffness Q of a film in plane stress, from the Voigt stiffness of its material.

    (σ_xx, σ_yy, σ_xy) = Q (ε_xx, ε_yy, 2 ε_xy) when σ_zz = σ_yz = σ_xz = 0. For an isotropic material
    Q_11 = E / (1 − ν²), Q_12 = ν Q_11, Q_33 = E / (2 (1 + ν)).

    Parameters
    ----------
    stiffness : array_like of float, shape (6, 6)
        The Voigt stiffness of the material, in Pa.

    Returns
    -------
    ndarray of float, shape (3, 3)
        Q in Pa.
    """
    c = np.asarray(stiffness, dtype=float)
    across = c[np.ix_(OUT_OF_PLANE, OUT_OF_PLANE)]
    return c[np.ix_(IN_PLANE, IN_PLANE)] - c[np.ix_(IN_PLANE, OUT_OF_PLANE)] @ np.linalg.solve(
        across, c[np.ix_(OUT_OF_PLANE, IN_PLANE)]
    )


def boundary_layer(material: Material, thickness: float, stress: float | None = None) -> float:
    """The distance from a clamped edge over which a film under tension still bends: h √(Q_11 / 12σ).

    The mesh must resolve it at the clamps for the dilution to be right; the frequencies do not depend on it.

    Parameters
    ----------
    material : Material
        The film's material.
    thickness : float
        The thickness h of the film, in µm.
    stress : float, optional
        The tensile stress σ in Pa. Default: the film stress of the material.

    Returns
    -------
    float
        The distance in µm.

    Raises
    ------
    ValueError
        If no `stress` is given and the material has no uniform film stress, or if the stress is not tensile.
    """
    if stress is None:
        film_stress = material.film_stress
        if film_stress is None or callable(film_stress):
            raise ValueError("Give the stress in Pa: the material has no uniform film stress.")
        stress = float(film_stress[0])
    if stress <= 0:
        raise ValueError(f"The boundary layer is that of a film under tension; the stress given is {stress} Pa.")
    return float(thickness * np.sqrt(plane_stress_stiffness(material.stiffness)[0, 0] / (12 * stress)))


@dataclass
class Plate:
    """A thin film: what ``film.release`` and ``film.solve`` work on.

    Parameters
    ----------
    mesh : ngsolve.Mesh
        A two-dimensional NGSolve mesh of the film's outline in the plane z = 0 (µm), its edges named "outer",
        "free", "sym_x" or "sym_y".
    material : Material
        The film's Material, a solid (with a stiffness and a density); its film stress is what ``film.release``
        relaxes.
    thickness : float
        The thickness h in µm.
    mirrors : tuple of str, default ()
        The mirror lines the mesh is cut by, of "x" (the line x = 0, edges "sym_x") and "y".
    name : str, default "film"
        For tables.
    face : netgen.occ shape, optional
        The netgen.occ face it was meshed from (`from_face`), or None: a run folder (io.runs) curves the reloaded
        mesh with it.
    curve : int, optional
        The order its mesh was curved to, or None.

    Raises
    ------
    ValueError
        If the mesh is not two-dimensional; if the material is not a solid; if the thickness is not positive; if
        an edge of the mesh has another name than the four above; if a mirror line is not "x" or "y"; or if the
        mirror lines given are not those the edges of the mesh are named after.
    """

    mesh: Mesh
    material: Material
    thickness: float
    mirrors: tuple[str, ...] = ()
    name: str = "film"
    face: TopoDS_Shape | None = field(default=None, repr=False, compare=False)
    curve: int | None = None

    def __post_init__(self) -> None:
        self.mirrors = tuple(self.mirrors)
        if self.mesh.dim != 2:
            raise ValueError(
                f"A film is a two-dimensional mesh of its outline; this mesh has dimension {self.mesh.dim}."
            )
        if not self.material.is_solid:
            raise ValueError(f"The film's material {self.material.name!r} has no stiffness or density.")
        if self.thickness <= 0:
            raise ValueError(f"The thickness must be positive, not {self.thickness} µm.")
        edges = set(self.mesh.GetBoundaries())
        unknown = sorted(edges - set(EDGE_NAMES))
        if unknown:
            raise ValueError(
                f"The mesh has edges named {unknown}. A film's edges are named 'outer' (held), 'free', 'sym_x' or "
                f"'sym_y'."
            )
        if any(mirror not in ("x", "y") for mirror in self.mirrors):
            raise ValueError(f"The mirror lines of a film are 'x' and 'y', not {self.mirrors}.")
        declared = {f"sym_{mirror}" for mirror in self.mirrors}
        on_the_mesh = {name for name in edges if name.startswith("sym_")}
        if declared != on_the_mesh:
            raise ValueError(
                f"The film declares the mirror lines {sorted(declared)}, but the mesh has {sorted(on_the_mesh)}. "
                f"Name the edges on the line x = 0 'sym_x' and those on y = 0 'sym_y', and list them in mirrors."
            )

    @property
    def stiffness(self) -> NDArray[np.floating]:
        """The plane-stress stiffness Q of the material (3 x 3, Pa): `plane_stress_stiffness`."""
        return plane_stress_stiffness(self.material.stiffness)

    @property
    def copies(self) -> int:
        """How many times the mesh fits in the whole film: 2 per mirror line."""
        return 2 ** len(self.mirrors)

    @property
    def area(self) -> float:
        """The area of the whole film in µm², the mirror images included."""
        return self.copies * Integrate(CF(1.0), self.mesh, order=0)

    @property
    def mass(self) -> float:
        """The mass of the whole film in kg."""
        return self.material.density * self.area * self.thickness * 1e-18

    def edges(self, *names: str) -> str:
        """The edge names among those given that this mesh has, joined for NGSolve.

        Parameters
        ----------
        *names
            Edge names, e.g. "outer", "sym_x".

        Returns
        -------
        str
            The names the mesh has, joined (``"outer|sym_x"``); ``""`` if none.
        """
        present = set(self.mesh.GetBoundaries())
        return "|".join(name for name in names if name in present)

    def boundary_layer(self, stress: float | None = None) -> float:
        """The distance from a clamped edge over which this film still bends: the `boundary_layer` of this module.

        Parameters
        ----------
        stress : float, optional
            The tensile stress in Pa. Default: the film stress of its material.

        Returns
        -------
        float
            The distance in µm.
        """
        return boundary_layer(self.material, self.thickness, stress)


def name_mirror_edges(face: TopoDS_Shape, mirrors: Sequence[str]) -> None:
    """Name the edges of an outline that lie on mirror lines: "sym_x" on the line x = 0, "sym_y" on y = 0.

    An edge that has a name keeps it. `from_face` does this; call it before, to tell these edges from the others
    (``if edge.name``) while naming and sizing those.

    Parameters
    ----------
    face : netgen.occ shape
        The outline, a netgen.occ face in the plane z = 0 (µm). Its edges are named in place.
    mirrors : sequence of str
        The mirror lines, of "x" and "y".
    """
    for edge in face.edges:
        points = np.array([[point[0], point[1]] for point in (edge.center, *(vertex.p for vertex in edge.vertices))])
        for index, axis in enumerate("xy"):
            if not edge.name and axis in mirrors and np.all(np.abs(points[:, index]) < MIRROR_TOLERANCE):
                edge.name = f"sym_{axis}"


def from_face(
    face: TopoDS_Shape,
    material: Material,
    thickness: float,
    mirrors: Sequence[str] = (),
    size: float | None = None,
    clamp_size: float | None = None,
    grading: float = 0.3,
    curve: int | None = 3,
    name: str = "film",
) -> Plate:
    """A Plate from the outline of the film: a netgen.occ face in the plane z = 0 (µm).

    Fine elements where the mode bends sharply elsewhere (where a tether meets a pad) are the caller's: set
    ``edge.maxh`` on those edges of the face.

    Parameters
    ----------
    face : netgen.occ shape
        The outline, with its edges named "outer" where the film is held. The edges on the mirror lines of
        `mirrors` are named here (`name_mirror_edges`); other edges without a name are free.
    material : Material
        As for `Plate`.
    thickness : float
        As for `Plate`: h in µm.
    mirrors : sequence of str, default ()
        As for `Plate`.
    size : float, optional
        The largest element (µm). Default: the mesher's choice for the outline.
    clamp_size : float, optional
        The element size (µm) along the held edges. Default: half the boundary layer of the material's film stress
        (``Plate.boundary_layer``), or `size` for a material without one. An edge that already has a smaller size
        of its own (``edge.maxh``) keeps it.
    grading : float, default 0.3
        How fast the elements grow away from small ones (netgen's grading, 0 to 1).
    curve : int, default 3
        The order to which curved edges are followed.
    name : str, default "film"
        As for `Plate`.

    Returns
    -------
    Plate
        The meshed film, with `face` kept on it.
    """
    from netgen.occ import OCCGeometry

    name_mirror_edges(face, mirrors)
    for edge in face.edges:
        edge.name = edge_name(edge.name)
    if clamp_size is None:
        film_stress = material.film_stress
        if film_stress is not None and not callable(film_stress) and film_stress[0] > 0:
            clamp_size = 0.5 * boundary_layer(material, thickness)
    if clamp_size is not None:
        for edge in face.edges:
            if edge.name == "outer":
                edge.maxh = min(edge.maxh, clamp_size)
    options = dict(grading=grading) if size is None else dict(maxh=size, grading=grading)
    mesh = Mesh(OCCGeometry(face, dim=2).GenerateMesh(**options))
    if curve and curve > 1:
        mesh.Curve(curve)
    return Plate(mesh, material, thickness, mirrors, name, face=face, curve=curve if curve and curve > 1 else None)


Film = Plate
"""The name of `Plate` until 21 December 2026: kept for the scripts that use it."""
