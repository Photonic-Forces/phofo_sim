"""Mirror planes, lattices and what follows from them: the symmetry group and which wavevectors a mirror allows.

A Structure declares its mirror planes and its periodicity (phofo_sim/model). This module turns the short
forms people write into geometry::

    mirrors=("y", "z")                                  the planes y = 0 and z = 0
    mirrors={"y": "y", "m60": ps.plane((-0.866, 0.5, 0))}  y = 0, and a plane through 0 at 60° to the x axis
    mirrors={"edge": ps.plane((1, 0, 0), point=(0.2, 0, 0))}   the plane x = 0.2 µm

    periodic={"x": 0.436}                               a period of 0.436 µm along x
    periodic={"a1": (0.5, 0, 0), "a2": (0.25, 0.433, 0)}   a hexagonal lattice, by its two lattice vectors

The name of a plane or lattice vector becomes the name of its boundary: ``sym_<name>``, ``periodic_<name>``.

What the physics needs from them:

* `symmetry_group`: the reflections the mirrors generate. Its size is how many copies of the model make the full
  structure (``Structure.mass_factor``): 8 for three perpendicular planes, 6 for two planes at 60°.
* mirrors that are not perpendicular: then some modes cannot be selected by conditions on the planes, and the
  model misses them (`not_perpendicular`, and the warning text of `not_perpendicular_message`).
* a mirror only applies to a Bloch mode if it maps the wavevector k onto itself, up to a reciprocal lattice
  vector (`wavevector_breaks`).

Lengths in µm, wavevectors in µm⁻¹.
"""

from __future__ import annotations

from dataclasses import dataclass
from itertools import combinations
from typing import TYPE_CHECKING

import numpy as np

from ..units import AXES

if TYPE_CHECKING:
    from collections.abc import Iterable, Mapping, Sequence

    from numpy.typing import ArrayLike

TOLERANCE = 1e-9  # µm, and for unit vectors


@dataclass(frozen=True)
class MirrorPlane:
    """A plane through `point` with unit `normal`; the sign of the normal does not matter.

    Make one with `plane`, which scales the normal to unit length and fixes its sign.

    Parameters
    ----------
    normal : tuple of 3 float
        The unit normal of the plane.
    point : tuple of 3 float, default (0.0, 0.0, 0.0)
        A point of the plane, in µm.
    """

    normal: tuple[float, float, float]
    point: tuple[float, float, float] = (0.0, 0.0, 0.0)

    @property
    def axis(self) -> str | None:
        """The axis the plane is normal to, "x", "y" or "z"; None for a plane in another direction."""
        n = np.abs(self.normal)
        i = int(np.argmax(n))
        return AXES[i] if n[i] > 1 - TOLERANCE else None

    @property
    def reflection(self) -> np.ndarray:
        """The 3 x 3 matrix of the mirror's linear part, I - 2 n nᵀ (what it does to vectors such as k)."""
        n = np.asarray(self.normal)
        return np.eye(3) - 2 * np.outer(n, n)

    def distance(self, points: ArrayLike) -> np.ndarray:
        """Signed distance of points from the plane.

        Parameters
        ----------
        points : array_like of float, shape (n, 3) or (3,)
            The points, in µm.

        Returns
        -------
        ndarray of float, shape (n,)
            The distance of each point in µm, positive on the side the normal points to.
        """
        return (np.atleast_2d(points) - np.asarray(self.point)) @ np.asarray(self.normal)

    def contains(self, points: ArrayLike, tolerance: float = TOLERANCE) -> bool:
        """Whether every one of the points lies in the plane.

        Parameters
        ----------
        points : array_like of float, shape (n, 3) or (3,)
            The points, in µm.
        tolerance : float, default 1e-9
            A point closer to the plane than this (µm) lies in it.

        Returns
        -------
        bool
            True if all points lie in the plane.
        """
        return bool(np.all(np.abs(self.distance(points)) < tolerance))

    def describe(self) -> str:
        """The plane in words, for messages.

        Returns
        -------
        str
            ``"y = 0"`` or ``"x = 0.2 µm"`` for a plane normal to an axis; otherwise its normal, and its point if
            that is not the origin.
        """
        if self.axis and abs(self.point[AXES.index(self.axis)]) < TOLERANCE:
            return f"{self.axis} = 0"
        if self.axis:
            return f"{self.axis} = {self.point[AXES.index(self.axis)]:g} µm"
        normal = ", ".join(f"{c:.4g}" for c in self.normal)
        where = "" if np.allclose(self.point, 0) else f" through ({', '.join(f'{c:g}' for c in self.point)})"
        return f"normal ({normal}){where}"


def plane(normal: ArrayLike, point: ArrayLike = (0.0, 0.0, 0.0)) -> MirrorPlane:
    """A mirror plane with the given normal through a point.

    Parameters
    ----------
    normal : array_like of float, shape (3,)
        The normal of the plane, of any length.
    point : array_like of float, shape (3,), default (0.0, 0.0, 0.0)
        A point of the plane, in µm. Default: the origin.

    Returns
    -------
    MirrorPlane
        The plane, with a unit normal whose first non-zero component is positive, so that equal planes compare
        equal.

    Raises
    ------
    ValueError
        If `normal` is not three numbers, or is all zero.
    """
    normal = np.asarray(normal, dtype=float)
    length = np.linalg.norm(normal)
    if normal.shape != (3,) or length == 0:
        raise ValueError(f"A plane needs a normal vector of three numbers, not all zero; got {normal.tolist()}.")
    normal = normal / length
    # One sign per plane, so that equal planes compare equal: the first non-zero component positive.
    first = normal[np.flatnonzero(np.abs(normal) > TOLERANCE)[0]]
    normal = normal * np.sign(first)
    return MirrorPlane(tuple(float(c) for c in normal), tuple(float(c) for c in np.asarray(point, dtype=float)))


def mirror_planes(mirrors: Sequence[str] | dict[str, str | MirrorPlane | ArrayLike]) -> dict[str, MirrorPlane]:
    """The mirror planes by name, from the forms a Structure accepts.

    Parameters
    ----------
    mirrors : sequence of str, or dict
        Axes, ``("x", "y")``, for the planes through 0, each named after its axis; or
        ``{name: "x" | MirrorPlane | normal}``, where an axis or a normal (three numbers) gives the plane through
        0 with that normal.

    Returns
    -------
    dict of str to MirrorPlane
        ``{name: MirrorPlane}``, in the order given.

    Raises
    ------
    ValueError
        If `mirrors` is a single MirrorPlane, without a name; if a name is not made of letters, digits and _; if
        an axis is not "x", "y" or "z"; or if two planes are parallel or the same.
    """
    if isinstance(mirrors, MirrorPlane):
        raise ValueError("Give mirror planes a name: mirrors={'m1': ps.plane(...)}.")
    items = mirrors.items() if isinstance(mirrors, dict) else ((name, name) for name in mirrors)
    planes = {}
    for name, value in items:
        if not isinstance(name, str) or not name.isidentifier():
            raise ValueError(
                f"A mirror plane needs a name of letters, digits and _ (it becomes the boundary "
                f"sym_<name>); got {name!r}."
            )
        if isinstance(value, MirrorPlane):
            planes[name] = value
        elif isinstance(value, str):
            if value not in AXES:
                raise ValueError(
                    f"Mirror {name!r}: an axis must be 'x', 'y' or 'z', not {value!r}. For another "
                    f"plane give ps.plane(normal, point)."
                )
            planes[name] = plane(np.eye(3)[AXES.index(value)])
        else:
            planes[name] = plane(value)
    for (name1, p1), (name2, p2) in combinations(planes.items(), 2):
        if np.allclose(p1.normal, p2.normal, atol=TOLERANCE):
            what = "the same plane" if abs(p1.distance(p2.point)[0]) < TOLERANCE else "parallel"
            raise ValueError(
                f"The mirror planes {name1!r} and {name2!r} are {what}. Two parallel mirrors make the "
                f"structure periodic: declare the period in `periodic` instead."
            )
    return planes


def lattice_vectors(periodic: Mapping[str, float | ArrayLike] | None) -> dict[str, np.ndarray]:
    """The lattice vectors by name, from the forms a Structure accepts.

    Parameters
    ----------
    periodic : dict of str to float or array_like or None
        ``{"x": period}`` for a period (µm) along an axis, or ``{name: vector}`` for a lattice vector of three
        numbers (µm). None or empty: no lattice.

    Returns
    -------
    dict of str to ndarray
        ``{name: lattice vector}``, each three numbers in µm.

    Raises
    ------
    ValueError
        If a name is not made of letters, digits and _; if a single number has a name other than "x", "y" or
        "z"; if a vector is not three numbers; or if it is zero.
    """
    vectors = {}
    for name, value in (periodic or {}).items():
        if not isinstance(name, str) or not name.isidentifier():
            raise ValueError(
                f"A lattice vector needs a name of letters, digits and _ (it becomes the boundary "
                f"periodic_<name>); got {name!r}."
            )
        if np.ndim(value) == 0:
            if name not in AXES:
                raise ValueError(
                    f"periodic={{{name!r}: {value}}}: a single number is a period along an axis, so "
                    f"the name must be 'x', 'y' or 'z'. For another direction give the vector, e.g. "
                    f"{{{name!r}: (0.25, 0.433, 0)}}."
                )
            vector = np.eye(3)[AXES.index(name)] * float(value)
        else:
            vector = np.asarray(value, dtype=float)
            if vector.shape != (3,):
                raise ValueError(f"Lattice vector {name!r} needs three numbers (µm), got {value!r}.")
        if np.linalg.norm(vector) == 0:
            raise ValueError(f"Lattice vector {name!r} is zero.")
        vectors[name] = vector
    return vectors


def independent_vectors(vectors: Iterable[ArrayLike], tolerance: float = 1e-9) -> list[np.ndarray]:
    """The first linearly independent vectors of a list.

    A hexagonal Wigner-Seitz cell has 3 face pairs but only 2 independent lattice vectors.

    Parameters
    ----------
    vectors : iterable of array_like of float, shape (3,)
        The vectors, e.g. the lattice vectors of a cell (µm).
    tolerance : float, default 1e-9
        Singular values below this, times the largest component of the vectors, count as zero.

    Returns
    -------
    list of ndarray
        Each vector that is independent of those before it, in the order given.
    """
    chosen = []
    for vector in vectors:
        trial = np.array(chosen + [vector])
        if np.linalg.matrix_rank(trial, tol=tolerance * np.abs(trial).max()) == len(trial):
            chosen.append(np.asarray(vector, dtype=float))
    return chosen


def lattice_shifts(lattice: Iterable[ArrayLike]) -> list[np.ndarray]:
    """The translations to the neighbouring cells of a lattice.

    Parameters
    ----------
    lattice : iterable of array_like of float, shape (3,)
        The lattice vectors, in µm.

    Returns
    -------
    list of ndarray
        The translations (µm): every independent lattice vector and every sum or difference of two, each with
        both signs. An empty list without a lattice.
    """
    from itertools import product

    vectors = independent_vectors(list(lattice))
    return [np.dot(c, vectors) for c in product((0, 1, -1), repeat=len(vectors)) if any(c)]


def reciprocal_vectors(lattice: Iterable[ArrayLike]) -> list[np.ndarray]:
    """Reciprocal lattice vectors b_i of the independent lattice vectors a_j.

    Parameters
    ----------
    lattice : iterable of array_like of float, shape (3,)
        The lattice vectors, in µm; the independent ones are used (`independent_vectors`).

    Returns
    -------
    list of ndarray
        The b_i in µm⁻¹: b_i · a_j = 2π δ_ij, with each b_i in the plane (or line) of the a_j.
    """
    a = np.array(independent_vectors(lattice))
    return list(2 * np.pi * np.linalg.solve(a @ a.T, a))


def symmetry_group(planes: Iterable[MirrorPlane], limit: int = 1024) -> list[np.ndarray]:
    """The group that the reflections of mirror planes generate.

    Parameters
    ----------
    planes : iterable of MirrorPlane
        The mirror planes.
    limit : int, default 1024
        The largest number of operations to look for.

    Returns
    -------
    list of ndarray
        The 3 x 3 matrix of each operation of the group, the identity first.

    Raises
    ------
    ValueError
        If the planes generate more than `limit` operations: their angles are not 180°/n.
    """
    group = [np.eye(3)]
    generators = [p.reflection for p in planes]
    frontier = list(group)
    while frontier:
        new = []
        for g in frontier:
            for r in generators:
                product = r @ g
                if not any(np.allclose(product, h, atol=1e-9) for h in group + new):
                    new.append(product)
        group += new
        frontier = new
        if len(group) > limit:
            raise ValueError(
                f"The mirror planes generate more than {limit} symmetry operations. Check the angles between "
                f"the planes: they must be 180°/n (n = 2, 3, 4 or 6 in a crystal; any n for a wedge of a disk, "
                f"which has 4n operations with the plane z = 0)."
            )
    return group


def angle_between(p1: MirrorPlane, p2: MirrorPlane) -> float:
    """The angle between two planes.

    Parameters
    ----------
    p1 : MirrorPlane
        One plane.
    p2 : MirrorPlane
        The other plane.

    Returns
    -------
    float
        The angle in degrees, 0 to 90.
    """
    return float(np.degrees(np.arccos(min(1.0, abs(np.dot(p1.normal, p2.normal))))))


def not_perpendicular(planes: Mapping[str, MirrorPlane]) -> list[tuple[str, str, float]]:
    """The pairs of mirror planes that are not perpendicular.

    Parameters
    ----------
    planes : dict of str to MirrorPlane
        The mirror planes by name.

    Returns
    -------
    list of tuple
        One (name1, name2, angle in degrees) for each pair that is not perpendicular.
    """
    return [
        (n1, n2, angle_between(p1, p2))
        for (n1, p1), (n2, p2) in combinations(planes.items(), 2)
        if abs(np.dot(p1.normal, p2.normal)) > 1e-9
    ]


def not_perpendicular_message(pairs: Iterable[tuple[str, str, float]]) -> str:
    """The warning text for mirror planes that are not perpendicular.

    Parameters
    ----------
    pairs : iterable of tuple
        The pairs, each (name1, name2, angle in degrees), as `not_perpendicular` gives them.

    Returns
    -------
    str
        Which planes are not perpendicular, which modes the model then misses, and what to do about it.
    """
    listing = ", ".join(f"{a} and {b} ({angle:.0f}°)" for a, b, angle in pairs)
    return (
        f"The mirror planes {listing} are not perpendicular. A condition on each plane (PEC or PMC, symmetric "
        f"or antisymmetric) selects modes that are even or odd under each mirror. Degenerate pairs of modes "
        f"(for example at the K point of a hexagonal crystal, or the E modes of a C3v or C6v structure) are "
        f"neither, so this model misses them, and some combinations of conditions have no modes at all. "
        f"Model the full cell, or a part cut only by perpendicular mirrors, to find every mode."
    )


def wavevector_breaks(
    planes: Mapping[str, MirrorPlane], k_vector: ArrayLike, lattice: Sequence[ArrayLike] = (), tolerance: float = 1e-6
) -> list[str]:
    """The mirror planes that do NOT map a wavevector onto itself, up to a reciprocal lattice vector.

    A mirror plane is a valid cut of a Bloch problem only at the k it leaves unchanged.

    For a nanobeam (periodic along x, mirrors y and z) every k along x is fine. For a hexagonal cell with a mirror
    containing the Γ-M line, only k on that line is.

    Parameters
    ----------
    planes : dict of str to MirrorPlane
        The mirror planes by name.
    k_vector : array_like of float, shape (3,)
        The wavevector k, in µm⁻¹.
    lattice : sequence of array_like of float, shape (3,), default ()
        The lattice vectors, in µm. Without them a plane must leave k itself unchanged.
    tolerance : float, default 1e-6
        A change of k below this counts as none, relative to the larger of ``|k|`` and the longest reciprocal
        lattice vector (1 µm⁻¹ without a lattice).

    Returns
    -------
    list of str
        The names of the planes that change k; empty means all are valid.
    """
    k_vector = np.asarray(k_vector, dtype=float)
    reciprocal = reciprocal_vectors(lattice) if len(lattice) else []
    broken = []
    for name, p in planes.items():
        difference = p.reflection @ k_vector - k_vector
        if reciprocal:
            b = np.array(reciprocal)
            coefficients = np.linalg.lstsq(b.T, difference, rcond=None)[0]  # in units of the b_i
            remainder = difference - b.T @ np.round(coefficients)
        else:
            remainder = difference
        scale = max(np.linalg.norm(k_vector), max((np.linalg.norm(v) for v in reciprocal), default=1.0))
        if np.linalg.norm(remainder) > tolerance * scale:
            broken.append(name)
    return broken
