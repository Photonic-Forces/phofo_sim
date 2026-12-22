"""Paths through the Brillouin zone: the wavevectors at which bands are computed.

The zone points depend on the lattice of the cell (``Structure.periodic``), with b1, b2 its reciprocal vectors::

    one lattice vector (a nanobeam, period a):   Γ  k = 0          X  k = b/2 = π/a, the zone edge
    two perpendicular vectors (a rectangle):     Γ, X = b1/2, Y = b2/2, M = (b1 + b2)/2 (also "S")
    two equal vectors at 60° or 120° (hexagonal): Γ, M = the middle of a zone edge, K = a zone corner
                                                  (|M| = 2π/(√3 a), |K| = 4π/(3a))

"G" is the same as Γ. For example:

>>> path = bloch.path("Γ", "X", n=30)              # 31 wavevectors from Γ to X, ends included
>>> path = bloch.path("Γ", "M", "K", "Γ", n=20)    # the usual path of a hexagonal crystal

The lattice is only known from the model, so a path is resolved when the bands are solved. Wavevectors are
3-vectors in µm⁻¹.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np

from ...model.symmetry import independent_vectors, reciprocal_vectors

if TYPE_CHECKING:
    from collections.abc import Sequence

    from numpy.typing import ArrayLike, NDArray

ALIASES = {"G": "Γ", "S": "M"}


def as_lattice(lattice: float | Sequence[ArrayLike]) -> list[NDArray[np.floating]]:
    """A list of lattice vectors from a list of vectors, or from a single period along x.

    Parameters
    ----------
    lattice : float or list of array_like of float, shape (3,)
        The lattice vectors, in µm, or one number: the period in µm of a lattice along x.

    Returns
    -------
    list of ndarray of float, shape (3,)
        The lattice vectors, in µm.
    """
    if np.ndim(lattice) == 0:
        return [np.array([float(lattice), 0.0, 0.0])]
    return [np.asarray(v, dtype=float) for v in lattice]


def zone_points(lattice: float | Sequence[ArrayLike]) -> dict[str, NDArray[np.floating]]:
    """The named points of the zone of a lattice.

    Parameters
    ----------
    lattice : float or list of array_like of float, shape (3,)
        The lattice vectors, in µm, or a period in µm along x.

    Returns
    -------
    dict of str to ndarray of float, shape (3,)
        ``{name: wavevector}``, in µm⁻¹: Γ and X for one lattice vector; Γ, X, Y and M for two perpendicular
        vectors; Γ, M and K for two equal vectors at 60° or 120°; Γ alone for any other lattice.

    Raises
    ------
    ValueError
        If there are no lattice vectors.
    """
    lattice = independent_vectors(as_lattice(lattice))
    if not lattice:
        raise ValueError("The structure has no lattice vectors (Structure.periodic), so it has no zone points.")
    b = reciprocal_vectors(lattice)
    points = {"Γ": np.zeros(3)}
    if len(b) == 1:
        points["X"] = b[0] / 2
    elif len(b) == 2:
        a1, a2 = lattice
        cosine = np.dot(a1, a2) / (np.linalg.norm(a1) * np.linalg.norm(a2))
        equal = abs(np.linalg.norm(a1) / np.linalg.norm(a2) - 1) < 1e-9
        if abs(cosine) < 1e-9:
            points.update(X=b[0] / 2, Y=b[1] / 2, M=(b[0] + b[1]) / 2)
        elif equal and abs(abs(cosine) - 0.5) < 1e-9:
            # Two of the six shortest reciprocal vectors that are 60° apart; K is equally far from them and Γ.
            g1, g2 = b[0], (b[0] + b[1] if np.dot(b[0], b[1]) < 0 else b[0] - b[1])
            points.update(M=g1 / 2, K=(g1 + g2) / 3)
    return points


def point(name: str, lattice: float | Sequence[ArrayLike]) -> NDArray[np.floating]:
    """The wavevector of one named zone point.

    Parameters
    ----------
    name : str
        The name of the point, e.g. ``"X"``. ``"G"`` stands for Γ and ``"S"`` for M.
    lattice : float or list of array_like of float, shape (3,)
        The lattice vectors, in µm, or a period in µm along x.

    Returns
    -------
    ndarray of float, shape (3,)
        The wavevector, in µm⁻¹.

    Raises
    ------
    ValueError
        If the zone of this lattice has no point of that name.
    """
    points = zone_points(lattice)
    key = ALIASES.get(name, name)
    if key not in points:
        raise ValueError(
            f"Unknown zone point {name!r} for this lattice; it has {sorted(points)}. Give other "
            f"wavevectors as numbers (µm⁻¹)."
        )
    return points[key]


@dataclass(frozen=True)
class KPath:
    """A path through named points of the zone, with n steps on each leg.

    Parameters
    ----------
    names : tuple of str
        The names of the zone points the path goes through, in order.
    n : int, default 20
        The number of steps on each leg.
    """

    names: tuple[str, ...]
    n: int = 20

    def resolve(
        self, lattice: float | Sequence[ArrayLike]
    ) -> tuple[NDArray[np.floating], NDArray[np.floating], list[float], list[str]]:
        """The wavevectors of the path for a lattice, with what a band plot needs to label them.

        Parameters
        ----------
        lattice : float or list of array_like of float, shape (3,)
            The lattice vectors, in µm, or a period in µm along x.

        Returns
        -------
        k : ndarray of float, shape (N, 3)
            The wavevectors, in µm⁻¹.
        distance : ndarray of float, shape (N,)
            The distance along the path at each wavevector, in µm⁻¹.
        ticks : list of float
            The distance along the path at each named point: the tick positions.
        labels : list of str
            The tick labels: the names of the points, with ``"G"`` written as Γ.
        """
        corners = [point(name, lattice) for name in self.names]
        k, ticks = [], [0.0]
        for start, end in zip(corners[:-1], corners[1:]):
            k.extend(start + (end - start) * step / self.n for step in range(self.n))
            ticks.append(ticks[-1] + float(np.linalg.norm(end - start)))
        k.append(corners[-1])
        k = np.array(k)
        distance = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(k, axis=0), axis=1))])
        return k, distance, ticks, ["Γ" if name == "G" else name for name in self.names]


def path(*names: str, n: int = 20) -> KPath:
    """A path through the named zone points.

    Parameters
    ----------
    *names
        The names of the zone points, in order, e.g. ``path("Γ", "X", n=30)``. One name alone is that point alone.
    n : int, default 20
        The number of steps on each leg.

    Returns
    -------
    KPath
        The path; it becomes wavevectors when the bands are solved, where the lattice is known.

    Raises
    ------
    ValueError
        If no name is given.
    """
    if len(names) < 1:
        raise ValueError('Give at least one zone point, e.g. path("Γ", "X").')
    if len(names) == 1:
        return KPath(tuple(names), n=1)
    return KPath(tuple(names), n=int(n))


def wavevectors(
    k: KPath | str | Sequence[str] | ArrayLike, lattice: float | Sequence[ArrayLike]
) -> tuple[NDArray[np.floating], NDArray[np.floating], list[float], list[str]]:
    """The wavevectors that `k` stands for, with what a band plot needs to label them.

    Parameters
    ----------
    k : KPath, str, sequence of str, or array_like of float
        A `KPath`, zone point names, wavevectors as 3-vectors (µm⁻¹), or plain numbers: the size of k along the
        first lattice vector (for a nanobeam, k along x).
    lattice : float or list of array_like of float, shape (3,)
        The lattice vectors, in µm, or a period in µm along x.

    Returns
    -------
    k : ndarray of float, shape (N, 3)
        The wavevectors, in µm⁻¹.
    distance : ndarray of float, shape (N,)
        The distance along the path at each wavevector, in µm⁻¹.
    ticks : list of float
        The tick positions along the path: one for each named point, none for wavevectors given as numbers.
    labels : list of str
        The tick labels: the names of the points.
    """
    lattice = as_lattice(lattice)
    if isinstance(k, KPath):
        return k.resolve(lattice)
    if isinstance(k, str):
        return wavevectors(KPath((k,), 1), lattice)
    if isinstance(k, (list, tuple)) and k and all(isinstance(name, str) for name in k):
        return wavevectors(path(*k), lattice)
    values = np.asarray(k, dtype=float)
    if values.ndim == 2 and values.shape[1] == 3:
        vectors = values
    else:
        direction = lattice[0] / np.linalg.norm(lattice[0])
        vectors = np.atleast_1d(values)[:, None] * direction[None, :]
    distance = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(vectors, axis=0), axis=1))])
    return vectors, distance, [], []
