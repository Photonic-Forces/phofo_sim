r"""Mirror-plane conditions for the displacement on planes that are not normal to x, y or z.

The mechanics stores the displacement as three scalar fields u_x, u_y, u_z on identical finite-element spaces
(physics/mechanics/forms.py). On the plane x = 0, "symmetric" (zero normal displacement) is simply u_x = 0:
a Dirichlet condition on one field. On an oblique plane with normal n the condition u · n = 0 mixes the three
fields, and no single field can carry it. This module imposes it exactly, as a linear constraint on the unknowns.

Why it is exact. The three fields share their shape functions φ_j, so u = Σ_j U_j φ_j with U_j = (u_x,j, u_y,j,
u_z,j) the three coefficients of shape function j. On a flat plane n is constant, so:

.. math::

    u \cdot n = \sum_j (n \cdot U_j) \, \varphi_j \qquad \text{on the plane,}

and since the shape functions that touch the plane are independent there, u · n = 0 on the whole plane exactly
when n · U_j = 0 for each of them. That is one equation per shape function on the plane ("symmetric"), or two,
t1 · U_j = t2 · U_j = 0 with t1, t2 along the plane ("antisymmetric": zero tangential displacement). Where two
mirror planes meet, a shape function on both gets both sets of equations.

How it is used. The coefficients that satisfy the equations are U_j = B_j c_j, with B_j a basis of the
directions left free (two for symmetric, one for antisymmetric). All of them together form one sparse real
matrix P, free DOF = P × (fewer unknowns). The solver works on Pᵀ A P and Pᵀ M P (EigenProblem.constraint); a
real P keeps complex symmetric and Hermitian matrices so. For a plane normal to x the result is the same as the
Dirichlet condition u_x = 0.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np
import scipy.sparse as sp

if TYPE_CHECKING:
    from collections.abc import Sequence

    from ngsolve import FESpace, Mesh
    from numpy.typing import ArrayLike, NDArray


def tangents(normal: ArrayLike) -> tuple[NDArray[np.floating], NDArray[np.floating]]:
    """Two unit vectors along a plane, perpendicular to each other.

    Parameters
    ----------
    normal : array_like of float, shape (3,)
        The unit normal of the plane.

    Returns
    -------
    first : ndarray of float, shape (3,)
        A unit vector along the plane.
    second : ndarray of float, shape (3,)
        The unit vector along the plane perpendicular to `first`: normal × first.
    """
    normal = np.asarray(normal, dtype=float)
    helper = np.eye(3)[int(np.argmin(np.abs(normal)))]
    first = np.cross(normal, helper)
    first /= np.linalg.norm(first)
    return first, np.cross(normal, first)


def mirror_constraint(
    mesh: Mesh,
    component_spaces: Sequence[FESpace],
    product_space: FESpace,
    planes: Sequence[tuple[str, ArrayLike, str]],
    free: NDArray[np.integer] | None = None,
) -> sp.csr_matrix:
    """The matrix P for the oblique mirror planes.

    Parameters
    ----------
    mesh : ngsolve.Mesh
        The mesh the planes are boundaries of.
    component_spaces : sequence of ngsolve.FESpace
        The three spaces of u_x, u_y, u_z (identical, apart from their Dirichlet conditions).
    product_space : ngsolve.FESpace
        The space of all three together (its free DOF are the rows of P).
    planes : list of tuple
        ``[(boundary name, unit normal, "symmetric" or "antisymmetric"), ...]``.
    free : ndarray of int, optional
        The unknowns, as indices into `product_space`, in order. Default its free DOF. Fewer for a problem on part
        of the mesh (g0's displacement extension solves in the air only); the others are known.

    Returns
    -------
    scipy.sparse.csr_matrix
        P: rows the unknowns (`free`, default the free DOF of `product_space`) in order, columns the remaining
        unknowns.

    Raises
    ------
    ValueError
        If the three displacement spaces are not identical in size, or `product_space` is not three times as large.
    """
    from ...linalg.operators import free_dof_indices

    first = component_spaces[0]
    size = first.ndof
    if any(space.ndof != size for space in component_spaces) or product_space.ndof != 3 * size:
        raise ValueError("The three displacement spaces must be identical for an oblique mirror condition.")
    if free is None:
        free = free_dof_indices(product_space)
    position = np.full(3 * size, -1)
    position[free] = np.arange(len(free))

    # The equations on each scalar shape function j: rows of a k x 3 matrix acting on U_j.
    equations = {}
    for boundary, normal, kind in planes:
        rows = [np.asarray(normal, dtype=float)] if kind == "symmetric" else list(tangents(normal))
        on_plane = np.flatnonzero(np.array(list(first.GetDofs(mesh.Boundaries(boundary))), dtype=bool))
        for j in on_plane:
            equations.setdefault(int(j), []).extend(rows)

    rows, columns, values = [], [], []
    handled = np.zeros(len(free), dtype=bool)
    column = 0
    for j, equation in equations.items():
        triple = np.array([j, j + size, j + 2 * size])
        is_free = position[triple] >= 0
        if not is_free.any():
            continue
        constraint = np.array(equation)[:, is_free]
        basis = _null_space(constraint)
        for direction in basis.T:
            for local, value in zip(position[triple[is_free]], direction):
                if abs(value) > 1e-14:
                    rows.append(local)
                    columns.append(column)
                    values.append(value)
            column += 1
        handled[position[triple[is_free]]] = True
    untouched = np.flatnonzero(~handled)
    rows.extend(untouched)
    columns.extend(range(column, column + len(untouched)))
    values.extend(np.ones(len(untouched)))
    column += len(untouched)
    return sp.csr_matrix((values, (rows, columns)), shape=(len(free), column))


def _null_space(matrix: NDArray[np.floating], tolerance: float = 1e-10) -> NDArray[np.floating]:
    """Orthonormal basis (columns) of the vectors x with matrix @ x = 0."""
    _, singular, vt = np.linalg.svd(matrix)
    rank = int(np.sum(singular > tolerance * max(1.0, singular.max(initial=0.0))))
    return vt[rank:].T
