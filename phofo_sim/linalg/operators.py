"""Matrices and matrix-vector products on the free degrees of freedom.

A finite-element space has degrees of freedom (DOF) that are fixed by boundary conditions (for example the
tangential field on a metal wall) and DOF that are free. The eigenproblem only involves the free ones. NGSolve
keeps all DOF in its vectors; the linear algebra here works on the free ones only. The helpers below translate.

The shifted matrix A - σM, which the eigensolver factorizes, is formed in exactly one place: `shifted_matrix`.
It must be built from the already assembled A and M. Assembled as a bilinear form of its own, it would need the
same quadrature rule as A and M to be the same matrix (VALIDATION.md).
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np
import scipy.sparse as sp
from ngsolve import TaskManager

if TYPE_CHECKING:
    from collections.abc import Callable

    from ngsolve import BaseMatrix, FESpace
    from numpy.typing import NDArray


def free_dof_indices(space: FESpace) -> NDArray[np.intp]:
    """Indices of the free DOF of an NGSolve finite-element space, as a numpy array.

    Parameters
    ----------
    space : ngsolve.FESpace
        The finite-element space.

    Returns
    -------
    ndarray of int
        The index of each free DOF, in increasing order.
    """
    return np.flatnonzero(np.array(list(space.FreeDofs()), dtype=bool))


def is_ngsolve_matrix(matrix: object) -> bool:
    """Whether a matrix is an NGSolve matrix: not a scipy sparse one, and with NGSolve's ``CreateColVector``.

    Parameters
    ----------
    matrix : object
        The matrix to look at.

    Returns
    -------
    bool
        True for an NGSolve matrix.
    """
    return not sp.issparse(matrix) and hasattr(matrix, "CreateColVector")


def to_scipy(matrix: BaseMatrix | sp.spmatrix, free_dofs: np.ndarray | None = None) -> sp.csr_matrix:
    """An assembled NGSolve matrix as a scipy CSR matrix, restricted to the free DOF.

    A scipy matrix is passed through, restricted in the same way.

    Parameters
    ----------
    matrix : ngsolve.BaseMatrix or scipy sparse matrix
        The assembled (sparse) NGSolve matrix, or a scipy sparse matrix.
    free_dofs : ndarray of int, optional
        The indices of the free DOF: the rows and columns to keep. Default: all DOF.

    Returns
    -------
    scipy.sparse.csr_matrix
        The matrix on the free DOF.
    """
    if sp.issparse(matrix):
        csr = sp.csr_matrix(matrix)
    else:
        rows, cols, values = matrix.COO()
        size = matrix.height
        csr = sp.csr_matrix((np.asarray(values), (np.asarray(rows), np.asarray(cols))), shape=(size, size))
        del rows, cols, values
    if free_dofs is None:
        return csr
    return csr[free_dofs][:, free_dofs]


def shifted_matrix(
    a_matrix: BaseMatrix | sp.spmatrix, m_matrix: BaseMatrix | sp.spmatrix, shift: complex
) -> BaseMatrix | sp.csr_matrix:
    """The shifted matrix A - shift * M, from the assembled matrices A and M.

    Works on two NGSolve matrices (returns an NGSolve matrix) or two scipy matrices (returns scipy).

    Parameters
    ----------
    a_matrix : ngsolve.BaseMatrix or scipy sparse matrix
        The assembled A.
    m_matrix : ngsolve.BaseMatrix or scipy sparse matrix
        The assembled M, of the same kind as `a_matrix`.
    shift : complex
        The shift σ.

    Returns
    -------
    ngsolve.BaseMatrix or scipy.sparse.csr_matrix
        A - shift * M, an NGSolve matrix for NGSolve matrices and a scipy CSR matrix for scipy matrices.

    Raises
    ------
    ValueError
        If two NGSolve matrices do not have the same number of stored entries: A and M must share their sparsity
        pattern, as two matrices assembled on the same space do.
    """
    # Always a Python complex: a numpy scalar times an NGSolve vector gives a numpy array instead of an NGSolve
    # expression, and assigning that crashed NGSolve (access violation) when the shift came from numpy.
    shift = complex(shift)
    if sp.issparse(a_matrix):
        return sp.csr_matrix(a_matrix - shift * m_matrix)
    if a_matrix.nze != m_matrix.nze:
        # A and M of one space share their sparsity pattern, so their value arrays line up entry by entry.
        # Anything else would subtract unrelated entries.
        raise ValueError("A and M have different sparsity patterns; were they assembled on the same space?")
    result = a_matrix.CreateMatrix()
    with TaskManager():
        result.AsVector().data = a_matrix.AsVector() - shift * m_matrix.AsVector()
    return result


def matvec_on_free_dofs(matrix: BaseMatrix | sp.spmatrix, free_dofs: np.ndarray) -> Callable[[np.ndarray], np.ndarray]:
    """A function x -> A x acting on vectors of the free DOF only.

    For an NGSolve matrix the product runs in NGSolve (multithreaded, no copy of the matrix). A scipy matrix that
    is already restricted to the free DOF is used directly.

    Parameters
    ----------
    matrix : ngsolve.BaseMatrix or scipy sparse matrix
        A: an assembled NGSolve matrix on all DOF, or a scipy sparse matrix already restricted to the free DOF.
    free_dofs : ndarray of int
        The indices of the free DOF; not used for a scipy matrix.

    Returns
    -------
    callable
        The function ``apply(x)``, which returns A x for a vector x on the free DOF.
    """
    if sp.issparse(matrix):
        return lambda vector: matrix @ vector
    full_input, full_output = matrix.CreateColVector(), matrix.CreateColVector()
    full_input[:] = 0

    def apply(vector):
        full_input.FV().NumPy()[free_dofs] = np.ravel(vector)
        with TaskManager():
            full_output.data = matrix * full_input
        return full_output.FV().NumPy()[free_dofs].copy()

    return apply


def by_columns(solve: Callable[[np.ndarray], np.ndarray], rhs: np.ndarray) -> np.ndarray:
    """A solver of one right-hand side applied to a vector b, or to each column of a 2D array b in turn.

    For the backends that keep one right-hand side at a time (NGSolve's inverses, cuDSS).

    Parameters
    ----------
    solve : callable
        ``solve(b)`` for a vector b.
    rhs : ndarray
        The right-hand side: a vector, or a 2D array with one b in each column.

    Returns
    -------
    ndarray
        The solution, of the shape of `rhs`.
    """
    rhs = np.asarray(rhs)
    if rhs.ndim == 2:
        return np.column_stack([solve(column) for column in rhs.T])
    return solve(rhs)
