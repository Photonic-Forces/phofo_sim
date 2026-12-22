"""Voigt matrices and the tensors they stand for: conversion, rotation of a crystal, and mirror symmetry.

Index order xx, yy, zz, yz, xz, xy. Fourth-order tensors (stiffness C, photoelastic p) are 6 x 6 matrices; the
third-order tensors of piezoelectricity are 3 x 6 (e_iJ, with D_i = e_iJ S_J and S_J the engineering strain) and of
the linear electro-optic effect 6 x 3 (r_Ik, with Δ(1/ε)_I = r_Ik E_k). Neither carries factors of 2: those sit in
the engineering strain, as for C and p."""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from ..units import AXES

if TYPE_CHECKING:
    from numpy.typing import ArrayLike, NDArray

# Voigt index I -> the pair of tensor indices (i, j) it stands for: xx, yy, zz, yz, xz, xy.
VOIGT_PAIRS = [(0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1)]


def cubic_voigt_matrix(c11: float, c12: float, c44: float) -> NDArray[np.floating]:
    """6 x 6 Voigt matrix of a cubic crystal in its own axes, for stiffness or photoelastic constants.

    Parameters
    ----------
    c11 : float
        The constant 11: the diagonal entries xx, yy and zz.
    c12 : float
        The constant 12: the entries that couple two of xx, yy and zz.
    c44 : float
        The constant 44: the diagonal entries of the shears yz, xz and xy.

    Returns
    -------
    ndarray of float, shape (6, 6)
        The matrix, in the unit of the constants; its other entries are zero.
    """
    matrix = np.zeros((6, 6))
    matrix[:3, :3] = c12
    np.fill_diagonal(matrix[:3, :3], c11)
    matrix[3, 3] = matrix[4, 4] = matrix[5, 5] = c44
    return matrix


def voigt_to_tensor(voigt: NDArray[np.floating]) -> NDArray[np.floating]:
    """The full 3 x 3 x 3 x 3 tensor T_ijkl of a 6 x 6 Voigt matrix.

    For C and p, whose Voigt form has no extra factors of 2; those sit in the engineering strain.

    Parameters
    ----------
    voigt : ndarray of float, shape (6, 6)
        The Voigt matrix, index order xx, yy, zz, yz, xz, xy.

    Returns
    -------
    ndarray of float, shape (3, 3, 3, 3)
        The tensor, with T_ijkl = T_jikl = T_ijlk.
    """
    tensor = np.zeros((3, 3, 3, 3))
    for I, (i, j) in enumerate(VOIGT_PAIRS):
        for J, (k, l) in enumerate(VOIGT_PAIRS):
            for a, b in {(i, j), (j, i)}:
                for c, d in {(k, l), (l, k)}:
                    tensor[a, b, c, d] = voigt[I, J]
    return tensor


def tensor_to_voigt(tensor: NDArray[np.floating]) -> NDArray[np.floating]:
    """The 6 x 6 Voigt matrix of a 3 x 3 x 3 x 3 tensor with the symmetries of C or p.

    Parameters
    ----------
    tensor : ndarray of float, shape (3, 3, 3, 3)
        The tensor T_ijkl.

    Returns
    -------
    ndarray of float, shape (6, 6)
        The Voigt matrix, index order xx, yy, zz, yz, xz, xy.
    """
    return np.array([[tensor[i, j, k, l] for (k, l) in VOIGT_PAIRS] for (i, j) in VOIGT_PAIRS])


def rotate_voigt_about_z(voigt: NDArray[np.floating], angle_degrees: float) -> NDArray[np.floating]:
    """A Voigt matrix rotated from the crystal frame into the simulation frame.

    The crystal is turned by `angle_degrees` about z, so that its [100] axis points at that angle from x.

    Parameters
    ----------
    voigt : ndarray of float, shape (6, 6)
        The Voigt matrix in the crystal frame.
    angle_degrees : float
        The angle in degrees between the crystal [100] axis and x.

    Returns
    -------
    ndarray of float, shape (6, 6)
        The Voigt matrix in the simulation frame: a copy of `voigt` when the angle is 0.
    """
    if angle_degrees == 0:
        return np.array(voigt, dtype=float)
    return rotate_voigt(voigt, rotation_about("z", angle_degrees))


def rotation_about(axis: str | ArrayLike, angle_degrees: float) -> NDArray[np.floating]:
    """The 3 x 3 matrix that turns vectors by an angle about an axis (right-handed).

    Parameters
    ----------
    axis : {"x", "y", "z"} or array_like of float, shape (3,)
        The axis: a coordinate axis or any vector.
    angle_degrees : float
        The angle in degrees.

    Returns
    -------
    ndarray of float, shape (3, 3)
        The rotation matrix R; ``R @ v`` is v turned.
    """
    if isinstance(axis, str):
        axis = np.eye(3)[AXES.index(axis)]
    n = np.asarray(axis, dtype=float)
    n = n / np.linalg.norm(n)
    angle = np.radians(angle_degrees)
    cross = np.array([[0.0, -n[2], n[1]], [n[2], 0.0, -n[0]], [-n[1], n[0], 0.0]])
    return np.cos(angle) * np.eye(3) + np.sin(angle) * cross + (1 - np.cos(angle)) * np.outer(n, n)


def rotate_voigt(voigt: ArrayLike, rotation: ArrayLike) -> NDArray[np.floating]:
    """A 6 x 6 Voigt matrix (C or p) turned from the crystal frame into the simulation frame.

    Parameters
    ----------
    voigt : array_like of float, shape (6, 6)
        The matrix in the crystal frame.
    rotation : array_like of float, shape (3, 3)
        The rotation R from crystal axes to simulation axes: column j is crystal axis j in the simulation frame.

    Returns
    -------
    ndarray of float, shape (6, 6)
        The matrix in the simulation frame.
    """
    R = np.asarray(rotation, dtype=float)
    tensor = voigt_to_tensor(np.asarray(voigt, dtype=float))
    return tensor_to_voigt(np.einsum("ia,jb,kc,ld,abcd->ijkl", R, R, R, R, tensor))


def piezoelectric_to_tensor(voigt: ArrayLike) -> NDArray[np.floating]:
    """The 3 x 3 x 3 tensor e_ijk of a 3 x 6 piezoelectric matrix e_iJ (symmetric in j, k).

    Parameters
    ----------
    voigt : array_like of float, shape (3, 6)
        e_iJ, J in the Voigt order.

    Returns
    -------
    ndarray of float, shape (3, 3, 3)
        e_ijk = e_ikj = e_iJ with J the Voigt index of (j, k).
    """
    voigt = np.asarray(voigt, dtype=float)
    tensor = np.zeros((3, 3, 3))
    for J, (j, k) in enumerate(VOIGT_PAIRS):
        tensor[:, j, k] = tensor[:, k, j] = voigt[:, J]
    return tensor


def tensor_to_piezoelectric(tensor: ArrayLike) -> NDArray[np.floating]:
    """The 3 x 6 matrix e_iJ of a tensor e_ijk symmetric in j, k.

    Parameters
    ----------
    tensor : array_like of float, shape (3, 3, 3)
        e_ijk.

    Returns
    -------
    ndarray of float, shape (3, 6)
        e_iJ.
    """
    tensor = np.asarray(tensor, dtype=float)
    return np.array([[tensor[i, j, k] for (j, k) in VOIGT_PAIRS] for i in range(3)])


def rotate_piezoelectric(voigt: ArrayLike, rotation: ArrayLike) -> NDArray[np.floating]:
    """A 3 x 6 piezoelectric matrix e turned from the crystal frame into the simulation frame.

    Parameters
    ----------
    voigt : array_like of float, shape (3, 6)
        e_iJ in the crystal frame.
    rotation : array_like of float, shape (3, 3)
        The rotation from crystal axes to simulation axes, as for `rotate_voigt`.

    Returns
    -------
    ndarray of float, shape (3, 6)
        e_iJ in the simulation frame.
    """
    R = np.asarray(rotation, dtype=float)
    return tensor_to_piezoelectric(np.einsum("ia,jb,kc,abc->ijk", R, R, R, piezoelectric_to_tensor(voigt)))


def rotate_electro_optic(voigt: ArrayLike, rotation: ArrayLike) -> NDArray[np.floating]:
    """A 6 x 3 electro-optic matrix r turned from the crystal frame into the simulation frame.

    r_Ik is the transpose of a matrix with the symmetry of e (r_ijk = r_jik), so it turns as e does.

    Parameters
    ----------
    voigt : array_like of float, shape (6, 3)
        r_Ik in the crystal frame.
    rotation : array_like of float, shape (3, 3)
        The rotation from crystal axes to simulation axes, as for `rotate_voigt`.

    Returns
    -------
    ndarray of float, shape (6, 3)
        r_Ik in the simulation frame.
    """
    return rotate_piezoelectric(np.asarray(voigt, dtype=float).T, rotation).T


def rotate_matrix(matrix: ArrayLike, rotation: ArrayLike) -> NDArray[np.floating]:
    """A 3 x 3 tensor of rank two (a permittivity) turned from the crystal frame into the simulation frame.

    Parameters
    ----------
    matrix : array_like of float, shape (3, 3)
        The tensor in the crystal frame.
    rotation : array_like of float, shape (3, 3)
        The rotation from crystal axes to simulation axes, as for `rotate_voigt`.

    Returns
    -------
    ndarray of float, shape (3, 3)
        R M Rᵀ.
    """
    R = np.asarray(rotation, dtype=float)
    return R @ np.asarray(matrix, dtype=float) @ R.T


def is_mirror_symmetric(voigt: ArrayLike, normal: str | ArrayLike, relative_tolerance: float = 1e-9) -> bool:
    """Whether a material with this stiffness looks the same in a mirror: the plane with this normal.

    The stiffness tensor is reflected, C'_ijkl = R_ia R_jb R_kc R_ld C_abcd with R = I - 2 n nᵀ, and compared with
    itself. A cubic crystal is mirror symmetric about the planes along its axes and the diagonal planes between
    them (crystal turned by 0° or 45° about z), but not about planes at other angles, such as 30° or 60°: a
    hexagonal structure in a (001) silicon slab is not mirror symmetric for the mechanics.

    Parameters
    ----------
    voigt : array_like of float, shape (6, 6)
        The stiffness as a Voigt matrix, in the frame of the simulation.
    normal : {"x", "y", "z"} or array_like of float, shape (3,)
        The normal of the mirror plane: an axis, or a normal vector (any direction, any length).
    relative_tolerance : float, default 1e-9
        The largest difference between an entry of the reflected tensor and of the tensor itself that still counts
        as the same, as a share of the largest entry of the tensor.

    Returns
    -------
    bool
        True if the reflected stiffness is the stiffness itself, to within the tolerance.
    """
    if isinstance(normal, str):
        normal = np.eye(3)[AXES.index(normal)]
    n = np.asarray(normal, dtype=float)
    n = n / np.linalg.norm(n)
    reflection = np.eye(3) - 2 * np.outer(n, n)
    tensor = voigt_to_tensor(np.asarray(voigt, dtype=float))
    reflected = np.einsum("ia,jb,kc,ld,abcd->ijkl", reflection, reflection, reflection, reflection, tensor)
    return bool(np.abs(reflected - tensor).max() <= relative_tolerance * np.abs(tensor).max())


def piezoelectric_mirror_parity(
    voigt: ArrayLike, normal: str | ArrayLike, relative_tolerance: float = 1e-9
) -> int | None:
    """How a piezoelectric (or electro-optic) tensor looks in a mirror: the same, the opposite, or neither.

    The tensor of rank three is reflected, e'_ijk = R_ia R_jb R_kc e_abc with R = I - 2 n nᵀ. A mirror of the crystal
    leaves it as it is (+1). A mirror that is the inversion times an operation of the crystal turns its sign (-1):
    every {100} plane of a zincblende crystal, whose e_xyz has one index along each axis. The equations of
    piezoelectricity do not change under e -> -e together with φ -> -φ, so a mirror plane of either kind can cut a
    model, with the potential of the parity of the mechanics (+1) or the opposite parity (-1). Otherwise (None) the
    plane is no symmetry of the coupled problem.

    Parameters
    ----------
    voigt : array_like of float, shape (3, 6)
        e_iJ in the frame of the simulation (for r, pass its transpose).
    normal : {"x", "y", "z"} or array_like of float, shape (3,)
        The normal of the plane.
    relative_tolerance : float, default 1e-9
        The largest difference that still counts as equal, as a share of the largest entry.

    Returns
    -------
    {1, -1, None}
        +1 if the reflected tensor is the tensor, -1 if it is minus the tensor, None otherwise; +1 for a zero tensor.
    """
    if isinstance(normal, str):
        normal = np.eye(3)[AXES.index(normal)]
    n = np.asarray(normal, dtype=float)
    n = n / np.linalg.norm(n)
    R = np.eye(3) - 2 * np.outer(n, n)
    tensor = piezoelectric_to_tensor(voigt)
    scale = np.abs(tensor).max()
    if scale == 0:
        return 1
    reflected = np.einsum("ia,jb,kc,abc->ijk", R, R, R, tensor)
    for sign in (1, -1):
        if np.abs(reflected - sign * tensor).max() <= relative_tolerance * scale:
            return sign
    return None


def zincblende_piezoelectric(e14: float) -> NDArray[np.floating]:
    """The 3 x 6 matrix of a crystal of class -43m (GaAs, GaP) in its cubic axes: e_x,yz = e_y,xz = e_z,xy = e14.

    Parameters
    ----------
    e14 : float
        The constant, in C/m² (or in m/V for the transpose of r41).

    Returns
    -------
    ndarray of float, shape (3, 6)
        e_iJ.
    """
    e = np.zeros((3, 6))
    e[0, 3] = e[1, 4] = e[2, 5] = e14
    return e


def hexagonal_piezoelectric(e15: float, e31: float, e33: float) -> NDArray[np.floating]:
    """The 3 x 6 matrix of a crystal of class 6mm (AlN, ZnO, ScAlN), c along z.

    e_x,xz = e_y,yz = e15; e_z,xx = e_z,yy = e31; e_z,zz = e33.

    Parameters
    ----------
    e15, e31, e33 : float
        The constants, in C/m².

    Returns
    -------
    ndarray of float, shape (3, 6)
        e_iJ.
    """
    e = np.zeros((3, 6))
    e[0, 4] = e[1, 3] = e15
    e[2, 0] = e[2, 1] = e31
    e[2, 2] = e33
    return e


def trigonal_piezoelectric(e15: float, e22: float, e31: float, e33: float) -> NDArray[np.floating]:
    """The 3 x 6 matrix of a crystal of class 3m (LiNbO3, LiTaO3) in the IEEE axes: z the c axis, x perpendicular to
    a mirror plane, y in it.

    e_x,xz = e_y,yz = e15; e_x,xy = e_y,xx = -e22; e_y,yy = e22; e_z,xx = e_z,yy = e31; e_z,zz = e33.

    Parameters
    ----------
    e15, e22, e31, e33 : float
        The constants, in C/m².

    Returns
    -------
    ndarray of float, shape (3, 6)
        e_iJ.
    """
    e = hexagonal_piezoelectric(e15, e31, e33)
    e[0, 5] = e[1, 0] = -e22
    e[1, 1] = e22
    return e


def hexagonal_voigt_matrix(
    c11: float, c12: float, c13: float, c33: float, c44: float, c66: float | None = None
) -> NDArray[np.floating]:
    """The 6 x 6 matrix of a hexagonal (transversely isotropic) crystal, c along z.

    Parameters
    ----------
    c11, c12, c13, c33, c44 : float
        The constants.
    c66 : float, optional
        The constant 66; default (c11 - c12) / 2, as the hexagonal symmetry has it. Give it for a set whose
        constants do not keep that relation (a ceramic's c66 measured on its own, as Boucher's PZT-4).

    Returns
    -------
    ndarray of float, shape (6, 6)
        The Voigt matrix.
    """
    matrix = np.zeros((6, 6))
    matrix[0, 0] = matrix[1, 1] = c11
    matrix[0, 1] = matrix[1, 0] = c12
    matrix[0, 2] = matrix[2, 0] = matrix[1, 2] = matrix[2, 1] = c13
    matrix[2, 2] = c33
    matrix[3, 3] = matrix[4, 4] = c44
    matrix[5, 5] = (c11 - c12) / 2 if c66 is None else c66
    return matrix


def proper_rotation(rotation: ArrayLike | None) -> NDArray[np.floating]:
    """A crystal's rotation as an array, checked: the identity for None.

    Parameters
    ----------
    rotation : array_like of float, shape (3, 3), or None
        Crystal axes to simulation axes (column j is crystal axis j in the simulation frame).

    Returns
    -------
    ndarray of float, shape (3, 3)
        R.

    Raises
    ------
    ValueError
        If it is not a proper rotation (orthogonal, determinant +1).
    """
    R = np.eye(3) if rotation is None else np.asarray(rotation, dtype=float)
    if R.shape != (3, 3) or not np.allclose(R @ R.T, np.eye(3)) or np.linalg.det(R) < 0:
        raise ValueError("rotation must be a proper 3 x 3 rotation matrix (orthogonal, determinant +1).")
    return R


def uniaxial_matrix(ordinary: float, extraordinary: float, rotation: ArrayLike | None = None) -> NDArray[np.floating]:
    """A uniaxial rank-two tensor (a dielectric constant) diag(a, a, c) in the crystal frame, turned by `rotation`.

    Parameters
    ----------
    ordinary, extraordinary : float
        The values across and along the crystal's z (ε11 and ε33).
    rotation : array_like of float, shape (3, 3), optional
        Crystal axes to simulation axes, as for `rotate_voigt`; default none.

    Returns
    -------
    ndarray of float, shape (3, 3)
        R diag(a, a, c) Rᵀ.
    """
    matrix = np.diag([ordinary, ordinary, extraordinary])
    return matrix if rotation is None else rotate_matrix(matrix, rotation)


def zincblende_tensors(
    e14: float | None, r41: float | None, rotation: ArrayLike
) -> tuple[NDArray[np.floating] | None, NDArray[np.floating] | None]:
    """The piezoelectric and electro-optic matrices of a crystal of class -43m (GaAs, GaP), turned by `rotation`.

    Parameters
    ----------
    e14 : float or None
        C/m²; None or 0 for none.
    r41 : float or None
        m/V; None or 0 for none.
    rotation : array_like of float, shape (3, 3)
        Crystal axes to simulation axes.

    Returns
    -------
    e : ndarray of float, shape (3, 6), or None
        e_iJ (`zincblende_piezoelectric`).
    r : ndarray of float, shape (6, 3), or None
        r_Ik, the transpose of the same pattern.
    """
    e = rotate_piezoelectric(zincblende_piezoelectric(e14), rotation) if e14 else None
    r = rotate_electro_optic(zincblende_piezoelectric(r41).T, rotation) if r41 else None
    return e, r


def trigonal_voigt_matrix(
    c11: float, c12: float, c13: float, c14: float, c33: float, c44: float
) -> NDArray[np.floating]:
    """The 6 x 6 stiffness of a crystal of class 3m in the IEEE axes (as `trigonal_piezoelectric`).

    That of `hexagonal_voigt_matrix` plus c14 at (xx, yz), -c14 at (yy, yz) and c14 at (xz, xy); c66 = (c11 - c12) / 2.

    Parameters
    ----------
    c11, c12, c13, c14, c33, c44 : float
        The constants, in Pa.

    Returns
    -------
    ndarray of float, shape (6, 6)
        The Voigt matrix.
    """
    matrix = hexagonal_voigt_matrix(c11, c12, c13, c33, c44)
    matrix[0, 3] = matrix[3, 0] = c14
    matrix[1, 3] = matrix[3, 1] = -c14
    matrix[4, 5] = matrix[5, 4] = c14
    return matrix
