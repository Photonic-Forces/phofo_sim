"""The rotations of crystal cuts: crystal axes to simulation axes, for the `rotation` of a crystalline material.

>>> LithiumNiobate(rotation=cut("x", 30))        # X-cut film, turned 30° in its plane
>>> LithiumNiobate(rotation=rotated_y_cut(128))  # 128° Y-X, the surface-wave cut
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from .tensors import rotation_about

if TYPE_CHECKING:
    from numpy.typing import NDArray


def cut(normal: str, angle: float = 0.0) -> NDArray[np.floating]:
    """The rotation of a crystal cut with its axis `normal` along the simulation's z, turned by `angle` about z.

    For a film in the xy-plane, as every slab of phofo_sim is. At angle 0:

    * ``"z"`` (Z-cut): the crystal axes are the simulation's;
    * ``"x"`` (X-cut): crystal x along z, crystal y along x, crystal z along y;
    * ``"y"`` (Y-cut): crystal y along z, crystal z along x, crystal x along y.

    Parameters
    ----------
    normal : {"x", "y", "z"}
        The crystal axis normal to the film.
    angle : float, default 0.0
        Degrees about the film's normal, turning the crystal (right-handed about +z).

    Returns
    -------
    ndarray of float, shape (3, 3)
        R: column j is crystal axis j in the simulation frame, for the `rotation` of the materials.

    Raises
    ------
    ValueError
        For another `normal`.
    """
    frames = {
        "z": np.eye(3),
        "x": np.array([[0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]]),
        "y": np.array([[0.0, 0.0, 1.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]),
    }
    if normal not in frames:
        raise ValueError(f"normal must be 'x', 'y' or 'z', not {normal!r}.")
    return rotation_about("z", angle) @ frames[normal]


def rotated_y_cut(angle: float) -> NDArray[np.floating]:
    """The rotation of a θ-rotated Y-cut with X propagation (128° Y-X LiNbO3, ST-X quartz): the film's normal z is
    the crystal's y turned by `angle` about the crystal's x, which lies along the simulation's x.

    Parameters
    ----------
    angle : float
        θ in degrees (right-handed about the crystal's x; 0 is the Y-cut, X propagating).

    Returns
    -------
    ndarray of float, shape (3, 3)
        R: column j is crystal axis j in the simulation frame.
    """
    normal = rotation_about("x", angle) @ np.array([0.0, 1.0, 0.0])
    x = np.array([1.0, 0.0, 0.0])
    return np.array([x, np.cross(normal, x), normal])  # rows: the simulation's axes in the crystal frame


def crystal_z_at(angle: float, normal: str = "x") -> NDArray[np.floating]:
    """The rotation of an X- or Y-cut film whose crystal Z lies in the film's plane at `angle` from the x axis.

    The beam or the propagation is usually along x: ``LithiumNiobate(rotation=crystal_z_at(30))`` is X-cut LiNbO3
    with Z at 30° from the beam. The same as `cut` turned so: ``cut("x", angle - 90)``, ``cut("y", angle)``.

    Parameters
    ----------
    angle : float
        Degrees from x to the crystal Z, right-handed about the film's normal z.
    normal : {"x", "y"}, default "x"
        The crystal axis normal to the film: X-cut or Y-cut.

    Returns
    -------
    ndarray of float, shape (3, 3)
        R: column j is crystal axis j in the simulation frame; its column 2 is (cos angle, sin angle, 0).

    Raises
    ------
    ValueError
        For another `normal`.
    """
    if normal not in ("x", "y"):
        raise ValueError(f'normal must be "x" or "y" (Z lies in the film), not {normal!r}.')
    return cut("x", angle - 90.0) if normal == "x" else cut("y", angle)
