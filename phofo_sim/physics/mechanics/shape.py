r"""The released shape: solve on the mesh moved by a release, for structures that a release moves by a lot.

A release (release.py) gives the displacement of a structure as its film, thermal or cooldown stress relaxes. Every
solve takes the mesh as drawn, and a mode solve with ``prestress=released`` adds the geometric stiffness of the
released stress to it. That is the vibration about the released state to first order in the displacement: right
where the release moves the structure by much less than the size it bends across (the thickness for a plate bending
out of its plane, the width for a beam bending in it), and for optics where it moves no surface by much against the
wavelength and the gaps. Where it does not, the shape itself must be the released one:

* a drum or a plate that sags by its thickness or more (a vacuum-gap drum pulled down by its clamp's step: its
  curvature couples bending to stretching);
* a beam past buckling (its frequency is set by its buckled shape, and on the drawn shape the compressive stress
  gives a mode near zero or below);
* the light of a released structure whose gaps change by a fair part of themselves (a zipper's slot, a sliced
  nanobeam's gap), and g0 there: the optical and the mechanical mode solved on the same released shape.

``Release.shape()`` moves the mesh there, for every solve inside it::

    released = mechanics.release(model, cooldown=..., nonlinear=True)
    with released.shape():
        modes = mechanics.solve(model, prestress=released, ...)   # about the released state
        light = optics.solve(model, ...)                           # the released structure's light

**What moves.** The solids by the release's displacement (times `scale`); the air around them by a smooth extension
of it, so that the mesh stays one piece: each component the solution of Laplace's equation in the air, equal to the
solids' displacement on their surface, zero on the outside faces of the mesh, in a PML and in held regions, its
component normal to a mirror plane zero there (a mirror plane stays a mirror plane), periodic across a periodic
cell's faces. Named faces inside the mesh (a film's sheets, the start of a PML) are not held. It is the
extension g0 uses (``optomechanics.g0.Extension``), with the outside faces of the mesh held instead of "outer".
Elements of the extension are squeezed where a gap closes; if one folds over (an element turned inside out, a gap
closed past its own width), `shape` raises: the shape is not one this mesh can follow, and the structure must be
drawn closer to it. A mesh that already has a deformation (curved elements straightened where they fold,
``mesh.meshing.curve``) keeps it, the release's added to it.

**Stress.** The prestress of a mode solve is the release's stress as it gives it: for the nonlinear release the
second Piola-Kirchhoff stress, in the drawn axes. On the released shape the geometric stiffness wants the Cauchy
stress in the moved axes; the two differ by the rotations and stretches of the release, of order its strain and its
rotation (1e-3 to 1e-2 in a released film): the error of the frequency is of that order, against the error of the
drawn shape, which is of order (deflection / thickness)².

**Results.** A ModeSet solved inside ``shape()`` keeps how in ``parameters["shape"]``. Its modes are vectors on the
mesh: a plot shows them on the drawn shape, and a coupling (g0) between two of them must be computed inside the same
``shape()``, the optical and the mechanical mode solved on it. A saved run keeps the record, not the shape: on load
the modes are checked on the released shape made again (io/kinds.py, ``restore_modes``); to use them, release again
and use ``shape()`` again.
"""

from __future__ import annotations

from contextlib import contextmanager
from typing import TYPE_CHECKING, Any

if TYPE_CHECKING:
    from collections.abc import Iterator

    from ngsolve import GridFunction

    from ...model import Model
    from .release import Release


def released_deformation(released: Release, scale: float = 1.0) -> GridFunction:
    """The mesh deformation of the released shape (module docstring): the solids' displacement, extended outside.

    Parameters
    ----------
    released : Release
        The release whose displacement moves the mesh.
    scale : float, default 1.0
        A factor on the displacement (a check of how the result depends on it; 1: the released shape).

    Returns
    -------
    ngsolve.GridFunction
        A real VectorH1 field on the whole mesh, in µm, of the order of the release (at least the mesh's curving):
        what ``mesh.SetDeformation`` takes, the mesh's own deformation not included.

    Raises
    ------
    NotImplementedError
        For a model with an oblique mirror plane.
    """
    from ngsolve import CF, GridFunction, TaskManager, VectorH1

    from ...mesh.measurements import outside_boundaries
    from ..optomechanics.g0 import Extension

    model = released.model
    mesh = model.mesh
    for name, plane in model.mirrors.items():
        if plane.axis is None:
            raise NotImplementedError(
                f"The released shape keeps mirror planes normal to x, y or z in place; {name} is oblique."
            )
    order = max(released.order, model.settings.order)
    displacement = CF(tuple(scale * c.real for c in released.displacement.components))
    deformation = GridFunction(VectorH1(mesh, order=order))
    if not model.regions("air"):  # nothing around the solids to extend into
        with TaskManager():
            deformation.Set(displacement, definedon=mesh.Materials("|".join(model.structure.solid_regions(True))))
        return deformation
    # zero on the outside of the mesh only (not on faces inside it), periodic across a periodic cell's faces; the
    # component normal to a mirror plane zero on it (Extension)
    periodic = model.periodic_boundaries()
    outside = sorted(b for b in outside_boundaries(mesh) if b not in periodic and not b.startswith("sym_"))
    extension = Extension(model, order, outside=outside, periodic=bool(periodic))
    try:
        field = extension.extend(displacement)
    finally:
        extension.close()
    with TaskManager():
        deformation.Set(CF(tuple(component.real for component in field.components)))
    return deformation


@contextmanager
def released_shape(released: Release, scale: float = 1.0) -> Iterator[GridFunction]:
    """Solve on the released shape inside this block (module docstring); the mesh is as drawn again after it.

    Parameters
    ----------
    released : Release
        The release.
    scale : float, default 1.0
        A factor on its displacement.

    Yields
    ------
    ngsolve.GridFunction
        The deformation of the release (`released_deformation`), the mesh's own not included.

    Raises
    ------
    ValueError
        If the moved mesh has elements that fold over (module docstring), or the model is already on a released
        shape.
    """
    from ngsolve import GridFunction

    from ...mesh.measurements import _folded

    model = released.model
    mesh = model.mesh
    if model.released_shape is not None:
        raise ValueError("This model is already on a released shape: leave that block first.")
    added = released_deformation(released, scale)
    own = getattr(mesh, "deformation_field", None)  # the curving's, where elements were straightened (meshing.curve)
    total = GridFunction(added.space)
    total.vec.data = added.vec
    if own is not None:
        from ngsolve import TaskManager

        with TaskManager():
            total.Set(own + added)
    mesh.SetDeformation(total)
    try:
        folded = _folded(mesh)
        if folded.any():
            raise ValueError(
                f"On the released shape (× {scale:g}) {int(folded.sum())} elements fold over: the release moves the "
                "structure more than this mesh can follow (a gap closed past its width?). Draw the structure "
                "closer to the released shape, or check the release."
            )
        model.released_shape = {"release": released, "scale": scale}
        yield added
    finally:
        model.released_shape = None
        if own is not None:
            mesh.SetDeformation(own)
        else:
            mesh.UnsetDeformation()


def shape_record(model: Model) -> dict[str, Any] | None:
    """What a solve keeps of the released shape it ran on: None on the drawn shape.

    Parameters
    ----------
    model : Model
        The model solved.

    Returns
    -------
    dict or None
        ``{"release": the release's record (as ``prestress_record`` keeps it), "scale": scale}``.
    """
    shape = model.released_shape
    if shape is None:
        return None
    from .records import prestress_record

    return {"release": prestress_record(shape["release"])["release"], "scale": shape["scale"]}
