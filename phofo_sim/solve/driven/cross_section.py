r"""The guided modes of a uniform waveguide from its cross-section alone: a 2D solve for β at a given frequency.

>>> for mode in cross_section.modes(model, "port1", 194e12, {"y": "pec", "z": "pmc"}):
...     print(mode.effective_index, mode.loss)

A waveguide that does not change along x has modes E(x, y, z) = (E_x, E_t)(y, z) exp(iβx), with E_t = (E_y, E_z). With
E_x = -iβφ Maxwell's equations become an eigenproblem on the cross-section, linear in β²: for all test fields (v, ψ),

.. math::

    \int (\nabla_t \times E_t)(\nabla_t \times v) - k_0^2 \varepsilon \, E_t \cdot v \, dA
        &= -\beta^2 \int (E_t + \nabla_t \varphi) \cdot v \, dA, \\
    0 &= -\beta^2 \int (E_t + \nabla_t \varphi) \cdot \nabla_t \psi - k_0^2 \varepsilon \, \varphi \psi \, dA,

E_t in H(curl) and φ in H1, one order higher. The frequency goes in and β comes out, of every guided mode at once: one
small solve, where the Bloch mode of the port's slab (ports.py) is searched for. The boundary conditions are the
model's: PEC on the outside and on the walls of the port's window, the symmetry class on the mirror planes, and the
model's PML.

`SlabProjection` puts such a mode on the 3D mesh of the port's slab, for a port with ``solver="2d"``. It is not an exact
mode of that mesh, as the slab's own is, so a little of what is launched goes elsewhere. And its β is that of the
waveguide, not that of the 3D mesh, which is off by the mesh's error. A photonic crystal waveguide is not uniform: it
needs the slab.
"""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np
import scipy.sparse as sp
from ngsolve import (
    CF,
    H1,
    BilinearForm,
    GridFunction,
    HCurl,
    LinearForm,
    Mesh,
    TaskManager,
    curl,
    dx,
    grad,
    pml,
)
from ngsolve import x as x_coordinate
from ngsolve import y as y_coordinate
from ngsolve import z as z_coordinate
from ngsolve.comp import IntegrationRuleSpace
from scipy.sparse.linalg import LinearOperator, eigs, splu

from ...geom import primitives as P
from ...physics.problem import pml_set
from .scattered import wavenumber

if TYPE_CHECKING:
    from collections.abc import Sequence

    from netgen.occ import Solid
    from ngsolve import CoefficientFunction, FESpace
    from ngsolve.comp.pml import PML
    from numpy.typing import ArrayLike, NDArray

    from ...model import Model
    from ...typehints import SymmetryClass
    from .ports import Port

ORDER = 3  # of E_t; φ is one higher
ELEMENTS_PER_WAVELENGTH = 8  # in each material
KRYLOV = 50  # vectors of the eigensolver, besides two per mode: with fewer it restarts many times
LOSS_MAX = 1e-3  # Im β² / Re β² of a guided mode; the modes of the air and the PML lose more (ports.GUIDED_Q_MIN)
UNIFORM_TOLERANCE = 1e-6  # a slab is uniform if each solid's volume is its end face times the length, to this


@dataclass
class CrossSectionMode:
    """A guided mode of a port's waveguide, from its cross-section (`modes`).

    Parameters
    ----------
    port : Port
        The port.
    frequency : float
        The frequency, in Hz.
    wavevector : float
        The wavevector β, in µm⁻¹.
    effective_index : float
        The effective index, β / k0.
    loss : float
        The imaginary part of β, in µm⁻¹: what the field loses along x to the PML and in the materials.
    field : ngsolve.GridFunction
        (E_t, φ) on the 2D mesh, whose x and y are the model's y and z. In the PML it is the field on the stretched
        coordinates, as the modes of the 3D meshes are.
    """

    port: Port
    frequency: float
    wavevector: float
    effective_index: float
    loss: float
    field: GridFunction

    def at(self, y: ArrayLike, z: ArrayLike) -> NDArray[np.complexfloating]:
        """E of the mode travelling along +x, at x = 0, up to a constant.

        Parameters
        ----------
        y : array_like of float
            The y of the points, in µm.
        z : array_like of float
            Their z, in µm.

        Returns
        -------
        ndarray of complex, shape (points, 3)
            (E_x, E_y, E_z) at each point; 0 outside the port's cross-section.
        """
        y, z = (np.atleast_1d(np.asarray(v, dtype=float)).ravel() for v in (y, z))
        points = self.field.space.mesh(y, z)
        inside = points["nr"] >= 0
        values = np.zeros((len(y), 3), dtype=complex)
        transverse, potential = self.field.components
        values[inside, 1:] = np.asarray(transverse(points[inside])).reshape(-1, 2)
        values[inside, 0] = -1j * self.wavevector * np.asarray(potential(points[inside])).ravel()
        return values


def is_uniform(solids: Sequence[Solid], port: Port) -> bool:
    """Whether a port's slab does not change along x.

    Parameters
    ----------
    solids : sequence of netgen.occ.Solid
        The solids of the slab.
    port : Port
        The port.

    Returns
    -------
    bool
        True if the volume of every solid is the area of its face at the slab's low end times the slab's length.
    """
    for solid in solids:
        area = sum(face.mass for face in solid.faces if P.on_plane(face, 0, port.slab[0]))
        if abs(solid.mass - area * port.length) > UNIFORM_TOLERANCE * solid.mass:
            return False
    return True


def cross_section_mesh(model: Model, port: Port, frequency: float) -> Mesh:
    """The 2D mesh of a port's cross-section, where the port launches: a cut through its slab.

    A cut of its own, not the slab's end faces: those are paired as periodic, and netgen then meshes the edges between
    two regions once for each, which leaves the regions unconnected.

    Parameters
    ----------
    model : Model
        A model with the port.
    port : Port
        The port.
    frequency : float
        The frequency the mesh is made for, in Hz.

    Returns
    -------
    ngsolve.Mesh
        The mesh in the plane (y, z), with the regions of the slab. Its boundaries are ``sym_<name>`` on the mirror
        planes and ``outer`` for the rest of the outside.
    """
    from netgen.occ import Axes, Axis, Glue, OCCGeometry, Pnt, Vec, WorkPlane, X, Y

    structure, at = model.structure, port.position
    regions = [r for r in port.regions(model) if r not in structure.mechanics_only]
    wavelength = 2 * np.pi / wavenumber(frequency)
    plane = WorkPlane(Axes(Pnt(at, -1e3, -1e3), n=X, h=Y)).Rectangle(2e3, 2e3).Face()
    faces = []
    for solid in structure.geometry.solids:
        if solid.name not in regions:
            continue
        size = wavelength / ELEMENTS_PER_WAVELENGTH / abs(np.sqrt(complex(model.materials[solid.name].permittivity)))
        for face in (plane * solid).faces:
            # (x, y, z) -> (y, z, x): the turn about (1, 1, 1) that takes the face into netgen's plane z = 0
            flat = face.Move(Vec(-at, 0, 0)).Rotate(Axis(Pnt(0, 0, 0), Vec(1, 1, 1)), -120)
            flat.name, flat.maxh = solid.name, float(size)
            faces.append(flat)
    shape = Glue(faces)
    sides = Counter(edge for face in shape.faces for edge in set(face.edges))
    for edge, count in sides.items():
        if count > 1:
            continue
        points = [(0.0, p.x, p.y) for p in (edge.center, *(vertex.p for vertex in edge.vertices))]
        planes = [name for name, plane in structure.mirrors.items() if plane.contains(points, P.PLANE_TOLERANCE)]
        edge.name = f"sym_{planes[0]}" if planes else "outer"
    with TaskManager():
        return Mesh(OCCGeometry(shape, dim=2).GenerateMesh(maxh=wavelength / ELEMENTS_PER_WAVELENGTH)).Curve(ORDER)


def _pml(model: Model) -> PML:
    """The model's optical PML in the plane (y, z)."""
    spec, far = model.structure.pml, 1e3
    if spec.radius is not None and spec.axis != "x":
        raise NotImplementedError(
            "A 2D port mode needs a PML that is the same all along the waveguide: a radial one around it, or flat. Use "
            'solver="slab".'
        )
    if spec.radius is not None:
        return pml.Radial(origin=(0, 0), rad=spec.radius, alpha=spec.optical_strength)
    low, high = spec.start_low[1:], spec.start[1:]
    return pml.Cartesian(
        mins=tuple(-far if v is None else v for v in low),
        maxs=tuple(far if v is None else v for v in high),
        alpha=spec.optical_strength,
    )


def modes(
    model: Model,
    port: Port | str,
    frequency: float,
    symmetry: SymmetryClass,
    n_modes: int = 4,
    near: float | None = None,
) -> list[CrossSectionMode]:
    """The guided modes of a port's waveguide at one frequency, from its cross-section.

    Parameters
    ----------
    model : Model
        A model with ports, whose waveguide does not change along x at this port.
    port : Port or str
        One of its ports, or its name.
    frequency : float
        The frequency, in Hz.
    symmetry : dict of str to str
        The symmetry class, e.g. ``{"y": "pec", "z": "pmc"}``.
    n_modes : int, default 4
        How many modes to look for. Fewer are given where fewer are guided.
    near : float, optional
        Find those of β nearest this (µm⁻¹). Default: those of the highest β.

    Returns
    -------
    list of CrossSectionMode
        The modes found, the highest β first. In a window, or without a PML, modes of the air between the walls can be
        among them: their effective index is below that of the cladding.

    Raises
    ------
    ValueError
        If the port's slab changes along x.
    """
    from .ports import get

    port = get(model, port) if isinstance(port, str) else port
    solids = [solid for solid in model.structure.geometry.solids if solid.name in port.regions(model)]
    if not is_uniform(solids, port):
        raise ValueError(f"Port {port.name}: its slab changes along x, so its modes are not those of a cross-section.")
    frequency = float(np.real(frequency))
    k0 = wavenumber(frequency)
    mesh = cross_section_mesh(model, port, frequency)
    absorbing = [r for r in mesh.GetMaterials() if r in (model.pml("optics") or {})]
    for region in absorbing:
        mesh.SetPML(_pml(model), region)
    conditions = model.optical_conditions(symmetry)
    pec = [name for name in dict.fromkeys(mesh.GetBoundaries()) if name in (*conditions["pec"], "outer")]
    epsilon = {r: complex(model.materials[r].permittivity) for r in mesh.GetMaterials()}
    lossy = bool(absorbing) or any(value.imag for value in epsilon.values())
    permittivity = mesh.MaterialCF(epsilon if lossy else {r: value.real for r, value in epsilon.items()})

    walls = {"dirichlet": "|".join(pec), "complex": lossy}
    space = HCurl(mesh, order=ORDER, **walls) * H1(mesh, order=ORDER + 1, **walls)
    (e, phi), (v, psi) = space.TnT()
    a, b = BilinearForm(space), BilinearForm(space)
    a += (curl(e) * curl(v) - k0**2 * permittivity * e * v) * dx
    b += ((e + grad(phi)) * (v + grad(psi)) - k0**2 * permittivity * phi * psi) * dx
    with TaskManager():
        a.Assemble()
        b.Assemble()
    free = np.flatnonzero(np.array(space.FreeDofs()))
    left, right = (sp.csr_matrix(form.mat.CSR(), shape=(space.ndof,) * 2)[free][:, free].tocsc() for form in (a, b))
    highest = k0 * np.sqrt(max(abs(value) for value in epsilon.values()))
    shift = -((near or highest) ** 2)
    factor = splu(left - shift * right)
    inverse = LinearOperator(left.shape, matvec=lambda u: factor.solve(right @ u), dtype=left.dtype)
    values, vectors = eigs(inverse, k=n_modes, which="LM", ncv=min(KRYLOV + 2 * n_modes, len(free) - 1), tol=1e-12)
    squares = -(shift + 1 / values)  # β²
    for region in absorbing:  # fields are read without the PML's map, as the 3D ones are (ports.PortModes)
        mesh.UnSetPML(region)
    found = []
    for square, vector in sorted(zip(squares, vectors.T), key=lambda pair: -pair[0].real):
        if square.real <= (1e-3 * k0) ** 2 or abs(square.imag) > LOSS_MAX * square.real:
            continue
        beta = complex(np.sqrt(square))
        field = GridFunction(space)
        largest = vector[np.argmax(abs(vector))]
        vector = vector / largest
        field.vec.FV().NumPy()[free] = vector if lossy else vector.real
        found.append(CrossSectionMode(port, frequency, beta.real, beta.real / k0, abs(beta.imag), field))
    return found


class SlabProjection:
    """Puts modes of a cross-section on the 3D mesh of their port's slab.

    The projection of E(y, z) exp(±iβx) onto the finite elements of the slab: the field nearest it in the mean square.
    The points where the mode is needed and the factorized mass matrix are kept: they serve every frequency.

    Parameters
    ----------
    model : Model
        The model with the port.
    port : Port
        The port.
    space : ngsolve.FESpace
        The space of E on the slab (``physics.optics.forms.optical_space`` with the slab's regions).
    """

    def __init__(self, model: Model, port: Port, space: FESpace) -> None:
        from .ports import slab_regions

        mesh = model.mesh
        self.mesh, self.space = mesh, space
        regions = slab_regions(model, port)
        with pml_set(mesh, None), TaskManager():
            self.points = IntegrationRuleSpace(mesh, order=2 * space.globalorder)
            self.volume = dx(definedon=mesh.Materials("|".join(regions)), intrules=self.points.GetIntegrationRules())
            self.inside = _values(self.points, mesh.MaterialCF(dict.fromkeys(regions, 1.0), default=0.0)) > 0.5
            self.x, self.y, self.z = (
                _values(self.points, c)[self.inside] for c in (x_coordinate, y_coordinate, z_coordinate)
            )
            e, v = space.TnT()
            mass = BilinearForm(space, symmetric=True)
            mass += e * v * self.volume
            mass.Assemble()
            self.inverse = mass.mat.Inverse(space.FreeDofs(), inverse="sparsecholesky")

    def fields(self, mode: CrossSectionMode) -> tuple[GridFunction, GridFunction]:
        """A mode on the slab, travelling along +x and along -x.

        Parameters
        ----------
        mode : CrossSectionMode
            A mode of the port.

        Returns
        -------
        tuple of ngsolve.GridFunction
            The mode along +x and the mode along -x.
        """
        profile = mode.at(self.y, self.z)
        v, fields = self.space.TestFunction(), []
        with pml_set(self.mesh, None), TaskManager():
            for way in (1, -1):
                values = profile * [way, 1, 1] * np.exp(1j * way * mode.wavevector * self.x)[:, None]
                components = []
                for component in values.T:
                    samples = [GridFunction(self.points), GridFunction(self.points)]
                    for part, numbers in zip(samples, (component.real, component.imag)):
                        part.vec.FV().NumPy()[self.inside] = numbers
                    components.append(samples[0] + 1j * samples[1])
                load = LinearForm(self.space)
                load += CF(tuple(components)) * v * self.volume
                load.Assemble()
                field = GridFunction(self.space)
                field.vec.data = self.inverse * load.vec
                fields.append(field)
        return tuple(fields)


def _values(points: IntegrationRuleSpace, function: CoefficientFunction) -> NDArray[np.floating]:
    """A function at every integration point of the mesh."""
    samples = GridFunction(points)
    samples.Interpolate(function)
    return samples.vec.FV().NumPy().copy()
