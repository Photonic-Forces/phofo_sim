r"""The static response: voltages on electrodes and tractions on faces, the displacement and potential they give.

>>> response = piezo.static(model, piezo.Electrodes({"top": ["electrode_top"]}), voltages={"top": 100.0})
>>> response.displacement(model.mesh(x, y, z))          # µm
>>> response.charge["top"]                              # C on the electrode
>>> sensor = piezo.static(model, pads.with_connection({"top": "floating"}), tractions={"load_end": (0, 0, -1e5)})
>>> sensor.voltage["top"]                               # the open-circuit voltage of a floating electrode

The coupled equations of physics/piezo/coupled.py at zero frequency, A x = f - A x_V: x_V the voltages on the
driven electrodes (Dirichlet values of φ), f the tractions on faces named ``load...`` (model/), the other electrodes
grounded or floating as `Electrodes` says. The structure must be held (``outer`` clamped, or mirror planes that
take away every rigid motion), or the solve fails. A floating electrode's voltage is part of the solution, and its
net charge is zero. The charge on an electrode at a given voltage is the reaction of Gauss's law there
(`coupled.CoupledProblem.charges`). The tractions are divided by the same reference density as the forms
(``mechanics.forms.reference_density`` of all the materials, held solids included).

With mirror planes the solution is that of the full structure, with the images driven and loaded as the mirror
classes say (``parities``). An electrode's charge counts its images across the even planes, at its own voltage, and
not those across odd planes, which are other electrodes at the opposite voltage (``terminal_images``).
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import TYPE_CHECKING, Any

import numpy as np
from ngsolve import CF, VERTEX, CoefficientFunction, GridFunction, LinearForm, NodeId, ds

from ...linalg import linear
from ...linalg.operators import to_scipy
from .coupled import coupled_problem
from .electrostatics import boundary_vertices

if TYPE_CHECKING:
    from collections.abc import Mapping, Sequence

    from numpy.typing import NDArray

    from ...model import Model
    from .electrostatics import Electrodes


@dataclass
class StaticResponse:
    """The displacement and potential of a static load.

    Parameters
    ----------
    displacement : ngsolve.GridFunction
        u in µm.
    potential : ngsolve.GridFunction
        φ in V.
    charge : dict of str to float
        The charge on each electrode at a given voltage (driven or grounded), in C, of the full structure.
    voltage : dict of str to float
        The voltage of every electrode: the given ones, and those of the floating electrodes.
    parities : dict of str to str
        The potential's parity on each mirror plane.
    model : Model
        The model.
    info : dict
        The solver's measurements.
    """

    displacement: GridFunction
    potential: GridFunction
    charge: dict[str, float]
    voltage: dict[str, float]
    parities: dict[str, str]
    model: Model = field(repr=False)
    info: dict[str, Any] = field(default_factory=dict, repr=False)

    def at(self, x: float, y: float, z: float) -> tuple[NDArray[np.floating], float]:
        """The displacement (µm) and the potential (V) at a point of the model, in µm.

        Parameters
        ----------
        x, y, z : float
            The point.

        Returns
        -------
        ndarray of float, shape (3,)
            u.
        float
            φ.
        """
        point = self.model.mesh(x, y, z)
        u = np.array([complex(c(point)).real for c in self.displacement.components])
        return u, complex(self.potential(point)).real


def static(
    model: Model,
    electrodes: Electrodes,
    voltages: Mapping[str, float] | None = None,
    tractions: Mapping[str, Sequence[float] | CoefficientFunction] | None = None,
    parities: Mapping[str, str] | None = None,
    order: int | None = None,
    backend: str = "auto",
    supports: Mapping[tuple[float, float, float], str] | None = None,
) -> StaticResponse:
    """The static displacement and potential of voltages and tractions (module docstring).

    Parameters
    ----------
    model : Model
        A model with a piezoelectric moving solid, held against rigid motion.
    electrodes : Electrodes
        The electrodes; those in `voltages` are driven, the others grounded or floating as it says.
    voltages : dict of str to float, optional
        Volts on driven electrodes.
    tractions : dict of str to sequence of 3 float or CoefficientFunction, optional
        ``{face: (t_x, t_y, t_z)}`` in Pa on faces named ``load...`` (or electrodes): force per area on the solid,
        constant, or a vector CoefficientFunction of the position (in µm, ``ngsolve.x``).
    parities : dict of str to str, optional
        The parity of the potential on each mirror plane; default even.
    order : int, optional
        Element order; default the mesh settings'.
    backend : str, default "auto"
        The direct solver.
    supports : dict of (float, float, float) to str, optional
        ``{point: components}``, e.g. ``{(0, 0, 0): "y"}``: the displacement components held at 0 at the mesh vertex
        nearest each point (µm), to take away a rigid motion the planes and clamps leave (as a node constraint in
        other codes).

    Returns
    -------
    StaticResponse
        u, φ, the charges and voltages of the electrodes.

    Raises
    ------
    ValueError
        If a driven name is not an electrode, or a traction face is not an outside face of the mesh.
    """
    from ...solve.eigen.modes import split_potential  # solve/eigen imports physics/piezo

    voltages = dict(voltages or {})
    tractions = dict(tractions or {})
    unknown = sorted(set(voltages) - set(electrodes.surfaces))
    if unknown:
        raise ValueError(f"{unknown} are not electrodes; the electrodes are {sorted(electrodes.surfaces)}.")
    missing = sorted(set(tractions) - set(model.mesh.GetBoundaries()))
    if missing:
        raise ValueError(f"No faces named {missing} in the mesh.")
    coupled = coupled_problem(model, electrodes, parities, list(voltages), order or model.settings.order)
    problem, settings = coupled.problem, coupled.settings
    given = coupled.driven_voltages(voltages)
    load = _traction_load(problem.space, tractions, coupled.density_scale)
    free, constraint = coupled.free, coupled.constraint
    if supports:
        free, constraint = _without_supports(free, constraint, _support_dofs(model.mesh, problem.space, supports))
    matrix = to_scipy(problem.a.mat, free)
    reaction = given.vec.CreateVector()
    reaction.data = problem.a.mat * given.vec
    rhs = (load.vec.FV().NumPy() - reaction.FV().NumPy())[free]
    if constraint is not None:
        matrix = (constraint.T @ matrix @ constraint).tocsr()
        rhs = constraint.T @ rhs
    x, info = linear.solve(matrix, rhs, symmetry=problem.symmetry, backend=backend)
    if constraint is not None:
        x = constraint @ x
    solution = GridFunction(problem.space)
    solution.vec.data = given.vec
    solution.vec.FV().NumPy()[free] += x
    displacement, potential = split_potential(problem, solution)

    held = {name: surfaces for name, surfaces in electrodes.surfaces.items() if name not in settings.floating}
    charge = {name: float(np.real(q)) for name, q in coupled.charges(solution, held).items()}
    voltage = {name: float(voltages.get(name, 0.0)) for name in held}
    for name in settings.floating:  # its voltage: the potential at the vertices of its surfaces
        values = potential.vec.FV().NumPy()[boundary_vertices(model.mesh, electrodes.surfaces[name])]
        voltage[name] = float(np.real(values.mean())) if len(values) else float("nan")
    voltage = {name: voltage[name] for name in electrodes.surfaces}  # in the order of the electrodes
    return StaticResponse(displacement, potential, charge, voltage, settings.parities, model, info)


def _traction_load(
    space, tractions: Mapping[str, Sequence[float] | CoefficientFunction], density_scale: float
) -> LinearForm:
    """∫ t · v ds / ρ_ref on each loaded face: the load in the units of A (divided by ρ_ref, as the forms are)."""
    load = LinearForm(space)
    test = space.TestFunction()
    for face, traction in tractions.items():
        vector = traction if isinstance(traction, CoefficientFunction) else CF(tuple(float(t) for t in traction))
        load += (vector / density_scale) * CF(tuple(test[:3])) * ds(face)
    load.Assemble()
    return load


def _without_supports(free: NDArray[np.integer], constraint, held: NDArray[np.integer]):
    """The free DOF and the floating constraint without the DOF that `supports` holds at 0."""
    kept = ~np.isin(free, held)
    if constraint is not None:  # its rows are the free DOF; a held DOF's own column goes with it
        constraint = constraint[np.flatnonzero(kept)]
        constraint = constraint[:, np.flatnonzero(constraint.getnnz(axis=0))].tocsr()
    return free[kept], constraint


def _support_dofs(mesh, space, supports: Mapping[tuple[float, float, float], str]) -> np.ndarray:
    """The global DOF of the displacement components `supports` holds, at the vertices nearest its points."""
    points = np.array([vertex.point for vertex in mesh.vertices])
    offsets = np.cumsum([0] + [component.ndof for component in space.components])
    held = []
    for point, letters in supports.items():
        vertex = int(np.argmin(np.linalg.norm(points - np.asarray(point, dtype=float), axis=1)))
        for letter in letters:
            component = "xyz".index(letter)
            dofs = space.components[component].GetDofNrs(NodeId(VERTEX, vertex))
            held += [offsets[component] + d for d in dofs if d >= 0]
    return np.array(held, dtype=int)
