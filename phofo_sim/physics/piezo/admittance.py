r"""The admittance of a terminal: a voltage on an electrode drives the coupled displacement and potential.

>>> y = piezo.admittance(model, pads, "left", np.linspace(5.4e9, 5.7e9, 301), parities={"y": "odd"}, quality_factor=1e4)
>>> y.to_touchstone("pad_left.ts")        # Touchstone 2, for scikit-rf, Sonnet, AWR, ADS (version=1: Qucs-S)
>>> print(y)
>>> both = piezo.admittance(model, pads, ["left", "right"], frequencies)   # the 2 × 2 matrix
>>> both.to_touchstone("pads.ts")

At each frequency the coupled equations of physics/piezo/coupled.py are solved with the terminal at V = 1 V (a
Dirichlet value of the potential), the other electrodes as `Electrodes` connects them, and no other source:
(A - λM) x = -(A - λM) x_V, with x_V the voltage on the terminal's surfaces. The charge on the terminal is the reaction
of Gauss's law there,

.. math::

    Q = -\int D \cdot \nabla\chi \, dV, \qquad D = e : S(u) - \varepsilon_0 \varepsilon_r \nabla\varphi,

with χ = 1 on the terminal and 0 at every other DOF (the discrete reaction, read from the φ rows of the assembled A:
exact for the discrete solution, whatever the elements next to the terminal; `coupled.CoupledProblem.charges`). The
current is dQ/dt. In the time convention of the solvers (e^{-iωt}) that is
I = -iω Q; the admittance is returned in the engineering convention (e^{jωt}, a capacitor has Y = jωC, the
convention of Touchstone files and circuit simulators): Y = jω Q*, with Q* the complex conjugate, for real ω.

Loss: a mechanical PML, if the model has one, and `quality_factor`, which solves at λ (1 + i/Q) (a loss that gives
every mode the same Q). Without loss the admittance is infinite at each resonance.

With mirror planes the admittance is that of the full structure, every image of the terminal driven with the sign
its class gives it (``parities``: even, the images at the same voltage; odd, at the opposite one). The terminal is
the electrode with its images across the even planes; an image across an odd plane is another electrode, at the
opposite voltage (with an odd plane the two form a differential pair, and Y is the current into this one at 1 V on it
and -1 V on its image). So the charge is that of the piece times ``terminal_images``: the copies at its voltage.

Several terminals make a multiport: every one of them is held at a voltage (0 V when another is driven, whatever
`Electrodes` says of it), each is driven in turn, and the charge on each is taken from the same solution, so Y_ij is
the current into terminal i with 1 V on terminal j and every other terminal at 0 V (the Y-parameters of the ports,
each against the ground: the grounded electrodes, a grounded outside, the odd planes). One factorization per
frequency serves all the terminals.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import TYPE_CHECKING, Any

import numpy as np
from ngsolve import GridFunction

from ...linalg.linear import ShiftedSolver
from ...linalg.operators import to_scipy
from ...messages import ShowsTable, Status, mesh_status_line
from ...units import mechanical_eigenvalue
from .coupled import CoupledProblem, coupled_problem

if TYPE_CHECKING:
    from collections.abc import Mapping, Sequence

    from numpy.typing import ArrayLike, NDArray

    from ...model import Model
    from .electrostatics import Electrodes


@dataclass
class Admittance(ShowsTable):
    """The admittance of one terminal, or the admittance matrix of several, against frequency.

    Parameters
    ----------
    terminals : list of str
        The driven electrodes, in the order of the ports.
    frequencies : ndarray of float
        Hz.
    matrix : ndarray of complex, shape (frequencies, ports, ports)
        Y_ij in S, engineering convention (module docstring): the current into terminal i with 1 V on terminal j.
    parities : dict of str to str
        The class of the potential on the mirror planes.
    model : Model
        The model.
    info : list of dict
        The solver's measurements, one per frequency.
    """

    terminals: list[str]
    frequencies: NDArray[np.floating]
    matrix: NDArray[np.complexfloating]
    parities: dict[str, str]
    model: Model = field(repr=False)
    info: list[dict[str, Any]] = field(default_factory=list, repr=False)

    @property
    def terminal(self) -> str:
        """The terminal of a one-port (ValueError for several)."""
        if len(self.terminals) != 1:
            raise ValueError(f"A {len(self.terminals)}-port has no single terminal: see .terminals.")
        return self.terminals[0]

    @property
    def values(self) -> NDArray[np.complexfloating]:
        """Y in S: of a one-port shape (frequencies,), of a multiport the matrix (frequencies, ports, ports)."""
        return self.matrix[:, 0, 0] if len(self.terminals) == 1 else self.matrix

    @property
    def conductance(self) -> NDArray[np.floating]:
        """Re Y in S, shaped as `values`."""
        return self.values.real

    @property
    def susceptance(self) -> NDArray[np.floating]:
        """Im Y in S, shaped as `values`."""
        return self.values.imag

    def to_touchstone(self, path: str | Path, reference: float = 50.0, version: int = 2) -> Path:
        """Write a Touchstone file of Y (``write_touchstone``, where the two versions are told apart).

        Parameters
        ----------
        path : str or Path
            The file: ``*.ts`` or ``*.y<ports>p`` for version 2, ``*.y<ports>p`` for version 1.
        reference : float, default 50
            The reference impedance in Ω.
        version : int, default 2
            The Touchstone version, 1 or 2.

        Returns
        -------
        Path
            The file written.
        """
        ports = ", ".join(f"{k + 1} {name}" for k, name in enumerate(self.terminals))
        comment = f"phofo_sim piezoelectric admittance, ports {ports}, potential {self.parities}"
        return write_touchstone(path, self.frequencies, self.matrix, reference, comment, version)

    def table(self) -> str:
        """Frequency, conductance and susceptance of each entry, with the mesh status above them."""
        n = len(self.terminals)
        pairs = [(i, j) for i in range(n) for j in range(n)]
        names = ", ".join(f"{k + 1} {name}" for k, name in enumerate(self.terminals))
        lines = [
            mesh_status_line(self.model.report),
            f"admittance of {names}, potential {self.parities} (engineering convention, Y = G + jB)",
            f"{'f (GHz)':>12}"
            + "".join(f"{f'G{i + 1}{j + 1} (µS)':>14}{f'B{i + 1}{j + 1} (µS)':>14}" for i, j in pairs),
        ]
        lines += [
            f"{f / 1e9:>12.6f}" + "".join(f"{y[i, j].real * 1e6:>14.6g}{y[i, j].imag * 1e6:>14.6g}" for i, j in pairs)
            for f, y in zip(self.frequencies, self.matrix)
        ]
        return "\n".join(lines)


def write_touchstone(
    path: str | Path,
    frequencies: ArrayLike,
    matrix: ArrayLike,
    reference: float = 50.0,
    comment: str = "phofo_sim admittance",
    version: int = 2,
) -> Path:
    """Write Y-parameters to a Touchstone file, version 2 (default) or 1: ``# Hz Y RI R <reference>``.

    Version 2 has Y itself in S, and keywords for the number of ports and frequencies. Version 1 has Y · reference
    (normalized, as its specification has it), and its readers take the number of ports from the extension.
    scikit-rf (2.3) reads Y of a version 1 file as the value times the reference, Y · R² in all, and version 2 back
    exactly: version 2 is the default for that reason (VALIDATION.md). Simulators that know only version 1 (ngspice
    has no Touchstone reader; Qucs-S, older ADS and AWR) take ``version=1``.

    The two-port is in the order Y11 Y21 Y12 Y22 of both versions (version 2's ``[Two-Port Data Order] 21_12``);
    three or more ports have each row of the matrix on lines of at most four entries.

    Parameters
    ----------
    path : str or Path
        The file. Version 1: its extension must be ``.?<ports>p`` (``.y1p``, ``.y2p``, ...). Version 2: any, ``.ts``
        by its specification.
    frequencies : array_like of float
        Hz.
    matrix : array_like of complex, shape (frequencies,) or (frequencies, ports, ports)
        Y in S, engineering convention (Y = jωC for a capacitor).
    reference : float, default 50
        The reference impedance in Ω.
    comment : str, default "phofo_sim admittance"
        The first line, after ``!``.
    version : int, default 2
        1 or 2.

    Returns
    -------
    Path
        The file written.

    Raises
    ------
    ValueError
        If the shapes do not match, the version is not 1 or 2, or a version 1 extension does not give the number of
        ports.
    """
    path = Path(path)
    frequencies = np.asarray(frequencies, dtype=float)
    matrix = np.asarray(matrix, dtype=complex)
    if matrix.ndim == 1:
        matrix = matrix[:, None, None]
    if matrix.ndim != 3 or matrix.shape[1] != matrix.shape[2] or matrix.shape[0] != len(frequencies):
        raise ValueError(f"matrix of shape {matrix.shape} for {len(frequencies)} frequencies: (frequencies, n, n).")
    if version not in (1, 2):
        raise ValueError(f"Touchstone version {version!r}: 1 or 2.")
    n = matrix.shape[1]
    if version == 1 and not re.fullmatch(rf"\.[a-z]{n}p", path.suffix.lower()):
        raise ValueError(f"A {n}-port Touchstone 1 file needs the extension .y{n}p (its readers count ports by it).")
    scale = reference if version == 1 else 1.0

    def pair(y: complex) -> str:
        return f"{(y * scale).real:.9e} {(y * scale).imag:.9e}"

    lines = [f"! {comment}"]
    if version == 2:
        lines += ["[Version] 2.0", f"# Hz Y RI R {reference:g}", f"[Number of Ports] {n}"]
        lines += ["[Two-Port Data Order] 21_12"] if n == 2 else []
        lines += [f"[Number of Frequencies] {len(frequencies)}", "[Network Data]"]
    else:
        lines.append(f"# Hz Y RI R {reference:g}")
    for f, y in zip(frequencies, matrix):
        if n <= 2:
            order = [(0, 0)] if n == 1 else [(0, 0), (1, 0), (0, 1), (1, 1)]
            lines.append(f"{f:.9e} " + " ".join(pair(y[i, j]) for i, j in order))
            continue
        for i in range(n):
            for start in range(0, n, 4):
                entries = " ".join(pair(y[i, j]) for j in range(start, min(start + 4, n)))
                lines.append((f"{f:.9e} " if i == 0 and start == 0 else " " * 16) + entries)
    lines += ["[End]"] if version == 2 else []
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def admittance(
    model: Model,
    electrodes: Electrodes,
    terminal: str | Sequence[str],
    frequencies: ArrayLike,
    parities: Mapping[str, str] | None = None,
    order: int | None = None,
    quality_factor: float | None = None,
    backend: str = "auto",
    quiet: bool = False,
) -> Admittance:
    """The admittance of a terminal, or the matrix of several, from the coupled displacement and potential.

    The module docstring has the method, the loss, the mirror planes and the multiport.

    Parameters
    ----------
    model : Model
        A model with a piezoelectric moving solid.
    electrodes : Electrodes
        The electrodes; the terminals are driven, the others are connected as it says.
    terminal : str or sequence of str
        The driven electrode, or several (the ports, in order): any electrode, also one `electrodes` calls
        floating (it is held at its voltage here).
    frequencies : array_like of float
        Hz.
    parities : dict of str to str, optional
        The parity of the potential on each mirror plane; default even.
    order : int, optional
        Element order; default the mesh settings'.
    quality_factor : float, optional
        A loss that gives every mode this Q; default none (only a mechanical PML).
    backend : str, default "auto"
        The direct solver.
    quiet : bool, default False
        No progress line.

    Returns
    -------
    Admittance
        Y(f), a matrix for several terminals.

    Raises
    ------
    ValueError
        If a terminal is not an electrode, or one is given twice.
    """
    terminals = _terminal_list(electrodes, terminal)
    coupled = coupled_problem(model, electrodes, parities, terminals, order or model.settings.order)
    frequencies = np.asarray(frequencies, dtype=float)
    ports = _Ports(coupled, terminals)
    matrix = np.zeros((len(frequencies), len(terminals), len(terminals)), dtype=complex)
    infos = []
    solver = ShiftedSolver(ports.stiffness, ports.mass, coupled.problem.symmetry, None, backend)
    try:
        with Status(quiet, indent="admittance: ") as status:
            for k, f in enumerate(frequencies):
                status(f"{k + 1}/{len(frequencies)}: {f / 1e9:.6g} GHz")
                shift = mechanical_eigenvalue(f) * (1 + (1j / quality_factor if quality_factor else 0))
                charges, measured = ports.charges(solver, shift)
                matrix[k] = 1j * 2 * np.pi * f * np.conj(charges)  # Y = jω Q*, engineering convention
                infos.append(
                    {
                        "backend": measured[0].get("backend"),
                        "residual": max((m.get("residual") or 0.0) for m in measured),
                        "seconds": sum((m.get("seconds") or 0.0) for m in measured),
                    }
                )
            status.done(f"admittance of {', '.join(terminals)}: {len(frequencies)} frequencies")
    finally:
        solver.close()
    return Admittance(terminals, frequencies, matrix, coupled.settings.parities, model, infos)


def _terminal_list(electrodes: Electrodes, terminal: str | Sequence[str]) -> list[str]:
    """The driven electrodes as a list, checked: electrodes of `electrodes`, each once."""
    terminals = [terminal] if isinstance(terminal, str) else list(terminal)
    if not terminals or len(set(terminals)) != len(terminals):
        raise ValueError(f"The terminals {terminals} must be one or more different electrodes.")
    for name in terminals:
        if name not in electrodes.surfaces:
            raise ValueError(f"{name!r} is not an electrode; the electrodes are {sorted(electrodes.surfaces)}.")
    return terminals


class _Ports:
    """The terminals of a `CoupledProblem` as ports: 1 V on each in turn, the charge on all of them."""

    def __init__(self, coupled: CoupledProblem, terminals: list[str]) -> None:
        self.coupled, self.terminals = coupled, terminals
        problem, free, constraint = coupled.problem, coupled.free, coupled.constraint
        self.stiffness, self.mass = to_scipy(problem.a.mat, free), to_scipy(problem.m.mat, free)
        if constraint is not None:
            self.stiffness = (constraint.T @ self.stiffness @ constraint).tocsr()
            self.mass = (constraint.T @ self.mass @ constraint).tocsr()
        self.voltages, self.right_hand_sides = [], []
        for name in terminals:
            voltage = coupled.driven_voltages({name: 1.0})  # x_V: 1 V on this terminal
            reaction = voltage.vec.CreateVector()
            reaction.data = problem.a.mat * voltage.vec
            rhs = -reaction.FV().NumPy()[free]  # M x_V = 0: the mass has no potential
            self.voltages.append(voltage)
            self.right_hand_sides.append(rhs if constraint is None else constraint.T @ rhs)
        self.field = GridFunction(problem.space)

    def charges(self, solver: ShiftedSolver, shift: complex) -> tuple[NDArray[np.complexfloating], list[dict]]:
        """Q_ij (C): the charge on terminal i with 1 V on terminal j, at one shift λ; and the solver's measurements."""
        n, constraint = len(self.terminals), self.coupled.constraint
        charges = np.zeros((n, n), dtype=complex)
        measured = []
        for j in range(n):  # the same shift: the factorization is kept (ShiftedSolver)
            x, info = solver.solve(shift, self.right_hand_sides[j])
            if constraint is not None:
                x = constraint @ x
            self.field.vec.data = self.voltages[j].vec
            self.field.vec.FV().NumPy()[self.coupled.free] += x
            on = self.coupled.charges(self.field, {name: self.coupled.settings.driven[name] for name in self.terminals})
            charges[:, j] = [on[name] for name in self.terminals]
            measured.append(info)
        return charges, measured
