r"""The electrodes and their modes as a lumped circuit, for circuit simulators and circuit quantization.

>>> c = piezo.capacitance(model, pads)
>>> branches = piezo.transduction(modes, c)
>>> circuit = piezo.lumped_circuit(c, branches, modes=[3])   # C between the terminals, and mode 3's L, C, R
>>> print(circuit)
>>> circuit.write_spice("pads.cir")                        # ngspice, Xyce, Qucs-S, LTspice: a .subckt
>>> network = qucat.Network(circuit.to_qucat() + [qucat.J(1, 0, "Lj")])   # QuCAT
>>> qubit = scqubits.Circuit.from_yaml_string(circuit.to_scqubits() + '- ["JJ", 1, 0, EJ=15, 0.3]\n',
...                                          ext_basis="harmonic")                        # scqubits 5
>>> y = circuit.admittance(frequencies)                    # the lumped Y, to set against piezo.admittance

**Nodes.** Node 0 is the ground: the grounded electrodes, a grounded outside, and the odd mirror planes. Nodes 1 to
N are the terminals in the order of the capacitance matrix; the nodes after them are inside the motional branches.
With an odd plane every element is per terminal volt (circuit.py): the circuit is that of the terminal against its
image's half-way potential, the odd plane, and the differential pair of the two is the series connection of two
such halves (a port of half the capacitances, ``Capacitance.port_factor``). Its admittance is then that of
``piezo.admittance`` with the same parities.

**Capacitors.** The Maxwell matrix C_ij of `piezo.capacitance` is the circuit with a capacitor -C_ij between
terminals i and j and Σ_j C_ij from terminal i to ground. Values below 1e-6 of the largest C_ii are left out (a
terminal enclosed by others has none to ground; the matrix of the solve gives it to round-off).

**Motional branches.** A mode is the series L_m, C_m, R_m of `piezo.transduction` across the terminals its charge
goes between: with every terminal grounded it puts Γ_i on terminal i and -Σ Γ_i on the ground. If only one Γ_i is
not negligible (1e-2 of the largest), the branch is from terminal i to ground; if two are, of opposite sign and
summing to nothing (a mode between two electrodes), the branch is between them. Any other mode needs a transformer per
terminal, which these formats do not have: it is put on its largest terminal, with a warning that says what is left
out. This is the Butterworth-Van Dyke circuit, exact near each mode's frequency with the terminals grounded (the
series resonance), the other modes' share of C0 not removed. A mode of Q above 1e14 has no resistor (that Q is the
round-off of a solve without loss).

**Formats.** SPICE takes every element. QuCAT takes C, L, R and J (``to_qucat`` returns its components, to which the
qubit is added). scqubits takes C, L and JJ by their energies in GHz (E_C = e²/2C, E_L = (ħ/2e)²/L, its convention),
and no resistor: ``to_scqubits`` joins the two nodes of each R. Mechanical modes are extreme as such circuits go
(C_m of attofarads, L_m of millihenries: E_C ~ 10⁴ GHz, E_L ~ 10⁻⁴ GHz); in scqubits give such a node the harmonic
basis.

The formats were checked in scikit-rf, QuCAT and scqubits on the plate of tests/test_piezo.py (VALIDATION.md,
"Piezoelectric plate and cell").
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np
from scipy.constants import elementary_charge, h

from ...messages import ShowsTable, mesh_status_line, warn

if TYPE_CHECKING:
    from collections.abc import Sequence

    from numpy.typing import ArrayLike, NDArray

    from .circuit import Capacitance, MotionalBranch, TransductionTable

NEGLIGIBLE_CAPACITANCE = 1e-6  # of the largest C_ii
NEGLIGIBLE_CHARGE = 1e-2  # of a mode's largest |Γ_i|
SAME_CHARGE = 1 - 1e-9  # two |Γ_i| within this ratio are a tie: the first terminal of the two takes the branch
LOSSLESS_Q = 1e14  # above it a Q is the round-off of a solve without loss (1e17 on the test plate): no resistor
ELEMENTARY_CHARGE = elementary_charge  # C (exact in SI since 2019)
PLANCK = h  # J s (exact)
REDUCED_FLUX_QUANTUM = PLANCK / (2 * np.pi) / (2 * ELEMENTARY_CHARGE)  # ħ / 2e, Wb


@dataclass
class Element:
    """One two-terminal element of a `LumpedCircuit`.

    Parameters
    ----------
    kind : str
        ``"C"`` (F), ``"L"`` (H) or ``"R"`` (Ω).
    nodes : tuple of int
        Its two nodes; 0 is the ground.
    value : float
        In F, H or Ω.
    name : str
        A label, as SPICE names it (``C1``, ``Lm3``, ...).
    """

    kind: str
    nodes: tuple[int, int]
    value: float
    name: str

    def admittance(self, omega: float) -> complex:
        """Its admittance at angular frequency ω (rad/s), engineering convention."""
        if self.kind == "C":
            return 1j * omega * self.value
        if self.kind == "L":
            return 1 / (1j * omega * self.value)
        return 1 / self.value


@dataclass
class LumpedCircuit(ShowsTable):
    """A lumped circuit of the terminals and modes (module docstring).

    Parameters
    ----------
    terminals : list of str
        The terminals: nodes 1 to N.
    elements : list of Element
        The elements.
    node_names : list of str
        The name of each node, 0 first (``"0"``, the terminals, then ``m<mode>_<k>`` inside the branches).
    capacitance : Capacitance
        Where the terminals come from.
    """

    terminals: list[str]
    elements: list[Element]
    node_names: list[str]
    capacitance: Capacitance

    @property
    def nodes(self) -> int:
        """The number of nodes, the ground included."""
        return len(self.node_names)

    def admittance(self, frequencies: ArrayLike) -> NDArray[np.complexfloating]:
        """The Y-parameters of the terminals (each against the ground, the others at 0 V), from nodal analysis.

        Parameters
        ----------
        frequencies : array_like of float
            Hz.

        Returns
        -------
        ndarray of complex, shape (frequencies, terminals, terminals)
            Y in S, engineering convention, as `piezo.admittance` gives it.
        """
        frequencies = np.asarray(frequencies, dtype=float)
        n, ports = self.nodes - 1, len(self.terminals)
        result = np.zeros((len(frequencies), ports, ports), dtype=complex)
        for k, f in enumerate(frequencies):
            y = np.zeros((n, n), dtype=complex)
            for element in self.elements:
                a, b = element.nodes
                value = element.admittance(2 * np.pi * f)
                for p, q, sign in ((a, a, 1), (b, b, 1), (a, b, -1), (b, a, -1)):
                    if p and q:
                        y[p - 1, q - 1] += sign * value
            outer, inner = slice(0, ports), slice(ports, n)
            result[k] = y[outer, outer]
            if n > ports:  # the nodes inside the branches carry no current in: eliminate them
                result[k] -= y[outer, inner] @ np.linalg.solve(y[inner, inner], y[inner, outer])
        return result

    def to_spice(self, name: str = "piezo") -> str:
        """The circuit as a SPICE subcircuit, its pins the terminals (node 0 is SPICE's global ground).

        Parameters
        ----------
        name : str, default "piezo"
            The subcircuit's name.

        Returns
        -------
        str
            The netlist: ``.subckt <name> <terminals>`` ... ``.ends``.
        """
        labels = [_spice_name(n) if k else "0" for k, n in enumerate(self.node_names)]
        lines = [
            f"* phofo_sim piezoelectric circuit: terminals {', '.join(self.terminals)}, "
            f"potential {self.capacitance.parities}",
            f"* {mesh_status_line(self.capacitance.model.report)}",
            f".subckt {_spice_name(name)} " + " ".join(labels[1 : len(self.terminals) + 1]),
        ]
        lines += [f"{e.name} {labels[e.nodes[0]]} {labels[e.nodes[1]]} {e.value:.9e}" for e in self.elements]
        lines.append(f".ends {_spice_name(name)}")
        return "\n".join(lines) + "\n"

    def write_spice(self, path: str | Path, name: str = "piezo") -> Path:
        """Write `to_spice` to a file (``*.cir``, ``*.sp``, ``*.lib``) and return its Path."""
        path = Path(path)
        path.write_text(self.to_spice(name), encoding="utf-8")
        return path

    def to_qucat(self) -> list:
        """The elements as QuCAT components, in SI units on the same node numbers (0 the ground).

        Add the qubit's or resonator's components and pass the list to ``qucat.Network``.

        Returns
        -------
        list
            ``qucat.C``, ``qucat.L`` and ``qucat.R`` objects.

        Raises
        ------
        ImportError
            If QuCAT is not installed.
        """
        try:
            import qucat
        except ImportError as error:
            raise ImportError("to_qucat needs QuCAT (pip install qucat).") from error
        kinds = {"C": qucat.C, "L": qucat.L, "R": qucat.R}
        return [kinds[e.kind](e.nodes[0], e.nodes[1], e.value) for e in self.elements]

    def to_scqubits(self) -> str:
        """The circuit as the branches of an scqubits ``Circuit`` description (YAML), energies in GHz.

        Each resistor's two nodes are joined (scqubits has no loss), and the nodes renumbered so that they stay 0 to
        n; the terminals keep nodes 1 to N. Append the qubit's branches (``- ["JJ", 1, 0, EJ=..., EC]``) and pass
        the text to ``scqubits.Circuit.from_yaml_string`` (scqubits 5; before it ``Circuit(text, from_file=False)``).

        Returns
        -------
        str
            ``branches:`` and one line per capacitor and inductor.
        """
        parent = list(range(self.nodes))

        def root(node: int) -> int:
            while parent[node] != node:
                node = parent[node]
            return node

        for e in self.elements:
            if e.kind == "R":
                a, b = sorted((root(e.nodes[0]), root(e.nodes[1])))
                parent[b] = a  # the lower number survives: the ground and the terminals keep theirs
        numbers: dict[int, int] = {}
        for node in range(self.nodes):
            numbers.setdefault(root(node), len(numbers))
        lines = [
            f"# phofo_sim piezoelectric circuit: nodes 1-{len(self.terminals)} the terminals "
            f"{', '.join(self.terminals)}; energies in GHz",
            "branches:",
        ]
        for e in self.elements:
            a, b = (numbers[root(node)] for node in e.nodes)
            if e.kind == "R" or a == b:
                continue
            if e.kind == "C":
                energy = ELEMENTARY_CHARGE**2 / (2 * e.value) / PLANCK / 1e9
            else:
                energy = REDUCED_FLUX_QUANTUM**2 / e.value / PLANCK / 1e9
            lines.append(f'- ["{e.kind}", {a}, {b}, {energy:.9g}]')
        return "\n".join(lines) + "\n"

    def table(self) -> str:
        """The elements, with the mesh status above them."""
        lines = [
            mesh_status_line(self.capacitance.model.report),
            f"circuit of {', '.join(self.terminals)}, potential {self.capacitance.parities}; node 0 the ground",
            f"{'element':>10} {'from':>12} {'to':>12} {'value':>14}",
        ]
        units = {"C": ("fF", 1e15), "L": ("nH", 1e9), "R": ("Ω", 1.0)}
        for e in self.elements:
            unit, factor = units[e.kind]
            if e.kind == "C" and e.value < 1e-16:
                unit, factor = "aF", 1e18
            if e.kind == "L" and e.value > 1e-6:
                unit, factor = "mH", 1e3
            lines.append(
                f"{e.name:>10} {self.node_names[e.nodes[0]]:>12} {self.node_names[e.nodes[1]]:>12} "
                f"{e.value * factor:>11.5g} {unit}"
            )
        return "\n".join(lines)


def _spice_name(name: str) -> str:
    """A SPICE node or subcircuit name: letters, digits and underscores."""
    return re.sub(r"[^A-Za-z0-9_]", "_", name)


def lumped_circuit(
    capacitance: Capacitance,
    transduction: TransductionTable | None = None,
    modes: Sequence[int] | None = None,
) -> LumpedCircuit:
    """The terminals of `capacitance` and the modes of `transduction` as a lumped circuit (module docstring).

    Parameters
    ----------
    capacitance : Capacitance
        From `piezo.capacitance`: the terminals and their capacitors.
    transduction : TransductionTable, optional
        From `piezo.transduction` on the same capacitance; default none (the capacitors alone).
    modes : sequence of int, optional
        The mode numbers to include; default every mode that couples to a terminal.

    Returns
    -------
    LumpedCircuit
        The circuit.

    Raises
    ------
    ValueError
        If `transduction` is of another capacitance, or a mode asked for is not in it or couples to no terminal.

    Warns
    -----
    SimulationWarning
        If a mode's charge goes to more terminals than one branch can join, or a capacitor is negative.
    """
    names = list(capacitance.names)
    matrix = np.asarray(capacitance.matrix, dtype=float)
    node_names = ["0", *names]
    elements: list[Element] = []
    smallest = NEGLIGIBLE_CAPACITANCE * float(np.max(np.abs(np.diag(matrix))))
    capacitors = [(i + 1, j + 1, -matrix[i, j]) for i in range(len(names)) for j in range(i + 1, len(names))]
    capacitors += [(i + 1, 0, matrix[i].sum()) for i in range(len(names))]
    for a, b, value in capacitors:
        if abs(value) < smallest:
            continue
        if value < 0:
            warn(
                f"The capacitor between {node_names[a]} and {node_names[b]} is negative ({value * 1e15:.4g} fF): "
                "the capacitance matrix is not diagonally dominant (a mesh too coarse at the electrodes?)."
            )
        elements.append(Element("C", (a, b), float(value), f"C{len(elements) + 1}"))

    if transduction is not None:
        if transduction.capacitance is not capacitance:
            raise ValueError("The transduction table is of another capacitance: compute it with this one.")
        by_mode: dict[int, list[MotionalBranch]] = {}
        for row in transduction:
            by_mode.setdefault(row.mode, []).append(row)
        wanted = list(modes) if modes is not None else list(by_mode)
        for number in wanted:
            if number not in by_mode:
                raise ValueError(f"Mode {number} is not in the transduction table; it has {sorted(by_mode)}.")
            rows = by_mode[number]
            branch = _motional_nodes(number, rows, names, explicit=modes is not None)
            if branch is None:
                continue
            row, a, b = branch
            lossy = row.motional_resistance > 0 and row.quality_factor < LOSSLESS_Q
            first = len(node_names)
            node_names += [f"m{number}_1"] + ([f"m{number}_2"] if lossy else [])
            chain = [("L", row.motional_inductance), ("C", row.motional_capacitance)]
            if lossy:
                chain.append(("R", row.motional_resistance))
            stops = [a, *range(first, len(node_names)), b]
            for (kind, value), start, end in zip(chain, stops[:-1], stops[1:]):
                elements.append(Element(kind, (start, end), float(value), f"{kind}m{number}"))
    return LumpedCircuit(names, elements, node_names, capacitance)


def _motional_nodes(
    number: int, rows: list[MotionalBranch], names: list[str], explicit: bool
) -> tuple[MotionalBranch, int, int] | None:
    """The row whose L_m, C_m, R_m make mode `number`'s branch, and the two nodes it joins (module docstring)."""
    gammas = np.array([row.charge_per_metre for row in rows])
    largest = int(np.flatnonzero(np.abs(gammas) >= SAME_CHARGE * np.max(np.abs(gammas)))[0])
    if not rows[largest].coupled or abs(gammas[largest]) == 0:
        if explicit:
            raise ValueError(f"Mode {number} couples to no terminal (another class of potential, or no charge).")
        return None
    phase = np.conj(gammas[largest]) / abs(gammas[largest])
    real = (gammas * phase).real  # the mode's own phase taken out
    scale = abs(real[largest])
    on = [i for i in range(len(rows)) if abs(real[i]) > NEGLIGIBLE_CHARGE * scale]
    terminal = names.index(rows[largest].terminal) + 1
    if len(on) == 1:
        return rows[largest], terminal, 0
    if len(on) == 2 and abs(real[on[0]] + real[on[1]]) < NEGLIGIBLE_CHARGE * scale:
        other = on[1] if on[0] == largest else on[0]
        return rows[largest], terminal, names.index(rows[other].terminal) + 1
    left = [f"{rows[i].terminal} {real[i] / scale:+.3g}" for i in on if i != largest]
    warn(
        f"Mode {number} puts charge on {len(on)} terminals (relative to {rows[largest].terminal}: "
        f"{', '.join(left)}); a branch joins two nodes, so it goes from {rows[largest].terminal} to ground and the "
        "rest is left out. A transformer per terminal would be exact."
    )
    return rows[largest], terminal, 0
