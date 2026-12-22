r"""Electrodes as a circuit: their capacitance matrix, and each mechanical mode as a motional branch.

>>> pads = piezo.Electrodes({"left": ["electrode_left"], "right": ["electrode_right"]})
>>> c = piezo.capacitance(model, pads, parities={"y": "odd"})   # the Maxwell capacitance matrix, F
>>> branches = piezo.transduction(modes, c)                       # Γ, C_m, L_m, R_m, k² per mode and electrode
>>> g = branches.coupling(row=0, total_capacitance=70e-15)        # rad/s, to a resonator or qubit node

**Capacitance.** Each terminal (an electrode that is not floating) at 1 V with the others grounded gives a potential
φ_i (V per V); the matrix is C_ij = ε₀ ∫ ∇φ_i · ε_r ∇φ_j dV, with ε_r of the clamped crystal: the capacitance with
the mechanics held still, C0 of the circuit.

**Transduction.** The charge a mode's strain puts on terminal i, with every terminal grounded, is by reciprocity

.. math::

    Q_i = -\int (e : S(u)) \cdot \nabla\varphi_i \, dV

(Green's identity on ∫ ∇φ_i · D dV: the part ε∇φ_u of D drops out because the mode's own potential is zero on the
terminals and φ_i solves Laplace's equation). Per unit amplitude x of the point that moves most (as g0 and the
effective mass count it), Γ_i = Q_i / x in C/m. With the modal stiffness k = m_eff Ω² and mass m_eff, the mode is a
series branch across terminal i (Butterworth–Van Dyke):

.. math::

    C_m = 2^{n_\mathrm{odd}} \Gamma^2 / k, \qquad L_m = m_\mathrm{eff} / (2^{n_\mathrm{odd}} \Gamma^2),
    \qquad R_m = \sqrt{L_m / C_m} \, / \, Q_m, \qquad k^2_\mathrm{eff} = C_m / (C_0 + C_m),

with C0 = C_ii and n_odd the number of odd planes (below). Coupled to a node of total capacitance C_Σ (C0 included)
at frequency ω_r,

.. math::

    g = \tfrac{1}{2} \sqrt{\omega_r \Omega} \sqrt{C_m / (C_\Sigma + C_m)} \approx (\Omega / 2) \sqrt{C_m / C_\Sigma}:

lossless, one mode, near resonance, C_m ≪ C_Σ (Arrangoiz-Arriola & Safavi-Naeini, PRA 94, 063864 (2016); Hu et
al., arXiv:2509.07900, eq. 3). Beyond that, put the whole admittance into a circuit model (``piezo.admittance``).

The modes should be those with the terminals grounded (the series resonance): a coupled solve with
``Electrodes(connection="grounded")``, or, for a weak crystal (GaAs, GaP), the uncoupled modes.

**Mirror planes and the volt of the circuit.** Each potential is solved in one class (`parities`), and the matrix and
the charges are those of the full structure: a terminal is the electrode with its images across the even planes.
Across an odd plane its image is another electrode at the opposite voltage. Every value here is *per terminal volt*:
the terminal at +1 V with its images across the odd planes at -1 V, the charge that on the terminal. That is C_ii,
the current of ``piezo.admittance`` and the node voltage of ``piezo.lumped_circuit``. A mode's charge on the terminal
is Γx and on its odd images ∓Γx, so at +V and -V on them its force is 2^n_odd Γ V: hence the 2^n_odd in C_m and L_m
(k² is then the same in every volt). The pair of a terminal and its image across one odd plane is one port with
2 V across it: its capacitances (C0 and C_m alike) are half these (`Capacitance.port_capacitance`,
`Capacitance.port_factor`). A mode couples to a terminal only if its potential has the same parities
(`mode_parities`); otherwise its row has Γ = 0.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
from typing import TYPE_CHECKING, Any

import numpy as np

from ...messages import ShowsTable, mesh_status_line
from ..problem import pml_set
from .electrostatics import (
    CAPACITANCE_UNITS,
    CHARGE_UNITS,
    EPSILON_0,
    PER_MICROMETRE,
    Electrodes,
    PotentialSolver,
    dielectric_overlap,
    mode_parities,
    odd_planes,
    parse_parities,
    piezoelectric_regions,
    strain_source,
    terminal_images,
)

if TYPE_CHECKING:
    from collections.abc import Iterator, Mapping

    from ngsolve import GridFunction
    from numpy.typing import NDArray

    from ...model import Model
    from ...results.modes import ModeSet


@dataclass
class Capacitance(ShowsTable):
    """The capacitance matrix of the terminals of a model, and the potential of each at 1 V.

    Parameters
    ----------
    names : list of str
        The terminals, in the order of the matrix.
    matrix : ndarray of float, shape (n, n)
        The Maxwell capacitance matrix in F, of the full structure, per terminal volt (module docstring).
    potentials : dict of str to ngsolve.GridFunction
        φ_i in V per V: terminal i at 1 V, the others grounded.
    parities : dict of str to str
        The class of the potentials on the mirror planes.
    electrodes : Electrodes
        The electrodes.
    model : Model
        The model.
    """

    names: list[str]
    matrix: NDArray[np.floating]
    potentials: dict[str, GridFunction]
    parities: dict[str, str]
    electrodes: Electrodes
    model: Model = field(repr=False)

    @property
    def port_factor(self) -> float:
        """From a capacitance per terminal volt (C_ii, C_m of `transduction`) to that of the port across the odd planes.

        With no odd plane the port is the terminal against the ground: 1. With n odd planes the port is the terminal's
        copies at +V (2^(n-1) of them) against those at -V, 2 V across it: 2^(n-1) / 2 = 2^(n-2), so 1/2 for one odd
        plane (a differential pair, an IDT cut along its axis of symmetry).
        """
        odd = odd_planes(self.parities)
        return 1.0 if odd == 0 else 2.0 ** (odd - 2)

    def port_capacitance(self, name: str | None = None) -> float:
        """C0 of the port of a terminal (`port_factor`): C_ii / 2 for a terminal cut by one odd plane.

        Parameters
        ----------
        name : str, optional
            The terminal; default the first.

        Returns
        -------
        float
            F.
        """
        i = self.names.index(name) if name is not None else 0
        return self.port_factor * float(self.matrix[i, i])

    def table(self) -> str:
        """The matrix in fF, with the mesh status above it."""
        width = max(8, *(len(n) for n in self.names))
        lines = [mesh_status_line(self.model.report), "capacitance matrix (fF), potentials " + str(self.parities)]
        lines.append(" " * width + "".join(f"{n:>{width + 2}}" for n in self.names))
        for name, row in zip(self.names, self.matrix):
            lines.append(f"{name:<{width}}" + "".join(f"{v * 1e15:>{width + 2}.4g}" for v in row))
        return "\n".join(lines)


def capacitance(
    model: Model,
    electrodes: Electrodes,
    parities: Mapping[str, str] | None = None,
    order: int | None = None,
    backend: str = "auto",
) -> Capacitance:
    """The capacitance matrix of the terminals (the electrodes that are not floating), mechanics clamped.

    Parameters
    ----------
    model : Model
        The model.
    electrodes : Electrodes
        The electrodes; the floating ones stay floating.
    parities : dict of str to str, optional
        The parity of the potentials on each mirror plane (``"even"``/``"odd"``); default even on all.
    order : int, optional
        Element order; default the mesh settings'.
    backend : str, default "auto"
        The direct solver.

    Returns
    -------
    Capacitance
        The matrix and the potentials.

    Raises
    ------
    ValueError
        If the electrodes have no terminal.
    """
    names = electrodes.terminals
    if not names:
        raise ValueError("The electrodes have no terminal: every one is floating.")
    parities = parse_parities(model, parities)
    with PotentialSolver(model, electrodes, parities, driven=names, order=order, backend=backend) as solver:
        potentials = {name: solver.solve(voltages={name: 1.0}) for name in names}
        eps = solver.dielectric
    images = terminal_images(model, parities)  # the terminal's copies at its own voltage
    matrix = np.zeros((len(names), len(names)))
    for i, a in enumerate(names):
        for j, b in enumerate(names[i:], start=i):
            overlap = float(np.real(dielectric_overlap(model, eps, potentials[a], potentials[b])))
            matrix[i, j] = matrix[j, i] = images * CAPACITANCE_UNITS * overlap
    return Capacitance(names, matrix, potentials, parities, electrodes, model)


@dataclass
class MotionalBranch:
    """One mode as a motional branch across one terminal (module docstring), per terminal volt.

    A row of `TransductionTable`; ``row["k2"]`` reads a field as ``row.k2`` does.

    Parameters
    ----------
    mode : int
        The mode's number.
    terminal : str
        The terminal.
    frequency : complex
        Hz.
    quality_factor : float
        The mode's Q.
    coupled : bool
        Whether the mode's class matches the terminal's potential.
    charge_per_metre : complex
        Γ in C/m, the charge on the terminal per unit amplitude of the point that moves most; its phase is the mode's.
    effective_mass : float
        kg, for that point.
    stiffness : float
        N/m, m_eff Ω².
    capacitance : float
        C0 = C_ii in F.
    motional_capacitance : float
        C_m in F.
    motional_inductance : float
        L_m in H (inf without coupling).
    motional_resistance : float
        R_m in Ω: 0 for a mode without loss (an infinite or a negative Q, the round-off of a lossless solve), inf
        without coupling.
    k2 : float
        C_m / (C0 + C_m).
    """

    mode: int
    terminal: str
    frequency: complex
    quality_factor: float
    coupled: bool
    charge_per_metre: complex
    effective_mass: float
    stiffness: float
    capacitance: float
    motional_capacitance: float
    motional_inductance: float
    motional_resistance: float
    k2: float

    def __getitem__(self, key: str) -> Any:
        return getattr(self, key)

    def keys(self) -> list[str]:
        """The field names, as a dict's keys (``dict(row)`` works)."""
        return list(asdict(self))


class TransductionTable(ShowsTable):
    """One row per mechanical mode and terminal: the mode as a motional branch across the terminal (`MotionalBranch`).

    Parameters
    ----------
    rows : list of MotionalBranch
        The rows.
    capacitance : Capacitance
        The terminals.
    """

    def __init__(self, rows: list[MotionalBranch], capacitance: Capacitance) -> None:
        self.rows, self.capacitance = rows, capacitance

    def __len__(self) -> int:
        return len(self.rows)

    def __getitem__(self, index: int) -> MotionalBranch:
        return self.rows[index]

    def __iter__(self) -> Iterator[MotionalBranch]:
        return iter(self.rows)

    def coupling(
        self,
        row: int | MotionalBranch,
        total_capacitance: float,
        resonator_frequency: float | None = None,
        port: bool = False,
    ) -> float:
        """g (rad/s) of a row's mode to a resonator or qubit node of total capacitance C_Σ (module docstring).

        Parameters
        ----------
        row : int or MotionalBranch
            A row of this table, or its index.
        total_capacitance : float
            C_Σ in F: the node's whole capacitance, C0 of the terminal included, per terminal volt; with `port`,
            that of the port across the odd planes (a qubit's capacitance plus `Capacitance.port_capacitance`).
        resonator_frequency : float, optional
            The node's frequency in Hz; default the mode's.
        port : bool, default False
            `total_capacitance` is the port's: C_m is taken per port volt too (`Capacitance.port_factor`).

        Returns
        -------
        float
            g in rad/s (g / 2π in Hz).
        """
        row = row if isinstance(row, MotionalBranch) else self.rows[int(row)]
        c_m = row.motional_capacitance * (self.capacitance.port_factor if port else 1.0)
        return coupling_rate(c_m, total_capacitance, row.frequency.real, resonator_frequency)

    def table(self) -> str:
        """The rows, with the mesh status above them."""
        lines = [
            mesh_status_line(self.capacitance.model.report),
            f"{'mode':>4} {'terminal':>10} {'f (GHz)':>10} {'Γ (nC/m)':>10} {'C0 (fF)':>9} {'C_m (aF)':>10} "
            f"{'L_m (H)':>10} {'R_m (Ω)':>10} {'k² (%)':>8}",
        ]
        for r in self.rows:
            lines.append(
                f"{r.mode:>4} {r.terminal:>10} {r.frequency.real / 1e9:>10.5f} "
                f"{abs(r.charge_per_metre) * 1e9:>10.4g} {r.capacitance * 1e15:>9.4g} "
                f"{r.motional_capacitance * 1e18:>10.4g} {r.motional_inductance:>10.4g} "
                f"{r.motional_resistance:>10.4g} {100 * r.k2:>8.4g}"
            )
        return "\n".join(lines)


def transduction(modes: ModeSet, capacitance: Capacitance) -> TransductionTable:
    """Each mechanical mode as a motional branch across each terminal, per terminal volt (module docstring).

    Parameters
    ----------
    modes : ModeSet
        Mechanical modes of the model of `capacitance`, solved with its terminals grounded.
    capacitance : Capacitance
        The terminals, from `capacitance`.

    Returns
    -------
    TransductionTable
        One row per mode and terminal.

    Raises
    ------
    ValueError
        If the modes are not mechanical modes of the capacitance's model.
    """
    from ..optomechanics.g0 import effective_mass, largest_displacement

    model = capacitance.model
    if modes.physics != "mechanics" or modes.model is not model:
        raise ValueError("transduction takes mechanical modes of the model the capacitance was computed on.")
    images = 2 ** odd_planes(capacitance.parities)  # the force of +V on the terminal and ∓V on its odd images
    rows = []
    for mode in modes:
        coupled = mode_parities(model, mode.symmetry) == capacitance.parities
        mass, _ = effective_mass(model, mode)
        stiffness = mass * (2 * np.pi * mode.frequency.real) ** 2
        largest = largest_displacement(model.mesh, mode.field) * 1e-6  # m
        for i, name in enumerate(capacitance.names):
            gamma = (_strain_charge(capacitance, mode, name) if coupled else 0j) / largest
            c0 = float(capacitance.matrix[i, i])
            if abs(gamma) > 0:
                c_m = images * abs(gamma) ** 2 / stiffness
                l_m = mass / (images * abs(gamma) ** 2)
                lossy = np.isfinite(mode.Q) and mode.Q > 0
                r_m = np.sqrt(l_m / c_m) / mode.Q if lossy else 0.0
            else:
                c_m, l_m, r_m = 0.0, np.inf, np.inf
            rows.append(
                MotionalBranch(
                    mode=mode.number,
                    terminal=name,
                    frequency=mode.frequency,
                    quality_factor=mode.Q,
                    coupled=coupled,
                    charge_per_metre=complex(gamma),
                    effective_mass=mass,
                    stiffness=stiffness,
                    capacitance=c0,
                    motional_capacitance=c_m,
                    motional_inductance=l_m,
                    motional_resistance=r_m,
                    k2=c_m / (c0 + c_m),
                )
            )
    return TransductionTable(rows, capacitance)


def _strain_charge(capacitance: Capacitance, mode, name: str) -> complex:
    """Q_i = -N ∫ (e : S(u)) · ∇φ_i dV of a mode on terminal `name` (module docstring), in C; N = `terminal_images`."""
    from ...solve.eigen.modes import integrate

    model = capacitance.model
    regions = piezoelectric_regions(model)
    if not regions:
        return 0j
    phi = capacitance.potentials[name]
    integrand = strain_source(model, mode.field.components, phi)  # e divided by ε₀ 10⁶: multiplied back below
    with pml_set(model.mesh, None):
        value = complex(
            integrate(
                integrand,
                model.mesh,
                order=2 * phi.space.globalorder + 2,  # the forms' quadrature: u and φ of the same order
                definedon=model.mesh.Materials("|".join(regions)),
            )
        )
    return -terminal_images(model, capacitance.parities) * value * EPSILON_0 * PER_MICROMETRE * CHARGE_UNITS


def coupling_rate(
    motional_capacitance: float,
    total_capacitance: float,
    mechanical_frequency: float,
    resonator_frequency: float | None = None,
) -> float:
    """g = ½ √(ω_r Ω) √(C_m / (C_Σ + C_m)) of a motional branch on a node (module docstring), in rad/s.

    Parameters
    ----------
    motional_capacitance : float
        C_m in F.
    total_capacitance : float
        C_Σ in F, the node's whole capacitance, in the same volt as C_m.
    mechanical_frequency : float
        Ω / 2π in Hz.
    resonator_frequency : float, optional
        ω_r / 2π in Hz; default the mechanical frequency.

    Returns
    -------
    float
        g in rad/s.
    """
    omega = 2 * np.pi * mechanical_frequency
    omega_r = omega if resonator_frequency is None else 2 * np.pi * resonator_frequency
    return float(
        0.5 * np.sqrt(omega_r * omega) * np.sqrt(motional_capacitance / (total_capacitance + motional_capacitance))
    )
