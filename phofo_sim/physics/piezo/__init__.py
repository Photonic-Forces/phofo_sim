"""Piezoelectricity: the electric potential a strain makes, and what it does.

>>> modes = mechanics.solve(model, near=5e9)
>>> piezo.potentials(modes, piezo.Electrodes({"top": ["electrode_top"]}))   # φ of each mode, its shift
>>> coupled = mechanics.solve(model, near=5e9, piezoelectric=piezo.Electrodes(...))   # u and φ together
>>> c = piezo.capacitance(model, electrodes); piezo.transduction(coupled, c)   # C0, Γ, C_m, L_m, R_m, k²
>>> piezo.admittance(model, electrodes, "top", frequencies, quality_factor=1e4).to_touchstone("y.ts")
>>> piezo.lumped_circuit(c, branches).write_spice("pads.cir")   # also .to_qucat(), .to_scqubits()
>>> piezo.shorted_and_open(model, electrodes, near=5e9).strongest().k2   # k² from f_s and f_p

Electrodes are named surfaces of the mesh, ``electrode<anything>`` (model/): outside faces, or faces inside it (a
film between two regions); each a perfect conductor: grounded, floating (one unknown potential), or driven. The
constants come from ``Material.piezoelectric``, ``.dielectric`` and ``.electro_optic`` (materials/). Mirror planes
keep working: a plane turns e into ±e, or into no symmetry at all, and the potential's parity follows
(``mode_parities``). The checks: VALIDATION.md, "Piezoelectric plate and cell". The files::

    electrostatics.py   Electrodes, PotentialSolver: φ of a strain or of electrode voltages; parities
    modes.py            potentials: each mode's φ and first-order shift (δf/f = electric / kinetic energy / 2)
    coupled.py          the coupled forms of u and φ, for mechanics.solve and bloch.solve; with driven electrodes
    circuit.py          capacitance, transduction (the motional branch of each mode), coupling_rate (g)
    admittance.py       admittance: Y(f) of a driven electrode or the matrix of several, and its Touchstone file
    lumped.py           lumped_circuit: capacitors and motional branches for SPICE, QuCAT and scqubits
    static.py           static: the displacement and potential of voltages and tractions (actuator, sensor)
    open_short.py       shorted_and_open: the modes shorted and open, paired, and k² from their frequencies
"""

from .admittance import Admittance, admittance, write_touchstone
from .circuit import Capacitance, MotionalBranch, TransductionTable, capacitance, coupling_rate, transduction
from .electrostatics import EPSILON_0, Electrodes, PotentialSolver, dielectric_constants, mode_parities
from .lumped import Element, LumpedCircuit, lumped_circuit
from .modes import electric_energy_share, potentials
from .open_short import ModePair, ShortedAndOpen, coupling_coefficient, shorted_and_open
from .static import StaticResponse, static

__all__ = [
    "Admittance",
    "admittance",
    "write_touchstone",
    "Element",
    "LumpedCircuit",
    "lumped_circuit",
    "Capacitance",
    "MotionalBranch",
    "TransductionTable",
    "capacitance",
    "coupling_rate",
    "transduction",
    "EPSILON_0",
    "Electrodes",
    "PotentialSolver",
    "dielectric_constants",
    "electric_energy_share",
    "mode_parities",
    "potentials",
    "ModePair",
    "ShortedAndOpen",
    "coupling_coefficient",
    "shorted_and_open",
    "StaticResponse",
    "static",
]
