r"""Benchmark: the LiNbO3 phononic-crystal cavity of Arrangoiz-Arriola et al. 2018, against their simulations.

A suspended beam of X-cut LiNbO3 (crystal Z along the beam), 224 nm thick in their model: blocks joined by struts,
a = 1 µm, struts 320 nm long and 240 nm wide, and one longer defect cell (1.6 µm, 500 nm wide) between ten mirror
cells on each side (PRX p. 2, Fig. 1; App. D, Fig. 7). Two Al gates beside the defect couple it to a SQUID-array
resonator of 33 fF.

Not stated, read off their figures (BENCHMARK_DATA.md): the mirror block's width (0.69 µm top face to 0.73 µm bottom
face; 0.71 here, the mid-plane), its corner fillets (about 70 nm convex, 60 nm where the strut meets the block). The
5° sidewalls are left out: the widths are mid-plane widths. Their LiNbO3 constants are not given; ours are
Kovacs's (``LithiumNiobate``).

Compared (references.toml, [arrangoiz_arriola2018]):

- **The unit cell** (`run_unit_cell`): the complete gap of the mirror cell, 6.394-6.539 GHz, read off Fig. 1(a),
  over every polarization (both parities about the film's mid-plane); with the piezoelectric coupling, vacuum
  around the beam. Ours 6.375-6.677 GHz at smoke: the lower edge within 0.3 %, the upper 2.1 % high. That edge is a
  band at Γ which neither the block's width (±20 nm), the constants (Kovacs or Warner), element order 3 nor twice the
  vacuum moves by more than 0.2 %; without the coupling there is no complete gap at all, so the electrostatics around
  the beam (theirs not stated) sets it.
- **The cavity** (`run_cavity`): a_def = 1.6 µm, six (smoke) or ten (full) mirror cells per side, clamped ends, the
  gates as perfect conductors. Two localized modes, as in Fig. 7: one with the gates' polarization (theirs 6.455 GHz,
  g/2π 2.2 MHz; ours 6.423 GHz, 3.67 MHz) and one without (6.527 GHz, 220 kHz; ours 6.443 GHz, 73 kHz). Their g
  (Arrangoiz-Arriola & Safavi-Naeini, PRA 94, 063864 (2016), App. A: the transmon node joined through C0 to a tank
  C1, L1 from the Foster synthesis of the admittance) is ours: for C1 ≫ C0 it is ½ √(ωΩ) C0 / √((C + C0) C1), and
  the series branch of the same admittance has C_m = C0² / C1. What differs is how localized the mode is: theirs
  has 0.37 of its energy in the defect (read off Fig. 7(a), whose axis the circles at the 0.3 threshold calibrate),
  ours 0.78, and g² follows that share: 17.3 MHz² per unit share at block widths of 0.69, 0.70 and 0.71 µm (shares 0.48,
  0.61, 0.78; g 2.89, 3.24, 3.67 MHz at smoke), while the frequency stays within 0.5 %. The share depends on how
  close the mode lies to its band's edge, which the block's width (read off, ±20 nm) moves. So g is compared scaled
  to their share, g √(0.37 / share): 2.53 MHz at smoke (+15 %). The rest is within the gates' unknown cross-section:
  100 nm thick, g −16 %; 100 nm thick and 0.2 µm from the defect (the device's SEM), −33 %.

References
----------
Arrangoiz-Arriola, Wollack, Pechal, Witmer, Hill and Safavi-Naeini, "Coupling a superconducting quantum circuit to a
phononic crystal defect cavity", Phys. Rev. X 8, 031007 (2018), doi 10.1103/PhysRevX.8.031007.

Examples
--------
>>> from phofo_sim.benchmarks import arrangoiz_arriola2018
>>> print(arrangoiz_arriola2018.run_unit_cell("smoke").table())
"""

from __future__ import annotations

import time
from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np

from . import BenchmarkReport, Comparison, references

if TYPE_CHECKING:
    from ..materials import Material
    from ..model import Structure

PERIOD = 1.0  # µm
THICKNESS = 0.224  # µm, their model's film
STRUT = (0.320, 0.240)  # µm, length along the beam and width
BLOCK_WIDTH = 0.71  # µm, read off Fig. 1(b): 0.69 top face, 0.73 bottom face
FILLETS = (0.070, 0.060)  # µm, block corners and strut corners, read off Fig. 1(b)
WINDOW = (5.4e9, 8.1e9)

LEVELS = {
    #          mesh preset, element order, steps from Γ to X, vacuum beyond the beam (µm)
    "smoke": dict(preset="smoke", order=2, steps=10, vacuum=0.6),
    "full": dict(preset="fine", order=3, steps=24, vacuum=1.0),
}


def material() -> Material:
    """X-cut LiNbO3 with crystal Z along the beam (x) and crystal X normal to the film (z)."""
    from ..materials import LithiumNiobate, crystal_z_at

    return LithiumNiobate(crystal_z_at(0.0), electro_optic=False, photoelastic=False)


def cell_design(length: float, block: float, width: float, fillets: tuple[float, float] = FILLETS):
    """One cell as a `geom.chain.ChainCell`: a block `block` long and `width` wide on half a strut on each side, the
    cell `length` long (µm)."""
    from ..geom import chain

    return chain.ChainCell(length, (block, width), STRUT[1], fillets)


def cell_outline(length: float, block: float, width: float, fillets: tuple[float, float] = FILLETS):
    """The outline of one cell, centred on the origin: a block `block` long and `width` wide, with half a strut on
    each side reaching the cell's ends at ±`length`/2 (µm). Not used here: tests/test_chain.py checks it against
    the outline drawn by hand."""
    return cell_design(length, block, width, fillets).outline()


def unit_cell(lithium_niobate: Material | None = None, block_width: float = BLOCK_WIDTH, vacuum: float = 0.6):
    """The mirror cell with vacuum around it: the half above the mid-plane (sym_z), periodic along x
    (`geom.chain.unit_cell`).

    Regions ``ln`` and ``vacuum``; ``outer`` (grounded) `vacuum` µm beyond the beam's sides and top face.
    """
    from ..geom import chain

    return chain.unit_cell(
        cell_design(PERIOD, PERIOD - STRUT[0], block_width),
        [("ln", -THICKNESS / 2, THICKNESS / 2)],
        {"ln": lithium_niobate or material()},
        {"mechanics": 6.5e9},
        vacuum=vacuum,
        mirrors=("z",),
        vacuum_maxh=0.25,
        features=(),
        name="Arrangoiz-Arriola 2018 mirror cell",
    )


DEFECT = (1.6, 0.5)  # µm, the defect cell's length (strut centre to strut centre) and its block's width
GATE = dict(base=0.51, tip=1.57, gap=0.15, domain=2.1)  # µm, read off Fig. 7(b): trapezoids from the domain's edge
RESONATOR_CAPACITANCE = 33e-15  # F, C_r (p. 3)
CAVITY_LEVELS = {
    #          mesh preset, element order, mirror cells per side, vacuum above the film (µm)
    "smoke": dict(preset="smoke", order=2, cells=6, vacuum=0.6),
    "full": dict(preset="medium", order=2, cells=10, vacuum=1.0),
}


def cavity(
    cells: int = 10,
    defect: tuple[float, float] = DEFECT,
    lithium_niobate: Material | None = None,
    block_width: float = BLOCK_WIDTH,
    vacuum: float = 0.6,
    gate_thickness: float = THICKNESS,
    gate_gap: float = GATE["gap"],
) -> Structure:
    """The defect cavity between `cells` mirror cells on each side, with its two gates, in vacuum: the half above
    the film's mid-plane (sym_z).

    The beam runs along x, clamped where it meets the box's ends (``outer``). The gates are perfect conductors, holes
    in the vacuum whose faces are the electrodes (``electrode_left`` at -y, ``electrode_right`` at +y): trapezoidal
    prisms from the box's sides (y = ±2.1 µm) to `gate_gap` from the defect block's side (0.15 µm in their model,
    about 0.2 µm in the device), 0.51 µm wide at the box and 1.57 µm at the tip (Fig. 7(b)), `gate_thickness` thick
    (µm; not stated: the film's by default) and centred on the film's mid-plane.
    """
    from netgen.occ import Box, Glue, Pnt

    from ..geom import chain
    from ..geom import primitives as P
    from ..materials import Vacuum
    from ..model import Structure

    top, side = THICKNESS / 2, GATE["domain"]
    length, width = defect
    mirror = cell_design(PERIOD, PERIOD - STRUT[0], block_width)
    outline = chain.row_outline([mirror] * cells + [cell_design(length, length - STRUT[0], width)] + [mirror] * cells)
    beam = P.extrude(outline.face(), 0.0, top).mat("ln")
    end = length / 2 + PERIOD * cells
    gates = []
    for sign in (-1, 1):
        near = width / 2 + gate_gap
        corners = [
            (-GATE["tip"] / 2, near),
            (GATE["tip"] / 2, near),
            (GATE["base"] / 2, side),
            (-GATE["base"] / 2, side),
        ]
        corners = [(x, sign * y) for x, y in corners]
        gate = P.extrude(P.polygon(corners).face(), 0.0, gate_thickness / 2)
        P.name_electrodes(gate, "electrode_left" if sign < 0 else "electrode_right")  # kept through the cut below
        gates.append(gate)
    box = Box(Pnt(-end, -side, 0.0), Pnt(end, side, top + vacuum))
    air = (box - beam - gates[0] - gates[1]).mat("vacuum")
    air.maxh = 0.3
    shape = Glue([beam, air])
    P.name_outside_faces(shape, mirrors=("z",), outer={"x": (-end, end), "y": (-side, side), "z": top + vacuum})
    return Structure(
        shape,
        {"ln": lithium_niobate or material(), "vacuum": Vacuum()},
        mirrors=("z",),
        nominal={"mechanics": 6.5e9},
        name=f"Arrangoiz-Arriola 2018 cavity, {cells} cells per side",
    )


@dataclass(frozen=True)
class CavityMode:
    """One mode of the cavity with the gates grounded (`run_cavity`).

    Parameters
    ----------
    frequency : float
        Hz.
    share : float
        Its share of ρ ``|u|²`` in the defect cell (Fig. 7(a)'s measure).
    g : float
        g/2π to the 33 fF resonator, Hz.
    motional_capacitance, capacitance : float
        C_m and C0 of its motional branch across the left gate, F.
    """

    frequency: float
    share: float
    g: float
    motional_capacitance: float
    capacitance: float


LOCALIZED = 0.3  # the least share in the defect of a localized mode: the threshold of Fig. 7(a)'s circles


def run_cavity(level: str = "smoke", backend: str = "auto", cells: int | None = None, **geometry) -> BenchmarkReport:
    """The localized modes of the defect cavity of Fig. 7 (a_def = 1.6 µm) and their g to the 33 fF resonator.

    Modes with the gates grounded (coupled u and φ) in 6.25-6.65 GHz; each one's share of the kinetic energy in the
    defect cell (Fig. 7(a)'s measure, above `LOCALIZED`); its motional branch across the left gate with the right one
    grounded, and g = ½ Ω √(C_m / (C_r + C_m)) with C_r = 33 fF. Compared: the localized mode with the largest g,
    its g scaled to mode 2's share in the defect (g² follows the share; module docstring), g √(share_2 / share),
    against mode 2's 2.2 MHz (Fig. 7(b)), and its frequency against 6.455 GHz (Fig. 7(a)); its g unscaled and its
    share in the notes. `geometry` goes to `cavity`. Raises a RuntimeError, with the modes found and their shares, if
    none is localized.
    """
    from ..physics import mechanics, piezo
    from ..solve.eigen.modes import box_share

    settings = CAVITY_LEVELS[level]
    reference = references("arrangoiz_arriola2018")
    geometry.setdefault("vacuum", settings["vacuum"])
    structure = cavity(cells or settings["cells"], **geometry)
    model = structure.mesh(settings["preset"], quiet=True)
    gates = piezo.Electrodes({"left": ["electrode_left"], "right": ["electrode_right"]}, connection="grounded")
    started = time.perf_counter()
    modes = mechanics.solve(
        model, near=6.45e9, n_modes=24, order=settings["order"], piezoelectric=gates, backend=backend, quiet=True
    )
    terminals = piezo.capacitance(model, gates, order=settings["order"], backend=backend)
    table = piezo.transduction(modes, terminals)
    seconds = time.perf_counter() - started
    half = DEFECT[0] / 2
    found = [
        CavityMode(
            mode.frequency.real,
            box_share(model, mode, (-half, None, None), (half, None, None)),
            table.coupling(row, RESONATOR_CAPACITANCE) / (2 * np.pi),
            row["motional_capacitance"],
            row["capacitance"],
        )
        for mode, row in zip(modes, [r for r in table if r["terminal"] == "left"])
    ]
    localized = [m for m in found if m.share > LOCALIZED]
    if not localized:
        shares = "; ".join(f"{m.frequency / 1e9:.4f} GHz {m.share:.2f}" for m in found)
        raise RuntimeError(f"No mode localized in the defect (share > {LOCALIZED}): {shares}\n" + modes.table())
    best = max(localized, key=lambda m: m.g)
    scaled = best.g * np.sqrt(reference["share_mode2"] / best.share)
    report = BenchmarkReport("arrangoiz_arriola2018_cavity", level)
    tol = reference[level]
    report.comparisons = [
        Comparison("localized mode, largest g, at their share: g √(share_2 / share) / 2π (Hz)", scaled,
                   reference["g_mode2_MHz"] * 1e6, tol["g_rel_tol"], "Fig. 7(b); share_2 read off Fig. 7(a)"),
        Comparison("its frequency (Hz)", best.frequency, reference["f_mode2_GHz"] * 1e9, tol["f_rel_tol"],
                   "Fig. 7(a)"),
    ]  # fmt: skip
    report.notes = {
        "mesh": model.report.status_line(),
        "its g/2π unscaled (MHz)": round(best.g / 1e6, 3),
        "its share in the defect (theirs, mode 2)": f"{best.share:.2f} ({reference['share_mode2']})",
        "modes (GHz, defect share, g/2π MHz)": "; ".join(
            f"{m.frequency / 1e9:.4f} {m.share:.2f} {m.g / 1e6:.3f}" for m in found
        ),
        "C0 left gate (fF)": round(best.capacitance * 1e15, 3),
        "seconds": round(seconds, 1),
    }
    report.results = {"modes": modes, "transduction": table}
    return report


def run_unit_cell(
    level: str = "smoke",
    backend: str = "auto",
    coupled: bool = True,
    lithium_niobate: Material | None = None,
    block_width: float = BLOCK_WIDTH,
) -> BenchmarkReport:
    """The mirror cell's bands from Γ to X, and its complete gap against Fig. 1(a).

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        `LEVELS`; also the tolerance.
    backend : str, default "auto"
        The direct solver.
    coupled : bool, default True
        With the piezoelectric coupling (u and φ, vacuum grounded far away), else the mechanics alone.
    lithium_niobate : Material, optional
        Default `material()`.
    block_width : float, default BLOCK_WIDTH
        The mirror block's width in µm.

    Returns
    -------
    BenchmarkReport
        The complete gap's edges; the `Bands` under ``results["bands"]``.
    """
    from ..physics import piezo
    from ..solve.eigen import bloch

    settings = LEVELS[level]
    reference = references("arrangoiz_arriola2018")
    tolerance = reference[level]["gap_rel_tol"]
    model = unit_cell(lithium_niobate, block_width, vacuum=settings["vacuum"]).mesh(settings["preset"], quiet=True)
    started = time.perf_counter()
    bands = bloch.solve(
        model,
        k=bloch.path("Γ", "X", n=settings["steps"]),
        physics="mechanics",
        window=WINDOW,
        order=settings["order"],
        piezoelectric=piezo.Electrodes() if coupled else False,
        backend=backend,
        quiet=True,
    )
    seconds = time.perf_counter() - started
    low, high = reference["complete_gap_GHz"]
    gap = bands.full_gap((low + high) / 2 * 1e9)
    source = "Arrangoiz-Arriola 2018, Fig. 1(a), read off"
    report = BenchmarkReport("arrangoiz_arriola2018_unit_cell", level)
    report.comparisons = [
        Comparison("complete gap, lower edge (Hz)", gap[0], low * 1e9, tolerance, source),
        Comparison("complete gap, upper edge (Hz)", gap[1], high * 1e9, tolerance, source),
    ]
    second = bands.full_gap(float(np.mean(reference["second_gap_GHz"])) * 1e9)
    at = {label: np.sort(np.real(bands.frequencies(label)[[0, -1]]), axis=1) for label in bands.labels}
    report.notes = {
        "mesh": model.report.status_line(),
        "coupled": coupled,
        "second gap (reported only)": f"{second[0] / 1e9:.3f}-{second[1] / 1e9:.3f} GHz; theirs "
        f"{reference['second_gap_GHz'][0]}-{reference['second_gap_GHz'][1]} GHz",
        "bands at Γ (GHz)": str(np.round(np.sort(np.concatenate([a[0] for a in at.values()])) / 1e9, 3).tolist()),
        "bands at X (GHz)": str(np.round(np.sort(np.concatenate([a[1] for a in at.values()])) / 1e9, 3).tolist()),
        "seconds": round(seconds, 1),
    }
    report.results = {"bands": bands}
    return report
