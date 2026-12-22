r"""Benchmark: the LN-on-SOI piezo-optomechanical transducer design of Chiappina et al. 2023, against their simulations.

A pure design paper (simulated; nothing measured). A two-finger -z-cut LiNbO3 "piezo box" (100 nm LN on a 220 nm Si
box, 80 nm Nb fingers) held by two phononic-shield chains (Si + Nb, which also carry the bus lines), joined end-on to
a 1D Si optomechanical crystal (OMC) nanobeam whose inner section is a phonon waveguide.

Coordinates as the paper's Figs. 2 and 6: x along the OMC beam and the IDT period, y along the fingers and the shield
chains, z up; z = 0 at the bottom of the Si device layer.

Compared (references.toml, [chiappina2023]):

- **OMC unit cells** (`run_unit_cells`), Si only, 220 nm: the mirror cell (a, w, h_x, h_y) = (436, 529, 181, 334) nm
  and the waveguide cell (436, 529, 295, 205) nm (Fig. 4 caption; h_x the full hole axis along the beam). The
  breathing-symmetry mechanical gap (u symmetric about y = 0 and z = 0) from Γ to X, and the optical gap at X of the
  y-symmetric TE-like class (PEC on y = 0, PMC on z = 0), against Fig. 4(b, c). The waveguide cell's optical gap is
  also the same as Mirhosseini et al. 2020's modified cell (ED Fig. 3c, 179.9-237.9 THz), reported beside it.
- **Phononic-shield cell** (`run_shield_cell`): (a, b_x, b_y, t_y) = (445, 225, 265, 70) nm, Si 220 nm under 80 nm
  Nb with the same outline (Fig. 2 caption); its complete gap over every polarization, 4.45-5.55 GHz (Fig. 2d).
- **Piezo box with its shield chains** (`run_piezo_box`): (p, w_p, e) = (795, 478, 102) nm, N = 2 (Fig. 3
  caption), five shield cells on each side of the box on each chain, the chains clamped at their far ends. The
  coupled (u, φ) modes with the IDT shorted, the motional branch of each across the IDT, and
  g = ½ Ω √(C_m / (C_q + C_IDT)) with C_q = 70 fF, against the mode of interest of Fig. 3(a): 5.114 GHz,
  g_pe/2π = 9.02 MHz. The convention of the paper's Eq. 1 is settled below and checked on the model. Two cuts:
  ``half="x"`` (the plane between the fingers, the LN's crystal x along x) and ``half="y"`` (the plane across the
  fingers, the crystal turned 90°); they differ by the LN's in-plane turn, which the paper finds changes g_pe by
  less than 5 %.
- **The whole transducer** (`run_transducer`, a simulation computer's run): the box at p = 820 nm with the 27-hole
  OMC of Fig. 4(a) on its -x face (hole spacings and sizes read off Fig. 4(a)), against the red mode of Fig. 6(c),
  5.151 GHz and g_om/2π = 827 kHz, and against √Σ g² over the hybrid modes, 8.53 MHz for g_pe and 1003 kHz for
  g_om (their six modes; `root_sum_square`). The red mode's own g_pe (theirs 2.77 MHz) is reported, not compared:
  how a hybrid shares the box's g_pe follows the detuning of the box from the OMC, and that is finer than the box's
  frequency is known. How the box's modes and the OMC's mix in ours, and the box's frequency against p:
  VALIDATION.md. ``"smoke"`` only meshes it. The light (air and an optical PML) is about the OMC only
  (`transducer`), centred on its defect's centre, hole 13 (`OMC_CENTRE`); the optical mode is the OMC's confined
  fundamental one in 180-210 THz, as ``geom.nanobeam.cavity``'s selectors pick it, an error if there is none. The
  OMC alone (``nanobeam.cavity`` of `omc_design`, modelled whole) is 3 % below their 194 THz (p. 22919), as the
  read-off spacings of Fig. 4(a) account for (VALIDATION.md).

Not compared: the OMC alone (Fig. 5a, 5.156 GHz, g_om 854 kHz) and the defect cells of Fig. 5(c).

Read off figures (nothing here is printed in the paper):

- the band edges of Figs. 2(d) and 4(b, c): ±0.02-0.03 GHz and ±1 THz;
- the Fig. 3(a) mode, 5.114 GHz and 9.02 MHz (vector plot, ±0.001 GHz, ±0.02 MHz; the text says 9.01 MHz);
- the IDT finger width (265 nm, two thirds of p/2) and its place (centres at ±p/4), ±15 nm, Fig. 2(b);
- the shield's fillets: block corners 30 nm, the tether roots 50 nm, Fig. 2(c), ±15 nm. The complete gap's lower
  edge is a flat band of the blocks on their tethers and moves by about 0.02 GHz per nm of the root fillet;
- the neck from the box to the first block: half a tether (110 nm) here, 80-140 nm in Fig. 2(b) and 6(d).

Guessed (not stated in the paper): Si's stiffness and orientation, (C11, C12, C44) = (166, 64, 80) GPa with [100]
along x (Chan 2012, the paper's ref. 28, whose OMC this one follows); LN's constants (only d15 = 69 pC/N is printed,
from Weis & Gaylord 1985; Kovacs's set here has the same d15) and its in-plane orientation (crystal x along x here,
which keeps x = 0 a mirror of the device; the paper finds g_pe within 5 % over a full in-plane rotation); Nb as an
isotropic solid (``electrode_metal("Nb")``, E = 105 GPa, ν = 0.40, ρ = 8570 kg/m³); the LN's sloped sidewalls of
Fig. 2(b) are left vertical; the electrodes shorted during the eigen-solve (the series resonance); vacuum around
the device, its outer boundary insulating (the qubit floats).

The convention of g_pe (Eq. 1)
------------------------------
Chiappina's Eq. 1 is g_pe = ω_m / (4 √(2 U_m U_q)) ∫_LN D_m · E_q dV with U_q = ½ (C_q + C_IDT) V0², the energy of
the qubit's node at the peak voltage V0 (its whole energy). Quantizing the interaction energy H = ∫ (e : S) · E dV
of a mode's strain S and the field E of a voltage V across the IDT: with V_zpf = √(ħω_q / (2 C_Σ)) and the zero-point
strain S_zpf = S √(ħΩ / (4 U_m)) of a mode of strain S and whole energy U_m (its peak kinetic energy; a classical
oscillation of amplitude x_zpf holds ħΩ/4), and V_zpf / V0 = √(ħω_q / (4 U_q)),

.. math::

    \hbar g = \int (e : S_\mathrm{zpf}) \cdot E_\mathrm{zpf} \, dV
    \quad\Rightarrow\quad
    g = \frac{\sqrt{\omega_q \Omega}}{4 \sqrt{U_m U_q}} \int (e : S) \cdot E_q \, dV,

and with Γ = ∫ (e : S) · ∇φ_q dV per unit amplitude (the charge on the shorted IDT), U_m = ½ k x², U_q = ½ C_Σ V0²,
this is g = ½ Ω √(C_m / C_Σ) with C_m = Γ² / k: phofo_sim's form (physics/piezo/circuit.py). So Eq. 1 with its
√2 is right only if U_m is half the mode's whole energy: the cycle-averaged kinetic (or strain) energy, as
finite-element software commonly reports for an eigenmode. With U_m the whole (peak) energy Eq. 1 gives g / √2.
`run_piezo_box` computes ∫ (e:S)·E, U_m and U_q on the model and checks the identity numerically, and compares both
readings with 9.02 MHz: g (U_m cycle-averaged, the self-consistent reading) and g / √2 (U_m peak).

D_m: e : S over the LN is the D of the shorted mode where it matters. Its full D = e:S + ε E_m adds ∫_LN ε E_m · E_q,
which integrated over all space vanishes (E_m's potential is zero on the electrodes); over the LN alone it does not,
and the run reports that variant too.

References
----------
Chiappina, Banker, Meesala, Lake, Wood and Painter, "Design of an ultra-low mode volume piezo-optomechanical quantum
transducer", Opt. Express 31, 22914 (2023), doi 10.1364/OE.493532.

Examples
--------
>>> from phofo_sim.benchmarks import chiappina2023
>>> print(chiappina2023.run_unit_cells("smoke").table())
>>> print(chiappina2023.run_shield_cell("smoke").table())
>>> print(chiappina2023.run_piezo_box("smoke").table())
"""

from __future__ import annotations

import time
from typing import TYPE_CHECKING, Any, NamedTuple

import numpy as np

from . import BenchmarkReport, Comparison, references
from .chan2012 import chan_silicon as silicon  # Si as Chan 2012 states it, [100] along x (assumed here)
from .shared import edges_or_nan, moving_density

if TYPE_CHECKING:
    from ..materials import Material
    from ..model import Structure

# ------------------------------------------------------------------------------------------------- materials

SILICON_THICKNESS = 0.220  # µm
LN_THICKNESS = 0.100  # µm
NB_THICKNESS = 0.080  # µm


def lithium_niobate(angle: float = 0.0, constants: str = "kovacs") -> Material:
    """-z-cut LiNbO3: crystal z along -z, crystal x at `angle` degrees from x about z (crystal y along -y at 0).

    At angle 0 the plane x = 0 is a mirror of the crystal (3m's mirror is normal to crystal x).
    """
    from ..materials import LithiumNiobate
    from ..materials.tensors import rotation_about

    flip = np.diag([1.0, -1.0, -1.0])  # Z-cut turned 180° about x: crystal z down
    return LithiumNiobate(
        rotation_about("z", angle) @ flip, electro_optic=False, photoelastic=False, constants=constants
    )


def niobium() -> Material:
    """Nb electrodes and shield top layer: polycrystalline, isotropic (not stated in the paper)."""
    from ..materials import electrode_metal

    return electrode_metal("Nb")


# ------------------------------------------------------------------------------------------------- OMC cells

OMC_CELLS = {
    #              a, w, h_x (along the beam), h_y (across), full axes, µm (Fig. 4 caption)
    "mirror": (0.436, 0.529, 0.181, 0.334),
    "waveguide": (0.436, 0.529, 0.295, 0.205),
}
OPTICAL_CLASS = {"y": "pec", "z": "pmc"}  # y-symmetric TE-like: E_y even in y
BREATHING_CLASS = {"y": "symmetric", "z": "symmetric"}
OPTICAL_WINDOW = (120e12, 300e12)  # Hz: the cells' optical modes at X
MECHANICAL_WINDOW = (0.0, 8e9)  # Hz: the cells' breathing bands, from the acoustic one up
LEVELS = {
    #          mesh preset, steps from Γ to X
    "smoke": dict(preset="smoke", steps=12),
    "full": dict(preset="fine", steps=24),
}


def omc_cell(a: float, w: float, hx: float, hy: float, material: Material | None = None) -> Structure:
    """An elliptical-hole nanobeam cell (220 nm Si) with full hole axes `hx` along and `hy` across the beam (µm).

    Built by ``nanobeam.unit_cell`` (a quarter: mirror planes y = 0 and z = 0, air to a lid 1 µm away).
    """
    from ..geom import nanobeam
    from ..geom.nanobeam_designs import HoleList

    design = HoleList(
        x=(0.0,), semi_x=(hx / 2,), semi_y=(hy / 2,), period=(a,), width=w, thickness=SILICON_THICKNESS,
        name=f"cell {hx * 1e3:.0f}x{hy * 1e3:.0f}",
    )  # fmt: skip
    return nanobeam.unit_cell(design, "mirror", material=material or silicon())


def cell_gaps(
    structure: Structure, preset: str, steps: int, mechanical_around: float, backend: str = "auto"
) -> dict[str, object]:
    """The optical gap at X around 194 THz (y-symmetric TE-like) and the breathing gap around a frequency.

    Returns a dict: ``optical`` (low, high) Hz, ``mechanical`` (low, high) Hz, nan for a missing edge;
    ``optical_at_X`` (Hz, sorted); ``bands`` (the optical and mechanical `Bands`); ``model``; ``seconds``; and
    ``unknowns``, (optical, mechanical) of their first class.
    """
    from ..solve.eigen import bloch

    model = structure.mesh(preset, quiet=True)
    started = time.perf_counter()
    optics = bloch.solve(
        model, k="X", physics="optics", symmetry=OPTICAL_CLASS, window=OPTICAL_WINDOW, backend=backend, quiet=True
    )
    at_x = np.sort(np.real(optics.frequencies()[0]))
    at_x = at_x[np.isfinite(at_x)]
    mechanics = bloch.solve(
        model,
        k=bloch.path("Γ", "X", n=steps),
        physics="mechanics",
        symmetry=BREATHING_CLASS,
        window=MECHANICAL_WINDOW,
        backend=backend,
        quiet=True,
    )
    return dict(
        optical=edges_or_nan(optics.gap_at("X", around=194e12)),
        mechanical=edges_or_nan(mechanics.gap_containing(mechanical_around)),
        optical_at_X=at_x,
        bands={"optics": optics, "mechanics": mechanics},
        model=model,
        seconds=time.perf_counter() - started,
        unknowns=(optics.classes[optics.labels[0]]["unknowns"], mechanics.classes[mechanics.labels[0]]["unknowns"]),
    )


def run_unit_cells(level: str = "smoke", backend: str = "auto") -> BenchmarkReport:
    """The OMC mirror and waveguide cells: their breathing gaps and optical gaps at X against Fig. 4(b, c).

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        `LEVELS`; also the tolerance.
    backend : str, default "auto"
        The direct solver.

    Returns
    -------
    BenchmarkReport
        Eight edges; the bands under ``results[cell]``.
    """
    settings = LEVELS[level]
    reference = references("chiappina2023")
    tol = reference[level]
    source = "Chiappina 2023, Fig. 4(b, c), read off"
    report = BenchmarkReport("chiappina2023_unit_cells", level)
    edges = {}
    for name, around in (("mirror", 4.4e9), ("waveguide", 3.9e9)):
        out = cell_gaps(omc_cell(*OMC_CELLS[name]), settings["preset"], settings["steps"], around, backend)
        (o_lo, o_hi), (m_lo, m_hi) = reference[f"{name}_optical_gap_THz"], reference[f"{name}_breathing_gap_GHz"]
        report.comparisons += [
            Comparison(f"{name}: optical gap at X, lower (Hz)", out["optical"][0], o_lo * 1e12, tol["optical_rel_tol"],
                       source),
            Comparison(f"{name}: optical gap at X, upper (Hz)", out["optical"][1], o_hi * 1e12, tol["optical_rel_tol"],
                       source),
            Comparison(f"{name}: breathing gap, lower (Hz)", out["mechanical"][0], m_lo * 1e9,
                       tol["mechanical_rel_tol"], source),
            Comparison(f"{name}: breathing gap, upper (Hz)", out["mechanical"][1], m_hi * 1e9,
                       tol["mechanical_rel_tol"], source),
        ]  # fmt: skip
        report.notes[f"{name}: mesh"] = out["model"].report.status_line()
        report.notes[f"{name}: unknowns (optics, mechanics); seconds"] = f"{out['unknowns']}; {out['seconds']:.0f}"
        report.notes[f"{name}: optical bands at X (THz)"] = str(np.round(out["optical_at_X"] / 1e12, 1).tolist())
        report.results[name] = out["bands"]
        edges[name] = out["optical"]
    lo, hi = reference["mirhosseini_modified_optical_gap_THz"]
    ours = edges["waveguide"]
    report.notes["waveguide cell vs Mirhosseini 2020 ED Fig. 3c modified cell (reported only)"] = (
        f"ours {ours[0] / 1e12:.1f}-{ours[1] / 1e12:.1f} THz; Mirhosseini {lo}-{hi} THz (their modified hole is "
        "320 x 189 nm, not 295 x 205: mirhosseini2020.run_unit_cells)"
    )
    return report


# ------------------------------------------------------------------------------------------------- shield

SHIELD = dict(a=0.445, bx=0.225, by=0.265, ty=0.070)  # µm (Fig. 2 caption): period, block along and across, tether
SHIELD_FILLETS = (0.030, 0.050)  # µm, block corners and tether roots, read off Fig. 2(c)
SHIELD_LEVELS = {
    "smoke": dict(preset="smoke", steps=10),
    "full": dict(preset="fine", steps=24),
}


def shield_design(fillets: tuple[float, float] = SHIELD_FILLETS):
    """The shield cell as a `geom.chain.ChainCell`: block, tether and fillets (Fig. 2 caption, Fig. 2(c))."""
    from ..geom import chain

    return chain.ChainCell(SHIELD["a"], (SHIELD["bx"], SHIELD["by"]), SHIELD["ty"], fillets)


def shield_outline(x0: float = 0.0, y0: float = 0.0, fillets: tuple[float, float] = SHIELD_FILLETS, half=True):
    """One shield cell's outline along x, centred on its block at (x0, y0): the upper half (y > y0) if `half`.

    Not used here: tests/test_chain.py checks it against the outline drawn by hand."""
    return shield_design(fillets).outline(start=(x0 - SHIELD["a"] / 2, y0), half=half)


def shield_cell(fillets: tuple[float, float] = SHIELD_FILLETS) -> Structure:
    """The shield cell, periodic along x (the chain's axis), the half y > 0 (sym_y): Si 220 nm under Nb 80 nm
    (`geom.chain.unit_cell`).

    Regions ``si`` and ``nb``; no air (mechanics only); the other outside faces ``free``.
    """
    from ..geom import chain

    return chain.unit_cell(
        shield_design(fillets),
        [("si", 0.0, SILICON_THICKNESS), ("nb", SILICON_THICKNESS, SILICON_THICKNESS + NB_THICKNESS)],
        {"si": silicon(), "nb": niobium()},
        {"mechanics": 5.0e9},
        mirrors=("y",),
        features=("nb thickness", "tether width"),
        name="Chiappina 2023 shield cell",
    )


def run_shield_cell(
    level: str = "smoke", backend: str = "auto", fillets: tuple[float, float] = SHIELD_FILLETS
) -> BenchmarkReport:
    """The shield cell's complete gap over every polarization against Fig. 2(d), 4.45-5.55 GHz.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        `SHIELD_LEVELS`; also the tolerance.
    backend : str, default "auto"
        The direct solver.
    fillets : (float, float), default SHIELD_FILLETS
        The block corners' and the tether roots' radii in µm (a sensitivity check).

    Returns
    -------
    BenchmarkReport
        The two edges; the `Bands` under ``results["bands"]``.
    """
    from ..solve.eigen import bloch

    settings = SHIELD_LEVELS[level]
    reference = references("chiappina2023")
    tol = reference[level]
    model = shield_cell(fillets).mesh(settings["preset"], quiet=True)
    started = time.perf_counter()
    bands = bloch.solve(
        model, k=bloch.path("Γ", "X", n=settings["steps"]), physics="mechanics", window=(0.5e9, 8e9),
        backend=backend, quiet=True,
    )  # fmt: skip
    seconds = time.perf_counter() - started
    gap = bands.full_gap(5.0e9)
    low, high = reference["shield_complete_gap_GHz"]
    source = "Chiappina 2023, Fig. 2(d), read off"
    report = BenchmarkReport("chiappina2023_shield_cell", level)
    report.comparisons = [
        Comparison("shield complete gap, lower (Hz)", gap[0], low * 1e9, tol["shield_low_rel_tol"], source),
        Comparison("shield complete gap, upper (Hz)", gap[1], high * 1e9, tol["shield_high_rel_tol"], source),
    ]
    every = np.sort(np.concatenate([bands.frequencies(label) for label in bands.labels], axis=1), axis=1)
    report.notes = {
        "mesh": model.report.status_line(),
        "fillets (µm)": fillets,
        "unknowns per class": {label: c["unknowns"] for label, c in bands.classes.items()},
        "bands at Γ (GHz)": str(np.round(every[0][np.isfinite(every[0])] / 1e9, 2).tolist()),
        "bands at X (GHz)": str(np.round(every[-1][np.isfinite(every[-1])] / 1e9, 2).tolist()),
        "theirs at Γ (GHz), read off": "4.05, 4.12 below the gap; 5.55, 5.63 above",
        "seconds": round(seconds, 1),
    }
    report.results = {"bands": bands}
    return report


# ------------------------------------------------------------------------------------------------- piezo box

BOX = dict(p=0.795, wp=0.478, e=0.102, fingers=2)  # µm (Fig. 3 caption)
FINGER_WIDTH = 0.265  # µm, read off Fig. 2(b): two thirds of p/2
SHIELD_CELLS = 5  # per side of the box, on each chain
QUBIT_CAPACITANCE = 70e-15  # F, C_q (p. 4)
BOX_WINDOW = (4.75e9, 5.45e9)  # Hz: the box's modes about the mode of interest, 5.114 GHz (Fig. 3(a): 4.82-5.38)
BOX_LEVELS = {
    #          mesh preset, element order, vacuum around the device (µm)
    "smoke": dict(preset="smoke", order=2, vacuum=0.4),
    "full": dict(preset="medium", order=2, vacuum=0.8),
}


def box_dimensions(p: float = BOX["p"], wp: float = BOX["wp"], e: float = BOX["e"]) -> dict[str, float]:
    """Half-lengths (µm) of the Si box (x, y), the LN slab (x, y), the chains' far ends (y), the finger centre (x)."""
    lp = BOX["fingers"] * p / 2
    return dict(
        si_x=lp / 2 + e, si_y=wp / 2 + e, ln_x=lp / 2, ln_y=wp / 2, finger_x=p / 4,
        end_y=wp / 2 + e + SHIELD_CELLS * SHIELD["a"],
    )  # fmt: skip


def chain_outline(xc: float, y0: float, sign: int, overlap: float = 0.02):
    """The outline of one shield chain along ±y (`sign`) from the box's edge at y = `y0`, centred on x = `xc`.

    Five cells, each centred on its block with half a tether at each end: the first half-tether is the neck onto the
    box (its root filleted like the others), the last the stub clamped at the far end. A strip `overlap` µm wide
    reaches into the box, so that the union with it is clean (`geom.chain.row_outline`).
    """
    direction = "+y" if sign > 0 else "-y"
    return shield_design().outline(SHIELD_CELLS, start=(xc, y0), direction=direction, ends=("wall", "cut"),
                                   overlap=overlap)  # fmt: skip


def _box_solids(p: float, wp: float, e: float, half: str):
    """The Si (box and chains), the LN slab and the Nb conductors of the piezo box, cut to the half x > 0 or y > 0.

    Returns (si, ln, conductors, d): `conductors` a dict {"left"/"right": Nb solid}, each a finger (conformal over
    the LN and down onto the Si) with its chain's top layer; `d` the half-lengths (`box_dimensions`).
    """
    from ..geom import primitives as P

    d = box_dimensions(p, wp, e)
    t_si, t_ln, t_nb = SILICON_THICKNESS, LN_THICKNESS, NB_THICKNESS
    top_ln = t_si + t_ln
    if d["finger_x"] - FINGER_WIDTH / 2 <= 0 or d["finger_x"] + FINGER_WIDTH / 2 >= d["ln_x"]:
        raise ValueError("Each finger must lie on the LN, clear of the plane x = 0.")
    x0 = 0.0 if half == "x" else -1.0  # the low end in x as a share of each half-length; y likewise
    y0 = 0.0 if half == "y" else -1.0
    ln = P.box((x0 * d["ln_x"], y0 * d["ln_y"], t_si), (d["ln_x"], d["ln_y"], top_ln))
    si = P.box((x0 * d["si_x"], y0 * d["si_y"], 0), (d["si_x"], d["si_y"], t_si))
    wall = d["ln_y"] + t_nb
    signs = (1,) if half == "x" else (-1, 1)
    conductors = {}
    for side in signs:
        xc = side * d["finger_x"]
        a, b = xc - FINGER_WIDTH / 2, xc + FINGER_WIDTH / 2
        nb = P.box((a, y0 * d["si_y"], t_si), (b, d["si_y"], t_si + t_nb))
        nb = (nb + P.box((a, y0 * wall, t_si + t_nb), (b, wall, top_ln + t_nb))) - ln
        for sign in (1,) if half == "y" else (1, -1):
            outline = chain_outline(xc, sign * d["si_y"], sign).face()
            si = si + P.extrude(outline, 0.0, t_si)
            nb = nb + P.extrude(outline, t_si, t_si + t_nb)
        conductors["right" if side > 0 else "left"] = nb
    return si, ln, conductors, d


def _name_conductors(shape, x_split: float = 0.0) -> None:
    """Name each Nb solid's faces (region nb, or nb_far) electrode_left or electrode_right, by its side of x =
    `x_split` (the box's centre); the faces in the mirror plane and the clamped far ends keep their names
    (``geom.primitives.name_electrodes``)."""
    from ..geom import primitives as P

    def electrode(solid) -> str | None:
        if solid.name.removesuffix("_far") != "nb":
            return None
        return "electrode_right" if solid.center.x > x_split else "electrode_left"

    P.name_electrodes(shape, electrode)


def _box_features(d: dict[str, float], y_side: float, dx: float = 0.0, dz: float = 0.0, suffix: str = "") -> list:
    """The mesh features of the box: LN and Si thickness (whole regions), the finger's Nb, a tether's width; the box
    moved by (dx, 0, dz), its regions ln, nb, si with `suffix` (``"_far"`` in the transducer)."""
    from ..model import features as ft

    t_si, top_ln = SILICON_THICKNESS + dz, SILICON_THICKNESS + LN_THICKNESS + dz
    xt, ty = d["finger_x"] + dx, SHIELD["ty"]
    y_tether = d["si_y"] + SHIELD["a"] + (SHIELD["a"] - SHIELD["bx"]) / 4  # the second cell's first half-tether
    x_si = d["si_x"] - 0.05 + dx
    return [
        ft.across("LN thickness", [((xt, y_side, t_si), (xt, y_side, top_ln))], group="thickness",
                  region="ln" + suffix, whole_region=True),
        ft.across("Nb thickness", [((xt, y_side, top_ln), (xt, y_side, top_ln + NB_THICKNESS))], group="thickness",
                  region="nb" + suffix),
        ft.across("Si thickness", [((x_si, y_side, dz), (x_si, y_side, t_si))], group="thickness",
                  region="si" + suffix, whole_region=True),
        ft.across("tether width", [((xt - ty / 2, y_tether, 0.1 + dz), (xt + ty / 2, y_tether, 0.1 + dz))],
                  group="width", region="si" + suffix),
    ]  # fmt: skip


def piezo_box(
    p: float = BOX["p"],
    wp: float = BOX["wp"],
    e: float = BOX["e"],
    vacuum: float = 0.4,
    lithium: Material | None = None,
    half: str = "x",
) -> Structure:
    """The piezo box on its two shield chains in vacuum, cut by a mirror plane.

    ``half="x"``: the half x > 0 (sym_x, between the two fingers), with the LN's crystal x along x (a mirror of the
    crystal): one finger, ``electrode_right``; the other is its image at the opposite voltage. ``half="y"``: the half
    y > 0 (sym_y, across the fingers), with the crystal x along y (`lithium_niobate` (90)): both fingers,
    ``electrode_left`` and ``electrode_right``, the potential even in y. The two differ by a 90° turn of the LN in
    the plane (the paper: g_pe within 5 % over a full turn).

    Regions ``si`` (box and chains), ``ln``, ``nb`` (each finger, conformal over the LN and down onto the Si, with
    its chain's top layer: one conductor) and ``vacuum``, a box `vacuum` µm beyond the Si box on every side but the
    mirror plane. The chains run on beyond it (their faces there ``free``: insulating for the potential, a small
    error: they carry no LN) to their far ends, ``outer``: clamped. The vacuum's walls are ``outer`` too, insulating
    for the potential with ``Electrodes(outer="insulating")``.
    """
    from netgen.occ import Glue

    from ..geom import primitives as P
    from ..materials import Vacuum
    from ..model import Structure

    if half not in ("x", "y"):
        raise ValueError(f'half must be "x" or "y", not {half!r}.')
    si, ln, conductors, d = _box_solids(p, wp, e, half)
    nb = None
    for solid in conductors.values():
        nb = solid if nb is None else nb + solid
    si, ln, nb = si.mat("si"), ln.mat("ln"), nb.mat("nb")
    top = SILICON_THICKNESS + LN_THICKNESS + NB_THICKNESS
    x_out, y_out, z_low, z_high = d["si_x"] + vacuum, d["si_y"] + vacuum, -vacuum, top + vacuum
    low = (0.0, -y_out) if half == "x" else (-x_out, 0.0)
    air = (P.box((*low, z_low), (x_out, y_out, z_high)) - si - ln - nb).mat("vacuum")
    shape = Glue([si, ln, nb, air])
    ends = (-d["end_y"], d["end_y"]) if half == "x" else d["end_y"]
    outer = {"x": x_out if half == "x" else (-x_out, x_out), "y": ends, "z": (z_low, z_high)}
    P.name_outside_faces(shape, mirrors=(half,), outer=outer, free="free")
    _name_conductors(shape)
    # the vacuum's walls across the chains, which run on beyond them (the others are `outer`'s)
    P.name_on_planes(shape, [(1, y_out)] + ([(1, -y_out)] if half == "x" else []), "outer", regions=("vacuum",))
    return Structure(
        shape,
        {"si": silicon(), "ln": lithium or lithium_niobate(0.0 if half == "x" else 90.0), "nb": niobium(),
         "vacuum": Vacuum()},
        mirrors=(half,),
        features=_box_features(d, 0.0 if half == "x" else 0.05),
        nominal={"mechanics": 5.1e9},
        name=f"Chiappina 2023 piezo box (p, w_p, e) = ({p * 1e3:.0f}, {wp * 1e3:.0f}, {e * 1e3:.0f}) nm, half {half} > 0",
    )  # fmt: skip


def box_electrodes(half: str = "x", connection: str = "grounded"):
    """The IDT. ``half="x"``: the right finger and its chain; the left one is its image across x = 0, at the
    opposite voltage (the potential odd in x). ``half="y"``: both, ``left`` and ``right``. The outer walls are
    insulating: the qubit floats."""
    from ..physics import piezo

    names = ("right",) if half == "x" else ("left", "right")
    return piezo.Electrodes({n: [f"electrode_{n}"] for n in names}, connection=connection, outer="insulating")


def port(capacitance) -> tuple[str, float, float]:
    """The IDT as one port: (the terminal whose row is the port's, C_IDT in F, the factor from the integral over the
    model to the whole device per port volt).

    With the potential odd across a plane (the half x > 0) the terminal at 1 V and its image at -1 V are 2 V
    across the port: C_IDT = C_ii / 2 (``Capacitance.port_capacitance``), and the integral is doubled over the
    halves and halved per port volt. With both fingers in the model (the half y > 0, the potential even) the port is
    the left finger at 1 V against the right one at 0 (insulating walls, so the potentials of the two add up to 1):
    C_IDT = C_ll, the integral doubled.
    """
    from ..physics.piezo.electrostatics import terminal_images

    name = capacitance.names[0]
    return name, capacitance.port_capacitance(name), terminal_images(capacitance.model, capacitance.parities)


def equation1(model, mode, capacitance, qubit: float = QUBIT_CAPACITANCE) -> dict[str, float]:
    """g of a mode by Chiappina's Eq. 1, from the fields, in both readings of U_m (module docstring).

    E_q is the field of 1 V across the port (`port`); the integrals over the model are scaled to the whole device.

    Returns
    -------
    dict
        ``integral`` ∫_LN (e:S)·E_q dV (J per port volt, the mode as normalized), ``integral_full_D`` the same with
        the whole D = e:S + ε E_m of the coupled mode, ``U_m`` the mode's whole (peak kinetic) energy (J),
        ``U_q`` ½ C_Σ (1 V)² (J), ``C_IDT`` (F), and the g/2π (Hz): ``g_peak`` (Eq. 1 with U_m the whole energy),
        ``g_averaged`` (Eq. 1 with U_m half of it, the cycle average), ``g_averaged_full_D``.
    """
    from ngsolve import CF, Conj, grad

    from ..physics.piezo.electrostatics import EPSILON_0, dielectric_constants, strain_source
    from ..solve.eigen.modes import integrate

    mesh = model.mesh
    ln = mesh.Materials("ln")
    name, c_idt, factor = port(capacitance)
    phi = capacitance.potentials[name]
    order = 2 * phi.space.globalorder + 2
    # strain_source is (e:S)·∇φ / (ε₀ 10⁶) with ∇ per µm: back to SI, times µm³
    e_s = complex(integrate(strain_source(model, mode.field.components, phi), mesh, order=order, definedon=ln))
    e_s *= EPSILON_0 * 1e6 * 1e6 * 1e-18
    eps = CF(tuple(dielectric_constants(model, ["ln"])["ln"].ravel()), dims=(3, 3))
    field = complex(integrate((eps * grad(mode.potential)) * grad(phi), mesh, order=order, definedon=ln))
    field *= EPSILON_0 * 1e12 * 1e-18  # ε₀ ε_r ∇φ_m · ∇φ_q, ∇ per µm, µm³
    integral = -factor * e_s  # E_q = -∇φ (per port volt, with the factor)
    integral_full_d = -factor * (e_s - field)  # D = e:S - ε ∇φ_m
    u = mode.vector()
    density = moving_density(model)
    mass = model.mass_factor * float(np.real(integrate(density * (u * Conj(u)), mesh, order=6))) * 1e-18 * 1e-12
    omega = 2 * np.pi * mode.frequency.real
    u_m = 0.5 * omega**2 * mass  # the whole energy: the peak kinetic energy, u in µm -> m
    u_q = 0.5 * (qubit + c_idt)
    g_peak = omega / (4 * np.sqrt(2 * u_m * u_q)) * abs(integral) / (2 * np.pi)
    return dict(
        integral=abs(integral),
        integral_full_D=abs(integral_full_d),
        U_m=u_m,
        U_q=u_q,
        C_IDT=c_idt,
        g_peak=g_peak,
        g_averaged=g_peak * np.sqrt(2),
        g_averaged_full_D=g_peak * np.sqrt(2) * abs(integral_full_d) / abs(integral),
    )


def root_sum_square(rates) -> float:
    """√Σ g² of a set of coupling rates: what hybridization does not change.

    A coupling rate of a mass-normalized mode is linear in it (g_pe = Γ / (2 √(m C_Σ)), Γ the charge per unit
    amplitude; g_om likewise up to √(Ω_j/Ω), within 4% of 1 across 5.0-5.4 GHz), so hybrid modes that mix a
    set of bare modes share the bare modes' couplings: Σ g² over the hybrids is the bare modes' Σ g², however the
    detuning spreads it.
    """
    return float(np.sqrt(np.sum(np.abs(np.asarray(rates, dtype=float)) ** 2)))


class IdtMode(NamedTuple):
    """One mode of the class the IDT drives, as `piezo_modes` gives it (it unpacks as (mode, branch, g)).

    Parameters
    ----------
    mode : Mode
        The coupled mode (IDT shorted).
    branch : MotionalBranch
        Its motional branch across the IDT's terminal, per terminal volt (``piezo.transduction``): C_m of the port
        is ``branch["motional_capacitance"]`` times ``Capacitance.port_factor``.
    g : float
        g_pe/2π to the qubit (Hz): ½ Ω √(C_m / (C_q + C_IDT)), C_m and C_IDT of the port (`port`).
    """

    mode: Any
    branch: Any
    g: float


def piezo_modes(model, half: str, window, order: int, backend: str = "auto", n_modes: int = 16):
    """The coupled modes of the class the IDT drives (IDT shorted), its capacitance, and each mode's g/2π (Hz).

    Returns (modes, capacitance, table, rows): `rows` an `IdtMode` per mode.
    """
    from ..physics import mechanics, piezo
    from ..physics.piezo.electrostatics import mechanical_class

    parities = {"x": "odd"} if half == "x" else {"y": "even"}
    modes = mechanics.solve(
        model, window=window, n_modes=n_modes, symmetry=mechanical_class(model, parities), order=order,
        piezoelectric=box_electrodes(half), backend=backend, quiet=True,
    )  # fmt: skip
    terminals = piezo.capacitance(model, box_electrodes(half), parities=parities, order=order, backend=backend)
    table = piezo.transduction(modes, terminals)
    name, c_idt, _ = port(terminals)
    rows = [
        IdtMode(mode, row, table.coupling(row, QUBIT_CAPACITANCE + c_idt, port=True) / (2 * np.pi))
        for mode, row in zip(modes, [r for r in table if r["terminal"] == name])
    ]
    return modes, terminals, table, rows


def run_piezo_box(
    level: str = "smoke", backend: str = "auto", vacuum: float | None = None, half: str = "x"
) -> BenchmarkReport:
    """The piezo box on its shield chains: its modes and g_pe to a 70 fF qubit, against Fig. 3(a).

    Coupled (u, φ) modes with the IDT shorted, of the class the IDT drives (one finger against the other), in
    4.75-5.45 GHz. Each mode's motional branch across the IDT (``piezo.transduction``) and
    g = ½ Ω √(C_m / (C_q + C_IDT)) (``piezo.coupling_rate``), C_IDT the port's capacitance (`port`). Compared:
    the mode with the largest g against the mode of interest, 5.114 GHz and 9.02 MHz. Its g by Eq. 1 from the
    fields (`equation1`) is checked against the circuit's, and both readings of U_m are compared: g (U_m
    cycle-averaged, self-consistent) and g / √2 (U_m the whole energy).

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        `BOX_LEVELS`; also the tolerance.
    backend : str, default "auto"
        The direct solver.
    vacuum : float, optional
        The vacuum around the device in µm; default the level's.
    half : {"x", "y"}, default "x"
        The mirror plane and the LN's in-plane turn (`piezo_box`): "y" turns the crystal by 90°.

    Returns
    -------
    BenchmarkReport
        The comparisons; every mode in the notes; ``results["modes"]``, ``["transduction"]``, ``["equation1"]``.
    """
    settings = BOX_LEVELS[level]
    reference = references("chiappina2023")
    tol = reference[level]
    structure = piezo_box(vacuum=settings["vacuum"] if vacuum is None else vacuum, half=half)
    model = structure.mesh(settings["preset"], quiet=True)
    started = time.perf_counter()
    modes, terminals, table, rows = piezo_modes(model, half, BOX_WINDOW, settings["order"], backend)
    seconds = time.perf_counter() - started
    best = max(rows, key=lambda r: r.g)
    mode, g = best.mode, best.g
    check = equation1(model, mode, terminals)
    f_ref, g_ref = reference["box_mode_GHz"] * 1e9, reference["box_g_pe_MHz"] * 1e6
    source = "Chiappina 2023, Fig. 3(a), read off (text: 9.01 MHz)"
    frequencies = sorted(r.mode.frequency.real for r in rows)
    i = frequencies.index(mode.frequency.real)
    below = mode.frequency.real - frequencies[i - 1] if i > 0 else np.nan
    above = frequencies[i + 1] - mode.frequency.real if i + 1 < len(frequencies) else np.nan
    report = BenchmarkReport(f"chiappina2023_piezo_box_{half}", level)
    report.comparisons = [
        Comparison("mode of interest (largest g): frequency (Hz)", mode.frequency.real, f_ref, tol["box_f_rel_tol"],
                   source),
        Comparison("g_pe/2π, U_m cycle-averaged (= circuit) (Hz)", g, g_ref, tol["box_g_rel_tol"], source),
        Comparison("g_pe/2π, U_m the whole energy (Eq. 1 literally) (Hz)", g / np.sqrt(2), g_ref,
                   tol["box_g_rel_tol"], source),
        Comparison("Eq. 1 from the fields / circuit (U_m cycle-averaged)", check["g_averaged"] / g, 1.0,
                   tol["identity_rel_tol"], "derivation (module docstring)"),
    ]  # fmt: skip
    report.notes = {
        "mesh": f"{model.report.status_line()}; {model.mesh.ne} elements",
        "modes (GHz, g/2π MHz, C_m of the port aF)": "; ".join(
            f"{r.mode.frequency.real / 1e9:.4f} {r.g / 1e6:.2f} "
            f"{r.branch['motional_capacitance'] * terminals.port_factor * 1e18:.3g}"
            for r in rows
        ),
        "theirs (GHz, g/2π MHz), Fig. 3(a)": "; ".join(f"{f:.3f} {g:.2f}" for f, g in reference["box_modes_fig3a"]),
        "isolation: nearest mode below, above (MHz)": f"{below / 1e6:.0f}, {above / 1e6:.0f}",
        "isolation: theirs (MHz)": f"{', '.join(f'{v:g}' for v in reference['box_isolation_MHz'])} (this class "
        "only: the other class does not couple to the IDT)",
        "C_IDT (fF)": round(port(terminals)[1] * 1e15, 4),
        "theirs C_IDT (fF)": "about 0.25, typical (p. 5)",
        "Eq. 1: ∫(e:S)·E_q, and with the whole D over the LN (J/V)": f"{check['integral']:.4g}, "
        f"{check['integral_full_D']:.4g}",
        "g/2π with the whole D over the LN (MHz)": round(check["g_averaged_full_D"] / 1e6, 3),
        "seconds": round(seconds, 1),
    }  # fmt: skip
    report.results = {"modes": modes, "transduction": table, "equation1": check, "capacitance": terminals}
    return report


# ------------------------------------------------------------------------------------------------- full transducer

# The OMC of Fig. 4(a) = Fig. 6(d), read off Fig. 4(a) at 1200 dpi: hole spacings from hole 0
# (the mirror end) to hole 26 (beside the box), ±3 nm; hole axes h_x (along) and h_y (across), the mean of the two
# calibrations, ±10 nm in the defect; the end cells as the caption's mirror and waveguide cells.
OMC_SPACINGS = (436,) * 7 + (422, 398, 379, 365, 355, 350, 349, 354, 363, 379, 398, 423, 436) + (436,) * 6  # nm
OMC_HX = (181,) * 7 + (184.5, 192, 197.5, 201, 206.5, 212.5, 207.5, 211.5, 218, 231, 246, 271.5, 299) + (295,) * 7
OMC_HY = (334,) * 7 + (338.5, 277.5, 229.5, 196.5, 169, 150.5, 150.5, 150.5, 151.5, 158.5, 171.5, 187, 205) + (205,) * 7
OMC_ENDS = (0.458, 0.436)  # µm, the mirror end past hole 0 (free), and hole 26 to the box's face
OMC_CENTRE = 13
"""The defect's centre hole: of the smallest cell, the one between the two smallest spacings (350 | 349 nm) and with
the smallest holes (150.5 nm across), Fig. 4(a). `omc_design` finds it from `OMC_SPACINGS`."""
TRANSDUCER_P = 0.820  # µm, the design point of Fig. 6(c, d)
AIR, PML_THICKNESS = 0.75, 0.5  # µm: the light's air and PML about the OMC, as geom.nanobeam.cavity has them
LIGHT = 5.10
"""µm from the defect's centre to where the optical PML starts, on both sides: in the web between holes 0 and 1
(4.98-5.23 µm) and between holes 25 and 26 (5.03-5.17 µm), so that holes 1-25 are in the light, holes 0 and 26 in
the PML, and the PML's end (5.60 µm) lies 0.15 µm short of the box's face (5.754 µm)."""
TRANSDUCER_WINDOW = (4.95e9, 5.40e9)  # Hz: the hybrid modes, about Fig. 6(c)'s 4.996-5.325 GHz
TRANSDUCER_LEVELS = {
    #          mesh preset, element order, vacuum (µm), where the optical PML starts (µm, `LIGHT`), the optical window
    #          (Hz) and the modes solved in it, and whether to solve. Both levels mesh with the "smoke" preset (medium
    #          would be several million optical unknowns): "smoke" only meshes it, "full" solves on that mesh.
    "smoke": dict(preset="smoke", order=2, vacuum=0.75, light=LIGHT, optical_window=(180e12, 210e12),
                  optical_modes=16, solve=False),
    "full": dict(preset="smoke", order=2, vacuum=0.75, light=LIGHT, optical_window=(180e12, 210e12),
                 optical_modes=24, solve=True),
}  # fmt: skip


def omc_holes(x_last: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """The 27 holes' centres (µm, hole 26 at `x_last`, hole 0 furthest to -x) and full axes h_x, h_y (µm)."""
    x = np.concatenate([[0.0], np.cumsum(OMC_SPACINGS)]) * 1e-3
    return x - x[-1] + x_last, np.array(OMC_HX) * 1e-3, np.array(OMC_HY) * 1e-3


def omc_design():
    """The OMC of Fig. 4(a) as a `geom.nanobeam.HoleList` about its defect's centre (hole 13 at x = 0, the box on
    the +x side): one-sided (7 mirror holes to its free end, 6 to the box), so ``nanobeam.cavity`` models it whole.

    The centre is the hole between the two smallest neighbouring spacings (`OMC_CENTRE`). Each hole's period is its
    spacing from the hole before it, outward from the centre (the centre's the smallest): the defect ends where it
    reaches the mirror's 436 nm (`geom.nanobeam.cavity_selectors`).

    Raises
    ------
    ValueError
        If the spacings put the centre elsewhere than `OMC_CENTRE`.
    """
    from ..geom.nanobeam_designs import HoleList

    x, hx, hy = omc_holes(0.0)
    spacing = np.diff(x)
    centre = int(np.argmin(spacing[:-1] + spacing[1:])) + 1  # the smallest cell: the two spacings around its hole
    if centre != OMC_CENTRE:
        raise ValueError(f"The smallest cell of OMC_SPACINGS is at hole {centre}, not {OMC_CENTRE}.")
    period = np.concatenate([spacing[:centre], [spacing.min()], spacing[centre:]])
    return HoleList(
        x=tuple(x - x[centre]), semi_x=tuple(hx / 2), semi_y=tuple(hy / 2), period=tuple(period),
        width=OMC_CELLS["mirror"][1], thickness=SILICON_THICKNESS, name="chiappina2023_omc",
        source="Chiappina 2023, Fig. 4(a), read off",
    )  # fmt: skip


def transducer(p: float = TRANSDUCER_P, vacuum: float = 0.75, light: float = LIGHT) -> Structure:
    """The whole transducer of Fig. 6(d): the piezo box (`piezo_box`, half y > 0, the LN turned 90° so that y = 0 is
    a mirror of the crystal) with the OMC beam (529 nm wide, 27 holes, `omc_design`) on its -x face; the defect's
    centre (hole 13) at x = 0, the Si's mid-plane at z = 0.

    The light needs only the OMC: air and an optical PML (a cylinder about the beam, 0.75 µm of air and 0.5 µm of
    PML as ``geom.nanobeam.cavity`` has them; ``geom.surroundings.light_in_the_centre``) out to `light` µm from the
    defect's centre on each side, the PML ending short of the box (whose face is 5.754 µm away; the beam's free end
    5.779 µm). The mirror holes past `light` (by default hole 0 on the free side and hole 26 on the box side,
    `LIGHT`) are in the PML: it absorbs the mode's tail there, so Q is the PML's lower bound rather than the
    radiation's, and g0 is the mode's. Beyond,
    the device carries only the mechanics and the potential: ``si_far``, ``ln_far``, ``nb_far`` (``mechanics_only``)
    in a box of vacuum ("vacuum_far", `vacuum` µm beyond the solids and around the PML) for the potential. The beam
    runs on through the PML's end towards the box; the PML is the optics' only: to the mechanics the Si in it is
    plain Si. The beam's mirror end is free; the chains are clamped at their far ends ("outer"). Electrodes
    ``electrode_left`` and ``electrode_right`` (the fingers' faces in the mirror plane y = 0 keep ``sym_y``); the far
    vacuum's walls ``outer``, insulating for the potential with ``box_electrodes("y")``.

    Raises
    ------
    ValueError
        If the optical PML would reach the box.
    """
    from netgen.occ import Vec

    from ..geom import nanobeam
    from ..geom import primitives as P
    from ..geom import surroundings as S
    from ..model import Structure

    si, ln, conductors, d = _box_solids(p, BOX["wp"], BOX["e"], "y")
    design = omc_design()
    width, t = design.width, design.thickness
    x_holes, sx, sy, period = (np.asarray(v) for v in (design.x, design.semi_x, design.semi_y, design.period))
    box_face = float(x_holes[-1] + OMC_ENDS[1])  # the box's -x face, from the defect's centre
    shift = Vec(box_face + d["si_x"], 0.0, -t / 2)  # the box's frame to the beam's
    x_end = float(x_holes[0] - OMC_ENDS[0])
    beam = nanobeam.drilled_beam(x_holes, sx, sy, (x_end, box_face + 0.02), (0.0, width / 2), (-t / 2, t / 2))
    nb = conductors["left"] + conductors["right"]
    parts = {"si": si.Move(shift) + beam, "ln": ln.Move(shift), "nb": nb.Move(shift)}
    if light + PML_THICKNESS >= box_face:
        raise ValueError(f"The optical PML ({light} + {PML_THICKNESS} µm) must end short of the box ({box_face:.3f}).")
    around = S.air_and_pml("cylinder", light, width / 2, t, AIR, PML_THICKNESS, mirrors=("y",))
    top = SILICON_THICKNESS + LN_THICKNESS + NB_THICKNESS - t / 2
    x_low, x_high = min(x_end - vacuum, -around.outer[0]), box_face + 2 * d["si_x"] + vacuum
    y_out = max(d["si_y"] + vacuum, around.outer[1])
    z_low, z_high = min(-t / 2 - vacuum, -around.outer[2]), max(top + vacuum, around.outer[2])
    walls = {"x": (x_low, x_high), "y": y_out, "z": (z_low, z_high)}
    far = P.box((x_low, 0.0, z_low), (x_high, y_out, z_high))
    shape = S.light_in_the_centre(parts, around, ("y",), (), walls=walls, far_vacuum=far)
    P.name_on_planes(shape, [(1, d["end_y"])], "outer", regions=lambda region: region.endswith("_far"))  # clamped
    _name_conductors(shape, x_split=box_face + d["si_x"])
    inside = np.abs(x_holes) < light
    return Structure(
        shape,
        S.device_materials(shape, {"si": silicon(), "ln": lithium_niobate(90.0), "nb": niobium()}),
        mirrors=("y",),
        pml=S.pml_spec("cylinder", light, around, PML_THICKNESS, 2j, regions=("pml", "si_pml"), mirrors=("y",),
                       mechanical_strength=0),
        mechanics_only=S.far_regions(shape),
        features=nanobeam.beam_features(x_holes[inside], sx[inside], sy[inside], t, (0.0, width / 2), light, around)
        + _box_features(d, 0.05, dx=box_face + d["si_x"], dz=-t / 2, suffix="_far"),
        selectors=nanobeam.cavity_selectors(x_holes[inside], period[inside], t, (0.0, width / 2)),
        nominal={"mechanics": 5.15e9, "optics": 194e12},
        recipe={"builder": "chiappina2023.transducer", "p": p, "vacuum": vacuum, "light": light,
                "box_face": box_face},
        name=f"Chiappina 2023 transducer, p = {p * 1e3:.0f} nm, half y > 0",
    )  # fmt: skip


def run_transducer(level: str = "full", backend: str = "auto") -> BenchmarkReport:
    """The whole transducer at p = 820 nm against Fig. 6(c): the hybrid mode with the largest g_om, its frequency
    and g_om (5.151 GHz, 827 kHz), and √Σ g_pe² and √Σ g_om² over the hybrid modes (8.53 MHz, 1003 kHz; the red
    mode's g_pe, 2.77 MHz, in the notes: module docstring). For a simulation computer; ``"smoke"`` only meshes it.

    The optical mode: of the y-symmetric TE-like modes (PEC on y = 0) in the level's window, the OMC's confined
    fundamental one (``geom.nanobeam.fundamental_optical_mode``: a Q of at least 1e3, more than half its energy in
    the defect, no sign change in its envelope; of those, the highest Q). The mechanical modes: coupled (u, φ), IDT
    shorted, potential even in y, in `TRANSDUCER_WINDOW` (`piezo_modes`); g_om by ``optomechanics.g0`` (moving
    boundary and photoelastic; Si's p, the LN's left out, far from the light), g_pe as `run_piezo_box`'s (U_m
    cycle-averaged). The piezo participation is reported as the share of ρ ``|u|²`` in the LN.

    Parameters
    ----------
    level : {"smoke", "full"}, default "full"
        `TRANSDUCER_LEVELS`; also the tolerance.
    backend : str, default "auto"
        The direct solver.

    Returns
    -------
    BenchmarkReport
        At smoke the mesh only (no comparisons); at full the comparisons and every mode in the notes.

    Raises
    ------
    RuntimeError
        If no optical mode in the level's window is the OMC's confined fundamental one.
    """
    from ngsolve import Conj

    from ..geom import nanobeam
    from ..physics import optics
    from ..physics.optomechanics import g0
    from ..results.coupling import CouplingTable
    from ..solve.eigen.modes import integrate

    settings = TRANSDUCER_LEVELS[level]
    reference = references("chiappina2023")
    tol = reference[level]
    started = time.perf_counter()
    structure = transducer(vacuum=settings["vacuum"], light=settings["light"])
    model = structure.mesh(settings["preset"], quiet=True)
    report = BenchmarkReport("chiappina2023_transducer", level)
    report.notes = {"mesh": f"{model.report.status_line()}; {model.mesh.ne} elements, {model.mesh.nv} vertices",
                    "meshing seconds": round(time.perf_counter() - started, 1)}  # fmt: skip
    if not settings["solve"]:
        report.results = {"model": model}
        return report
    optical = optics.solve(model, window=settings["optical_window"], n_modes=settings["optical_modes"],
                           symmetry={"y": "pec"}, order=settings["order"], backend=backend, quiet=True)  # fmt: skip
    optical_mode = nanobeam.fundamental_optical_mode(optical, "the OMC")
    modes, terminals, table, rows = piezo_modes(model, "y", TRANSDUCER_WINDOW, settings["order"], backend, 20)
    coupling = g0(optical_mode, modes, quiet=True, backend=backend, photoelastic_regions=["si"])
    g_om = {row["mechanical"]: CouplingTable.g0(row) for row in coupling.rows}
    ln = model.mesh.Materials("ln_far")
    density = moving_density(model)
    lines, best = [], None
    for row in rows:
        u = row.mode.vector()
        share = abs(integrate(density * (u * Conj(u)), model.mesh, definedon=ln)) / abs(
            integrate(density * (u * Conj(u)), model.mesh)
        )
        g = g_om[row.mode.number]
        lines.append(f"{row.mode.frequency.real / 1e9:.4f} {g / 1e3:.0f} {row.g / 1e6:.2f} {100 * share:.2f}")
        if best is None or g > best[1]:
            best = (row.mode, g, row.g, share)
    mode, g, g_pe, share = best
    rss_pe, rss_om = root_sum_square([r.g for r in rows]), root_sum_square(list(g_om.values()))
    source = "Chiappina 2023, Fig. 6(c), read off (p = 820 nm, the red mode)"
    sums = "Chiappina 2023, Fig. 6(c), read off (p = 820 nm, its six modes)"
    report.comparisons = [
        Comparison("hybrid mode, largest g_om: frequency (Hz)", mode.frequency.real,
                   reference["transducer_mode_GHz"] * 1e9, tol["transducer_f_rel_tol"], source),
        Comparison("its g_om/2π (Hz)", g, reference["transducer_g_om_kHz"] * 1e3, tol["transducer_g_om_rel_tol"],
                   source),
        Comparison("√Σ g_pe² over the hybrid modes (Hz)", rss_pe, reference["transducer_rss_g_pe_MHz"] * 1e6,
                   tol["transducer_g_pe_rel_tol"], sums),
        Comparison("√Σ g_om² over the hybrid modes (Hz)", rss_om, reference["transducer_rss_g_om_kHz"] * 1e3,
                   tol["transducer_g_om_rel_tol"], sums),
    ]  # fmt: skip
    report.notes.update(
        {
            "optical mode (THz, Q)": (
                round(optical_mode[0].frequency.real / 1e12, 2),
                float(f"{abs(optical_mode[0].Q):.3g}"),
            ),
            "optical modes in the window (THz, Q, share in the defect)": "; ".join(
                f"{m.frequency.real / 1e12:.2f} {abs(m.Q):.3g} {structure.selectors['defect_fraction'](model, m):.2f}"
                for m in optical
            ),
            "modes (GHz, g_om kHz, g_pe MHz, LN share %)": "; ".join(lines),
            "the red mode's g_pe/2π (MHz; not compared: it follows the detuning)": (
                round(g_pe / 1e6, 3), f"theirs {reference['transducer_g_pe_MHz']}"),
            "theirs, Fig. 6(c) (GHz, g_om kHz, g_pe MHz, LN share %)": "; ".join(
                " ".join(f"{v:g}" for v in m) for m in reference["transducer_modes_fig6c"]
            ),
            "C_IDT (fF)": round(port(terminals)[1] * 1e15, 4),
            "seconds": round(time.perf_counter() - started, 1),
        }
    )  # fmt: skip
    report.results = {"optics": optical, "mechanics": modes, "transduction": table, "coupling": coupling}
    return report
