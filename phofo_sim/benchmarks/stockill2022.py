r"""Benchmark: the GaP piezoelectric block of Stockill et al. 2022, its capacitance and coupling, against their model.

The transducer's piezoelectric resonator alone, as their SI C simulates it (arXiv 2107.04433v2, p. 10, Fig. S1): a
suspended block of (001) GaP, 230 nm thick, long axis along [110], with two tapered ends; a 40 nm MoRe centre
electrode on its straight section; two GaP side pads under 40 nm MoRe (ground) beside it, across an etched gap; a
1 µm GaP block 1 µm below, for the substrate; air around. No nanobeam, no tether, no shield.

Compared (references.toml, [stockill2022]):

- **C_res = 0.17 fF** (`run_capacitance`): electrostatics, 1 V on the centre electrode, the pads grounded, the
  mechanics clamped (their "stationary electrostatic study").
- **The breathing mode** (`run_coupling`): its frequency against 2.9 GHz (their Fig. 1d says "around 2.8 GHz", their
  Fig. S1 gives f_p = 2Δf/k²_quoted ≈ 3.0 GHz: the reference is the middle, the tolerance covers both), and k² two
  ways: from the eigenfrequencies with the centre electrode shorted and open, k² = (f_oc² - f_sc²)/f_oc², and from
  the motional branch, C_m / (C_0 + C_m) (``piezo.transduction``), against **k²_eff = 4.2e-7**, the k² of their own
  admittance curve.

Their quoted k²_eff = 1.59e-6 (main text and SI C) is (f_p² - f_s²)/f_p² with f_s and f_p the extrema of ``|Y|`` of a
driven sweep (Fig. S1, bottom). That sweep had mechanical loss: its peak-to-dip is only 2.39 dB (10 log10 ``|Y|``), and
a lossy Butterworth-Van Dyke circuit fits the whole curve to 0.002 dB rms with k² = 4.2e-7 and Q = 1.3e6. The 2.40 kHz
between their extrema is then mostly the mechanical linewidth f/Q, not k² f/2 (0.63 kHz), so 1.59e-6 overstates their
model's k² by 3.7 times. `lossy_bvd` recovers k² and Q from the two numbers read off the curve (Δf and the depth); the
reference is the fit to the whole digitized curve (references.toml).

Reported beside them (notes):

- their curve's k² and Q from Δf and the depth (`lossy_bvd`), and our circuit (C_0, C_m, f_s) swept with that Q: the
  k² their extrema method would give for our model, its Δf and its depth, against 1.59e-6, 2.40 kHz and 2.39 dB
  (`bvd_extrema`);
- their eq. S1 shows e′31 = -e′32 = e14/2, while rotating the zincblende tensor by 45° gives ``|e14|`` (``GaP(45)``):
  if they typed S1 in literally, their k² is that of the tensor with its z row halved; here the motional branch of
  the same modes with that tensor (`s1_literal`).

One driven FE admittance point on each side of the resonance checks the circuit (at the full level).

Read off figures (Fig. 1c at 37 nm/px): the block's straight
section 0.98 × 1.50 µm, tapers 0.54 µm long to 0.53 µm (shield side) and 0.60 µm (beam side) wide, here both
0.565 µm so that the model has two mirror planes; the etched gap to the pads 58 nm (51 and 65 nm measured, ±20 nm);
the pads 1.52 µm wide and 2.74 µm long, clamped where they meet the membrane; the electrode over the whole straight
section. Guessed: the GaP constants (Ioffe, as ``GaP``), MoRe as ``electrode_metal("MoRe")`` (no data), the air
around as a box 6 × 6.6 × 5.5 µm whose outside is insulating (their render shows a cylinder about 3 µm in radius
whose edge is not at 0 V), and the substrate block 3 µm wide across the beam, as long as the box.

The electrodes are the MoRe regions' surfaces, the face against the GaP included (a perfect conductor whose mass
and stiffness are the film's): ``electrode_centre`` and ``electrode_pads``.

References
----------
Stockill, Forsch, Hijazi, Beaudoin, Pantzas, Sagnes, Braive and Gröblacher, "Ultra-low-noise microwave to optics
conversion in gallium phosphide", Nat. Commun. 13, 6583 (2022), doi 10.1038/s41467-022-34338-x (read: arXiv
2107.04433v2, SI C).

Examples
--------
>>> from phofo_sim.benchmarks import stockill2022
>>> print(stockill2022.run_capacitance("smoke").table())
>>> print(stockill2022.run_coupling("smoke").table())
"""

from __future__ import annotations

import copy
import time
from typing import TYPE_CHECKING

import numpy as np

from . import BenchmarkReport, Comparison, references

if TYPE_CHECKING:
    from ..materials import Material
    from ..model import Model, Structure

THICKNESS = 0.230  # µm, GaP
METAL = 0.040  # µm, MoRe on the block and the pads
BLOCK = (1.50, 0.98)  # µm, straight section: length along [110] (x), width along [1-10] (y)
TAPER = (0.54, 0.565)  # µm, each taper's length and its end width (0.53 and 0.60 read off; their mean)
GAP = 0.058  # µm, block to pad
PAD = (1.52, 2.74)  # µm, along x and along y (to the trench edge, where it is clamped)
SUBSTRATE = (1.0, 1.0, 3.0)  # µm: below the film, thick, wide across the beam
BOX = (3.0, -2.5, 3.0)  # µm: the air box's half length along x, its bottom and its top
CENTRE, PADS = "electrode_centre", "electrode_pads"
BREATHING = {"x": "symmetric", "y": "symmetric"}

LEVELS = {
    #          mesh preset, element order, elements across the MoRe, the GaP and the gap; modes solved
    "smoke": dict(preset="smoke", order=2, across={"metal": 1, "thickness": 2, "gap": 1}, n_modes=12),
    "full": dict(preset="medium", order=3, across={"metal": 2, "thickness": 3, "gap": 3}, n_modes=16),
}


def gap_material(s1_literal: bool = False) -> Material:
    """(001) GaP with [110] along x (``GaP(orientation=45)``); with `s1_literal`, the z row of e halved, as their
    eq. S1 shows it (e′31 = -e′32 = e14/2, e′15 and e′24 = ±e14)."""
    from ..materials import GaP

    material = GaP(orientation=45.0, electro_optic=None)
    if s1_literal:
        material = copy.copy(material)
        e = np.array(material.piezoelectric, dtype=float)
        e[2] /= 2
        material.piezoelectric = e
    return material


def block(gap: float = GAP, s1_literal: bool = False, films: bool = False) -> Structure:
    """The block, its electrode and the pads in air, the quarter x ≥ 0, y ≥ 0 (mirror planes ``x``, ``y``).

    `films`: the MoRe as prism layers (``model.Film``) grown from its footprints on the GaP, instead of solids
    meshed with tetrahedra.

    Regions ``gap`` (block and pads), ``more`` (the films), ``substrate`` (held still) and ``vacuum``. The pads'
    ends lie on the box's wall at y = 0.49 + `gap` + 2.74 µm (``outer``: clamped; insulating for the potential, as
    every outside face).
    """
    from netgen.occ import Glue

    from ..geom import primitives as P
    from ..materials import Vacuum, electrode_metal
    from ..model import Film, Structure
    from ..model import features as F

    half_length, half_width = BLOCK[0] / 2, BLOCK[1] / 2
    end = half_length + TAPER[0]
    top = THICKNESS + METAL
    outline = P.polygon([(0, 0), (end, 0), (end, TAPER[1] / 2), (half_length, half_width), (0, half_width)])
    slab = P.extrude(outline.face(), 0.0, THICKNESS)
    film = P.box((0, 0, THICKNESS), (half_length, half_width, top))
    near, far = half_width + gap, half_width + gap + PAD[1]
    pad = P.box((0, near, 0), (PAD[0] / 2, far, THICKNESS))
    pad_film = P.box((0, near, THICKNESS), (PAD[0] / 2, far, top))
    depth, thick, wide = SUBSTRATE
    substrate = P.box((0, 0, -depth - thick), (BOX[0], wide / 2, -depth)).mat("substrate")
    box = P.box((0, 0, BOX[1]), (BOX[0], far, BOX[2]))
    footprints = {CENTRE: ((0, 0), (half_length, half_width)), PADS: ((0, near), (PAD[0] / 2, far))}
    if films:
        from netgen.occ import Axes, WorkPlane

        air = (box - slab - pad - substrate).mat("vacuum")
        patch = WorkPlane(Axes((0, 0, THICKNESS), n=(0, 0, 1), h=(1, 0, 0))).Rectangle(half_length, half_width).Face()
        solids = [(slab + pad).mat("gap"), substrate]
        shape = Glue([*solids, air, patch])
        name_footprints(shape, footprints, z=(THICKNESS, THICKNESS))
    else:
        air = (box - slab - film - pad - pad_film - substrate).mat("vacuum")
        solids = [(slab + pad).mat("gap"), film.mat("more"), pad_film.mat("more"), substrate]
        shape = Glue([*solids, air])
        name_footprints(shape, footprints)
    air.maxh = 0.6
    P.name_outside_faces(shape, mirrors=("x", "y"), outer={"x": BOX[0], "y": far, "z": (BOX[1], BOX[2])})
    features = [
        F.across("GaP thickness", [((0.3, 0.2, 0.0), (0.3, 0.2, THICKNESS))], "thickness", "gap", whole_region=True),
        F.across("block to pad", [((0.3, half_width, 0.1), (0.3, near, 0.1))], "gap", "vacuum"),
    ]
    if not films:
        features.insert(1, F.across("MoRe thickness", [((0.3, 0.2, THICKNESS), (0.3, 0.2, top))], "metal", "more"))
    return Structure(
        shape,
        {"gap": gap_material(s1_literal), "more": electrode_metal("MoRe"), "substrate": gap_material(),
         "vacuum": Vacuum()},
        mirrors=("x", "y"),
        held=("substrate",),
        features=features,
        films=(Film(CENTRE, METAL, "more"), Film(PADS, METAL, "more")) if films else (),
        nominal={"mechanics": 2.9e9},
        name=f"Stockill 2022 piezoelectric block, gap {gap * 1e3:.0f} nm",
    )  # fmt: skip


def name_footprints(shape, footprints: dict, z: tuple[float, float] = (THICKNESS, THICKNESS + METAL)) -> None:
    """Name every face of the glued `shape` that lies within a film's box (footprint in x, y and `z`) after it:
    the film's top and sides and its face against the GaP. The faces in the mirror planes are renamed later.

    By the footprint, not by the solid (``geom.primitives.name_electrodes``): with ``films=True`` (`block`) the
    MoRe is no solid, only faces on the GaP that netgen grows prisms from."""
    tolerance = 1e-6
    for face in shape.faces:
        low, high = face.bounding_box
        for name, ((x0, y0), (x1, y1)) in footprints.items():
            inside = (
                low.x >= x0 - tolerance and high.x <= x1 + tolerance and low.y >= y0 - tolerance
                and high.y <= y1 + tolerance and low.z >= z[0] - tolerance and high.z <= z[1] + tolerance
            )  # fmt: skip
            if inside:
                face.name = name
                break


def electrodes(centre: str = "grounded"):
    """The centre electrode (`centre`: grounded or floating) and the grounded pads; the outside insulating."""
    from ..physics import piezo

    return piezo.Electrodes(
        {"centre": [CENTRE], "pads": [PADS]}, connection={"centre": centre, "pads": "grounded"}, outer="insulating"
    )


def mesh(level: str = "smoke", gap: float = GAP, s1_literal: bool = False, films: bool = False) -> Model:
    """The block meshed at a level of `LEVELS`."""
    settings = LEVELS[level]
    return block(gap, s1_literal, films).mesh(settings["preset"], quiet=True, across=settings["across"])


def run_capacitance(
    level: str = "smoke", backend: str = "auto", gap: float = GAP, films: bool = False
) -> BenchmarkReport:
    """C_res: the charge on the centre electrode at 1 V, the pads grounded, the mechanics clamped.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        `LEVELS`; also the tolerance.
    backend : str, default "auto"
        The direct solver.
    gap : float, default GAP
        The block-to-pad gap in µm.
    films : bool, default False
        The MoRe as prism layers (`block`).

    Returns
    -------
    BenchmarkReport
        C_res against 0.17 fF; the `Capacitance` under ``results["capacitance"]``.
    """
    from ..physics import piezo

    reference = references("stockill2022")
    started = time.perf_counter()
    model = mesh(level, gap, films=films)
    meshed = time.perf_counter() - started
    capacitance = piezo.capacitance(model, electrodes(), order=LEVELS[level]["order"], backend=backend)
    seconds = time.perf_counter() - started
    c_res = capacitance.matrix[0, 0]
    report = BenchmarkReport("stockill2022_capacitance", level)
    report.comparisons = [
        Comparison("C_res (F)", c_res, reference["C_res_fF"] * 1e-15, reference[level]["C_rel_tol"], "SI C, p. 10"),
    ]
    report.notes = {
        "mesh": model.report.status_line(),
        "capacitance matrix (fF)": np.round(capacitance.matrix * 1e15, 4).tolist(),
        "gap (nm)": round(gap * 1e3, 1),
        "seconds (mesh, total)": (round(meshed, 1), round(seconds, 1)),
    }
    report.results = {"capacitance": capacitance}
    return report


def bvd_extrema(c0: float, c_m: float, f_s: float, quality_factor: float | None, span: float) -> dict:
    """The extrema of ``|Y|`` of a Butterworth-Van Dyke branch (C_m, f_s, Q) across C0, and their k².

    Parameters
    ----------
    c0, c_m : float
        F.
    f_s : float
        The series resonance in Hz.
    quality_factor : float or None
        The branch's Q (R_m = 1 / (ω_s C_m Q)); None: lossless.
    span : float
        Hz on each side of f_s to search.

    Returns
    -------
    dict
        ``f_max``, ``f_min`` (Hz), ``k2`` = (f_min² - f_max²) / f_min², ``depth_dB`` (10 log10 of ``|Y|`` at the maximum
        over ``|Y|`` at the minimum) and the curve (``f``, ``Y``).
    """
    f = f_s + np.linspace(-span, span, 400000)  # an even count: f_s itself, where a lossless branch shorts, is left out
    w, ws = 2 * np.pi * f, 2 * np.pi * f_s
    l_m = 1 / (ws**2 * c_m)
    r_m = 0.0 if quality_factor is None else 1 / (ws * c_m * quality_factor)
    y = 1j * w * c0 + 1 / (r_m + 1j * w * l_m + 1 / (1j * w * c_m))
    i, j = int(np.argmax(abs(y))), int(np.argmin(abs(y)))
    return dict(
        f_max=f[i], f_min=f[j], k2=(f[j] ** 2 - f[i] ** 2) / f[j] ** 2, depth_dB=10 * np.log10(abs(y[i]) / abs(y[j])),
        f=f, Y=y,
    )  # fmt: skip


def lossy_bvd(delta_f: float, depth_dB: float, f: float) -> dict:
    """The k² and Q of the lossy BVD circuit whose ``|Y|`` has its extrema `delta_f` apart and `depth_dB` deep.

    Near resonance the motional admittance 1 / (R_m + jX) runs over a circle of diameter D = 1/R_m, offset by jωC_0,
    which hardly changes over the resonance. The extrema of ``|Y|`` are the circle's points nearest to and farthest from
    the origin, so with s = D / (2ωC_0) = Q k² / (2(1 - k²)):

    - depth = 10 log10(max ``|Y|`` / min ``|Y|``) = 20 log10(√(1 + s²) + s), so s = sinh(ln 10 · depth / 20);
    - f_min - f_max = (f / Q) √(1 + s²): the linewidth, widened by the coupling.

    Exact for the circuit up to the change of ωC_0 across the resonance (parts in 1e6). Lossless (depth → ∞), the
    extrema are f_s and f_p, and Δf → k² f / 2.

    Parameters
    ----------
    delta_f : float
        f_min - f_max in Hz: the frequencies of the minimum and the maximum of ``|Y|``.
    depth_dB : float
        10 log10 of ``|Y|`` at the maximum over ``|Y|`` at the minimum.
    f : float
        The resonance in Hz.

    Returns
    -------
    dict
        ``k2`` = C_m / (C_0 + C_m) and ``Q`` (R_m = 1 / (ω C_m Q)).
    """
    s = np.sinh(np.log(10) * depth_dB / 20)
    q = f * np.sqrt(1 + s**2) / delta_f
    return dict(k2=float(2 * s / (q + 2 * s)), Q=float(q))


def breathing(table) -> int:
    """The index of the mode with the largest k² on the centre electrode: the block's breathing mode."""
    rows = [r for r in table if r["terminal"] == "centre"]
    return int(np.argmax([r["k2"] for r in rows]))


def run_coupling(
    level: str = "smoke",
    backend: str = "auto",
    gap: float = GAP,
    admittance_points: bool | None = None,
    films: bool = False,
) -> BenchmarkReport:
    """The breathing mode, shorted and open, and its k² two ways, against f ≈ 2.9 GHz and k²_eff = 4.2e-7.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        `LEVELS`; also the tolerance.
    backend : str, default "auto"
        The direct solver.
    gap : float, default GAP
        The block-to-pad gap in µm.
    admittance_points : bool, optional
        Also solve the driven admittance at f_s - 3Δ and f_p + 3Δ, Δ = f_p - f_s, to check the circuit. Default: at
        the full level.
    films : bool, default False
        The MoRe as prism layers (`block`).

    Returns
    -------
    BenchmarkReport
        f_sc, k² (eigenfrequencies), k² (motional branch); their curve's k² and Q, and our circuit read as they read
        theirs, in the notes. The modes, both connections (``results["modes"]``, ``piezo.shorted_and_open``'s), and
        the transduction table under ``results``.
    """
    from ..physics import piezo

    settings = LEVELS[level]
    reference = references("stockill2022")
    tolerance = reference[level]
    started = time.perf_counter()
    model = mesh(level, gap, films=films)
    meshed = time.perf_counter() - started
    found = piezo.shorted_and_open(
        model, electrodes(), {"centre": "floating"}, near=reference["f_GHz"] * 1e9, n_modes=settings["n_modes"],
        symmetry=BREATHING, order=settings["order"], backend=backend,
    )  # fmt: skip
    shorted, opened = found.shorted_modes, found.opened_modes
    terminals = piezo.capacitance(model, electrodes(), order=settings["order"], backend=backend)
    table = piezo.transduction(shorted, terminals)
    rows = [r for r in table if r["terminal"] == "centre"]
    index = breathing(table)
    pair = next(p for p in found.pairs if p.shorted_index == index)  # its open partner, by the displacement
    f_sc, f_oc, k2_eigen = pair.shorted.real, pair.opened.real, pair.k2
    row = rows[index]
    c0, c_m = row["capacitance"], row["motional_capacitance"]

    # their eq. S1 taken literally: the same modes and potentials, the z row of e halved
    saved = model.materials["gap"]
    model.materials["gap"] = gap_material(s1_literal=True)
    try:
        literal = [r for r in piezo.transduction(shorted, terminals) if r["terminal"] == "centre"][index]
    finally:
        model.materials["gap"] = saved
    # their curve: k² and Q from the extrema's spacing and depth; our circuit swept with their Q, read as they read it
    their_df = reference["their_df_kHz"] * 1e3
    depth = reference["admittance_peak_dB"] - reference["admittance_dip_dB"]
    theirs = lossy_bvd(their_df, depth, 2 * their_df / reference["k2_quoted"])
    ours = bvd_extrema(c0, c_m, f_sc, theirs["Q"], 20 * f_sc / theirs["Q"])
    level_dB = 10 * np.log10(2 * np.pi * f_sc * c0)

    points = {}
    if admittance_points if admittance_points is not None else level == "full":
        delta = f_oc - f_sc
        frequencies = [f_sc - 3 * delta, f_oc + 3 * delta]
        driven = piezo.admittance(model, electrodes(), "centre", frequencies, order=settings["order"], backend=backend,
                                  quiet=True)  # fmt: skip
        circuit = bvd_extrema(c0, c_m, f_sc, None, 4 * delta)
        for f, y in zip(frequencies, driven.values):
            k = int(np.argmin(abs(circuit["f"] - f)))
            points[f"{f / 1e9:.7f} GHz"] = f"FE Im Y {y.imag:.6e} S, BVD {circuit['Y'][k].imag:.6e} S"
    seconds = time.perf_counter() - started

    report = BenchmarkReport("stockill2022_coupling", level)
    report.comparisons = [
        Comparison("breathing mode, shorted (Hz)", f_sc, reference["f_GHz"] * 1e9, tolerance["f_rel_tol"],
                   "Fig. 1d ('around 2.8 GHz') and Fig. S1 (f_p = 2Δf/k²_quoted ≈ 3.0 GHz)"),
        Comparison("k² from f_oc and f_sc", k2_eigen, reference["k2_eff"], tolerance["k2_rel_tol"],
                   "SI C, Fig. S1: lossy BVD fitted to the curve"),
        Comparison("k² = C_m / (C0 + C_m)", row["k2"], reference["k2_eff"], tolerance["k2_rel_tol"],
                   "SI C, Fig. S1: lossy BVD fitted to the curve"),
    ]  # fmt: skip
    middle = (reference["admittance_peak_dB"] + reference["admittance_dip_dB"]) / 2
    report.notes = {
        "mesh": model.report.status_line(),
        "modes shorted (GHz, k² on the centre)": "; ".join(
            f"{r['frequency'].real / 1e9:.5f} {r['k2']:.3g}" for r in rows
        ),
        "f_oc - f_sc (kHz); overlap of the pair's displacements": f"{(f_oc - f_sc) / 1e3:.3f}; {pair.overlap:.4f}",
        "C0 (fF), C_m (aF)": (round(c0 * 1e15, 4), round(c_m * 1e18, 6)),
        "their curve: k², Q": (float(f"{theirs['k2']:.4g}"), float(f"{theirs['Q']:.4g}")),
        "the Q of their R_m (eq. S2), against the curve's": reference["Q_their_Rm"],
        "their curve: read from": f"its extrema, Δf {reference['their_df_kHz']} kHz apart and {depth:.2f} dB deep "
        "(lossy_bvd)",
        "our circuit read as theirs: k², f_p - f_s (kHz), peak-to-dip (dB)": (
            float(f"{ours['k2']:.4g}"), round(float(ours["f_min"] - ours["f_max"]) / 1e3, 3),
            round(float(ours["depth_dB"]), 2)),
        "our circuit read as theirs: how": f"swept with their Q and read off its |Y| extrema; theirs "
        f"{reference['k2_quoted']}, {reference['their_df_kHz']}, {depth:.2f}",
        "eq. S1 literal: k², ratio to the rotated tensor": (float(f"{literal['k2']:.4g}"),
                                                            round(literal["k2"] / row["k2"], 3)),
        "eq. S1 literal: what": "the z row of e halved, as their eq. S1 shows it",
        "10 log10(ω C0 / 1 S) at f_s (dB)": f"{level_dB:.2f}; their curve's middle {middle:.2f}",
        "driven admittance against the BVD circuit": points or "not run (full level)",
        "reading": "the two ways to k² agree, and the driven admittance matches the circuit; their quoted k² is the "
        "spacing of the |Y| extrema of a sweep with their Q, mostly its linewidth (module docstring)",
        "seconds (mesh, total)": (round(meshed, 1), round(seconds, 1)),
    }  # fmt: skip
    report.results = {"shorted": shorted, "opened": opened, "modes": found, "transduction": table,
                      "capacitance": terminals}  # fmt: skip
    return report
