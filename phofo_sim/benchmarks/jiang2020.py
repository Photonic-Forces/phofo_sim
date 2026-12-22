r"""Benchmark: the optomechanical crystal of Jiang et al. 2020 (piezo-optomechanical transduction), its mirror cell in
X-cut LiNbO3 at 135°, against their Supplementary Fig. 1.

Their crystal is Jiang 2019's "identical OMC geometry and orientation" (p. 3-4): the mirror cell of `jiang2019`
(a, w1, w2, h_x, h_y) = (558, 1247, 919, 330, 859) nm on the top face, 300 nm thick, holes' walls 22° and the outer
edge's 11° from the vertical, in X-cut LiNbO3 with crystal Z at 135° from the beam (``jiang2019.rotation("x",
135)``). What `jiang2019` reads off figures and guesses holds here too (its module docstring). X-cut keeps the mirror
z → -z of the crystal, but the sloped walls break it, and no other mirror is left: the whole cell is modelled and the
bands have no classes. With the piezoelectric coupling by default, vacuum around the cell grounded 0.6 µm away, as
in `jiang2019`, whose Fig. 1(d) bands need it.

**Their cell is not quite the 2019 design.** Supplementary Fig. 1 shows the coupled bands of a cell about 7 % lower in
frequency throughout: our coupled bands divided by 1.07-1.08 lie within 1.3-1.6 % of all 96 points read off at ka/π =
0, 0.1, ..., 1 (at most 3.6 % at Γ and X), while the uncoupled ones fit no single scale better than 2.2 % (8 % at
worst; at Γ the fifth band lies 6 % below theirs, the others 1-10 % above), and a cell 8 % larger in the plane
only (thickness kept) 2.2 % with the upper edge at X 6 % low (smoke, 17 December 2026). Jiang 2019 itself has the same
offset: its Fig. 4(a, b) shade "the simulated mechanical bandgap of the nanobeam mirror unit cell" at 1.38-2.02 GHz,
0.93 times the 1.48-2.17 GHz of its Fig. 1(d) for the same design. Neither paper says what that simulation changed
(the measured breathing modes, 1.80-1.97 GHz in 2019 and 1.85 GHz here, lie 7-14 % below the designed 2.1 GHz). Our
frequencies are therefore multiplied by that factor, 0.93 (references.toml, ``simulation_scale``), fixed before the
comparison and not fitted; the scale that fits best is reported among the notes. X-cut 45° instead of 135° does not
explain the offset (bands within 2 % of 135°'s).

Compared (references.toml, [jiang2020]; Supplementary Fig. 1, right panel, read off: ±0.01 GHz, ka/π ±0.02), ours
times ``simulation_scale``:

- the window at X: the highest band below it, 1.43 GHz, and the lowest above it, 1.85 GHz (the band that comes down
  to X there);
- where the L1 band, the one band inside the window, crosses 1.85 GHz (the measured breathing mode, their dashed
  line): ka/π ≈ 0.40 (their arrow);
- the mean deviation of our bands at Γ and at X from the read-off ones, each with the number of bands, which must
  agree exactly (``jiang2019.band_count``).

The transducer of Jiang 2020 (IDT, horn, waveguide, the taper into the crystal) is not modelled: Dahmani et al.
2020, its design paper, describes another transducer (1.7 GHz, SH0, 1.92 µm pitch) and not this one (2.68 µm pitch,
SH2 to L1). That one's unit cell is (`run_idt_cell`, references.toml [jiang2020], ``idt_*``): X-cut, 300 nm thick,
3.4 µm wide, Al fingers 100 nm thick, pitch 1.92 µm at 50 % duty, the fingers ending 300 nm from 400 nm bus wires
along the slab's edges (their Sec. II), SH waves along crystal Y; their App. B gives at Γ f_s = 1683 MHz (fingers
shorted), f_p = 1795 MHz (open) and k²_eff = π²/8 (f_p²/f_s² - 1) = 16.97 %, C0 = 1.339 fF per period. Straight
walls are assumed. Found (smoke, 15 December 2026): f_s 1675 MHz, f_p 1782 MHz, k²_eff 0.163. The fingers across
the whole width without bus wires (the layout first guessed) gave 0.305. Their Sec. II scales e by 0.67 for the
S-matrix; that scaling on this layout gives k² 0.096, so App. B used bulk e. Our C0 per period, 0.68 fF, is half
theirs and is not compared.

References
----------
Dahmani, Sarabalis, Jiang, Mayor and Safavi-Naeini, "Piezoelectric transduction of a wavelength-scale mechanical
waveguide", Phys. Rev. Applied 13, 024069 (2020), doi 10.1103/PhysRevApplied.13.024069.
Jiang, Sarabalis, Dahmani, Patel, Mayor, McKenna, Van Laer and Safavi-Naeini, "Efficient bidirectional
piezo-optomechanical transduction between microwave and optical frequency", Nat. Commun. 11, 1166 (2020),
doi 10.1038/s41467-020-14863-3, and its Supplementary Information.

Examples
--------
>>> from phofo_sim.benchmarks import jiang2020
>>> print(jiang2020.run_unit_cell("smoke").table())
"""

from __future__ import annotations

import time
from typing import TYPE_CHECKING

import numpy as np

from . import BenchmarkReport, Comparison, references
from .jiang2019 import LEVELS, band_count, band_deviation, unit_cell
from .shared import or_nan

if TYPE_CHECKING:
    from ..model import Structure
    from ..results import Bands

CUT, PHI = "x", 135.0
WINDOW = (0.3e9, 4.0e9)
"""Hz, the bands solved for: up past their highest band at X, 3.43 GHz, which is 3.69 GHz before the 0.93 of the module
docstring (to 3.6 GHz it was left out, and compared with our band at 3.10)."""
INSIDE = 1.64e9  # inside their window at X


def crossing(bands: Bands, frequency: float, floor: float, before: float = 0.9) -> float:
    """Where the band that rises through a window crosses its top, going from Γ towards X, as ka/π.

    The band is found at the first wavevector with a mode between `floor` and `frequency` (the window), and followed
    by linear extrapolation: at each next wavevector the mode nearest the extrapolated value is taken, until one lies
    above `frequency`; the crossing is interpolated linearly. (The count of modes below `frequency` does not do:
    another band may enter the window from below at the same step. Nor does ``Bands.crossings``, which matches the
    modes of neighbouring wavevectors by frequency and gives every band's crossing, not the one band that rose
    through the window.)

    Parameters
    ----------
    bands : Bands
        Bands of one class from Γ to X.
    frequency : float
        The window's top, Hz.
    floor : float
        The window's bottom, Hz.
    before : float, default 0.9
        Where the search for the band's first point ends, ka/π.

    Returns
    -------
    float
        ka/π of the crossing; nan if no band rises through the window.
    """
    f = [row[np.isfinite(row)] for row in bands.frequencies()]
    reduced = bands.distance / bands.distance[-1]
    for i in range(1, len(f) - 1):
        if reduced[i] > before:
            break
        inside = f[i][(f[i] > floor) & (f[i] < frequency)]
        lower = f[i - 1][f[i - 1] < (inside.max() if len(inside) else 0.0)]
        if not len(inside) or not len(lower):
            continue
        last, slope = inside.max(), inside.max() - lower.max()
        for j in range(i + 1, len(f)):
            following = f[j][np.argmin(np.abs(f[j] - (last + slope)))]
            if following > frequency:
                return float(reduced[j - 1] + (reduced[j] - reduced[j - 1]) * (frequency - last) / (following - last))
            slope, last = following - last, following
        return np.nan
    return np.nan


def band_shape_scale(bands: Bands, reference: dict) -> tuple[float, float]:
    """The single factor s that brings our bands at Γ and X closest to the read-off ones (ours / s against theirs).

    s is searched from 0.8 to 1.2 in steps of 0.001 for the smallest mean of `band_deviation` at Γ and at X.

    Parameters
    ----------
    bands : Bands
        Ours, unscaled.
    reference : dict
        references.toml's [jiang2020]: ``gamma_GHz`` and ``x_GHz``.

    Returns
    -------
    (float, float)
        s (ours / theirs) and the mean deviation after it.
    """
    at = {point: bands.frequencies()[bands.nearest_k(point)] for point in ("Γ", "X")}
    keys = {"Γ": "gamma_GHz", "X": "x_GHz"}

    def mean_deviation(s: float) -> float:
        return float(np.mean([band_deviation(at[p] / s, reference[keys[p]]).mean for p in at]))

    scales = np.arange(0.8, 1.2005, 0.001)
    deviations = [mean_deviation(s) for s in scales]
    best = int(np.argmin(deviations))
    return float(scales[best]), float(deviations[best])


def run_unit_cell(level: str = "smoke", coupled: bool = True, backend: str = "auto") -> BenchmarkReport:
    """The mirror cell's bands from Γ to X at X-cut 135°, against Supplementary Fig. 1.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        ``jiang2019.LEVELS``; also the tolerance.
    coupled : bool, default True
        With the piezoelectric coupling; else the mechanics alone.
    backend : str, default "auto"
        The direct solver.

    Returns
    -------
    BenchmarkReport
        The window's edges at X, the L1 band's crossing of 1.85 GHz, and the mean deviation and the number of the
        bands at Γ and X, all of our frequencies times ``simulation_scale`` (references.toml; the module docstring);
        the scale that fits best and our unscaled window among the notes; the unscaled `Bands` under
        ``results["bands"]``.
    """
    from ..physics import piezo
    from ..solve.eigen import bloch

    settings = LEVELS[level]
    reference = references("jiang2020")
    tol = reference[level]
    model = unit_cell(CUT, PHI, vacuum=settings["vacuum"], mirror=False).mesh(settings["preset"], quiet=True)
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
    scale = reference["simulation_scale"]  # their simulated frequencies against the design's (module docstring)
    below, above = bands.gap_at("X", around=INSIDE)
    low, high = reference["window_at_X_GHz"]
    line = reference["breathing_line_GHz"]
    source = f"Jiang 2020, Supplementary Fig. 1, read off; ours x {scale:g} (Jiang 2019, Fig. 4 against Fig. 1(d))"
    report = BenchmarkReport("jiang2020_unit_cell", level)
    report.comparisons = [
        Comparison("window at X, lower edge (Hz)", scale * or_nan(below), low * 1e9, tol["edge_rel_tol"], source),
        Comparison("window at X, upper edge (Hz)", scale * or_nan(above), high * 1e9, tol["edge_rel_tol"], source),
        Comparison(f"L1 band crosses {line} GHz at ka/π", crossing(bands, line * 1e9 / scale, low * 1e9 / scale),
                   reference["l1_crossing_ka_pi"], tol["crossing_rel_tol"], source),
    ]  # fmt: skip
    notes = {}
    for point, key in (("Γ", "gamma_GHz"), ("X", "x_GHz")):
        deviation = band_deviation(scale * bands.frequencies()[bands.nearest_k(point)], reference[key])
        report.comparisons.append(
            Comparison(f"bands at {point}: mean |rel. dev.|", deviation.mean, 0.0, tol["bands_mean_tol"], source)
        )
        report.comparisons.append(band_count(deviation, reference[key], f"bands at {point}", source))
        notes[f"bands at {point}, ours x {scale:g} (GHz)"] = deviation.text
    fitted, after = band_shape_scale(bands, reference)
    unscaled = "none" if below is None or above is None else f"{below / 1e9:.3f}-{above / 1e9:.3f} GHz"
    report.notes = {
        "mesh": model.report.status_line(),
        "coupled": coupled,
        "unknowns": bands.classes[bands.labels[0]]["unknowns"],
        "simulation_scale (fixed, compared)": scale,
        "band-shape scale (fitted at Γ and X, ours / theirs)": f"{fitted:.3f}, i.e. ours x {1 / fitted:.3f}: "
        f"mean |rel. dev.| {after:.4f}",
        "window at X, ours unscaled": unscaled,
        **notes,
        "seconds": round(seconds, 1),
    }
    report.results = {"bands": bands}
    return report


# ------------------------------------------------------------------------------------------------- the IDT's cell

# Their Sec. II: "a 1.92-µm-pitch 100-nm-thick aluminum IDT with a duty cycle of 50%", whose "fingers end 300 nm away
# from the 400-nm-wide bus wires that run along the edges of the waveguide"; the slab 3.4 µm x 300 nm (Fig. 1). They
# also scale the piezoelectric tensor "from its bulk values by 0.67" for the S-matrix; App. B's k² is not scaled: with
# this layout bulk e gives 0.163 against their 0.170, e x 0.67 gives 0.096 (smoke, 15 December 2026)
IDT = dict(pitch=1.92, width=3.4, thickness=0.300, aluminium=0.100, finger=0.48, bus=0.4, end_gap=0.3)  # µm
IDT_WINDOW = (1.2e9, 2.2e9)  # Hz: the modes of the cell at Γ, shorted and open, about their 1.68-1.80 GHz
IDT_LEVELS = {
    #          mesh preset, element order, vacuum above, below and beside the slab (µm)
    "smoke": dict(preset="smoke", order=2, vacuum=1.0),
    "full": dict(preset="fine", order=3, vacuum=1.5),
}


def idt_cell(
    finger: float = IDT["finger"],
    vacuum: float = 1.0,
    pitch: float = IDT["pitch"],
    bus: float | None = IDT["bus"],
    end_gap: float = IDT["end_gap"],
    piezo_scale: float = 1.0,
) -> Structure:
    """One period of Dahmani et al.'s 1.92 µm-pitch IDT on its suspended slab: periodic along x (crystal Y, the SH
    waves' direction), X-cut LiNbO3 300 nm thick and 3.4 µm wide (y, crystal Z), two Al fingers 100 nm thick at
    x = ∓pitch/4, each joined to a bus wire along one edge, their faces ``electrode_a`` and ``electrode_b``.

    Parameters
    ----------
    finger : float, default IDT["finger"]
        The fingers' width along x (µm): 50 % duty by default.
    vacuum : float, default 1.0
        Vacuum around the slab to the grounded "outer" walls (µm).
    pitch : float, default IDT["pitch"]
        The period, two fingers (µm): 1.92.
    bus : float, optional
        Bus wires this wide (µm) along the slab's two edges, finger a joined to the one at -y and b to the one at +y,
        each finger ending ``end_gap`` short of the other bus. None: no bus wires, the fingers across the whole width.
    end_gap : float, default 0.3
        With bus wires, the gap between a finger's end and the other bus wire (µm).
    piezo_scale : float, default 1.0
        Scales LiNbO3's piezoelectric matrix (Dahmani's 0.67).

    Returns
    -------
    Structure
        Regions ``ln``, ``al`` and ``vacuum``.
    """
    from netgen.occ import Glue

    from ..geom import primitives as P
    from ..materials import LithiumNiobate, Vacuum, crystal_z_at, electrode_metal
    from ..model import Structure
    from ..model import features as ft

    s = IDT
    half, w, t, h = pitch / 2, s["width"] / 2, s["thickness"], s["aluminium"]
    slab = P.box((-half, -w, -t / 2), (half, w, t / 2)).mat("ln")
    fingers = []
    for name, xc, sign in (("a", -half / 2, -1), ("b", half / 2, 1)):
        if bus is None:
            metal = P.box((xc - finger / 2, -w, t / 2), (xc + finger / 2, w, t / 2 + h))
        else:
            # finger from its own bus wire (at sign * w) to end_gap short of the other one
            end = -sign * (w - bus - end_gap)
            low_y, high_y = sorted((sign * w, end))
            metal = P.box((xc - finger / 2, low_y, t / 2), (xc + finger / 2, high_y, t / 2 + h))
            low_y, high_y = sorted((sign * w, sign * (w - bus)))
            metal = metal + P.box((-half, low_y, t / 2), (half, high_y, t / 2 + h))
        fingers.append(P.name_electrodes(metal.mat("al"), f"electrode_{name}"))
    side, low, top = w + vacuum, -t / 2 - vacuum, t / 2 + h + vacuum
    air = (P.box((-half, -side, low), (half, side, top)) - slab - fingers[0] - fingers[1]).mat("vacuum")
    shape = Glue([slab, *fingers, air])
    P.name_outside_faces(shape, periodic={"x": pitch}, outer={"y": (-side, side), "z": (low, top)})
    crystal = LithiumNiobate(crystal_z_at(90.0), electro_optic=False, photoelastic=False)
    crystal.name = "LiNbO3, X-cut, Y along the IDT's period"
    if piezo_scale != 1.0:
        crystal.piezoelectric = piezo_scale * crystal.piezoelectric
        crystal.name += f", e × {piezo_scale}"
    features = [
        ft.across("film thickness", [((0.0, 0.0, -t / 2), (0.0, 0.0, t / 2))], "thickness", "ln", whole_region=True),
        ft.across("Al thickness", [((-half / 2, 0.0, t / 2), (-half / 2, 0.0, t / 2 + h))], "thickness", "al"),
    ]
    return Structure(
        shape,
        {"ln": crystal, "al": electrode_metal("Al"), "vacuum": Vacuum()},
        periodic={"x": pitch},
        features=features,
        nominal={"mechanics": 1.7e9},
        name="Dahmani 2020 IDT cell",
    )


def run_idt_cell(
    level: str = "smoke", finger: float = IDT["finger"], backend: str = "auto", **layout: float
) -> BenchmarkReport:
    """Dahmani et al.'s IDT unit cell at Γ, shorted and open, against their App. B: f_s, f_p and k²_eff.

    The modes of the shorted cell (both fingers grounded) and of the open one (finger a floating, no net charge,
    finger b grounded) are paired by their displacements (``piezo.shorted_and_open``: a mode that enters or leaves
    the window when the finger opens is left unpaired), each pair's k²_eff = π²/8 (f_p²/f_s² - 1) (their Eq. B3),
    and the SH mode is the pair of the largest.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        `IDT_LEVELS`; also the tolerance.
    finger : float, default IDT["finger"]
        The fingers' width (µm).
    backend : str, default "auto"
        The direct solver.
    **layout
        To `idt_cell`: pitch, bus, end_gap, piezo_scale; the defaults are the layout they state (`IDT`).

    Returns
    -------
    BenchmarkReport
        f_s, f_p and k²_eff; the cell's capacitance per period among the notes; the shorted and open modes and
        their pairs under ``results["modes"]``, the `Capacitance` under ``results["capacitance"]``.

    Raises
    ------
    RuntimeError
        If no shorted mode has an open partner.
    """
    from ..physics import piezo

    settings = IDT_LEVELS[level]
    reference = references("jiang2020")
    tol = reference[level]
    model = idt_cell(finger, settings["vacuum"], **layout).mesh(settings["preset"], quiet=True)
    fingers = piezo.Electrodes({"a": ["electrode_a"], "b": ["electrode_b"]})
    started = time.perf_counter()
    found = piezo.shorted_and_open(
        model, fingers, {"a": "floating"}, k=(0.0, 0.0, 0.0), convention="idt", window=IDT_WINDOW,
        order=settings["order"], backend=backend,
    )  # fmt: skip
    seconds = time.perf_counter() - started
    if not found.pairs:
        raise RuntimeError(f"No shorted mode of the cell has an open partner in {IDT_WINDOW} Hz.")
    sh = found.strongest()
    fs, fp, k2 = sh.shorted.real, sh.opened.real, sh.k2
    terminals = piezo.capacitance(model, fingers, order=settings["order"], backend=backend)
    shorted = np.array([f.real for f, _ in found.shorted])
    opened = np.array([f.real for f, _ in found.opened])
    source = "Dahmani 2020, App. B (FEM)"
    report = BenchmarkReport("jiang2020_idt_cell", level)
    report.comparisons = [
        Comparison("f_s, SH mode at Γ, shorted (Hz)", fs, reference["idt_fs_MHz"] * 1e6, tol["idt_f_rel_tol"], source),
        Comparison("f_p, open (Hz)", fp, reference["idt_fp_MHz"] * 1e6, tol["idt_f_rel_tol"], source),
        Comparison("k²_eff, Eq. B3", k2, reference["idt_k2"], tol["idt_k2_rel_tol"], source),
    ]
    report.notes = {
        "mesh": model.report.status_line(),
        "finger (µm)": finger,
        "layout (idt_cell's keywords)": str(layout) if layout else "as stated (IDT), bulk e",
        "shorted modes (GHz)": str(np.round(shorted / 1e9, 4).tolist()),
        "open modes (GHz)": str(np.round(opened / 1e9, 4).tolist()),
        "the SH pair's overlap of displacements": round(sh.overlap, 4),
        "capacitance": terminals.table(),
        "theirs, reported only": f"C0 = {reference['idt_c0_fF']} fF per period (from the susceptance near dc, "
        "piezoelectric slab)",
        "seconds": round(seconds, 1),
    }
    report.results = {"modes": found, "capacitance": terminals}
    return report
