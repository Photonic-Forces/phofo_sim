r"""Benchmark: the OMC of the AlN-on-SOI transducer of Mirhosseini et al. 2020, against their simulations.

The device: an AlN Lamb-wave resonator with an Al IDT on a released Si beam, a 2D Si phononic shield, a phonon
waveguide and a 1D Si optomechanical crystal (OMC) nanobeam with elliptical holes, 220 nm Si, a = 436 nm,
beam width b = 529 nm (ED Fig. 3 caption). Only the OMC is benchmarked here: the piezoacoustic cavity's geometry is
essentially not given (finger count, finger width, electrode thickness, shield cells), and its AlN constants are
scaled by an unstated rule (d33 three times smaller than bulk).

Compared (references.toml, [mirhosseini2020]):

- **The unit cells** (`run_unit_cells`): the "original" (mirror) and "modified" (phonon waveguide) cells of ED Fig.
  3, as ED Fig. 3 was computed (`CELLS`), against its optical TE-like bands at X (original 176.2 / 209.4 THz,
  modified 179.9 / 237.9 THz) and the mechanical bands of the plotted class (original: band 1 tops out at 3.38 GHz,
  band 2 bottoms at 6.22 GHz; modified: band 1 3.29 GHz, band 2 from 3.87 to 5.98 GHz). The class plotted is not
  stated; it is taken as the breathing class (u symmetric about y = 0 and z = 0).

  - The original panel is neither printed hole: it is Chan 2012's mirror cell, d1 x d2 = 366 x 165 nm (d1 across
    the beam, d2 along it), in isotropic Si (E 170 GPa, ν 0.28, ρ 2329 kg/m³: the usual isotropic Si, a guess as to
    where it came from). That reproduces all six of its band values read off (bands 1-3 at Γ, at X and at their
    extremes) to 1 %, and its optical bands are those of the group's earlier model of Chan's cell (176.2-209.2 THz).
    In Chan's anisotropic Si the same cell's band 2 bottoms at 5.67 GHz. The caption's d1 = 366 nm is right, its
    d2 = 205 nm is not (Chan's 165 nm keeps the holes' area, as the Methods say the design does).
  - The modified panel is ED Fig. 2d's waveguide end cell, 189 x 320 nm, in Chan's anisotropic Si ([100] along
    the beam); isotropic Si puts its band 1 10 % high.
  - The holes the paper prints for the original cell (ED Fig. 2d's 295 x 205 nm, the caption's 366 x 205 nm) and
    the caption's modified cell (295 x 320 nm) are reported in the notes (`PRINTED`), not compared: with them band
    2 of the original cell bottoms near 5.3 GHz against 6.22.

- **The OMC alone** (`run_omc`, ED Fig. 2b): 5.16 GHz, 194 THz, g_om/2π = 1.09 MHz. A guessed beam: the rendering
  shows mirror holes on both sides, so the mirror half of ED Fig. 2d's hole profile (holes 1-14, centre hole 14,
  d1 157 nm, d2 210 nm) mirrored about the centre hole: 27 holes. The lattice taper is not given anywhere (`TAPERS`);
  the default is Chiappina et al. 2023's (same group, same 27-hole topology, same centre hole): spacings 350, 355,
  365, 379, 398, 422 nm from the centre out, 436 nm beyond. The beam runs one period past its last hole into a PML
  (``nanobeam.cavity``), as chan2012.run_cavity models Chan's cavity: an octant, air and a PML.

  g_om is compared as √Σ g0² over the confined breathing modes in 4.7-5.6 GHz (`chiappina2023.root_sum_square`):
  with the guessed taper the breathing mode's coupling is shared by two confined modes about 110 MHz apart, and how
  it is shared depends on the taper, the total hardly (VALIDATION.md has the three `TAPERS`).
  The largest single g0 is reported, not compared. The frequencies compared are the optical mode's and those of the
  breathing mode with the largest g0.

Read off figures: ED Fig. 3's band values (±0.03 GHz, ±1 THz); ED Fig. 2d's hole diameters (±0.5 nm; hole 13's d2
±1 nm). Guessed: Si as Chan 2012, (C11, C12, C44) = (166, 64, 80) GPa with [100] along the beam (their OMC reference
[30]), and the photoelastic constants of ``Silicon`` (Biegelsen 1974, Chan's); the original cell's isotropic Si
(above); n of Si at 1550 nm and 295 K (``Silicon``); the lattice taper and the beam's ends (above).

The simulated dimensions are before the 0.96 scaling the paper applies for fabrication; all numbers here are the
simulation's.

References
----------
Mirhosseini, Sipahigil, Kalaee and Painter, "Superconducting qubit to optical photon transduction", Nature 588, 599
(2020), doi 10.1038/s41586-020-3038-6.

Chan, Safavi-Naeini, Hill, Meenehan and Painter, "Optimized optomechanical crystal cavity with acoustic radiation
shield", Appl. Phys. Lett. 101, 081115 (2012), doi 10.1063/1.4747726.

Examples
--------
>>> from phofo_sim.benchmarks import mirhosseini2020
>>> print(mirhosseini2020.run_unit_cells("smoke").table())
>>> print(mirhosseini2020.run_omc("smoke").table())
>>> print(mirhosseini2020.run_omc("smoke", taper="quadratic 327").table())
"""

from __future__ import annotations

import time
from typing import TYPE_CHECKING

import numpy as np

from . import BenchmarkReport, Comparison, references
from .chan2012 import chan_silicon as silicon  # Si as Chan 2012, [100] along x: assumed (not stated)
from .chiappina2023 import MECHANICAL_WINDOW, OMC_CENTRE, OMC_SPACINGS

if TYPE_CHECKING:
    from ..geom.nanobeam_designs import HoleList
    from ..materials import Material

PERIOD, WIDTH, THICKNESS = 0.436, 0.529, 0.220  # µm (ED Fig. 3 caption)
CELLS = {
    #   cell: (d1 across, d2 along) in µm, and the Si: ED Fig. 3 as computed (module docstring)
    "original": (0.366, 0.165, "isotropic"),  # Chan 2012's mirror cell
    "modified": (0.189, 0.320, "chan"),  # ED Fig. 2d's waveguide end cell
}
PRINTED = {
    #   version: {cell: (d1 across, d2 along) in µm}, in Chan's Si: reported, not compared
    "ED Fig. 2d": {"original": (0.295, 0.205), "modified": (0.189, 0.320)},
    "ED Fig. 3 caption": {"original": (0.366, 0.205), "modified": (0.295, 0.320)},
}
LEVELS = {
    #          mesh preset, steps from Γ to X
    "smoke": dict(preset="smoke", steps=12),
    "full": dict(preset="fine", steps=24),
}

# ED Fig. 2d, holes 14 (the centre) to 8, then 7 more mirror holes: d1 across, d2 along (nm)
HOLES_D1 = (157.0, 199.2, 233.7, 260.5, 279.7, 291.2, 295.0, 295.0, 295.0, 295.0, 295.0, 295.0, 295.0, 295.0)
HOLES_D2 = (210.0, 208.7, 207.3, 206.3, 205.6, 205.1, 205.0, 205.0, 205.0, 205.0, 205.0, 205.0, 205.0, 205.0)
# Guessed from Chiappina 2023 (Fig. 4a): the spacing of each hole from the previous one, from the centre out (nm), on
# its free side (350, 355, 365, 379, 398, 422, then 436)
SPACINGS = tuple(float(v) for v in OMC_SPACINGS[OMC_CENTRE - 1 :: -1])
TAPERS = {
    #   name: (shape, centre cell length in µm) of the guessed lattice taper over the 6 holes from the centre to
    #   hole 8, ED Fig. 2d's tapered holes. "chiappina": SPACINGS. "smoothstep": Chan 2012's taper shape
    #   (nanobeam_designs.chan_holes, η = 1.08). "quadratic": a_i = a - (a - a_0)(1 - i/6)², the shape of ED Fig.
    #   2d's hole areas (their (A_mirror - A_i) / (A_mirror - A_centre) is (1 - i/6)² to 0.01)
    "chiappina": ("chiappina", 0.350),
    "smoothstep 350": ("smoothstep", 0.350),
    "quadratic 327": ("quadratic", 0.327),
}
TAPER_HOLES = 6
CHAN_ETA = 1.08  # the shape of Chan 2012's taper (nanobeam_designs.PUBLISHED["Chan2012"], fitted to their Fig. 2a)
WINDOW_AROUND = {"original": 4.8e9, "modified": 3.6e9}  # Hz: inside each cell's breathing gap (ED Fig. 3)


def isotropic_silicon() -> Material:
    """Isotropic Si, E 170 GPa, ν 0.28, ρ 2329 kg/m³ (the usual ones), n as `silicon`: ED Fig. 3's original cell.

    Returns
    -------
    Material
        The isotropic Si, with Chan's p11 and p12 (p44 = (p11 - p12) / 2; not used by the cells).
    """
    from ..materials import Isotropic

    n = float(np.sqrt(np.real(silicon().permittivity)))
    return Isotropic(
        "Si (isotropic)", n=n, E=170e9, nu=0.28, rho=2329.0, photoelastic=(-0.094, 0.017),
        source="usual isotropic Si (E, ν, ρ): what reproduces Mirhosseini 2020 ED Fig. 3b's original cell (guessed)",
    )  # fmt: skip


def _cell(d1: float, d2: float, material: Material, settings: dict, around: float, backend: str):
    """`chiappina2023.cell_gaps` of one cell, and its band 2 (Hz) along Γ-X.

    The bands are lined up (``results.bands.line_up``): band 2 is the second band even where the solver returned no
    acoustic mode at 0 Hz at Γ.
    """
    from ..results.bands import line_up
    from .chiappina2023 import cell_gaps, omc_cell

    out = cell_gaps(omc_cell(PERIOD, WIDTH, d2, d1, material), settings["preset"], settings["steps"], around, backend)
    bands, _ = line_up(np.real(out["bands"]["mechanics"].frequencies()), *MECHANICAL_WINDOW)
    return out, bands[:, 1]


def _edges(reference: dict, out: dict, band2, cell: str) -> list[tuple[str, float, float, str]]:
    """(quantity, ours, theirs, tolerance key) of one cell's compared edges."""
    opt = reference[f"{cell}_optical_X_THz"]
    rows = [
        ("optical band 1 at X (Hz)", out["optical"][0], opt[0] * 1e12, "optical_rel_tol"),
        ("optical band 2 at X (Hz)", out["optical"][1], opt[1] * 1e12, "optical_rel_tol"),
        ("mechanical band 1, top (Hz)", out["mechanical"][0], reference[f"{cell}_band1_top_GHz"] * 1e9,
         "mechanical_rel_tol"),
        ("mechanical band 2, bottom (Hz)", float(np.nanmin(band2)), reference[f"{cell}_band2_bottom_GHz"] * 1e9,
         "mechanical_rel_tol"),
    ]  # fmt: skip
    if cell == "modified":
        rows.append(
            ("mechanical band 2, top (Hz)", float(np.nanmax(band2)), reference["modified_band2_top_GHz"] * 1e9,
             "mechanical_rel_tol")
        )  # fmt: skip
    return rows


def _against(rows: list[tuple[str, float, float, str]]) -> str:
    """One cell's edges, ours against theirs, as text."""
    parts = []
    for quantity, ours, theirs, _ in rows:
        unit, name = (1e12, "THz") if quantity.startswith("optical") else (1e9, "GHz")
        parts.append(
            f"{quantity.removesuffix(' (Hz)')} {ours / unit:.4g} against {theirs / unit:.4g} {name} "
            f"({100 * (ours / theirs - 1):+.1f} %)"
        )
    return "; ".join(parts)


def run_unit_cells(level: str = "smoke", backend: str = "auto") -> BenchmarkReport:
    """The original and modified cells as ED Fig. 3 was computed, against ED Fig. 3 (module docstring).

    The printed hole sets (`PRINTED`) that differ from `CELLS` are solved too, and reported in the notes.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        `LEVELS`; also the tolerance.
    backend : str, default "auto"
        The direct solver.

    Returns
    -------
    BenchmarkReport
        Nine comparisons (the original cell's four, the modified cell's five); the printed hole sets' band edges and
        their errors under notes; the bands under ``results[cell]`` and ``results[(version, cell)]``.
    """
    settings = LEVELS[level]
    reference = references("mirhosseini2020")
    tol = reference[level]
    source = "Mirhosseini 2020, ED Fig. 3(b, c), read off"
    report = BenchmarkReport("mirhosseini2020_unit_cells", level)
    materials = {"chan": silicon, "isotropic": isotropic_silicon}
    solved = {}
    for cell, (d1, d2, si) in CELLS.items():
        out, band2 = _cell(d1, d2, materials[si](), settings, WINDOW_AROUND[cell], backend)
        solved[(d1, d2, si)] = (out, band2)
        label = f"ED Fig. 3 as computed, {cell} {d1 * 1e3:.0f} x {d2 * 1e3:.0f} ({si} Si)"
        report.comparisons += [
            Comparison(f"{label}: {quantity}", ours, theirs, tol[key], source)
            for quantity, ours, theirs, key in _edges(reference, out, band2, cell)
        ]
        report.notes[f"{label}: mesh; unknowns; seconds"] = (
            f"{out['model'].report.status_line()}; {out['unknowns']}; {out['seconds']:.0f}"
        )
        report.notes[f"{label}: optical bands at X (THz)"] = str(np.round(out["optical_at_X"] / 1e12, 1).tolist())
        report.results[cell] = out["bands"]
    for version, cells in PRINTED.items():
        for cell, (d1, d2) in cells.items():
            if (d1, d2, "chan") not in solved:
                solved[(d1, d2, "chan")] = _cell(d1, d2, silicon(), settings, WINDOW_AROUND[cell], backend)
            out, band2 = solved[(d1, d2, "chan")]
            report.notes[f"printed, not compared: {version}, {cell} {d1 * 1e3:.0f} x {d2 * 1e3:.0f} (chan Si)"] = (
                _against(_edges(reference, out, band2, cell))
            )
            report.results[(version, cell)] = out["bands"]
    return report


# ------------------------------------------------------------------------------------------------- the OMC alone

OMC_LEVELS = {
    #          mesh preset: smoke about 220k optical unknowns per class (3.4 GB with what the process holds), 15k
    #          mechanical
    "smoke": "smoke",
    "full": "medium",  # for a simulation computer
}


def taper_spacings(taper: str = "chiappina") -> tuple[float, ...]:
    """The spacing of each hole from the previous one, from the centre out (nm), for one of `TAPERS`.

    Parameters
    ----------
    taper : str, default "chiappina"
        A key of `TAPERS`.

    Returns
    -------
    tuple of float
        13 spacings (nm), 436 nm beyond the taper.

    Raises
    ------
    KeyError
        If `taper` is not a key of `TAPERS`.
    """
    from ..geom.nanobeam_designs import chan_taper

    shape, centre = TAPERS[taper]
    if shape == "chiappina":
        return SPACINGS
    i = np.arange(len(SPACINGS) + 1)
    s = np.minimum(i / TAPER_HOLES, 1.0)
    if shape == "smoothstep":
        bump = chan_taper(s, CHAN_ETA)  # 1 at the centre, 0 from hole 8 out
    else:  # quadratic
        bump = (1 - s) ** 2
    cells = PERIOD - (PERIOD - centre) * bump
    return tuple(float(v) for v in np.round((cells[:-1] + cells[1:]) / 2 * 1e3, 1))


def omc_design(taper: str = "chiappina") -> HoleList:
    """The OMC of ED Fig. 2b as guessed (module docstring): 27 holes, symmetric about the centre hole.

    Parameters
    ----------
    taper : str, default "chiappina"
        The guessed lattice taper, a key of `TAPERS`.

    Returns
    -------
    HoleList
        The beam: holes 1-14 of ED Fig. 2d (d1 across, d2 along) and their mirror images, at the taper's spacings.
        A hole's period is the mean of its two spacings (the centre's and the last's, their one spacing);
        ``chiappina2023.omc_design`` takes the spacing to the hole before it instead. Either is the cell the
        defect's selectors measure; they differ by half a step of the taper.
    """
    from ..geom.nanobeam_designs import HoleList

    spacings = taper_spacings(taper)
    x = np.concatenate([[0.0], np.cumsum(spacings)]) * 1e-3
    spacing = np.array(spacings) * 1e-3
    period = np.concatenate([[spacing[0]], (spacing[:-1] + spacing[1:]) / 2, [spacing[-1]]])
    return HoleList.from_half(
        x,
        np.array(HOLES_D2) * 1e-3 / 2,
        np.array(HOLES_D1) * 1e-3 / 2,
        period,
        width=WIDTH,
        thickness=THICKNESS,
        name=f"Mirhosseini2020 OMC (guessed taper: {taper})",
        source=f"Mirhosseini et al. 2020, ED Fig. 2d (holes 1-14, mirrored); lattice taper guessed ({taper})",
    )


def run_omc(level: str = "smoke", backend: str = "auto", taper: str = "chiappina") -> BenchmarkReport:
    """The OMC alone (ED Fig. 2b): its optical mode, its confined breathing modes and their g_om.

    As chan2012.run_cavity: the optical mode is, of the y-symmetric TE-like modes (PEC on y = 0, PMC on z = 0, both
    classes on x = 0), the highest-Q one confined in the defect with envelope order 0; the mechanical modes, of the
    modes symmetric about x = 0, y = 0 and z = 0 in 4.7-5.6 GHz, those confined in the defect. g_om is compared as
    √Σ g0² over them (module docstring); the frequency compared is that of the one with the largest g0.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        `OMC_LEVELS`; also the tolerance.
    backend : str, default "auto"
        The direct solver.
    taper : str, default "chiappina"
        The guessed lattice taper, a key of `TAPERS`.

    Returns
    -------
    BenchmarkReport
        The two frequencies and √Σ g0² against ED Fig. 2b; the largest single g0 and every confined mode's g0 in the
        notes; the results under "optics", "mechanics" and "coupling".

    Raises
    ------
    RuntimeError
        If no confined mechanical mode, or no confined fundamental optical mode, is found.
    """
    from ..geom import nanobeam
    from ..physics import mechanics, optics
    from ..physics.optomechanics import g0
    from ..results.coupling import CouplingTable, khz
    from .chiappina2023 import root_sum_square

    reference = references("mirhosseini2020")
    tol = reference[level]
    source = "Mirhosseini 2020, ED Fig. 2b (simulated)"
    model = nanobeam.cavity(omc_design(taper), material=silicon()).mesh(OMC_LEVELS[level], quiet=True)
    started = time.perf_counter()
    mech = mechanics.solve(
        model, window=(4.7e9, 5.6e9), n_modes=10, symmetry={"x": "symmetric", "y": "symmetric", "z": "symmetric"},
        backend=backend, quiet=True,
    )  # fmt: skip
    confined = mech.select(q_min=1e3, defect_fraction=(0.5, 1.0))
    if not len(confined):
        raise RuntimeError("No confined mechanical mode found:\n" + mech.table())
    optical_classes = [{"x": x, "y": "pec", "z": "pmc"} for x in ("pec", "pmc")]
    optical = optics.solve(model, near=194e12, n_modes=6, symmetry=optical_classes, backend=backend, quiet=True)
    optical_mode = nanobeam.fundamental_optical_mode(optical, "the OMC")
    coupling = g0(optical_mode, confined, quiet=True, backend=backend)
    row = max(coupling.rows, key=CouplingTable.g0)
    total = root_sum_square([CouplingTable.g0(r) for r in coupling.rows])
    seconds = time.perf_counter() - started
    report = BenchmarkReport("mirhosseini2020_omc", level)
    report.comparisons = [
        Comparison("optical frequency (Hz)", row["optical_frequency"].real, reference["omc_optical_THz"] * 1e12,
                   tol["omc_frequency_rel_tol"], source),
        Comparison("mechanical frequency, largest g0 (Hz)", row["mechanical_frequency"].real,
                   reference["omc_mechanical_GHz"] * 1e9, tol["omc_frequency_rel_tol"], source),
        Comparison("g_om/2π, √Σ g0² over the confined breathing modes (Hz)", total, reference["omc_g_om_MHz"] * 1e6,
                   tol["omc_g_rel_tol"], source),
    ]  # fmt: skip
    report.notes = {
        "taper": f"{taper}: spacings {taper_spacings(taper)[:TAPER_HOLES]} nm from the centre out, then 436",
        "mesh": model.report.status_line(),
        "optical Q": f"{abs(optical_mode[0].Q):.3g}",
        "largest single g0 (kHz; not compared, theirs 1090)": f"{CouplingTable.g0(row) / 1e3:.0f}",
        "confined breathing modes (GHz, g0 kHz, g_MB kHz, g_PE kHz)": "; ".join(
            f"{r['mechanical_frequency'].real / 1e9:.4f} {CouplingTable.g0(r) / 1e3:.0f} "
            f"{khz(r['g_mb']):.0f} {khz(r['g_pe']):.0f}"
            for r in coupling.rows
        ),
        "MB and PE": "add" if CouplingTable.same_sign(row) else "partly cancel",
        "seconds": round(seconds, 1),
    }
    report.results = {"optics": optical, "mechanics": mech, "coupling": coupling}
    return report
