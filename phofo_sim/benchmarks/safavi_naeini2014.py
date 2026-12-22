"""Benchmark: the band gaps of the Safavi-Naeini et al. 2014 snowflake crystal, against the paper's simulation.

The crystal: (d, a, w) = (220, 500, 75) nm, r = 210 nm in the text but 200 nm in the bands of Fig. 1(b, c), from
which the gaps are read. So r = 200 nm is the pass/fail case, and r = 210 nm is reported beside it
(`text_radius=True`). The corners are "slightly rounded" without a radius; here they are sharp.

Compared (references.toml, [safavi_naeini2014_crystal]):

- the photonic pseudo-gap of the even (TE-like) slab modes below the light line, 185-235 THz: PMC on z = 0,
  over the path Γ-M-K-Γ
- the full phononic gap, 6.9-9.5 GHz: both classes of z = 0 together, over the same path

The material is not given, so Silicon() with x along [100]. The lower edge of the phononic gap converges slowly
with the mesh (the bending of the webs between arm tips sets it), so the smoke tolerance on the mechanics is loose;
VALIDATION.md, "The snowflake cell", has the convergence.

References
----------
Safavi-Naeini, Hill, Meenehan, Chan, Gröblacher and Painter, "Two-dimensional phononic-photonic band gap
optomechanical crystal cavity", Phys. Rev. Lett. 112, 153603 (2014).

Examples
--------
>>> from phofo_sim.benchmarks import safavi_naeini2014
>>> print(safavi_naeini2014.run_unit_cell("smoke").table())
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from ..geom import snowflake
from ..results.bands import band_gaps
from . import BenchmarkReport, Comparison, references

if TYPE_CHECKING:
    from ..geom.snowflake_designs import SnowflakeCrystal
    from ..model import Model
    from ..results import Bands

LEVELS = {
    #           mesh preset, steps per leg of Γ-M-K-Γ for the optics and the mechanics
    # smoke: Γ, M and K only. The gap edges lie there: 2 and 3 steps per leg gave the same edges to five digits
    "smoke": dict(preset="smoke", optical_steps=1, mechanical_steps=1),  # about 15 s on 4 threads
    "full": dict(preset="fine", optical_steps=8, mechanical_steps=10),  # for a simulation computer
}

OPTICAL_CLASS = {"z": "pmc"}  # even slab modes, TE-like
OPTICAL_WINDOW = (60e12, 300e12)
MECHANICAL_WINDOW = (0.0, 11e9)
INSIDE_OPTICAL_GAP, INSIDE_MECHANICAL_GAP = 210e12, 8.2e9  # the gaps are the ones that contain these


def crystal_gaps(
    crystal: SnowflakeCrystal, level: str = "smoke", backend: str = "auto"
) -> tuple[tuple[float, float], tuple[float, float], Model, Bands, Bands]:
    """The optical pseudo-gap and the full mechanical gap (Hz) of a crystal, and the Bands they come from.

    Parameters
    ----------
    crystal : SnowflakeCrystal
        The crystal, e.g. ``snowflake.published("SafaviNaeini2014_fig1")``.
    level : {"smoke", "full"}, default "smoke"
        The mesh preset and the steps per leg of Γ-M-K-Γ: ``"smoke"`` with Γ, M and K only (about 15 s on 4 threads),
        or ``"full"``, the "fine" mesh with 8 steps for the optics and 10 for the mechanics (for a simulation
        computer).
    backend : str, default "auto"
        The direct solver: ``"auto"`` or one of ``linalg.direct.BACKENDS``.

    Returns
    -------
    optical_gap : tuple of float
        The (low, high) in Hz of the gap of the even slab modes that contains 210 THz, or (nan, nan).
    mechanical_gap : tuple of float
        The (low, high) in Hz of the gap of both classes together that contains 8.2 GHz, or (nan, nan).
    model : Model
        The meshed cell.
    optics : Bands
        The optical bands.
    mechanics : Bands
        The mechanical bands.
    """
    from ..solve.eigen import bloch

    settings = LEVELS[level]
    model = snowflake.unit_cell(crystal).mesh(settings["preset"], quiet=True)
    optics = bloch.solve(
        model,
        k=bloch.path("Γ", "M", "K", "Γ", n=settings["optical_steps"]),
        physics="optics",
        symmetry=OPTICAL_CLASS,
        window=OPTICAL_WINDOW,
        backend=backend,
        quiet=True,
    )
    mechanics = bloch.solve(
        model,
        k=bloch.path("Γ", "M", "K", "Γ", n=settings["mechanical_steps"]),
        physics="mechanics",
        window=MECHANICAL_WINDOW,
        backend=backend,
        quiet=True,
    )
    optical_gap = optics.gap_containing(INSIDE_OPTICAL_GAP) or (np.nan, np.nan)
    every_class = np.hstack([mechanics.frequencies(label) for label in mechanics.labels])
    mechanical_gap = next(
        (
            (low, high)
            for low, high in band_gaps(every_class, upper=MECHANICAL_WINDOW[1])
            if low < INSIDE_MECHANICAL_GAP < high
        ),
        (np.nan, np.nan),
    )
    return optical_gap, mechanical_gap, model, optics, mechanics


def run_unit_cell(level: str = "smoke", backend: str = "auto", text_radius: bool = False) -> BenchmarkReport:
    """Solve the crystal's bands (r = 200 nm) and compare the gaps with the paper.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        The mesh preset and the steps per leg of Γ-M-K-Γ: ``"smoke"`` with Γ, M and K only (about 15 s on 4 threads),
        or ``"full"``, the "fine" mesh with 8 steps for the optics and 10 for the mechanics (for a simulation
        computer). Also the tolerances.
    backend : str, default "auto"
        The direct solver: ``"auto"`` or one of ``linalg.direct.BACKENDS``.
    text_radius : bool, default False
        Also solve r = 210 nm, the radius of the paper's text, and report its gaps (not pass/fail).

    Returns
    -------
    BenchmarkReport
        The edges of the two gaps against the paper; the `Bands` under ``results`` ("optics", "mechanics").
    """
    reference = references("safavi_naeini2014_crystal")
    tolerances = reference[level]
    source = "Safavi-Naeini 2014, p. 1"
    optical_gap, mechanical_gap, model, optics, mechanics = crystal_gaps(
        snowflake.published("SafaviNaeini2014_fig1"), level, backend
    )
    (opt_lo, opt_hi), (mech_lo, mech_hi) = reference["optical_pseudo_gap_THz"], reference["mechanical_gap_GHz"]
    report = BenchmarkReport("safavi_naeini2014_crystal", level)
    optical, mechanical = tolerances["optical_rel_tol"], tolerances["mechanical_rel_tol"]
    report.comparisons = [
        Comparison("optical pseudo-gap, lower edge (Hz)", optical_gap[0], opt_lo * 1e12, optical, source),
        Comparison("optical pseudo-gap, upper edge (Hz)", optical_gap[1], opt_hi * 1e12, optical, source),
        Comparison("mechanical gap, lower edge (Hz)", mechanical_gap[0], mech_lo * 1e9, mechanical, source),
        Comparison("mechanical gap, upper edge (Hz)", mechanical_gap[1], mech_hi * 1e9, mechanical, source),
    ]
    report.notes = {
        "mesh": model.report.status_line(),
        "optical unknowns": optics.classes[optics.labels[0]]["unknowns"],
        "mechanical unknowns": mechanics.classes[mechanics.labels[0]]["unknowns"],
    }
    if text_radius:
        text_optical, text_mechanical, *_ = crystal_gaps(snowflake.published("SafaviNaeini2014"), level, backend)
        report.notes["r = 210 nm (the text's radius, not pass/fail)"] = (
            f"optical {text_optical[0] / 1e12:.1f}-{text_optical[1] / 1e12:.1f} THz, "
            f"mechanical {text_mechanical[0] / 1e9:.3f}-{text_mechanical[1] / 1e9:.3f} GHz"
        )
    report.results = {"optics": optics, "mechanics": mechanics}
    return report
