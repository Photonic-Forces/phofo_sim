r"""Benchmark: the band gaps of the corrugated nanobeam cell of Pennec et al. 2011, the cell of A. Martínez's group's
optomechanical crystals, against the published simulations.

The cell (Pennec p. 7, Oudich Fig. 1a): a = 500 nm, a square block of the beam (w = a) with a round hole (r = 0.3a)
and on each side a stub 0.5a long along the beam reaching a beyond its edge (3a tip to tip), t = 0.44a = 220 nm.
Silicon is cubic, (C11, C12, C44) = (165.7, 63.9, 79.62) GPa, ρ = 2331 kg/m³, n = 3.47 (Pennec p. 2); the crystal's
orientation is not given: here [100] along the beam (BENCHMARK_DATA.md).

Compared (references.toml, [pennec2011_unit_cell]; numbers stated in the papers' text):

- the full phononic gap, 3.54-4.11 GHz (Oudich p. 3): over all four symmetry classes, from Γ to X
- the lower edge of the photonic "oe" gap, 0.270 in reduced frequency a/λ (Pennec p. 6): the top of the lowest
  band at X in the class with E_y even across y = 0 (PEC on y = 0) and TE-like (PMC on z = 0). Pennec's "oe"
  is odd about the plane across the beam's width and even about its mid-plane by the vector-field convention;
  the lowest band of the cell is in this class, as Pennec's first branch is "oe".

Reported only: Pennec's own phononic gap, 0.306-0.355 in units of c_t / a (c_t = 5844 m/s: 3.58-4.15 GHz), and the
upper edge of the "oe" gap, 0.337. This class has a flat band at about 0.29 (a stub mode) that Pennec's diagram does
not show, so the upper edge is not compared; Mercadé et al. 2020's TE bands of a cell like it show that band too
(VALIDATION.md).

References
----------
Pennec, Djafari-Rouhani, Li, Escalante, Martínez, Benchabane, Laude and Papanikolaou, "Band gaps and cavity modes in
dual phononic and photonic strip waveguides", AIP Advances 1, 041901 (2011); the same cell in Oudich et al.,
"Optomechanic interaction in a corrugated phoxonic nanobeam cavity", Phys. Rev. B 89, 245122 (2014), Fig. 1.

Examples
--------
>>> from phofo_sim.benchmarks import pennec2011
>>> print(pennec2011.run_unit_cell("smoke").table())
"""

from __future__ import annotations

import numpy as np

from ..geom import corrugated_nanobeam
from ..materials import Material, cubic_voigt_matrix, rotate_voigt_about_z
from ..materials.base import Constant
from ..units import SPEED_OF_LIGHT
from . import BenchmarkReport, Comparison, references

LEVELS = {
    #           mesh preset, steps from Γ to X for the mechanical bands
    "smoke": dict(preset="smoke", steps=16),  # a few thousand unknowns: seconds
    "full": dict(preset="fine", steps=24),  # for a simulation computer
}

PERIOD = 0.5  # µm
OPTICAL_CLASS = {"y": "pec", "z": "pmc"}  # Pennec's "oe": E_y even across y = 0, TE-like
OPTICAL_WINDOW = (100e12, 260e12)
MECHANICAL_WINDOW = (2.0e9, 6.0e9)
GAP_CENTRE = 3.8e9  # the full phononic gap is the one containing this
STIFFNESS = (165.7e9, 63.9e9, 79.62e9)  # Pa, (C11, C12, C44)


def design() -> corrugated_nanobeam.CorrugatedDesign:
    """The cell as a CorrugatedDesign (two cells; unit_cell takes the mirror one).

    Returns
    -------
    CorrugatedDesign
        The design, with the period a = 0.5 µm.
    """
    a = PERIOD
    return corrugated_nanobeam.CorrugatedDesign.from_cells(
        spacing=(a, a),
        radius=0.3 * a,
        hx=0.5 * a,
        hy=a,
        width=a,
        thickness=0.44 * a,
        name="Pennec2011",
        source="Pennec et al., AIP Advances 1, 041901 (2011), p. 7; Oudich et al., PRB 89, 245122 (2014), Fig. 1",
    )


def material(orientation: float = 0.0) -> Material:
    """Silicon as Pennec et al. take it: cubic, [100] at `orientation` degrees from the beam.

    Parameters
    ----------
    orientation : float, default 0.0
        The angle in degrees between [100] and the beam, about z. Their orientation is not stated; 0 here, 45 for
        [110] along the beam.

    Returns
    -------
    Material
        Silicon with Pennec's stiffness, density and refractive index.
    """
    source = "Pennec et al. 2011, p. 2"
    return Material(
        f"Si (Pennec 2011, [100] at {orientation:g}° from x)",
        permittivity=3.47**2,
        density=2331.0,
        stiffness=rotate_voigt_about_z(cubic_voigt_matrix(*STIFFNESS), orientation),
        constants=[
            Constant("refractive index", 3.47, "", source),
            Constant("(C11, C12, C44)", STIFFNESS, "Pa", source + f"; [100] at {orientation:g}° from x, assumed"),
            Constant("density", 2331.0, "kg/m³", source),
        ],
    )


def run_unit_cell(level: str = "smoke", backend: str = "auto", silicon: Material | None = None) -> BenchmarkReport:
    """Solve the cell's bands and compare the gaps with the papers.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        The mesh preset and the steps from Γ to X for the mechanical bands: ``"smoke"`` with 16 steps (a few thousand
        unknowns: seconds), or ``"full"``, the "fine" mesh with 24 steps (for a simulation computer). Also the
        tolerance.
    backend : str, default "auto"
        The direct solver: ``"auto"`` or one of ``linalg.direct.BACKENDS``.
    silicon : Material, optional
        Another Material (default ``material()``: [100] along the beam), e.g. ``material(45)`` for [110].

    Returns
    -------
    BenchmarkReport
        The edges of the full phononic gap and the lower edge of the "oe" gap against the papers; what is reported
        only, as notes; the `Bands` under ``results`` ("optics", "mechanics").
    """
    from ..solve.eigen import bloch

    settings = LEVELS[level]
    reference = references("pennec2011_unit_cell")
    tolerance = reference[level]["relative_tolerance"]
    reduced = SPEED_OF_LIGHT / (PERIOD * 1e-6)  # Hz per unit of a/λ

    cell = corrugated_nanobeam.unit_cell(design(), "mirror", material=silicon or material())
    model = cell.mesh(settings["preset"], quiet=True)
    mechanics = bloch.solve(
        model,
        k=bloch.path("Γ", "X", n=settings["steps"]),
        physics="mechanics",
        window=MECHANICAL_WINDOW,
        backend=backend,
        quiet=True,
    )
    gap = mechanics.full_gap(GAP_CENTRE)
    optics = bloch.solve(
        model, k="X", physics="optics", symmetry=OPTICAL_CLASS, window=OPTICAL_WINDOW, backend=backend, quiet=True
    )
    at_x = np.sort(np.real(optics.frequencies()[0]))
    at_x = at_x[np.isfinite(at_x)]
    lowest = float(at_x[0]) if len(at_x) else np.nan

    (mech_lo, mech_hi), oe_low = reference["full_phononic_gap_GHz"], reference["oe_gap_reduced"][0]
    oudich, pennec = "Oudich 2014, p. 3 (text)", "Pennec 2011, p. 6 (text)"
    report = BenchmarkReport("pennec2011_unit_cell", level)
    report.comparisons = [
        Comparison("full phononic gap, lower edge (Hz)", gap[0], mech_lo * 1e9, tolerance, oudich),
        Comparison("full phononic gap, upper edge (Hz)", gap[1], mech_hi * 1e9, tolerance, oudich),
        Comparison("oe gap, lower edge: lowest band at X (a/λ)", lowest / reduced, oe_low, tolerance, pennec),
    ]
    c_t = reference["transverse_sound_speed_m_per_s"]
    pennec_gap = [v * c_t / (PERIOD * 1e-6) / 1e9 for v in reference["pennec_phononic_gap_reduced"]]
    report.notes = {
        "mesh": model.report.status_line(),
        "silicon": (silicon or material()).name,
        "Pennec's phononic gap (reported only)": f"{pennec_gap[0]:.3f}-{pennec_gap[1]:.3f} GHz "
        f"(0.306-0.355 c_t/a); ours {gap[0] / 1e9:.3f}-{gap[1] / 1e9:.3f} GHz",
        "oe class at X (a/λ)": f"{np.round(at_x / reduced, 3).tolist()}; Pennec's upper edge "
        f"{reference['oe_gap_reduced'][1]} is not compared: this class has a flat stub band near 0.29 "
        "(module docstring)",
        "optical unknowns": optics.classes[optics.labels[0]]["unknowns"],
        "mechanical unknowns": mechanics.classes[mechanics.labels[0]]["unknowns"],
    }
    report.results = {"optics": optics, "mechanics": mechanics}
    return report
