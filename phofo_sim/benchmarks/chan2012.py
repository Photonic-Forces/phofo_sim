"""Benchmark: the band gaps of the Chan et al. 2012 nanobeam mirror cell, against the paper's own simulation.

The mirror cell is fully published: (a, t, w, hx, hy) = (436, 220, 529, 165, 366) nm with hx, hy the full axes of
the hole, and (C11, C12, C44) = (166, 64, 80) GPa.

Compared (references.toml, [chan2012_unit_cell]; values read off Fig. 1c, e, so a few % uncertain):

- optical "quasi-gap at X for y-symmetric modes", about 174-207 THz. Chan's y-symmetric optical modes are those
  with E_y even across y = 0, which is PEC on y = 0, and TE-like (PMC on z = 0). (By the vector-field
  convention of phofo_sim/model they are "odd" in y; the benchmark uses the explicit names.)
- mechanical gap of the y- and z-symmetric modes, about 3.05-5.7 GHz, over the whole path from Γ to X
- the breathing band, which starts at about 6.1 GHz at Γ

Cross-check, reported only and never pass/fail: the group's earlier band model
(the group's files, unpublished), with w = 530 nm and n = 3.48. Its gaps are in references.toml, read
once from the model's exports, so the benchmark needs no file outside the package.

References
----------
Chan, Safavi-Naeini, Hill, Meenehan and Painter, "Optimized optomechanical crystal cavity with acoustic radiation
shield", Appl. Phys. Lett. 101, 081115 (2012).

Examples
--------
>>> from phofo_sim.benchmarks import chan2012
>>> print(chan2012.run_unit_cell("smoke").table())
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from ..geom import nanobeam
from ..materials import Silicon
from . import BenchmarkReport, Comparison, references

if TYPE_CHECKING:
    from collections.abc import Mapping
    from typing import Any

LEVELS = {
    #           mesh preset, steps from Γ to X for the mechanical bands
    "smoke": dict(preset="smoke", steps=8),  # about 15k optical and 3k mechanical unknowns: seconds
    "full": dict(preset="fine", steps=20),  # for a simulation computer
}

OPTICAL_CLASS = {"y": "pec", "z": "pmc"}  # Chan's "y-symmetric", TE-like
MECHANICAL_CLASS = {"y": "symmetric", "z": "symmetric"}  # Chan's "y- and z-symmetric"
OPTICAL_WINDOW = (140e12, 260e12)
MECHANICAL_WINDOW = (0.0, 8e9)
CAVITY_OPTICAL, CAVITY_MECHANICAL = 194e12, 5.16e9  # the cavity modes sit in these gaps


def chan_silicon() -> Silicon:
    """Silicon as Chan 2012 states it: (C11, C12, C44) = (166, 64, 80) GPa; n at 1550 nm and 295 K.

    Returns
    -------
    Silicon
        Silicon with that stiffness.
    """
    return Silicon(stiffness=(166e9, 64e9, 80e9)).cite("(C11, C12, C44)", "Chan et al., APL 101, 081115 (2012)")


def run_unit_cell(level: str = "smoke", backend: str = "auto") -> BenchmarkReport:
    """Solve the mirror cell's bands and compare the gaps with the paper.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        The mesh preset and the steps from Γ to X for the mechanical bands: ``"smoke"`` with 8 steps (about 15k
        optical and 3k mechanical unknowns: seconds), or ``"full"``, the "fine" mesh with 20 steps (for a simulation
        computer). Also the tolerance.
    backend : str, default "auto"
        The direct solver: ``"auto"`` or one of ``linalg.direct.BACKENDS``.

    Returns
    -------
    BenchmarkReport
        The edges of the optical gap at X and of the mechanical gap, and the breathing band at Γ, against the paper;
        the cross-check among the notes; the `Bands` under ``results`` ("optics", "mechanics").
    """
    from ..solve.eigen import bloch

    settings = LEVELS[level]
    reference = references("chan2012_unit_cell")
    tolerance = reference[level]["relative_tolerance"]
    source = "Chan 2012, Fig. 1 (digitized)"

    cell = nanobeam.unit_cell(nanobeam.published("Chan2012"), "mirror", material=chan_silicon())
    model = cell.mesh(settings["preset"], quiet=True)

    optics = bloch.solve(
        model, k="X", physics="optics", symmetry=OPTICAL_CLASS, window=OPTICAL_WINDOW, backend=backend, quiet=True
    )
    optical_low, optical_high = optics.gap_at("X", around=CAVITY_OPTICAL)
    mechanics = bloch.solve(
        model,
        k=bloch.path("Γ", "X", n=settings["steps"]),
        physics="mechanics",
        symmetry=MECHANICAL_CLASS,
        window=MECHANICAL_WINDOW,
        backend=backend,
        quiet=True,
    )
    gap = mechanics.gap_containing(CAVITY_MECHANICAL) or (np.nan, np.nan)
    at_gamma = mechanics.frequencies()[mechanics.nearest_k("Γ")]
    above_gap = at_gamma[np.isfinite(at_gamma) & (at_gamma > gap[1])] if np.isfinite(gap[1]) else []
    breathing = float(above_gap.min()) if len(above_gap) else np.nan

    (opt_lo, opt_hi), (mech_lo, mech_hi) = reference["optical_gap_at_X_THz"], reference["mechanical_gap_GHz"]
    report = BenchmarkReport("chan2012_unit_cell", level)
    report.comparisons = [
        Comparison("optical gap at X, lower edge (Hz)", _or_nan(optical_low), opt_lo * 1e12, tolerance, source),
        Comparison("optical gap at X, upper edge (Hz)", _or_nan(optical_high), opt_hi * 1e12, tolerance, source),
        Comparison("mechanical gap, lower edge (Hz)", gap[0], mech_lo * 1e9, tolerance, source),
        Comparison("mechanical gap, upper edge (Hz)", gap[1], mech_hi * 1e9, tolerance, source),
        Comparison(
            "breathing band at Γ (Hz)", breathing, reference["breathing_band_at_gamma_GHz"] * 1e9, tolerance, source
        ),
    ]
    report.notes = {
        "mesh": model.report.status_line(),
        "optical unknowns": optics.classes[optics.labels[0]]["unknowns"],
        "mechanical unknowns": mechanics.classes[mechanics.labels[0]]["unknowns"],
        "the group's earlier model (cross-check, not pass/fail)": group_crosscheck(reference),
    }
    report.results = {"optics": optics, "mechanics": mechanics}
    return report


CAVITY_LEVELS = {
    "smoke": "smoke",  # about 345k optical unknowns per class, 4 GB for each factorization, 3-4 minutes
    "full": "medium",  # for a simulation computer
}


def run_cavity(
    level: str = "smoke",
    backend: str = "auto",
    design_changes: Mapping[str, Any] | None = None,
    quiet: bool = True,
    **cavity_options: Any,
) -> BenchmarkReport:
    """The Chan 2012 cavity: optical and mechanical modes and g0, against the paper's simulation.

    The optical mode: of the y-symmetric TE-like modes (PEC on y = 0, PMC on z = 0, both classes on x = 0), the
    highest-Q one confined in the defect with envelope order 0. The mechanical mode: of the modes symmetric about
    all three planes and confined in the defect, the one with the largest g0 with that optical mode.

    Compared with the paper (references.toml, [chan2012_cavity]): the two frequencies, m_eff, ``|g_PE|`` and
    ``|g_MB|``. Reported only: Q_o, g0 and whether MB and PE add. The paper gives MB and PE opposite signs
    (g0 = 950 - 90 kHz); our code and the group's earlier model both find them adding (VALIDATION.md), so that is not a
    pass criterion until a better-documented reference settles it.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        The mesh preset and the tolerances: ``"smoke"`` (about 345k optical unknowns per class, 4 GB for each
        factorization, 3-4 minutes), or ``"full"``, the "medium" mesh (for a simulation computer).
    backend : str, default "auto"
        The direct solver: ``"auto"`` or one of ``linalg.direct.BACKENDS``.
    design_changes : dict, optional
        Changes to the published design, e.g. ``{"total_holes": 14}`` for a longer mirror.
    quiet : bool, default True
        No progress lines.
    **cavity_options
        Passed on to ``nanobeam.cavity``, e.g. ``pml_shape="box"``, ``pml_mesh="tetrahedra"``, ``air=1.0``.

    Returns
    -------
    BenchmarkReport
        The comparisons with the paper; what is reported only, as notes; the results under "optics", "mechanics" and
        "coupling".

    Raises
    ------
    RuntimeError
        If no confined fundamental optical mode, or no confined mechanical mode, is found.
    """
    from ..physics import mechanics, optics
    from ..physics.optomechanics import g0
    from ..results.coupling import CouplingTable, khz

    reference = references("chan2012_cavity")
    tolerances = reference[level]
    source = "Chan 2012, p. 081115-3 (simulated)"
    design = nanobeam.published("Chan2012").replace(**(design_changes or {}))
    structure = nanobeam.cavity(design, material=chan_silicon(), **cavity_options)
    model = structure.mesh(CAVITY_LEVELS[level], quiet=quiet)

    optical_classes = [{"x": x, **OPTICAL_CLASS} for x in ("pec", "pmc")]
    optical = optics.solve(
        model, near=CAVITY_OPTICAL, n_modes=6, symmetry=optical_classes, quiet=quiet, backend=backend
    )
    candidates = optical.select(q_min=1e3, defect_fraction=(0.5, 1.0), envelope_order=0)
    if not len(candidates):
        raise RuntimeError("No confined fundamental optical mode found:\n" + optical.table())
    best = int(np.argmax(candidates.quality_factors))
    optical_mode = candidates[best : best + 1]

    mechanical_class = {"x": "symmetric", **MECHANICAL_CLASS}
    found = mechanics.solve(
        model, window=(4.5e9, 5.7e9), n_modes=8, symmetry=mechanical_class, quiet=quiet, backend=backend
    )
    mechanical = found.select(q_min=1e3, defect_fraction=(0.5, 1.0))
    if not len(mechanical):
        raise RuntimeError("No confined mechanical mode found:\n" + found.table())
    coupling = g0(optical_mode, mechanical, quiet=quiet, backend=backend)
    row = max(coupling.rows, key=CouplingTable.g0)

    report = BenchmarkReport("chan2012_cavity", level)
    report.comparisons = [
        Comparison(
            "optical frequency (Hz)",
            row["optical_frequency"].real,
            reference["optical_frequency_THz"] * 1e12,
            tolerances["frequency_rel_tol"],
            source,
        ),
        Comparison(
            "mechanical frequency (Hz)",
            row["mechanical_frequency"].real,
            reference["mechanical_frequency_GHz"] * 1e9,
            tolerances["frequency_rel_tol"],
            source,
        ),
        Comparison(
            "effective mass (fg)",
            row["effective_mass"] * 1e18,
            reference["effective_mass_fg"],
            tolerances["mass_rel_tol"],
            source,
        ),
        Comparison("|g_PE|/2π (kHz)", khz(row["g_pe"]), abs(reference["g_pe_kHz"]), tolerances["g_pe_rel_tol"], source),
        Comparison("|g_MB|/2π (kHz)", khz(row["g_mb"]), abs(reference["g_mb_kHz"]), tolerances["g_mb_rel_tol"], source),
    ]
    report.notes = {
        "g0/2π (kHz), reported only": f"{CouplingTable.g0(row) / 1e3:.1f}, paper {reference['g0_kHz']:.0f}",
        "MB and PE, reported only": (
            f"{'add' if CouplingTable.same_sign(row) else 'partly cancel'}; the paper has them partly cancel, the "
            f"group's earlier model adds them ({reference['group_g_mb_kHz']} + {reference['group_g_pe_kHz']} = "
            f"{reference['group_g0_kHz']} kHz)"
        ),
        "|g_MB| surface form (kHz)": f"{khz(row['g_mb_surface']):.1f}",
        "optical Q, reported only": f"{abs(optical_mode[0].Q):.3g}, paper {reference['optical_Q']:.2g}",
        "mesh": model.report.status_line(),
    }
    report.results = {"optics": optical, "mechanics": mechanical, "coupling": coupling}
    return report


def _or_nan(value: float | None) -> float:
    return np.nan if value is None else value


def group_crosscheck(reference: Mapping[str, Any]) -> str:
    """The same gaps from the group's earlier band model, as text (references.toml, [chan2012_unit_cell]).

    Parameters
    ----------
    reference : dict
        The entry of references.toml: ``references("chan2012_unit_cell")``.

    Returns
    -------
    str
        One line with that model's optical gap at X in THz and its mechanical gap in GHz.
    """
    optical, mechanical = reference["group_optical_gap_at_X_THz"], reference["group_mechanical_gap_GHz"]
    return (
        f"w = 530 nm, n = 3.48, 11 k points: optical gap at X {optical[0]:.1f}-{optical[1]:.1f} THz, "
        f"mechanical gap {mechanical[0]:.3f}-{mechanical[1]:.3f} GHz"
    )
