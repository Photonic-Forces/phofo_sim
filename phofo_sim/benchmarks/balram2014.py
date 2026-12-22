"""Benchmark: g0 of a GaAs microdisk, against Balram et al. 2014: moving boundary and photoelastic of the same sign.

A free GaAs disk, R = 1 µm, t = 220 nm; its TE1,m whispering-gallery mode near 1550 nm and its radial breathing
mode. The paper: in disks MB and PE are "comparable in magnitude, and of the same sign" (p. 417), about
168 + 198 = 370 kHz at R = 1 µm (read off its figure), while in its optimized nanobeams they have opposite signs.
A disk is fully given by R and t, so it is the cleanest check of the signs.

Compared (references.toml, [balram2014_disk]): whether MB and PE have the same sign (pass/fail, exactly), and
``|g_MB|``, ``|g_PE|`` and g0 within the tolerance of the digitized values. Reported: the mode's m, its frequency
and Q, the breathing frequency.

Model: one octant (geom.disk), the optical class cos(m φ) with m odd (PEC on x = 0, PMC on y = 0 and z = 0: TE),
the mechanical class symmetric on all three planes. The other standing wave of the same m (sin) is degenerate and
has the same g0 with the breathing mode, which is round.

References
----------
Balram, Davanço, Lim, Song and Srinivasan, "Moving boundary and photoelastic coupling in GaAs optomechanical
resonators", Optica 1, 414 (2014).

Examples
--------
>>> from phofo_sim.benchmarks import balram2014
>>> print(balram2014.run_disk("smoke").table())
"""

from __future__ import annotations

import numpy as np

from .. import units
from ..geom import disk
from ..materials import GaAs
from . import BenchmarkReport, Comparison, references

LEVELS = {"smoke": "smoke", "full": "medium"}  # smoke: about 120k optical unknowns, 20 s on 4 threads
OPTICAL_CLASS = {"x": "pec", "y": "pmc", "z": "pmc"}
MECHANICAL_CLASS = {"x": "symmetric", "y": "symmetric", "z": "symmetric"}


def run_disk(level: str = "smoke", backend: str = "auto", quiet: bool = True) -> BenchmarkReport:
    """Solve the disk's TE1,m mode near 1550 nm and its breathing mode, and compare g0 with the paper.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        The mesh preset and the tolerance: ``"smoke"`` (about 120k optical unknowns, 20 s on 4 threads), or
        ``"full"``, the "medium" mesh.
    backend : str, default "auto"
        The direct solver: ``"auto"`` or one of ``linalg.direct.BACKENDS``.
    quiet : bool, default True
        No progress lines.

    Returns
    -------
    BenchmarkReport
        Whether MB and PE have the same sign, and ``|g_MB|``, ``|g_PE|`` and g0 against the paper; the modes and the
        mesh as notes; the results under "optics", "mechanics" and "coupling".

    Raises
    ------
    RuntimeError
        If no whispering-gallery mode (Q of 1e3 or more) is found near 1550 nm.
    """
    from ..physics import mechanics, optics
    from ..physics.optomechanics import g0
    from ..results.coupling import CouplingTable, khz

    reference = references("balram2014_disk")
    tolerance = reference[level]["g_rel_tol"]
    source = "Balram 2014, disks (digitized)"
    design = disk.Disk(reference["radius_um"], 0.220, name="Balram 2014")
    model = disk.microdisk(design, material=GaAs()).mesh(LEVELS[level], quiet=quiet)

    target = units.SPEED_OF_LIGHT / (reference["optical_wavelength_nm"] * 1e-9)
    optical = optics.solve(model, near=target, n_modes=4, symmetry=OPTICAL_CLASS, quiet=quiet, backend=backend)
    whispering = optical.select(q_min=1e3)
    if not len(whispering):
        raise RuntimeError("No whispering-gallery mode found near 1550 nm:\n" + optical.table())
    nearest = int(np.argmin(np.abs(whispering.frequencies.real - target)))
    optical_mode = whispering[nearest : nearest + 1]

    breathing = model.structure.nominal["mechanics"]
    mechanical = mechanics.solve(
        model, window=(0.7 * breathing, 1.3 * breathing), n_modes=4, symmetry=MECHANICAL_CLASS, quiet=quiet,
        backend=backend,
    )  # fmt: skip
    coupling = g0(optical_mode, mechanical, quiet=quiet)
    row = max(coupling.rows, key=CouplingTable.g0)
    same = CouplingTable.same_sign(row)

    report = BenchmarkReport("balram2014_disk", level)
    report.comparisons = [
        Comparison("MB and PE of the same sign (1 = yes)", 1.0 if same else 0.0, 1.0, 0.0, "Balram 2014, p. 417"),
        Comparison("|g_MB|/2π (kHz)", khz(row["g_mb"]), reference["g_mb_kHz"], tolerance, source),
        Comparison("|g_PE|/2π (kHz)", khz(row["g_pe"]), reference["g_pe_kHz"], tolerance, source),
        Comparison("g0/2π (kHz)", CouplingTable.g0(row) / 1e3, reference["g0_kHz"], tolerance, source),
    ]
    mode = optical_mode[0]
    m = model.structure.selectors["azimuthal_order"](model, mode)
    report.notes = {
        "optical mode": (
            f"TE1,{m} at {mode.frequency.real / 1e12:.3f} THz ({units.SPEED_OF_LIGHT / mode.frequency.real * 1e9:.1f} nm), "
            f"Q {mode.Q:.3g}"
        ),
        "breathing mode": f"{row['mechanical_frequency'].real / 1e9:.4f} GHz (thin-disk estimate {breathing / 1e9:.4f})",
        "|g_MB| surface form (kHz)": f"{khz(row['g_mb_surface']):.1f}",
        "mesh": model.report.status_line(),
    }
    report.results = {"optics": optical, "mechanics": mechanical, "coupling": coupling}
    return report
