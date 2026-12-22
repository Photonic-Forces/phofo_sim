r"""Benchmark: the sliced photonic crystal nanobeam of Leijssen, La Gala, Freisem, Muhonen & Verhagen, Nat. Commun.
8, 16024 (2017), doi 10.1038/ncomms16024 (the device of Muhonen et al., PRL 123, 113601 (2019) too), against the
paper's simulated values and its measured wavelength, with the group's earlier models of the fabricated beam as a
cross-check that decides nothing (BENCHMARK_DATA.md, "The group's published sliced nanobeams").

``run("smoke")``
    The optical cavity mode, the in-plane flexural modes, and g0 between them.

The paper gives the simulated g0/2π = 35 MHz, m_eff = 1.5 pg, x_zpf = 43 fm and dω_c/dx = 0.8 THz/nm, but not the
geometry. That is in the group's files of the fabricated beam (unpublished): the Mar16-3 beam, its hole table and
the finite-element models it was simulated with. BENCHMARK_DATA.md, "The group's published sliced nanobeams", has the
parameters read from them.

* the beam: 16 µm long, 650 nm wide, 250 nm thick; rails of 120 nm, a slit of 45 nm between the outermost holes;
  16 trapezoidal holes on each side of a tooth at the centre, a 5-hole taper and the 5% double period of the
  paper's outcoupling grating (HOLES);
* its supports: each end on a bar 0.4 µm wide and 9 µm long in front of a 3 x 9 µm hole in a pad 18.8 x 15 µm, and
  two bars 1 µm wide along the beam joining the pads at ``|y| = 6.5`` to 7.5 µm;
* the pads undercut by 3.8 µm from their edges and from the hole: what is left, 7.8 x 7.4 µm, is the anchor.
  The model's fixed faces are given only by number, so here the device is clamped on the anchor's edges [derived: the
  undercut leaves exactly that rectangle on the oxide];
* isotropic silicon as the paper's simulation has it (shared.isotropic_silicon). The paper's g0 is the
  moving-boundary part (the models have no photoelastic constants), and that is what is compared. The photoelastic
  part is reported beside it, with silicon's p11, p12 (PHOTOELASTIC; p44 then (p11 - p12) / 2 = -0.0555 for its
  -0.051).

The results stored in those models: the optical cavity mode at 203.56 THz with Im f = 4.31 GHz (Q 2.4e4; the
paper's "simulated optical decay 8.8 GHz" is 2 Im f), and 24 mechanical modes of the whole device from 3.2405 MHz
(MECH_GROUP_MHZ), which include those of the pads and the bars. Measured: 1457.5 nm, two in-plane modes near 3.3
MHz, g0/2π = 24.7 and 25.4 MHz.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from ..geom import sliced_nanobeam
from ..units import SPEED_OF_LIGHT
from . import BenchmarkReport, Comparison, references
from .shared import isotropic_silicon, one_side

if TYPE_CHECKING:
    from typing import Any

    from ..model import Structure

SOURCE = "Leijssen et al. 2017; the group's files of the fabricated beam (unpublished)"
# x of each hole from the centre, and its half length at the slit (hwt) and at its floor (hws), µm: the .csv and
# xh01..16, hwt01..16, hws01..16 of the group's earlier models
HOLES = dict(
    position=(0.21735, 0.65375, 1.0955, 1.547, 2.0153, 2.534, 3.0527, 3.5714, 4.09, 4.6087, 5.1274, 5.6461, 6.1647,
              6.6834, 7.2021, 7.7208),
    hole_halfwidth=(0.14707, 0.13327, 0.14802, 0.13511, 0.15159, 0.14327, 0.15835, 0.14327, 0.15835, 0.14327,
                    0.15835, 0.14327, 0.15835, 0.14327, 0.15835, 0.14327),
    hole_edgehalfwidth=(0.10143, 0.092442, 0.1045, 0.098426, 0.11614, 0.125, 0.13816, 0.125, 0.13816, 0.125,
                        0.13816, 0.125, 0.13816, 0.125, 0.13816, 0.125),
)  # fmt: skip
LENGTH, WIDTH, THICKNESS, RAIL, GAP = 16.0, 0.65, 0.25, 0.12, 0.045
PAD, PAD_HOLE, BAR, UNDERCUT, CRUTCH = 15.0, (3.0, 9.0), 0.4, 3.8, 1.0  # µm: supportpadsq, the hole, supbeamwidth
OPTICAL_NEAR, MECHANICAL_NEAR = 203.6e12, 3.5e6
PHOTOELASTIC = (-0.094, 0.017)  # p11, p12 of silicon (Biegelsen 1974, Silicon's default set)
MECH_GROUP_MHZ = (3.2405, 3.5769, 3.7032, 3.7356, 4.9050, 6.5513, 6.8083, 7.0302, 10.157, 10.276)
LEVELS = {"smoke": "smoke", "full": "medium"}
OPTICAL_CLASSES = [{"x": x, "y": "pec", "z": "pmc"} for x in ("pec", "pmc")]  # E_y across the slit
# the strands moving apart and together (the slit opening): in the plane, even about the centre
MECHANICAL_CLASS = {"x": "symmetric", "y": "symmetric", "z": "symmetric"}


def design() -> sliced_nanobeam.SlicedDesign:
    """The fabricated Mar16-3 beam as a SlicedDesign: the holes on both sides of the centre.

    Returns
    -------
    SlicedDesign
        The beam, the same at -x and +x.
    """
    return sliced_nanobeam.SlicedDesign.mirrored(
        **HOLES,
        half_length=LENGTH / 2,
        width=WIDTH,
        gap=GAP,
        hole_width=WIDTH - 2 * RAIL,
        thickness=THICKNESS,
        name="Leijssen 2017 (Mar16-3)",
        source=SOURCE,
    )


def supports() -> tuple[
    list[tuple[float, float, float, float]],
    list[tuple[float, float, float, float]],
    list[tuple[float, float, float, float]],
]:
    """The supports, support holes and anchors of ``sliced_nanobeam.cavity``, from the group's earlier model.

    The pads, their holes and the crutches, and the anchors the undercut leaves, from that model's rectangles
    r49 to r53.

    Returns
    -------
    supports : list of tuple of 4 float
        The pads and the crutches, as rectangles (x_low, y_low, x_high, y_high) in µm.
    support_holes : list of tuple of 4 float
        The holes in the pads, as such rectangles.
    anchors : list of tuple of 4 float
        The anchors the undercut leaves, as such rectangles.
    """
    half, (hole_x, hole_y) = LENGTH / 2, PAD_HOLE
    pad_length = hole_x + 2 * BAR + PAD  # r49: from the beam's end outwards
    pads, holes, anchors = [], [], []
    for side in (-1, 1):
        pads.append(one_side(side, half, half + pad_length, -PAD / 2, PAD / 2))
        holes.append(one_side(side, half + BAR, half + BAR + hole_x, -hole_y / 2, hole_y / 2))
        inner = half + BAR + hole_x + UNDERCUT  # r53: the undercut from the hole and from the pad's outer edge
        anchors.append(one_side(side, inner, half + pad_length - UNDERCUT, -(PAD / 2 - UNDERCUT), PAD / 2 - UNDERCUT))
    crutches = [(-half, PAD / 2 - CRUTCH, half, PAD / 2), (-half, -PAD / 2, half, -PAD / 2 + CRUTCH)]
    return pads + crutches, holes, anchors


def structure(optical_holes: int | None = None) -> Structure:
    """The beam on its supports, as a Structure.

    Parameters
    ----------
    optical_holes : int, optional
        How many holes from the centre the air and the optical PML reach, as for ``sliced_nanobeam.cavity``.

    Returns
    -------
    Structure
        The device, of the isotropic silicon of the paper's simulation with the photoelastic constants PHOTOELASTIC.
    """
    pads, holes, anchors = supports()
    return sliced_nanobeam.cavity(
        design(),
        optical_holes=optical_holes,
        material=isotropic_silicon(photoelastic=PHOTOELASTIC),
        supports=pads,
        support_holes=holes,
        anchors=anchors,
        nominal={"optics": OPTICAL_NEAR, "mechanics": MECHANICAL_NEAR},
    )


def run(
    level: str = "smoke", quiet: bool = True, optical_holes: int | None = None, **solver_options: Any
) -> BenchmarkReport:
    """The optical cavity mode, the slit-opening flexural modes and g0, against the paper.

    The optical mode: of the modes with E_y across the slit confined in the defect, the one with the highest Q. The
    mechanical mode: of the in-plane modes in which the strands move apart, even about the centre, the one with the
    largest moving-boundary g0.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        The mesh preset and the tolerances: ``"smoke"``, or ``"full"``, the "medium" mesh.
    quiet : bool, default True
        No progress lines.
    optical_holes : int, optional
        How many holes from the centre the air and the optical PML reach, as for ``sliced_nanobeam.cavity``.
    **solver_options
        For ``optics.solve`` and ``mechanics.solve``, e.g. ``backend``.

    Returns
    -------
    BenchmarkReport
        The optical frequency against the measured one, and the moving-boundary g0, the effective mass, x_zpf and
        ``|dω/dx|`` against the paper's simulated ones; the group's earlier values among the notes;
        the results under "optics", "mechanics" and "coupling".

    Raises
    ------
    RuntimeError
        If no optical mode is confined in the defect.
    """
    from ..physics import mechanics, optics
    from ..physics.optomechanics import g0
    from ..results.coupling import CouplingTable

    reference = references("leijssen2017")
    tolerances = reference[level]
    model = structure(optical_holes).mesh(LEVELS[level], quiet=quiet)

    optical = optics.solve(model, near=OPTICAL_NEAR, n_modes=6, symmetry=OPTICAL_CLASSES, quiet=quiet, **solver_options)
    confined = optical.select(defect_fraction=(0.5, 1.0))
    if not len(confined):
        raise RuntimeError("No optical mode confined in the defect:\n" + optical.table())
    optical_mode = confined.highest_q()
    mechanical = mechanics.solve(
        model, near=MECHANICAL_NEAR, n_modes=8, symmetry=MECHANICAL_CLASS, quiet=quiet, **solver_options
    )
    coupling = g0(optical_mode, mechanical, quiet=quiet)
    row = max(coupling.rows, key=lambda r: abs(r["g_mb"]))
    g_mb = abs(row["g_mb"]) / (2 * np.pi)  # Hz

    f_o, q_o = row["optical_frequency"].real, abs(optical_mode[0].Q)
    g_x = g_mb / row["x_zpf"]  # Hz per m: |dω/dx| / 2π, moving boundary
    paper, measured = "Leijssen 2017, Sec. 2.1 (simulated)", "Leijssen 2017 (measured)"
    f_measured = SPEED_OF_LIGHT / (reference["measured_wavelength_nm"] * 1e-9)
    report = BenchmarkReport("leijssen2017", level)
    report.comparisons = [
        Comparison("optical frequency (THz)", f_o / 1e12, f_measured / 1e12, tolerances["optical_rel_tol"], measured),
        Comparison("g0/2π, moving boundary (MHz)", g_mb / 1e6, reference["g0_MHz"], tolerances["g0_rel_tol"], paper),
        Comparison("effective mass (pg)", row["effective_mass"] * 1e15, reference["effective_mass_pg"], tolerances["mass_rel_tol"], paper),
        Comparison("x_zpf (fm)", row["x_zpf"] * 1e15, reference["x_zpf_fm"], tolerances["mass_rel_tol"], paper),
        Comparison("|dω/dx|/2π (THz/nm)", g_x / 1e21, reference["domega_dx_THz_per_nm"], tolerances["g0_rel_tol"], paper),
    ]  # fmt: skip
    in_order = sorted(m.frequency.real / 1e6 for m in mechanical)
    report.notes = {
        "optical mode": f"{f_o / 1e12:.3f} THz ({SPEED_OF_LIGHT / f_o * 1e9:.1f} nm), Q {q_o:.3g}, κ/2π = f/Q = "
        f"{f_o / q_o / 1e9:.2f} GHz (paper: simulated decay 8.8 GHz)",
        "the earlier model (cross-check, not pass/fail)": f"{reference['group_optical_THz']:g} THz, Q 2.4e4; ours "
        f"{f_o / 1e12 / reference['group_optical_THz'] - 1:+.2%}",
        "mechanical mode": f"{row['mechanical_frequency'].real / 1e6:.4f} MHz (measured: two in-plane modes near 3.3 "
        f"MHz, g0/2π 24.7 and 25.4 MHz)",
        "g0/2π with the photoelastic part (MHz)": f"MB {g_mb / 1e6:.2f}, PE {abs(row['g_pe']) / 2 / np.pi / 1e6:.2f}, "
        f"total {CouplingTable.g0(row) / 1e6:.2f} (MB and PE "
        + ("of one sign" if np.sign(row["g_mb"].real) == np.sign(row["g_pe"].real) else "of opposite signs")
        + ")",
        "the class's modes (MHz)": ", ".join(f"{f:.4f}" for f in in_order),
        "the earlier model, all classes (MHz)": ", ".join(f"{f:g}" for f in MECH_GROUP_MHZ) + ", ...",
        "unknowns": str(model.degrees_of_freedom()),
        "mesh": model.report.status_line(),
    }
    report.results = {"optics": optical, "mechanics": mechanical, "coupling": coupling}
    return report
