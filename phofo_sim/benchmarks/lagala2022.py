r"""Benchmark: the single-mode sliced nanobeams of La Gala, Mathew, Neveu & Verhagen, J. Phys. D 55, 225101 (2022),
doi 10.1088/1361-6463/ac569d: the in-plane flexural modes of a sliced beam on notches of 0, 1, 3 and 10 µm, against
the measured frequencies (BENCHMARK_DATA.md, "The group's published sliced nanobeams"). Mechanics only.

``run("smoke")``
    The four notches, the 65 nm slit.
``run("smoke", gap=0.070)``
    The 70 nm slit of the same layout.

Two strands sharing their clamps make two first-order modes: the strands moving apart (differential, the slit
opening, "a" in the paper) and together (common, "b"). A notch, a narrow beam between the slit beam and its
support, softens the common mode much more than the differential one: the design that keeps one mode in the
optical measurement. The paper gives the layer (220 nm), the notches and, for the 10 µm notch, the measured a =
2.56 and b = 1.94 MHz (and the third-order differential c = 8.66 MHz, Fig. 5); its simulated frequencies are only
a plot (Fig. 5c). The geometry is from the layout of the fabricated devices (the group's files, unpublished).
BENCHMARK_DATA.md, "The group's published sliced nanobeams", has the devices and how they were read.

Compared: a/b at each notch against the paper's Fig. 5(c), the measured ΔΩ/Ω_mean averaged over three devices
(read by pixel, ±0.3%); the frequencies of the 10 µm notch against the paper's device, a only: the common mode is
a note, because under tension no stress fits it (VALIDATION.md).

* the beam: 2 x 15 µm long, 650 nm wide, 220 nm thick, rails of 120 nm, 29 trapezoidal holes on each side of a
  tooth at the centre (HOLES; cavity period 417.5 nm, mirror 512.7 nm, a -5% double period);
* the notch: 1/3 of the width (217 nm; the GDS 216 nm, the SEM of Fig. 4 about 240 nm), 0, 1, 3 or 10 µm long;
* the supports: at the end of each notch an arm 0.8 µm wide from y = -7 to +7 µm, with a square of 3.5 µm in each
  corner where it meets the bulk silicon at ``|y| = 7`` µm. The device is clamped where the arms and squares meet it
  [derived: the bulk's undercut is not known; it would soften the clamp].

The measured devices of the 0, 1 and 3 µm notches have the 70 nm slit and the 10 µm one the 65 nm slit, as read from
the layout's array; their magnification (1.00, 1.02 or 1.04, which scales in-plane frequencies by its
inverse) is not recorded [derived]. Cubic silicon with [100] along the beam (``Silicon()``), the group's orientation,
to which Leijssen 2017's measured modes point (VALIDATION.md). The isotropic silicon of the 2017 simulation
(shared.isotropic_silicon, E 170 GPa) puts the unstressed in-plane modes about 13% higher.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

from ..geom import sliced_nanobeam
from . import BenchmarkReport, Comparison, references
from .shared import one_side

if TYPE_CHECKING:
    from collections.abc import Sequence
    from typing import Any

    from ..materials import Material
    from ..model import Model, Structure
    from ..physics.mechanics import Release

SOURCE = "La Gala et al. 2022; the layout of the fabricated devices (the group's files, unpublished)"
# The 29 holes on each side (µm), from g65_n10_29htrapz_05htaper_dp-05.json (the same in every notch and slit)
HOLES = dict(
    position=(0.20893, 0.62827, 1.05225, 1.48475, 1.93171, 2.41677, 2.93085, 3.44493, 3.95901, 4.47309, 4.98717,
              5.50125, 6.01533, 6.52941, 7.04349, 7.55757, 8.07165, 8.58573, 9.09981, 9.61389, 10.12797, 10.64205,
              11.15613, 11.67021, 12.18429, 12.69837, 13.21245, 13.72653, 14.24061),
    hole_halfwidth=(0.10321, 0.11488, 0.10550, 0.11954, 0.11264) + (0.14034, 0.12698) * 12,
    hole_edgehalfwidth=(0.07945, 0.08894, 0.08263, 0.09541, 0.09256) + (0.12434, 0.11250) * 12,
)  # fmt: skip
HALF_LENGTH, WIDTH, THICKNESS, RAIL = 15.0, 0.65, 0.22, 0.12
ARM_WIDTH, ARM_REACH, CORNER, BULK = 0.8, 7.0, 3.5, 16.0  # µm: support_arms_width, distance_from_support, ...
NOTCH_WIDTH = WIDTH / 3  # µm, notch_width_fraction 1/3 of the layout
NOTCHES = (0.0, 1.0, 3.0, 10.0)


UNMATCHED_COMMON = (10.0,)  # notches whose measured common mode is a note, not a comparison (module docstring)
MECHANICAL_NEAR = 2.5e6
LEVELS = {"smoke": "smoke", "full": "medium"}
DIFFERENTIAL = {"x": "symmetric", "y": "symmetric", "z": "symmetric"}  # the strands move apart: the slit opens
COMMON = {"x": "symmetric", "y": "antisymmetric", "z": "symmetric"}  # the strands move together


def design(gap: float = 0.065) -> sliced_nanobeam.SlicedDesign:
    """The beam of the layout as a SlicedDesign.

    Parameters
    ----------
    gap : float, default 0.065
        The slit, in µm.

    Returns
    -------
    SlicedDesign
        The beam, the same at -x and +x.
    """
    return sliced_nanobeam.SlicedDesign.mirrored(
        **HOLES,
        half_length=HALF_LENGTH,
        width=WIDTH,
        gap=gap,
        hole_width=WIDTH - 2 * RAIL,
        thickness=THICKNESS,
        name=f"La Gala 2022, slit {gap * 1e3:.0f} nm",
        source=SOURCE,
    )


def supports(notch: float) -> tuple[list[tuple[float, float, float, float]], list[tuple[float, float, float, float]]]:
    """The supports and the anchors of ``sliced_nanobeam.cavity`` for a notch of `notch` µm.

    The supports are the arms and their corner squares, the anchors the bulk silicon they end in.

    Parameters
    ----------
    notch : float
        The length of the notch, in µm.

    Returns
    -------
    supports : list of tuple of 4 float
        The arms and their corner squares, as rectangles (x_low, y_low, x_high, y_high) in µm.
    anchors : list of tuple of 4 float
        The bulk silicon they end in, as such rectangles.
    """
    start = HALF_LENGTH + notch  # where the notch ends and the arm begins
    pieces = []
    for side in (-1, 1):
        pieces += [
            one_side(side, start, start + ARM_WIDTH, -ARM_REACH, ARM_REACH),
            one_side(side, start - CORNER, start, ARM_REACH - CORNER, ARM_REACH),
            one_side(side, start - CORNER, start, -ARM_REACH, -ARM_REACH + CORNER),
        ]
    reach = start + ARM_WIDTH
    anchors = [(-reach, ARM_REACH, reach, ARM_REACH + BULK), (-reach, -ARM_REACH - BULK, reach, -ARM_REACH)]
    return pieces, anchors


def silicon(film_stress: float | None = None) -> Material:
    """Cubic Si with [100] along the beam (x), its device layer's stress before release `film_stress` (Pa)."""
    from ..materials import Silicon

    return Silicon(orientation=0.0, film_stress=film_stress)


def structure(
    notch: float, gap: float = 0.065, film_stress: float | None = None, notch_width: float = NOTCH_WIDTH
) -> Structure:
    """The beam on a notch of `notch` µm, as a Structure.

    Parameters
    ----------
    notch : float
        The length of the notch, in µm.
    gap : float, default 0.065
        The slit, in µm.
    film_stress : float, optional
        The device layer's stress before release, in Pa.
    notch_width : float, default NOTCH_WIDTH
        The width of the notch, in µm.

    Returns
    -------
    Structure
        The beam, its notches and its supports.
    """
    pieces, anchors = supports(notch)
    return sliced_nanobeam.cavity(
        design(gap),
        notch_length=notch,
        notch_width=notch_width,
        material=silicon(film_stress),
        supports=pieces,
        anchors=anchors,
        nominal={"optics": sliced_nanobeam.NOMINAL["optics"], "mechanics": MECHANICAL_NEAR},
    )


def first_modes(
    model: Model, quiet: bool = True, prestress: Release | None = None, **solver_options: Any
) -> dict[str, list[float]]:
    """The lowest differential and common modes, in Hz.

    Parameters
    ----------
    model : Model
        The meshed device (`structure`).
    quiet : bool, default True
        No progress lines.
    prestress : Release, optional
        A Release (``mechanics.release``) of a stressed film, whose stress the modes then carry.
    **solver_options
        For ``mechanics.solve``, e.g. ``backend``.

    Returns
    -------
    dict of str to list of float
        The frequencies in Hz, in rising order, under "differential" and "common".
    """
    from ..physics import mechanics

    found = {}
    for name, symmetry, count in (("differential", DIFFERENTIAL, 4), ("common", COMMON, 3)):
        modes = mechanics.solve(
            model, near=1e6, n_modes=count, symmetry=symmetry, prestress=prestress, quiet=quiet, **solver_options
        )
        found[name] = sorted(m.frequency.real for m in modes)
    return found


def run(
    level: str = "smoke",
    gap: float = 0.065,
    notches: Sequence[float] = NOTCHES,
    film_stress: float | None = None,
    quiet: bool = True,
    **solver_options: Any,
) -> BenchmarkReport:
    """The first differential and common modes for each notch, and their ratio, against the measured ones.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        The mesh preset and the tolerance: ``"smoke"``, or ``"full"``, the "medium" mesh.
    gap : float, default 0.065
        The slit, 0.065 or 0.070 µm (the layout has both; which the measured devices have is a reading of the array,
        see the module docstring).
    notches : sequence of float, default NOTCHES
        The lengths of the notches, in µm: of 0, 1, 3 and 10, those with a measured device.
    film_stress : float, optional
        The device layer's stress before release, in Pa (default none); the beam is released
        (``mechanics.release``) and its modes carry what stress is left.
    quiet : bool, default True
        No progress lines.
    **solver_options
        For ``mechanics.solve``, e.g. ``backend``.

    Returns
    -------
    BenchmarkReport
        At the 10 µm notch the differential mode a against the paper's measured device (Fig. 5); at every notch
        a/b against the paper's Fig. 5(c) (three devices averaged), but for a notch in UNMATCHED_COMMON, where b and
        a/b are only a note. All the modes found as notes.
    """
    from ..physics import mechanics

    reference = references("lagala2022")
    tolerance = reference[level]["frequency_rel_tol"]
    ratio_tolerance = reference[level]["ratio_rel_tol"]
    report = BenchmarkReport("lagala2022", level)
    report.notes["slit (nm)"] = f"{gap * 1e3:.0f}"
    report.notes["film stress before release (MPa)"] = f"{(film_stress or 0) / 1e6:g}"
    for notch in notches:
        model = structure(notch, gap, film_stress).mesh(LEVELS[level], quiet=quiet)
        released = mechanics.release(model, quiet=quiet) if film_stress else None
        modes = first_modes(model, quiet, prestress=released, **solver_options)
        a, b = modes["differential"][0], modes["common"][0]
        key = f"{notch:g}"
        ratio = reference["fig5c_ratio"][key]
        if notch == 10:
            source = "La Gala 2022, Fig. 5 (measured)"
            measured = reference["paper_10um_MHz"]
            report.comparisons.append(
                Comparison(
                    f"{key} µm notch: differential a (MHz)", a / 1e6, measured["differential"], tolerance, source
                )
            )
        if notch in UNMATCHED_COMMON:
            report.notes[f"{key} µm notch: common b and a/b, not compared"] = (
                f"ours b {b / 1e6:.4f} MHz, a/b {a / b:.3f}; measured b {reference['paper_10um_MHz']['common']:g} "
                f"(La Gala 2022, Fig. 5), a/b {ratio:g} (Fig. 5(c)); under tension a/b depends on the geometry alone "
                "and no stress fits it (VALIDATION.md)"
            )
        else:
            report.comparisons.append(
                Comparison(
                    f"{key} µm notch: a/b", a / b, ratio, ratio_tolerance,
                    "La Gala 2022, Fig. 5(c) (measured, three devices averaged)",
                )
            )  # fmt: skip
        third = [f for f in modes["differential"][1:] if f > 2 * a]
        report.notes[f"{key} µm notch"] = (
            f"differential {', '.join(f'{f / 1e6:.4f}' for f in modes['differential'])} MHz; common "
            f"{', '.join(f'{f / 1e6:.4f}' for f in modes['common'])} MHz; a/b {a / b:.3f}"
            + (f"; third-order differential {third[0] / 1e6:.3f} (paper c = 8.66 at 10 µm)" if third else "")
            + f"; {model.degrees_of_freedom()['mechanics']:,} mechanical unknowns"
        )
    return report
