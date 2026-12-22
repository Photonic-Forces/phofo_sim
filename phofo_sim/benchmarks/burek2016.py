r"""Benchmark: the angle-etched diamond optomechanical crystal of Burek et al., Optica 3, 1404 (2016), and its
static heating as Ortiz et al., Phys. Rev. A 109, 023504 (2024) simulate it (BENCHMARK_DATA.md, "Burek et al.").

Compared with Burek's simulation (their Fig. 1 and text): the optical mode (196 THz), the "flapping" mode (6.18 GHz,
g0 136 kHz, x_zpf 3.1 fm) and the "swelling" mode (9.01 GHz, g0 234 kHz, x_zpf 2.2 fm). Each mechanical mode is the
one of largest ``|g0|`` among those solved near its frequency; g0 in size, since the sign of a mode is arbitrary. The
split into moving boundary and photoelastic is a note.

Ortiz 2024 heat this cavity (their Fig. 7): 11.03 pm/K of largest thermal displacement per kelvin of peak
temperature, and an optical shift whose slope grows with T. These are notes, not comparisons: Ortiz give neither the
diamond beam's length nor diamond's expansion or n(T) in their model. Their Table I repeats Burek's couplings
(times √n̄_cav, n̄_cav = 40 400). ``run`` reports ours beside theirs:

* **The deformation, on Ortiz's beam** (`heating_design`): the heating is solved on a beam that runs on as far past
  its last hole as Ortiz's silicon beam does in their script, 3.41 mirror periods (`ortiz_end_periods`), 1.69 µm
  beyond the clamp of the Burek comparison. The deformation depends on that length (at smoke 15.4, 14.0, 12.8 and
  9.9 pm/K with 0, 0.5, 1 and 2 µm more beam); the optical shift does not (2.61e-6 1/K at each).
* **The shift per unit optical frequency, against their tangent at 293.15 K**: ours takes one dn/dT, at 293 K; their
  points (Zenodo 10477620) curve, the slope rising 37% from 293 to 328 K, so the straight fit their text gives
  (-3.95e9 rad/(s K), -3.07e-6 1/K at 204.55 THz) is a mean over that range. The tangent at 293.15 K of a quadratic
  fit to their points is -2.60e-6 1/K. Their mode is at 204.55 THz, ours at 195.1, so per unit frequency.

``run("smoke")``
    On an office computer, about two minutes (the optics twice: on the beam of the comparison with Burek, then on
    Ortiz's longer beam for the heating; about 4.3 GB each): 2 mirror cells fewer in the light's air than at "full",
    0.75 µm of air and a PML of 2 layers.

Geometry (angled_nanobeam.burek2016): a beam of triangular cross-section, 929 nm wide on top and etched at 35° from
the vertical (664 nm high), with elliptical holes straight through; 7 taper cells (quadratic) and 6 mirror cells on
each side of the defect hole at x = 0, clamped half a period after the last hole. Diamond with Burek's stiffness
(1076, 125, 578) GPa, [110] along the beam.

Not given by the papers, and taken here:

* The index: neither paper gives it; Ruf et al. 2000's 2.3875.
* The beam's length and its ends: Ortiz's Fig. 4a ends the beam about half a period after the last hole; clamped
  there for the comparison with Burek. The heating: clamped 3.41 mirror periods after the last hole, as Ortiz's
  silicon beam in their `Heat_Transfer.m` (`heating_design`).
* The holes' axis: vertical (perpendicular to the top face), as Burek's Fig. 1a draws them.
"""

from __future__ import annotations

import dataclasses
from typing import TYPE_CHECKING

import numpy as np

from ..geom import angled_nanobeam, corrugated_nanobeam
from ..materials import Diamond
from . import BenchmarkReport, Comparison, references

if TYPE_CHECKING:
    from collections.abc import Mapping
    from typing import Any

    from ..model import Model, Structure
    from ..results import ModeSet

BUREK_STIFFNESS = (1076e9, 125e9, 578e9)  # Pa, (C11, C12, C44): Burek 2016, Supplement
OPTICAL_NEAR = 196e12
OPTICAL_CLASS = [{"x": "pec", "y": "pec"}]
MECHANICAL_CLASS = {"x": "symmetric", "y": "symmetric"}
MODES = {"flapping": 6.18e9, "swelling": 9.01e9}
LEVELS: dict[str, dict[str, Any]] = {
    # smoke: the air of geom.surroundings, 0.75 µm (VALIDATION.md, "Meshing and PML"); 0.5 µm had 9% fewer elements
    "smoke": dict(preset="smoke", light_mirrors=3, air=0.75, overrides=dict(pml_layers=2, grading=0.5)),
    "full": dict(preset="medium", light_mirrors=5, air=1.0, overrides={}),
}


def ortiz_end_periods() -> float:
    """How far Ortiz's silicon beam runs on past its last hole, in mirror periods: 3.41.

    Their `Heat_Transfer.m` clamps the silicon beam at ±17.3375/2 µm, 1.70625 µm past its last hole, with mirror
    cells of 500 nm (`corrugated_nanobeam.published("Ortiz2024")`). Their diamond beam's ends are not given; the
    heating here takes the same length in the diamond's mirror periods.

    Returns
    -------
    float
        The plain beam past the last hole's centre, over the mirror period.
    """
    silicon = corrugated_nanobeam.published("Ortiz2024")
    return float((silicon.length / 2 - silicon.position[-1]) / silicon.cell("mirror")[0])


def heating_design() -> angled_nanobeam.AngledDesign:
    """Burek's design on the beam of Ortiz's convention (`ortiz_end_periods`): clamped 1.69 µm further out.

    Returns
    -------
    AngledDesign
        ``angled_nanobeam.burek2016()`` with ``beam_past_holes`` = (3.41 - 1/2) mirror periods, since the design
        already ends half a period past its last hole.
    """
    design = angled_nanobeam.burek2016()
    period = design.mirror[0]
    return dataclasses.replace(design, beam_past_holes=(ortiz_end_periods() - 0.5) * period)


def structure(level: str = "smoke", heating: bool = False) -> Structure:
    """The cavity at a level of `LEVELS`: Burek's design in diamond with Burek's stiffness.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        The light's air and mirror cells (`LEVELS`).
    heating : bool, default False
        On the longer beam of `heating_design`, for the heating beside Ortiz's; else clamped half a period past
        the last hole, for the comparison with Burek.

    Returns
    -------
    Structure
        One quarter of the beam (angled_nanobeam.cavity).
    """
    settings = LEVELS[level]
    return angled_nanobeam.cavity(
        heating_design() if heating else angled_nanobeam.burek2016(),
        light_mirrors=settings["light_mirrors"],
        air=settings["air"],
        material=Diamond(stiffness=BUREK_STIFFNESS),
    )


def meshed(level: str = "smoke", heating: bool = False) -> Model:
    """The cavity of `structure`, meshed at the level's preset.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        The level (`LEVELS`).
    heating : bool, default False
        The beam of `heating_design` (`structure`).

    Returns
    -------
    Model
        The meshed cavity.
    """
    settings = LEVELS[level]
    return structure(level, heating).mesh(settings["preset"], quiet=True, **settings["overrides"])


def compare_mode(
    report: BenchmarkReport,
    model: Model,
    light: ModeSet,
    name: str,
    ref: Mapping[str, Any],
    tol: Mapping[str, float],
    quiet: bool = True,
) -> None:
    """Add a mechanical mode's frequency, ``|g0|`` and x_zpf to the report, with the split of g0 as a note.

    Parameters
    ----------
    report : BenchmarkReport
        The report.
    model : Model
        The meshed cavity.
    light : ModeSet
        The optical mode, a ModeSet of one.
    name : {"flapping", "swelling"}
        The mode (`MODES`).
    ref : dict
        The entry of references.toml: ``references("burek2016_cavity")``.
    tol : dict
        Its level.
    quiet : bool, default True
        No progress lines.
    """
    from ..physics import mechanics, optomechanics

    motion = mechanics.solve(model, near=MODES[name], n_modes=12, symmetry=MECHANICAL_CLASS, quiet=quiet)
    rows = optomechanics.g0(light, motion, quiet=quiet).rows
    row = max(rows, key=lambda r: abs(r["g_mb"] + r["g_pe"]))
    khz = 1 / (2 * np.pi * 1e3)
    g0, mb, pe = ((row["g_mb"] + row["g_pe"]).real * khz, row["g_mb"].real * khz, row["g_pe"].real * khz)
    frequency = row["mechanical_frequency"].real
    report.comparisons += [
        Comparison(f"{name} mode (GHz)", frequency / 1e9, ref[f"{name}_GHz"], tol["frequency_rel_tol"], "Fig. 1"),
        Comparison(f"{name} |g0| (kHz)", abs(g0), ref[f"{name}_g0_kHz"], tol["g0_rel_tol"], "text, p. 1405"),
        Comparison(f"{name} x_zpf (fm)", row["x_zpf"] * 1e15, ref[f"{name}_x_zpf_fm"], tol["g0_rel_tol"], "p. 1405"),
    ]
    same = np.sign(mb) == np.sign(pe)
    report.notes[f"{name} g0 (kHz)"] = (
        f"MB {abs(mb):.1f} (paper {ref[f'{name}_mb_kHz']}), PE {abs(pe):.1f} (paper {ref[f'{name}_pe_kHz']}), "
        f"{'of one sign' if same else 'OF OPPOSITE SIGNS'} (paper: one)"
    )


def optical_mode(model: Model, quiet: bool = True) -> ModeSet:
    """The cavity's optical mode: of six modes near 196 THz, the one of highest Q among those with Q at least 1e3 and
    at least half their energy in the defect (``defect_fraction``).

    Parameters
    ----------
    model : Model
        The meshed cavity (`meshed`).
    quiet : bool, default True
        No progress lines.

    Returns
    -------
    ModeSet
        The mode, a ModeSet of one.

    Raises
    ------
    RuntimeError
        If no optical mode is confined in the defect, with the table of the modes found.
    """
    from ..physics import optics

    found = optics.solve(model, near=OPTICAL_NEAR, n_modes=6, symmetry=OPTICAL_CLASS, quiet=quiet)
    confined = found.select(q_min=1e3, defect_fraction=(0.5, 1.0))
    if not len(confined):
        raise RuntimeError("No optical mode confined in the defect found:\n" + found.table())
    return confined.highest_q()


def heating_notes(report: BenchmarkReport, level: str, ref: Mapping[str, Any], quiet: bool = True) -> None:
    """Add the static heating, per kelvin of peak temperature, beside Ortiz's Fig. 7 to the report's notes.

    On the beam of `heating_design` (clamped 3.41 mirror periods past its last hole, as Ortiz's silicon beam), meshed
    and lit on its own: the deformation beside their 11.03 pm/K, and the optical shift per unit optical frequency
    beside the tangent at 293.15 K of their points.

    Parameters
    ----------
    report : BenchmarkReport
        The report; ``results["heating"]`` gets (deformation, shift, peak, response) and ``results["heating_cavity"]``
        (model, light).
    level : {"smoke", "full"}
        The level (`LEVELS`).
    ref : dict
        The entry of references.toml: ``references("burek2016_cavity")``.
    quiet : bool, default True
        No progress lines.
    """
    from ..physics import mechanics, thermal

    model = meshed(level, heating=True)
    light = optical_mode(model, quiet)
    mode = light[0]
    response = thermal.respond(model, thermal.absorption(model, mode), quiet=quiet)
    peak = response.maximum(0)
    released = mechanics.release(model, temperature=response.static_temperature(1.0), quiet=quiet)
    deformation = released.largest_displacement * 1e6 / peak  # µm per W -> pm per K
    shift = response.thermo_optic_shift(mode, response.temperature(0)).real / peak
    per_frequency = shift / (2 * np.pi * mode.frequency.real)
    report.notes["heating (Ortiz Fig. 7), on Ortiz's beam"] = (
        f"clamped {heating_design().clamp():.3f} µm out ({ortiz_end_periods():.2f} mirror periods past the last hole); "
        f"optical mode {mode.frequency.real / 1e12:.3f} THz; peak {peak:.4g} K/W; deformation {deformation:.4g} pm/K "
        f"(Ortiz {ref['ortiz_deformation_pm_per_K']}, {deformation / ref['ortiz_deformation_pm_per_K'] - 1:+.1%}); "
        f"shift {shift:.4g} rad/(s K), per unit frequency {per_frequency:.4g} 1/K (Ortiz's tangent at 293.15 K "
        f"{ref['ortiz_shift_per_K_tangent']:.4g}, {per_frequency / ref['ortiz_shift_per_K_tangent'] - 1:+.1%}); "
        f"mode-weighted / peak T {response.thermal_resistance(0).real / peak:.3f}"
    )
    report.results["heating"] = (deformation, shift, peak, response)
    report.results["heating_cavity"] = (model, light)


def run(level: str = "smoke", quiet: bool = True, with_heat: bool = True) -> BenchmarkReport:
    """The optical mode, the flapping and the swelling mode against Burek 2016, and the heating beside Ortiz 2024.

    The optical mode: `optical_mode`. The heating is solved on a model of its own, Ortiz's longer beam
    (`heating_notes`), after the comparisons with Burek.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        The mesh and the light's air (`LEVELS`), and the tolerances.
    quiet : bool, default True
        No progress lines.
    with_heat : bool, default True
        Also the static heating (`heating_notes`).

    Returns
    -------
    BenchmarkReport
        Seven comparisons and the notes; ``results``: the model and the optical mode under "cavity", and with the
        heating its (deformation, shift, peak, response) under "heating" and its model and mode under
        "heating_cavity".

    Raises
    ------
    RuntimeError
        If no optical mode is confined in the defect, with the table of the modes found.
    """
    ref = references("burek2016_cavity")
    tol = ref[level]
    report = BenchmarkReport("burek2016_cavity", level)
    model = meshed(level)
    light = optical_mode(model, quiet)
    mode = light[0]
    report.comparisons.append(
        Comparison("optical mode (THz)", mode.frequency.real / 1e12, ref["optical_THz"], tol["optical_rel_tol"])
    )
    report.notes["optical mode"] = (
        f"{2.99792458e5 / (mode.frequency.real / 1e12):.1f} nm, Q {mode.Q:.3g}, "
        f"in the defect {mode.diagnostics['defect_fraction']:.3f}"
    )
    for name in MODES:
        compare_mode(report, model, light, name, ref, tol, quiet)
    report.results["cavity"] = (model, light)
    if with_heat:
        heating_notes(report, level, ref, quiet)
    return report


__all__ = [
    "BUREK_STIFFNESS",
    "LEVELS",
    "MECHANICAL_CLASS",
    "MODES",
    "OPTICAL_CLASS",
    "OPTICAL_NEAR",
    "compare_mode",
    "heating_design",
    "heating_notes",
    "meshed",
    "optical_mode",
    "ortiz_end_periods",
    "run",
    "structure",
]
