r"""Benchmark: static heating of the silicon optomechanical crystal of Ortiz et al., Phys. Rev. A 109, 023504
(2024), arXiv 2401.04557; data Zenodo 10477620 (BENCHMARK_DATA.md, "Photothermal forces").

The static route: the optical mode heats the beam (absorption in Si), the stationary temperature (thermal.respond at
Ω = 0, with heat conduction in the air around the beam, as Ortiz simulate), the thermal deformation
(mechanics.release with temperature=) and the thermo-optic shift. Compared, as in their Fig. 7, per kelvin of the
peak temperature rise: the largest thermal displacement (3.86 pm/K) and the optical shift (-4.40e10 rad/(s K)), and
the coupling of the 4.01 GHz mode (Table I) per zero-point amplitude, ``|g0| / x_zpf`` (156 kHz/fm).

``run("smoke")``
    In conducting air (the paper's model), and in vacuum beside it.

Geometry (Heat_Transfer.m): corrugated_nanobeam.published("Ortiz2024"), a beam 570 x 220 nm with, at each hole, a
rectangular corrugation (length hx along x, full width hy in Heat_Transfer.m) and a round hole; 7 graded cells and 9
mirror cells on each side of the centre, which is between two holes; clamped at x = ±Length/2, Length = 17.3375 µm.
corrugated_nanobeam.cavity runs the beam on through the PML so that its clamp, "outer", is at ±Length/2 as in the
paper.

Not as in the paper, and why it matters little:

* The air box: Ortiz's reaches 6.84 µm to each side and 2.28 µm above the mid-plane; slab.planar takes one `air`
  for both, AIR_ABOVE at level "full" and the 1 µm the light needs at "smoke". The air carries about a tenth of the
  beam's heat to near the clamps; the box's outer faces barely matter.
* Their model fixes T on six faces that its face numbers do not identify; here T = 0 on the silicon's clamp faces only.
* The convective h = 5 W/(m² K) on the air box's outer faces is left out: 1e-9 W/K against the beam's 4e-6 W/K.
* Silicon as their model has it (material, ORTIZ_THERMAL): the cubic stiffness of the solid's D matrix, and the
  293 K values of the paper's tables (the temperature dependence does not enter a slope at first order).
* dn/dT is the mean slope of the table n_iso(T) over the temperatures of Fig. 7b (n_iso_slope), which is what the
  optical solve behind the figure uses; the script's polynomial for dn/dT only enters its g_TO.
* g0 is compared per zero-point amplitude: Heat_Transfer.m's effective mass, ``ρ · 4 ∫|u|²/max|u|²`` over a model
  that is half the beam, counts the beam's mass twice, so its x_zpf and its g0 are √2 small.
* Table I's 15.36 MHz mode is the in-plane bending of the beam, odd about y = 0: its first-order g0 vanishes by
  symmetry. It is not compared.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from ..geom import corrugated_nanobeam
from ..materials import Air, Material, ThermalConstants, Vacuum, cubic_voigt_matrix
from ..materials.base import Constant
from . import BenchmarkReport, Comparison, references

if TYPE_CHECKING:
    from collections.abc import Mapping
    from typing import Any

    from ..model import Model, Structure
    from ..physics.thermal import ThermalResponse
    from ..results import ModeSet

DESIGN = corrugated_nanobeam.published("Ortiz2024")
AIR_ABOVE, PML = 2.17, 0.5
OPTICAL_NEAR, MECHANICAL_NEAR = 182.8e12, 4.01e9
OPTICAL_CLASSES = [{"x": x, "y": "pec", "z": "pmc"} for x in ("pec", "pmc")]
MECHANICAL_CLASS = {"x": "symmetric", "y": "symmetric", "z": "symmetric"}
LEVELS = {"smoke": dict(preset="smoke", air=1.0), "full": dict(preset="medium", air=AIR_ABOVE)}
STIFFNESS = (166e9, 64e9, 80e9)  # Pa, (C11, C12, C44): the D matrix of Heat_Transfer.m, [100] along x
N_ISO_T = (40, 80, 150, 298, 398, 498, 598, 698, 800, 900, 1000, 1100, 1200, 1300)  # K, Heat_Transfer.m
N_ISO = (3.453, 3.455, 3.461, 3.481, 3.499, 3.523, 3.547, 3.571, 3.595, 3.619, 3.643, 3.667, 3.691, 3.715)
FIGURE_7B_RANGE = (298.48, 324.74)  # K, the first and last silicon points of Fig. 7b (Data_Figs7_8.xlsx)


def n_iso_slope(low: float = FIGURE_7B_RANGE[0], high: float = FIGURE_7B_RANGE[1]) -> float:
    """The mean dn/dT of Ortiz's n_iso(T) table between `low` and `high`.

    The table is interpolated by a cubic spline, for the paper's piecewise cubic: PCHIP differs by 0.3%.

    Parameters
    ----------
    low : float, default FIGURE_7B_RANGE[0]
        The lower temperature, in K.
    high : float, default FIGURE_7B_RANGE[1]
        The upper temperature, in K.

    Returns
    -------
    float
        The slope (n(high) - n(low)) / (high - low), in 1/K.
    """
    from scipy.interpolate import CubicSpline

    n = CubicSpline(N_ISO_T, N_ISO)
    return float((n(high) - n(low)) / (high - low))


ORTIZ_THERMAL = ThermalConstants(
    150.0,
    713.0,
    2.62e-6,
    n_iso_slope(),
    name="Ortiz 2024 model",
    source="Ortiz et al., PRA 109, 023504 (2024), Heat_Transfer.m (Zenodo 10477620): the 293 K entries of its k, c_p "
    "and α tables; dn/dT the mean slope of its n_iso(T) table over Fig. 7b; the inputs of their model, which this "
    "benchmark reproduces",
)


def material() -> Material:
    """Silicon as Ortiz et al. simulate it (module docstring).

    Returns
    -------
    Material
        Cubic silicon with [100] along x and the thermal constants ORTIZ_THERMAL.
    """
    pe = (-0.094, 0.017, -0.051)
    source = "Ortiz et al. 2024, Heat_Transfer.m (Zenodo 10477620), 293 K"
    return Material(
        "Si (Ortiz 2024)",
        permittivity=12.1,
        density=2328.0,
        stiffness=cubic_voigt_matrix(*STIFFNESS),
        photoelastic=cubic_voigt_matrix(*pe),
        constants=[
            Constant("permittivity", 12.1, "", source),
            Constant("(C11, C12, C44)", STIFFNESS, "Pa", source + ", [100] along x"),
            Constant("density", 2328.0, "kg/m³", source),
            Constant("(p11, p12, p44)", pe, "", source),
        ],
        thermal=ORTIZ_THERMAL,
    )


def structure(air_conducts: bool = True, air: float = AIR_ABOVE) -> Structure:
    """The octant as a Structure, in conducting air or in vacuum.

    Parameters
    ----------
    air_conducts : bool, default True
        In conducting air (vacuum to the light, and no heat in the PML, as in the paper's model). False: in vacuum.
    air : float, default AIR_ABOVE
        The air beyond the outline, in µm.

    Returns
    -------
    Structure
        The cavity of ``corrugated_nanobeam.cavity``, of the silicon of `material`.
    """
    built = corrugated_nanobeam.cavity(
        DESIGN,
        air=air,
        pml=PML,
        material=material(),
        nominal={"optics": OPTICAL_NEAR, "mechanics": MECHANICAL_NEAR},
    )
    if air_conducts:
        built.materials["air"] = Air(n=1.0)  # conducting air, vacuum to the light, as in the paper's model
        built.materials["pml"] = Vacuum()  # the paper's heat problem leaves out the PML
    return built


def in_vacuum(model: Model, air: float = AIR_ABOVE) -> Model:
    """The cavity in vacuum, on the mesh of the cavity in conducting air.

    The two structures differ only in the heat that the air carries: to the light the conducting air is vacuum
    (n = 1), so the geometry, the mesh sizes and the optical problem are the same, and one mesh and one optical
    solve serve both. The thermal code takes ε from the model it is given, and that is the same ε.

    Parameters
    ----------
    model : Model
        The meshed cavity in conducting air: ``structure(True, air).mesh(...)``.
    air : float, default AIR_ABOVE
        The air beyond the outline that `model` was built with, in µm.

    Returns
    -------
    Model
        ``structure(False, air)`` on the mesh of `model` (the same mesh object), with its settings and its report.

    Raises
    ------
    ValueError
        If the mesh is not one of the structure in vacuum (`check_mesh_against_structure`).
    """
    from dataclasses import replace

    from ..model import Model, check_mesh_against_structure

    built = structure(False, air)
    check_mesh_against_structure(model.mesh, built)
    report = replace(
        model.report,
        materials=dict(built.materials),
        points_per_wavelength={k: dict(v) for k, v in model.report.points_per_wavelength.items()},
    )
    return Model(model.mesh, built, model.settings, report)


def optical_mode(model: Model, quiet: bool = True) -> ModeSet:
    """The optical mode near 182.8 THz, of the classes with PEC on y = 0 and PMC on z = 0.

    Of six modes in each class, the one of highest Q among those with Q at least 1e3 and at least half their energy
    in the defect (``defect_fraction``).

    Parameters
    ----------
    model : Model
        The meshed cavity (`structure`).
    quiet : bool, default True
        No progress lines.

    Returns
    -------
    ModeSet
        That one mode.

    Raises
    ------
    RuntimeError
        If no mode is confined in the defect, with the table of the modes found.
    """
    from ..physics import optics

    found = optics.solve(model, near=OPTICAL_NEAR, n_modes=6, symmetry=OPTICAL_CLASSES, quiet=quiet)
    confined = found.select(q_min=1e3, defect_fraction=(0.5, 1.0))
    if not len(confined):
        raise RuntimeError("No optical mode confined in the defect found:\n" + found.table())
    return confined.highest_q()


def static_heating(model: Model, mode: ModeSet, quiet: bool = True) -> tuple[float, float, float, ThermalResponse]:
    """The static heating by an optical mode: deformation and thermo-optic shift per kelvin of peak temperature.

    Parameters
    ----------
    model : Model
        The meshed cavity (`structure`).
    mode : ModeSet
        The optical mode, as a ModeSet of one (`optical_mode`).
    quiet : bool, default True
        No progress lines.

    Returns
    -------
    deformation : float
        The largest thermal displacement, in pm per K of peak temperature.
    shift : float
        The thermo-optic shift, in rad/(s K) of peak temperature.
    peak : float
        The peak temperature, in K/W: that of the hottest point (in the silicon, where the light is).
    response : ThermalResponse
        The stationary temperature the mode's absorption gives.
    """
    from ..physics import mechanics, thermal

    response = thermal.respond(model, thermal.absorption(model, mode[0]), quiet=quiet)
    peak = response.maximum(0)  # K/W, the hottest point (in the silicon, where the light is)
    released = mechanics.release(model, temperature=response.static_temperature(1.0), quiet=quiet)
    deformation = released.largest_displacement * 1e6 / peak  # µm per W -> pm per K
    shift = response.thermo_optic_shift(mode[0], response.temperature(0)).real / peak
    return deformation, shift, peak, response


def compare_g0(
    report: BenchmarkReport, model: Model, mode: ModeSet, ref: Mapping[str, Any], tolerance: float, quiet: bool = True
) -> None:
    """Add the coupling of the 4.01 GHz mode (Table I) to the report, per zero-point amplitude and in size.

    The sign of a mode is arbitrary, hence in size. The paper's effective mass counts the beam twice (module
    docstring), hence per zero-point amplitude.

    Parameters
    ----------
    report : BenchmarkReport
        The report, which gets one comparison and one note.
    model : Model
        The meshed cavity (`structure`).
    mode : ModeSet
        The optical mode, as a ModeSet of one (`optical_mode`).
    ref : dict
        The entry of references.toml: ``references("ortiz2024_cavity")``.
    tolerance : float
        The relative tolerance of the comparison.
    quiet : bool, default True
        No progress lines.
    """
    from ..physics import mechanics, optomechanics

    motion = mechanics.solve(model, near=MECHANICAL_NEAR, n_modes=6, symmetry=MECHANICAL_CLASS, quiet=quiet)
    coupling = optomechanics.g0(mode, motion, quiet=quiet)
    row = max(coupling.rows, key=lambda r: abs(r["g_mb"] + r["g_pe"]))
    khz = 1 / (2 * np.pi * 1e3)
    g0, x_zpf = (row["g_mb"] + row["g_pe"]).real * khz, row["x_zpf"]
    per_fm = abs(g0) / (x_zpf * 1e15)
    paper_x_zpf = ref["x_zpf_4GHz_m"]
    paper_per_fm = abs(ref["g0_4GHz_kHz"]) / (paper_x_zpf * 1e15)
    name = f"|g0| / x_zpf of the {row['mechanical_frequency'].real / 1e9:.3f} GHz mode (kHz/fm)"
    report.comparisons.append(Comparison(name, per_fm, paper_per_fm, tolerance, "Table I"))
    same_sign = np.sign(row["g_mb"].real) == np.sign(row["g_pe"].real)
    report.notes["g0 (kHz)"] = (
        f"|g0| {abs(g0):.1f} (paper {abs(ref['g0_4GHz_kHz'])}), MB {abs(row['g_mb'].real) * khz:.1f} (paper "
        f"{abs(ref['g0_4GHz_mb_kHz'])}), PE {abs(row['g_pe'].real) * khz:.1f} (paper "
        f"{abs(ref['g0_4GHz_pe_kHz'])}), MB and PE {'of one sign' if same_sign else 'OF OPPOSITE SIGNS'} "
        f"(paper: one); x_zpf {x_zpf:.3e} m (paper {paper_x_zpf:.3g}, ratio {x_zpf / paper_x_zpf:.3f}; "
        f"√2 = 1.414)"
    )


def run(level: str = "smoke", quiet: bool = True, with_g0: bool = True) -> BenchmarkReport:
    """The slopes of Fig. 7 (and g0 of the 4.01 GHz mode) against the paper.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        The mesh preset and the air: ``"smoke"`` with 1 µm of air, or ``"full"``, the "medium" mesh with AIR_ABOVE.
        Also the tolerances.
    quiet : bool, default True
        No progress lines.
    with_g0 : bool, default True
        Also compare g0 of the 4.01 GHz mode (`compare_g0`).

    Returns
    -------
    BenchmarkReport
        The optical frequency and the two slopes in conducting air against the paper, with those in vacuum as a
        note; ``results``: (model, mode, response) under "in air" and "in vacuum". The two models share one mesh
        and one optical mode (`in_vacuum`).
    """
    ref, tol = references("ortiz2024_cavity"), references("ortiz2024_cavity")[level]
    slope_tol = tol["slope_rel_tol"]
    report = BenchmarkReport("ortiz2024_cavity", level)
    in_air = structure(True, LEVELS[level]["air"]).mesh(LEVELS[level]["preset"], quiet=True)
    mode = optical_mode(in_air, quiet)  # the light is the same in vacuum: meshed and solved once
    for conducts in (True, False):
        model = in_air if conducts else in_vacuum(in_air, LEVELS[level]["air"])
        deformation, shift, peak, response = static_heating(model, mode, quiet)
        label = "in air" if conducts else "in vacuum"
        if conducts:
            f_thz = mode[0].frequency.real / 1e12
            report.comparisons += [
                Comparison("optical frequency (THz)", f_thz, ref["optical_frequency_THz"], 0.02),
                Comparison("deformation per peak T (pm/K)", deformation, ref["deformation_pm_per_K"], slope_tol),
                Comparison("optical shift per peak T (rad/(s K))", shift, ref["optical_shift_rad_per_s_K"], slope_tol),
            ]
        report.notes[label] = (
            f"f_o {mode[0].frequency.real / 1e12:.3f} THz (Q {mode[0].Q:.3g}, in the defect "
            f"{mode[0].diagnostics['defect_fraction']:.3f}), peak {peak:.4g} K/W, R_th "
            f"{response.thermal_resistance(0).real:.4g} K/W, deformation {deformation:.4g} pm/K, shift {shift:.4g} "
            f"rad/(s K), mode-weighted / peak T {response.thermal_resistance(0).real / peak:.3f}"
        )
        if conducts and with_g0:
            compare_g0(report, model, mode, ref, tol["g0_rel_tol"], quiet)
        report.results[label] = (model, mode, response)
    return report
