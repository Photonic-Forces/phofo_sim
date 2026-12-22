r"""Benchmark: the photothermal force on the asymmetric-tether zipper of Jansen, Kersul & Verhagen, ACS Photonics
(2026), doi 10.1021/acsphotonics.5c03092 (BENCHMARK_DATA.md "Photothermal forces").

The device is YF4 (gap 200 nm, the fourth device of `YF_gapsweep_sepsweep_plus1tethdisp.json`, sweep index 3) with
its mini-tethers moved to A = -1 ... +1, as the simulated sweep behind Fig. 2f and SI Fig. S5. Si at
30 K as in that simulation, with the thermal constants from the measurements they came from (`material`): k 23.01
W/(m K), c_p 17.13 J/(kg K), α -5.29e-8 1/K (the models: -5.33e-8), ρ 2330 kg/m³, (C11, C12) = (166, 64) GPa,
ε = 11.7, Biegelsen's photoelastic constants at 1.15 µm (the simulation rounds his p12, 0.0093, to 0.0094). T = 0 where the tethers are clamped, as there.

``run_thermal("smoke")``
    The thermal mode times at A = -1 against SI Fig. S5: no optics, seconds.
``run("smoke")``
    The whole chain at A = -1, 0, +1: optical mode, the bowing mode, g0, the photothermal force; Ωτ_eff,
    Im G_pt / G_x and δΓ per photon (the Fig. 2f recipe) against the paper, and at A = +1 (YF4 as fabricated) ``|g0|``
    against the paper's simulated value (SI Table S3). The other A are YF4 with its tethers moved, not the
    fabricated devices of those A, so their g0 is a note.

The geometry is the fabrication design file (JSON) of the YF devices (FAB_JSON, in benchmarks/data, from the
paper's sources); `run` needs about 7 GB at smoke level (10 optical holes)
and some minutes per tether position on 4 threads.

Fig. 2f recipe (the paper's notebook): κ_abs/2π = 132.5 MHz, κ_e/2π = 0.45 GHz, κ_i/2π = 3.21 GHz; δΓ_pt at
Δ = κ/2 and δΓ_rp at Δ = κ/(2√3), each per photon at Δ = 0 (the photon number at Δ is (κ²/4) / (Δ² + κ²/4) of it).
Ωτ_eff of the summed force comes out negative in the group's file (the Re and Im parts have opposite signs); the
paper quotes its magnitude, and so does the comparison.
"""

from __future__ import annotations

from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np

from ..materials import Silicon, casimir_length
from . import BenchmarkReport, Comparison, references

if TYPE_CHECKING:
    from collections.abc import Callable, Sequence

    from ..model import Model, Structure
    from ..physics.optomechanics import PhotothermalRow, PhotothermalTable
    from ..results import CouplingTable, ModeSet

FAB_JSON = Path(__file__).with_name("data") / "YF_gapsweep_sepsweep_plus1tethdisp.json"
DEVICE = 3  # YF4: gap 200 nm, sep 0.975 µm, scale 1 (the devices are numbered from 1 in the paper's names)
BONDING = {"x": "pec", "y": "pec", "z": "pmc"}  # the even optical mode: E_y even across the gap
MIRROR_IMAGE = {"x": "symmetric", "y": "symmetric", "z": "symmetric"}  # the beams bow towards each other
OPTICAL_NEAR, MECHANICAL_NEAR = 196e12, 5.4e6
LEVELS = {"smoke": dict(preset="smoke", optical_holes=10), "full": dict(preset="medium", optical_holes=14)}


CASIMIR_LENGTH = casimir_length((0.170 + 0.500) / 2, 0.220)
"""µm: 1.12 √(335 nm x 220 nm), the mean width of the beams with and without a hole, and the thickness (SI §6, whose
text leaves out the 1.12; the 23 W/(m K) it quotes includes it)."""


def material() -> Silicon:
    """Silicon at 30 K as in the paper's simulation, with the thermal constants from their measurements.

    The constants (module docstring): k from bulk silicon with Casimir's boundary limit, c_p from Desai 1986, α from
    Lyon 1977 (Middelmann 2015, which the paper cites, gives -5.58e-8 1/K). dn/dT is Komma's at 30 K, not the simulation's
    room-temperature value: it enters only the thermo-optic shift, which this benchmark does not compare.

    Returns
    -------
    Silicon
        The silicon of the zipper.
    """
    silicon = Silicon(
        T=30,
        stiffness=(166e9, 64e9, 79.6e9),
        permittivity=11.7,
        density=2330.0,
        photoelastic="biegelsen1975_1.15um",
        casimir_length=CASIMIR_LENGTH,
        expansion="lyon1977",
    )
    simulation = "the simulation of Jansen 2026"
    return silicon.cite("(C11, C12, C44)", simulation).cite("permittivity", simulation).cite("density", simulation)


def structure(tethers: float, optical_holes: int = 10, path: str | Path | None = None) -> Structure:
    """YF4 with its mini-tethers at A = `tethers` (-1 ... 1).

    Parameters
    ----------
    tethers : float
        The position A of the mini-tethers, from -1 to 1.
    optical_holes : int, default 10
        How far the light's domain reaches, in holes.
    path : str or Path, optional
        The fabrication design file (JSON) of the YF devices; `FAB_JSON`, the copy in the package, if not given.

    Returns
    -------
    Structure
        The tethered zipper, of the silicon of `material`.
    """
    from ..geom import nanobeam
    from ..geom.nanobeam_designs import zipper_from_fab_json, zipper_parts_from_fab_json

    path = FAB_JSON if path is None else path
    beam, _ = zipper_from_fab_json(path, structure=DEVICE)
    parts = zipper_parts_from_fab_json(path, structure=DEVICE)
    parts["miniteth_disp"] = float(tethers)
    return nanobeam.tethered_zipper(beam, material=material(), optical_holes=optical_holes, **parts)


def run_thermal(level: str = "smoke", n_modes: int = 50) -> BenchmarkReport:
    """The thermal mode times at A = -1 against SI Fig. S5 (τ₁, τ₂, τ₄₄).

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        The mesh preset and the optical holes: ``"smoke"`` with 10 holes, or ``"full"``, the "medium" mesh with 14.
        Also the tolerance.
    n_modes : int, default 50
        The number of thermal modes to solve: at least 44, for τ₄₄.

    Returns
    -------
    BenchmarkReport
        The three times against the figure's; the results under "thermal_modes" and "model".
    """
    from ..physics import thermal

    settings, ref = LEVELS[level], references("jansen2026_zipper")
    tolerance = ref[level]["tau_rel_tol"]
    model = structure(-1.0, settings["optical_holes"]).mesh(settings["preset"], quiet=True)
    tm = thermal.modes(model, n_modes=n_modes, quiet=True)
    report = BenchmarkReport("jansen2026_zipper (thermal)", level)
    for k, value in ((0, ref["tau_thermal_A_minus_1_ns"][0]), (1, ref["tau_thermal_A_minus_1_ns"][1])):
        report.comparisons.append(
            Comparison(f"τ_{k + 1} at A = -1 (ns)", tm.taus[k] * 1e9, value, tolerance, "SI Fig. S5")
        )
    report.comparisons.append(Comparison("τ_44 at A = -1 (ps)", tm.taus[43] * 1e12, 66.1, tolerance, "SI Fig. S5"))
    report.notes = {"thermal unknowns": tm.info["unknowns"], "seconds": f"{tm.info['seconds']:.0f}"}
    report.results = {"thermal_modes": tm, "model": model}
    return report


def fig2f_backaction(row: PhotothermalRow, kappa_abs: float, kappa_e: float, kappa_i: float) -> dict[str, float]:
    """The backaction δΓ_pt and δΓ_rp per photon (Hz, /2π) by the paper's recipe (module docstring).

    Parameters
    ----------
    row : PhotothermalRow
        The photothermal force on the mechanical mode, with its g0.
    kappa_abs : float
        The absorption rate κ_abs, in rad/s.
    kappa_e : float
        The rate κ_e, in rad/s.
    kappa_i : float
        The rate κ_i, in rad/s; the total decay rate is κ = κ_e + κ_i.

    Returns
    -------
    dict of str to float
        Each δΓ/2π in Hz, per photon at Δ = 0: "photothermal", at Δ = κ/2, and "radiation_pressure", at Δ = κ/(2√3).
    """
    from ..physics.optomechanics import backaction

    kappa = kappa_e + kappa_i
    g_x = row.g_x  # the papers' G_x = -dω_c/dx
    f_pt = row.f_pt(kappa_abs)
    out = {}
    for name, detuning in (("photothermal", kappa / 2), ("radiation_pressure", kappa / (2 * np.sqrt(3)))):
        photons = (kappa**2 / 4) / (detuning**2 + kappa**2 / 4)  # per photon at zero detuning
        ba = backaction(row.omega, row.effective_mass, g_x, kappa, detuning, n_photons=photons, f_pt=f_pt)
        out[name] = ba[name][1] / (2 * np.pi)
    return out


def chain(model: Model, quiet: bool = True) -> tuple[ModeSet, ModeSet, CouplingTable, PhotothermalTable]:
    """The optical mode, the bowing mode, g0 and the photothermal row of one model.

    Parameters
    ----------
    model : Model
        The meshed zipper (`structure`).
    quiet : bool, default True
        No progress lines.

    Returns
    -------
    optical : ModeSet
        The optical mode: of four modes near 196 THz in the class of the even mode, the one of highest Q among those
        with Q at least 1e3, at least half their energy in the defect and envelope order 0 (the selectors of
        ``nanobeam.tethered_zipper``).
    mechanical : ModeSet
        The bowing mode: of the modes near 5.4 MHz in which the beams bow towards each other, the one with the
        largest g0.
    coupling : CouplingTable
        The coupling g0 of the two.
    table : PhotothermalTable
        The photothermal force of the optical mode's absorption on the mechanical mode.

    Raises
    ------
    RuntimeError
        If no confined fundamental optical mode is found, with the table of the modes found.
    """
    from ..physics import mechanics, optics, optomechanics, thermal

    found = optics.solve(model, near=OPTICAL_NEAR, n_modes=4, symmetry=BONDING, quiet=quiet)
    candidates = found.select(q_min=1e3, defect_fraction=(0.5, 1.0), envelope_order=0)
    if not len(candidates):
        raise RuntimeError("No confined fundamental optical mode found:\n" + found.table())
    light = candidates.highest_q()
    motion = mechanics.solve(model, near=MECHANICAL_NEAR, n_modes=4, symmetry=MIRROR_IMAGE, q_min=0, quiet=quiet)
    coupling = optomechanics.g0(light, motion, quiet=quiet)
    best = int(np.argmax([abs(row["g_mb"] + row["g_pe"]) for row in coupling.rows]))
    motion, coupling.rows = motion[best : best + 1], [coupling.rows[best]]
    source = thermal.absorption(model, light[0])
    table = optomechanics.photothermal(model, source, motion, optical=light[0], coupling=coupling, quiet=quiet)
    return light, motion, coupling, table


def run(
    level: str = "smoke",
    tethers: Sequence[float] = (-1.0, 0.0, 1.0),
    quiet: bool = True,
    after: Callable[..., object] | None = None,
    optical_holes: int | None = None,
) -> BenchmarkReport:
    """The photothermal force and its backaction against the paper at each tether position.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        The mesh preset and the optical holes: ``"smoke"`` with 10 holes, or ``"full"``, the "medium" mesh with 14.
        Also the tolerances.
    tethers : sequence of float, default (-1.0, 0.0, 1.0)
        The tether positions A. A = -1 and +1 are compared with the paper; any other is only reported.
    quiet : bool, default True
        No progress lines.
    after : callable, optional
        A function called as ``after(A, model, optical, mechanical, table)`` at each position, for more checks on the
        same solve.
    optical_holes : int, optional
        How far the light's domain reaches, instead of the level's (10 at smoke); 8 keeps the optical factorization
        within half of a 16 GB computer and gives the same photothermal force to 1e-4 (examples/13_heat.ipynb).

    Returns
    -------
    BenchmarkReport
        The comparisons, with ``results``: ``{A: (optical, mechanical, coupling, table)}``.
    """
    settings, ref = LEVELS[level], references("jansen2026_zipper")
    if optical_holes is not None:
        settings = dict(settings, optical_holes=optical_holes)
    tol = ref[level]
    kappa_abs = 2 * np.pi * ref["kappa_abs_over_2pi_MHz"] * 1e6
    kappa_e, kappa_i = 2 * np.pi * ref["kappa_e_over_2pi_GHz"] * 1e9, 2 * np.pi * ref["kappa_i_over_2pi_GHz"] * 1e9
    report = BenchmarkReport("jansen2026_zipper", level)
    for a in tethers:
        model = structure(a, settings["optical_holes"]).mesh(settings["preset"], quiet=True)
        light, motion, coupling, table = chain(model, quiet=quiet)
        row = table[0]
        gammas = fig2f_backaction(row, kappa_abs, kappa_e, kappa_i)
        key = f"{a:g}"
        if a in (-1.0, 1.0):
            target = ref["omega_tau_eff_A_plus_1" if a > 0 else "omega_tau_eff_A_minus_1"]
            gamma_tol, figure = tol["delta_gamma_rel_tol"], "Fig. 2f (recomputed)"
            gamma_pt, gamma_rp = ref["delta_gamma_pt_per_photon_Hz"][key], ref["delta_gamma_rp_per_photon_Hz"][key]
            report.comparisons += [
                Comparison(
                    f"A = {a:+g}: |Ωτ_eff|", abs(row.omega_tau_eff), target, tol["omega_tau_eff_rel_tol"], "CSV"
                ),
                Comparison(
                    f"A = {a:+g}: δΓ_pt/2π per photon (Hz)", gammas["photothermal"], gamma_pt, gamma_tol, figure
                ),
                Comparison(
                    f"A = {a:+g}: δΓ_rp/2π per photon (Hz)", gammas["radiation_pressure"], gamma_rp, gamma_tol, figure
                ),
            ]
        if a == 1.0:
            report.comparisons.append(
                Comparison(
                    "A = +1: |g0|/2π (kHz)",
                    abs(row.g0) / 2 / np.pi / 1e3,
                    abs(ref["g0_sim_kHz_SI_table_S3"]["1"]),
                    tol["g0_rel_tol"],
                    "SI Table S3 (simulated)",
                )
            )
        report.notes[f"A = {a:+g}"] = (
            f"f_o {light[0].frequency.real / 1e12:.3f} THz, f_m {motion[0].frequency.real / 1e6:.4f} MHz, "
            f"g0/2π {abs(row.g0) / 2 / np.pi / 1e3:.1f} kHz, Ωτ_eff {row.omega_tau_eff:+.2f}, "
            f"R_th {row.thermal_resistance:.4g} K/W, Im f_pt/ħG_x {row.ratio_to_radiation_pressure(kappa_abs).imag:+.4f}, "
            f"δΓ_pt {gammas['photothermal']:+.3f} Hz, δΓ_rp {gammas['radiation_pressure']:+.4f} Hz"
        )
        report.results[a] = (light, motion, coupling, table)
        if after is not None:
            after(a, model, light, motion, table)
    return report
