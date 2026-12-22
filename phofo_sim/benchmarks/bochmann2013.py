r"""Benchmark: the AlN piezo-optomechanical beam of Bochmann et al. 2013, its extensional modes and its static tuning.

A suspended AlN beam, 0.33 × 1 × 100 µm, clamped at both ends, with an optomechanical crystal near one end (≈80 µm
from the other) and a pair of Al electrodes over the other part. A voltage across the electrodes strains the beam;
the strain reaches the cavity and moves its optical resonance: measured 2π × 310 MHz/V, linear, "in agreement with
numerical simulations" that the paper does not give (p. 714). No geometry of the electrodes is given: the
capacitance of 12 fF (SI p. 2, stated without a method) points to a top and a bottom electrode (a sandwich, the field
along the c axis), and Fig. 1a shows them over about 52 ± 5 µm from one anchor; the beam's driven extensional modes
(41.7, 126 and 172 MHz read off Fig. 2a; 41, 130, 170 MHz on Fig. 2d) depend on where the Al is, and here they set the
electrode's length.

Compared (references.toml, [bochmann2013]), all against measurements:

- **The extensional modes** (`run_extensional`): the beam with Al films top and bottom over a length L_e from one
  anchor, for L_e on a grid; the L_e whose first, third and fourth extensional modes fit 41.7, 126 and 172 MHz best
  (least squares in the relative errors). Compared: those three at the best L_e (a fit, so a check of the model's
  shape: one length fits three frequencies), and the capacitance of the sandwich at that L_e against 12 fF (not
  fitted). The best L_e is also to be checked against Fig. 1a's 52 ± 5 µm (not compared).
- **The static tuning** (`run_tuning`): 1 V across the sandwich (``piezo.static``), the strain at the cavity's
  centre; the optical shift from it, dω/ω = -Σ η_i S_ii, with η_i the relative sensitivity of the dielectric band
  edge at X of the cavity's centre cell to stretching the cell along i (Bloch solves of the cell, stretched and not),
  and ω the cavity's measured 196 THz (Fig. 1d, 1531.5 nm; the cell's band edge is ≈209 THz).
  Compared: ``|dω/dV|`` / 2π against 310 MHz/V, as log2(ours / theirs) within ±1: a factor of 2 either way is all the
  paper supports (no electrode or cavity geometry, no simulated number, no AlN photoelastic constants).

Read off figures: the electrode starts at one anchor; the cavity's
centre 80 µm from it; the centre pitch 0.44-0.46 µm, the holes 0.15-0.25 µm, slots across the beam near the
centre (Fig. 1b); the patterned crystal covers the whole part of the beam without electrodes, ≈48 µm (Figs. 1a, 1c).
Guessed: the sandwich, each Al film 150 nm thick and the full width of the beam. With 100 nm films (the on-chip
lines' thickness, SI p. 2) the modes want L_e ≈ 60 µm, outside Fig. 1a's 52 ± 5 µm, and C is 44% high; with 150 nm
they want 50 µm and fit better (rms 0.26% against 0.78% at smoke). The film is chosen so that the fitted L_e, not
fixed to the read-off, can be checked against it. c axis normal to the film (``AluminiumNitride()``, Tsubouchi's
constants); Al as ``electrode_metal("Al")``; rigid anchors; no holes in the beam's mechanics, though they cover the
whole crystal part: the centre cell's holes slow sound along the beam to 0.86 of the solid beam's, as much as the Al
does, so leaving them out lengthens the fitted L_e and raises C and the tuning (a 1D bar with weak holes, the axial
stiffness 0.87 of the solid's, fits the modes at L_e = 52 µm with 100 nm Al); the cavity's centre cell a = 0.45 µm
with an elliptical hole 0.15 µm along the beam and 0.40 µm across; the photoelastic and the electro-optic shifts left
out (no AlN constants for them in the code): the geometric shift alone.

The model is a quarter: mirror planes y = 0 (the beam's axis) and z = 0 (the AlN's mid-plane), the top film's image
the bottom one. Across z = 0 the AlN's e turns sign, so the potential of an extensional (z-symmetric) motion is odd
there: the bottom electrode is at -V when the top one is at +V, and 1 V across the pair is ±0.5 V.

References
----------
Bochmann, Vainsencher, Awschalom and Cleland, "Nanomechanical coupling between microwave and optical photons",
Nat. Phys. 9, 712-716 (2013), doi 10.1038/nphys2748, and its Supplementary Information.

Examples
--------
>>> from phofo_sim.benchmarks import bochmann2013
>>> report = bochmann2013.run_extensional("smoke")
>>> print(report.table())
>>> print(bochmann2013.run_tuning("smoke", electrode_length=report.results["best_length"]).table())
"""

from __future__ import annotations

import time
from typing import TYPE_CHECKING

import numpy as np

from . import BenchmarkReport, Comparison, references

if TYPE_CHECKING:
    from ..model import Model, Structure

LENGTH, WIDTH, THICKNESS = 100.0, 1.0, 0.33  # µm
METAL = 0.150  # µm, each Al film (guessed; the module docstring says why not 100 nm)
CAVITY_X = 80.0  # µm from the electrode's anchor
F_CAVITY = 196e12  # Hz, the cavity's optical mode (Fig. 1d, 1531.5 nm)
ELECTRODE_READ_OFF = 52.0  # µm, the electrode's length read off Fig. 1a (±5)
ALN_PERMITTIVITY = 9.5e-11  # F/m, ε₀ ε33 of AlN (ε33 ≈ 10.7): the parallel-plate estimate in the notes
CELL = dict(period=0.45, semi_x=0.075, semi_y=0.20)  # µm, the cavity's centre cell (guessed from Fig. 1b)
EXTENSIONAL = {"y": "symmetric", "z": "symmetric"}
TE_LIKE = {"y": "pec", "z": "pmc"}

LEVELS = {
    #          mesh preset, elements across the Al film and the AlN, element order; electrode lengths tried (µm); the
    #          cell's stretch for the derivatives
    "smoke": dict(preset="smoke", across={"metal": 1, "thickness": 1}, order=2,
                  lengths=(40.0, 45.0, 50.0, 55.0, 60.0, 65.0), stretch=0.01),
    "full": dict(preset="medium", across={"metal": 2, "thickness": 2}, order=3,
                 lengths=tuple(np.arange(40.0, 66.0, 2.5)), stretch=0.005),
}  # fmt: skip


def beam(electrode_length: float, metal: float = METAL) -> Structure:
    """The quarter beam (y ≥ 0, z ≥ 0): AlN (``aln``) with an Al film (``al``) on top from x = 0 to
    `electrode_length`; both ends clamped (``outer``), the rest ``free``, the film's faces ``electrode_top``."""
    from netgen.occ import Glue

    from ..geom import primitives as P
    from ..materials import AluminiumNitride, electrode_metal
    from ..model import Structure
    from ..model import features as F

    half = THICKNESS / 2
    aln = P.box((0, 0, 0), (LENGTH, WIDTH / 2, half)).mat("aln")
    al = P.box((0, 0, half), (electrode_length, WIDTH / 2, half + metal)).mat("al")
    shape = Glue([aln, al])
    P.name_outside_faces(shape, mirrors=("y", "z"), outer={"x": (0.0, LENGTH)}, free="free")
    P.name_electrodes(shape, {"al": "electrode_top"})
    features = [
        F.thickness("AlN thickness", LENGTH / 2, WIDTH / 4, THICKNESS, "aln"),
        F.across("Al film", [((electrode_length / 2, WIDTH / 4, half), (electrode_length / 2, WIDTH / 4,
                 half + metal))], "metal", "al"),
    ]  # fmt: skip
    return Structure(
        shape,
        {"aln": AluminiumNitride(), "al": electrode_metal("Al")},
        mirrors=("y", "z"),
        features=features,
        nominal={"mechanics": 2e8},
        name=f"Bochmann 2013 beam, electrodes over {electrode_length:g} µm",
    )


def electrodes():
    """The top film (its image across z = 0 is the bottom one); outside insulating."""
    from ..physics import piezo

    return piezo.Electrodes({"top": ["electrode_top"]}, outer="insulating")


def mesh(level: str, electrode_length: float) -> Model:
    """The beam meshed at a level of `LEVELS` (its preset and its elements across the Al film and the AlN)."""
    settings = LEVELS[level]
    return beam(electrode_length).mesh(settings["preset"], quiet=True, across=settings["across"])


def axial_share(model: Model, mode) -> float:
    """∫ ``|u_x|²`` / ∫ ``|u|²`` over the solids: near 1 for an extensional mode."""
    from ngsolve import Conj

    from ..solve.eigen.modes import integrate

    u = mode.field.components
    axial = abs(integrate(u[0] * Conj(u[0]), model.mesh))
    total = abs(integrate(sum(c * Conj(c) for c in u), model.mesh))
    return axial / total


def extensional_modes(model: Model, order: int, backend: str = "auto", top: float = 2.2e8) -> np.ndarray:
    """The frequencies (Hz) of the extensional modes below `top`: the y- and z-symmetric modes whose motion is
    mostly along the beam (`axial_share` > 0.8)."""
    from ..physics import mechanics

    modes = mechanics.solve(model, window=(1e7, top), n_modes=12, symmetry=EXTENSIONAL, order=order,
                            backend=backend, quiet=True)  # fmt: skip
    return np.array(sorted(m.frequency.real for m in modes if axial_share(model, m) > 0.8))


def run_extensional(level: str = "smoke", backend: str = "auto") -> BenchmarkReport:
    """The electrode length from the extensional modes, and the capacitance there against 12 fF.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        `LEVELS`; also the tolerance.
    backend : str, default "auto"
        The direct solver.

    Returns
    -------
    BenchmarkReport
        The first, third and fourth extensional modes at the best length and its capacitance; the best length
        under ``results["best_length"]`` (µm).
    """
    from ..physics import piezo

    settings = LEVELS[level]
    reference = references("bochmann2013")
    measured = np.array(reference["extensional_MHz"]) * 1e6
    started = time.perf_counter()
    found, misfit = {}, {}
    for length in settings["lengths"]:
        model = mesh(level, length)
        f = extensional_modes(model, settings["order"], backend)
        found[length] = f
        picked = f[[0, 2, 3]] if len(f) >= 4 else np.full(3, np.nan)
        misfit[length] = float(np.sqrt(np.mean(((picked - measured) / measured) ** 2)))
    best = min(misfit, key=lambda k: misfit[k] if np.isfinite(misfit[k]) else np.inf)
    model = mesh(level, best)
    capacitance = piezo.capacitance(model, electrodes(), parities={"z": "odd"}, order=settings["order"],
                                    backend=backend)  # fmt: skip
    port = capacitance.port_capacitance()  # top at +1 V, its image at -1 V: 2 V across the pair, C_ii / 2
    seconds = time.perf_counter() - started
    tolerance = reference[level]
    source = "Fig. 2a, read off (driven S21)"
    picked = found[best][[0, 2, 3]]
    report = BenchmarkReport("bochmann2013_extensional", level)
    report.comparisons = [
        *[Comparison(f"extensional mode {n} at the best L_e (Hz)", f, m, tolerance["mode_rel_tol"], source)
          for n, f, m in zip((1, 3, 4), picked, measured)],
        Comparison("C of the sandwich at the best L_e (F)", port, reference["C_fF"] * 1e-15, tolerance["C_rel_tol"],
                   "SI p. 2"),
    ]  # fmt: skip
    report.notes = {
        "mesh (best L_e)": model.report.status_line(),
        "elements (best L_e)": model.mesh.ne,
        "best L_e (µm), read off Fig. 1a (±5)": (best, ELECTRODE_READ_OFF),
        "L_e: extensional modes (MHz), rms misfit of modes 1, 3, 4": "; ".join(
            f"{k:g}: {np.round(v / 1e6, 1).tolist()} {misfit[k]:.4f}" for k, v in found.items()
        ),
        "L_e for 12 fF by parallel plates (µm)": round(
            reference["C_fF"] * 1e-15 * THICKNESS * 1e-6 / (ALN_PERMITTIVITY * WIDTH * 1e-6) * 1e6, 1
        ),
        "Al films (nm, guessed)": METAL * 1e3,
        "reading": "with 100 nm films the modes want L_e ≈ 60 µm, outside Fig. 1a, and C is 44% high; with 150 nm, "
        "50 µm. C = 12 fF has no stated method: a parallel plate at ε_r ≈ 8.6 over 52 µm gives it (ours 10.7)",
        "seconds": round(seconds, 1),
    }
    report.results = {"best_length": best, "modes": found, "misfit": misfit, "capacitance": capacitance}
    return report


def strain_at(response, x: float, y: float = 0.01, z: float = 0.01) -> np.ndarray:
    """The normal strains (S_xx, S_yy, S_zz) of a static response at a point (µm), from the gradient of u; by
    default just off the beam's axis, inside the quarter."""
    from ngsolve import grad

    point = response.model.mesh(x, y, z)
    components = response.displacement.components
    return np.array([float(np.real(grad(components[i])(point)[i])) for i in range(3)])


def optical_cell(stretch: tuple[float, float, float] = (0.0, 0.0, 0.0)):
    """The cavity's centre cell in AlN, stretched by (S_xx, S_yy, S_zz): period, hole and width along x and y, the
    thickness along z (``nanobeam.unit_cell``, periodic along x, air to a lid 1 µm away)."""
    from ..geom import nanobeam
    from ..materials import AluminiumNitride

    sx, sy, sz = stretch
    a, hx, hy = CELL["period"] * (1 + sx), CELL["semi_x"] * (1 + sx), CELL["semi_y"] * (1 + sy)
    design = nanobeam.ChanDesign(
        period=a, cavity_period=a, hole_halfwidth=hx, hole_transhalfwidth=hy, cavity_hole_halfwidth=hx,
        cavity_hole_transhalfwidth=hy, tapering_holes=1, total_holes=2, eta=1.0, width=WIDTH * (1 + sy),
        thickness=THICKNESS * (1 + sz), name="bochmann_centre_cell",
    )  # fmt: skip
    return nanobeam.unit_cell(design, "defect", material=AluminiumNitride(),
                              nominal={"optics": 196e12, "mechanics": 4.2e9})  # fmt: skip


def band_edge(stretch: tuple[float, float, float], level: str, backend: str = "auto") -> float:
    """The dielectric band edge at X (Hz) of the TE-like class of the stretched centre cell."""
    from ..solve.eigen import bloch

    model = optical_cell(stretch).mesh(LEVELS[level]["preset"], quiet=True)
    bands = bloch.solve(model, k="X", physics="optics", symmetry=TE_LIKE, window=(120e12, 260e12), backend=backend,
                        quiet=True)  # fmt: skip
    f = np.real(bands.frequencies())
    f = f[np.isfinite(f)]
    return float(f.min())


def run_tuning(level: str = "smoke", backend: str = "auto", electrode_length: float = 50.0) -> BenchmarkReport:
    """The static tuning dω/dV of the cavity: the strain of 1 V at the cavity, the band edge's sensitivity to it.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        `LEVELS`; also the tolerance.
    backend : str, default "auto"
        The direct solver.
    electrode_length : float, default 50
        L_e in µm, from `run_extensional` (its ``results["best_length"]``).

    Returns
    -------
    BenchmarkReport
        log2 of ``|dω/dV|`` over theirs, against 0 within ±1 (a factor of 2); the strain, η and the shift in the notes.
    """
    from ..physics import piezo

    settings = LEVELS[level]
    reference = references("bochmann2013")
    started = time.perf_counter()
    model = mesh(level, electrode_length)
    response = piezo.static(model, electrodes(), voltages={"top": 0.5}, parities={"z": "odd"},
                            order=settings["order"], backend=backend)  # fmt: skip
    strain = strain_at(response, CAVITY_X)
    actuated = strain_at(response, electrode_length / 2)
    f0 = band_edge((0.0, 0.0, 0.0), level, backend)
    delta = settings["stretch"]
    eta = np.array([
        -(band_edge(tuple(delta if i == j else 0.0 for j in range(3)), level, backend) - f0) / (f0 * delta)
        for i in range(3)
    ])  # fmt: skip
    shift = -F_CAVITY * float(eta @ strain)  # Hz per volt: η is relative, the cavity's frequency the measured one
    seconds = time.perf_counter() - started
    theirs = reference["tuning_MHz_per_V"] * 1e6
    report = BenchmarkReport("bochmann2013_tuning", level)
    report.comparisons = [
        Comparison("log2(|dω/dV| ours / theirs)", float(np.log2(abs(shift) / theirs)), 0.0,
                   reference[level]["tuning_log2_tol"], "p. 714, Fig. 2c (measured); a factor of 2"),
    ]  # fmt: skip
    report.notes = {
        "mesh": model.report.status_line(),
        "elements": model.mesh.ne,
        "dω/dV / 2π (MHz/V), theirs": (round(shift / 1e6, 1), reference["tuning_MHz_per_V"]),
        "strain at the cavity per V (S_xx, S_yy, S_zz)": np.round(strain, 9).tolist(),
        "strain in the actuated part per V (S_xx, S_yy, S_zz)": np.round(actuated, 9).tolist(),
        "|free strain| |d31| / t per V (Tsubouchi d31 = -2.65 pm/V)": round(2.65e-12 / (THICKNESS * 1e-6), 9),
        "band edge at X (THz), its η_x, η_y, η_z": (round(f0 / 1e12, 2), np.round(eta, 3).tolist()),
        "cavity frequency the shift scales (THz, Fig. 1d)": F_CAVITY / 1e12,
        "electrode length (µm), Al films (nm)": (electrode_length, METAL * 1e3),
        "left out": "photoelastic and electro-optic shifts (no AlN constants), the holes in the beam's mechanics",
        "seconds": round(seconds, 1),
    }
    report.results = {"static": response, "strain": strain, "eta": eta, "band_edge": f0}
    return report
