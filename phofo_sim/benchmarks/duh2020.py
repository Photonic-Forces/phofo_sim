r"""Benchmark: a silicon nanoblock cooling on quartz under oil, against Duh et al., Nat. Commun. 11, 4101 (2020).
The blocks under CW light (their Fig. 3) are in `duh2020_steady`, which takes its
silicon and quartz from here.

Their Fig. 4b (simulation, p. 6; the axis in ns by the correction, Nat. Commun. 11, 5136): a block 290 x 290 nm,
150 nm high, on quartz in index-matching oil, starts at 1500 K in the block and 300 K around it, with no source
(Methods, p. 8: the 1 ps pump heats it before it cools); "the relaxation is dominated by quartz". Their Table 1 (p.
8): Si ρ 2329, c_p 712; quartz 2648, 739; oil 1050, 1760, with ρ and c_p constant at 300 K and k "as a function of
T" from the literature (their refs. 42-46), printed as ranges: Si 260-20, quartz 1.29-11.52, air 0.026-0.094, oil
0.14-0.016 W/(m K). The ranges are the ends of those curves: silicon's is ours from 200 K to its melting point (266 at
200 K, 22.7 at 1500 K); air's is Lemmon & Jacobsen 2004 (ref. 42, `materials.air_thermal`) from 295 to 1548 K;
quartz's 1.29 is the clear fused quartz of NSRDS-8 (ref. 43, `materials.fused_silica_thermal`) at 255 K, and 11.52
lies near 1700 K on that curve extrapolated. So their quartz is fused quartz along its curve, and so is this
model's (`quartz`: NSRDS-8's k(T) with Table 1's ρ and c_p held). The oil's k(T) has no source in hand (refs. 44
and 46 are handbooks; Lange's has no liquids), and 0.14 to 0.016 is not an immersion oil's: it is held at 0.14.
The paper settles the substrate as fused silica: its FDTD takes the quartz's index as 1.46 (Methods, p. 7;
crystalline quartz's ordinary index is 1.54), each k range of Table 1 starts at its lowest temperature and quartz's
at fused silica's 1.29, and ref. 45 (Zeller & Pohl) is on non-crystalline solids; the wafer is Shin-Etsu's silicon on
quartz, bonded below 1000 °C, which crystalline quartz would not survive past its α-β transition at 573 °C (our
reading). Only Table 1's ρ, 2648 (crystalline quartz's; fused silica's is 2200), and Fig. 4b's "relaxation lifetime of
~1 ns" point the other way. Their Fig. 4b, however, cools as crystalline quartz would (√(k∥ k⊥) = 8.7 at 293 K,
`quartz("crystalline")`), not fused: on fused quartz the block cools far slower than their curve under either
reading of its colours, on crystalline quartz it follows it read as their data's range (VALIDATION.md, "Fig. 4b on
fused quartz"). So fused quartz is the reference and crystalline a note: a difference with the paper's Fig. 4b, not
with its substrate. NSRDS-8 gives crystalline quartz along c 11.6 at 273 K, near Table 1's 11.52.

The model: a quarter of the block (mirrors through its centre) on a quartz half-sphere of radius OUTER under an oil
half-sphere, T = 0 (the bath, 300 K) on both. The block starts at RISE = 1200 K above it (``thermal.transient(...,
initial=...)``, projected in C), silicon's k along its curve with c_p held at 712, as theirs, and the quartz along
its own. The projected start rings by half the jump in the block's corners, beyond silicon's melting point, and
hundreds of K below the bath in the quartz and oil next to it, for as long as heat takes to cross an element (h²/D);
there the constants are held at their data's ends (``ThermalState.cover`` warns of it). The projection also spreads
the start over the elements around the block (the block's mean at t = 0, a note). A bounded start
(``start="bounded"``) cannot ring, but at smoke it puts a third of the heat outside the block at t = 0.

What is compared:

- **Two routes** (pass/fail): with the constants at the bath the stepper from the warm block against the reduced
  model's impulse response, Σ φ_k β_k E e^{-λ_k t} with E = ρc_p V ΔT₀ (the warm start is C⁻¹ b E for the uniform
  source b in the block): the block's mean at 0.1, 1 and 7.5 ns.
- **Their Fig. 4b** (context): the simulated curve is ΔS/S, coloured by the block's mean ΔT; the dots, 0.1 ns apart,
  read off by their colour on the colour bar (its labels 0-800 K; the dark end coarse, so the last ns is
  uncertain to some tens of K). Against ours along the curves on Table 1's quartz, and on crystalline quartz.
- **Their colour scale** (context): the colours span the data's range, not ΔT from 0. The last dots (7-7.5 ns) are
  drawn in the bar's "0" while their ΔS/S (FIG4B_DSS, read off the curve's position) is still -1.24%, and ΔS/S over
  their colour's ΔT grows fivefold as it cools, where a ΔS/S linear in a small ΔT keeps it constant. So the colours
  are compared as c (ours - m), c and m fitted; and ΔS/S over our ΔT, which settles to a constant if their ΔT is ours.
  On both quartzes: only the crystalline one fits.
"""

from __future__ import annotations

import dataclasses
import warnings
from typing import TYPE_CHECKING

import numpy as np

from . import BenchmarkReport, Comparison, nanoparticle, references

if TYPE_CHECKING:
    from ..materials import Material
    from ..model import Model

SIDE, HEIGHT = 0.29, 0.15  # µm, the block of Fig. 4b
OUTER = 1.0  # µm, the quartz and oil half-spheres
BATH = 300.0  # K
RISE = 1200.0  # K: 1500 K in the block
LIGHT = 0.561  # µm: their light, and where their silicon's dn/dT is given
SILICON = dict(density=2329.0, heat_capacity=712.0)  # Table 1, held constant
OIL = dict(conductivity=0.14, heat_capacity=1760.0, density=1050.0)  # Table 1, at 300 K
QUARTZ = dict(density=2648.0, heat_capacity=739.0)  # Table 1, held
QUARTZ_VARIANTS = ("crystalline",)  # beside Table 1's (fused, along T): the quartz their Fig. 4b cools as
CHECK_TIMES = (0.1e-9, 1e-9, 7.5e-9)  # s, where the two routes are compared

FIG4B = {
    0.1: 771.0,
    0.2: 677.0,
    0.3: 613.0,
    0.5: 529.0,
    0.75: 437.0,
    1.0: 379.0,
    1.5: 298.0,
    2.5: 195.0,
    3.0: 150.0,
    4.0: 95.0,
    5.0: 59.0,
    6.0: 31.0,
    7.0: 6.0,
}
"""Their Fig. 4b, simulated: the block's mean ΔT (K) at t (ns), read off by the colour of the dots on the colour bar
(400 dpi; the bar's labels fitted to 8 K; the colour matched to 5 RGB levels or better at each dot)."""
FIG4B_SHOWN = (0.1, 1.0, 3.0, 6.0)  # ns: the times of FIG4B at which the notes print the variants

FIG4B_DSS = {
    0.1: -17.65,
    0.2: -14.83,
    0.3: -12.97,
    0.4: -11.61,
    0.5: -10.50,
    0.75: -8.57,
    1.0: -7.28,
    1.5: -5.57,
    2.0: -4.48,
    2.5: -3.75,
    3.0: -3.15,
    4.0: -2.41,
    5.0: -1.85,
    6.0: -1.54,
    7.0: -1.27,
    7.5: -1.24,
}
"""Their Fig. 4b, simulated: ΔS/S (%) at t (ns), read off the dots' position on the right axis (the arXiv version,
2001.08421v1, p. 10, which labels it "Simulated NDR (%)"; 600 dpi, the axis fitted to its six major ticks within
0.07%, each dot's centre to a pixel, 0.03%). The published figure is the same."""
DSS_SHOWN = (0.2, 1.0, 3.0, 6.0)  # ns: where the notes print their ΔS/S over our ΔT

LEVELS = {
    #        order; elements in the block over its height, on its contact over its side
    "smoke": dict(order=3, in_block=1 / 3, at_contact=1 / 6),
    "full": dict(order=4, in_block=1 / 6, at_contact=1 / 12),
}


def silicon() -> Material:
    """Silicon with k along its curve and ρ c_p held at Table 1's, the bath at 300 K.

    Returns
    -------
    Material
        ``Silicon()`` with the thermal set "duh2020".
    """
    from ..materials import Silicon

    # the thermal constants at the bath with Duh's dn/dT at 561 nm (optics="duh2020"), their curve with it
    base = Silicon(T=BATH, wavelength=LIGHT, optics="duh2020").thermal

    def held(temperature: float):
        return dataclasses.replace(base.at(temperature), **SILICON)

    thermal = dataclasses.replace(
        base,
        curve=held,
        name="duh2020",
        source="k, α: silicon_thermal along its curve; dn/dT: Duh et al., Nat. Commun. 11, 4101 (2020), Eq. 1, at "
        "561 nm; ρ, c_p: their Table 1, held",
        **SILICON,
    )
    return Silicon(T=BATH, wavelength=LIGHT, optics="duh2020", thermal=thermal)


def quartz(conductivity: float | str | None = None) -> Material:
    """Quartz with Table 1's ρ and c_p: Table 1's, fused quartz along its curve in T, or crystalline.

    Parameters
    ----------
    conductivity : float, "crystalline" or None, default None
        None: Table 1's quartz, k along NSRDS-8's fused quartz (`table1_quartz`). ``"crystalline"``: √(k∥ k⊥) at
        293 K, held (``Quartz(thermal="duh2020")``). A number: crystalline quartz with that k in W/(m K), held.

    Returns
    -------
    Material
        The quartz.
    """
    from ..materials import Quartz

    if conductivity is None:
        return Quartz(thermal=table1_quartz(BATH))
    material = Quartz(thermal="duh2020")
    if conductivity == "crystalline":
        return material
    source = f"k: {conductivity:g} W/(m K), a variant of this benchmark, held; ρ, c_p: Duh 2020, Table 1"
    return Quartz(thermal=dataclasses.replace(material.thermal, conductivity=float(conductivity), source=source))


def table1_quartz(T: float):
    """Table 1's quartz at temperature T: k along fused quartz, ρ and c_p held.

    k: NSRDS-8's clear fused quartz (`materials.fused_silica_thermal`); ρ 2648 and c_p 739 (Duh 2020, Table 1).

    Parameters
    ----------
    T : float
        The temperature, in K (100-1400 K, the table's).

    Returns
    -------
    ThermalConstants
        On its curve.
    """
    from ..materials import fused_silica_thermal

    fused = fused_silica_thermal(T)
    return dataclasses.replace(
        fused,
        density=QUARTZ["density"],
        heat_capacity=QUARTZ["heat_capacity"],
        name="duh2020 (fused, along T)",
        source=f"at {T:g} K: k: Powell, Ho & Liley, NSRDS-NBS 8 (1966), Table 14, clear fused quartz (Duh 2020's ref. "
        "43, their Table 1's 1.29-11.52 W/(m K)); ρ, c_p: Duh et al. 2020, Table 1, held",
        curve=table1_quartz,
    )


def oil() -> Material:
    """The immersion oil of Table 1, at 300 K.

    Returns
    -------
    Material
        A medium with ρ, c_p and k (index 1.515², unused).
    """
    from ..materials import Constant, Material, ThermalConstants

    thermal = ThermalConstants(**OIL, name="duh2020", source="Duh et al. 2020, Table 1, at 300 K")
    oil = Material(
        "oil",
        1.515**2,
        constants=[Constant("permittivity", 1.515**2, "", "index-matching oil, n 1.515 (no light in this benchmark)")],
        thermal=thermal,
    )
    return oil


def build(level: str, k_quartz: float | str | None = None) -> Model:
    """A quarter of the block on a quartz half-sphere under an oil half-sphere.

    Parameters
    ----------
    level : {"smoke", "full"}
        The element sizes and order (`LEVELS`).
    k_quartz : float, "crystalline" or None, default None
        The quartz (`quartz`): None, Table 1's.

    Returns
    -------
    Model
        Regions "block", "quartz", "oil"; faces "outer" (both half-spheres), ``sym_x``, ``sym_y``. The block's
        bottom at z = 0, its centre on the z axis.
    """
    from netgen.occ import Box, Glue, Pnt, Sphere

    from ..geom import primitives as P

    settings = LEVELS[level]
    big = 2 * OUTER
    block = Box(Pnt(0, 0, 0), Pnt(SIDE / 2, SIDE / 2, HEIGHT)).mat("block")
    block.maxh = settings["in_block"] * HEIGHT
    outside = Sphere(Pnt(0, 0, 0), OUTER)
    outside.faces.name = "outer"
    below = (outside * Box(Pnt(0, 0, -big), Pnt(big, big, 0))).mat("quartz")
    above = (outside * Box(Pnt(0, 0, 0), Pnt(big, big, big)) - block).mat("oil")

    def under_the_block(face) -> bool:
        return abs(face.center.z) < 1e-12 and all(
            v.p.x < SIDE / 2 + 1e-9 and v.p.y < SIDE / 2 + 1e-9 for v in face.vertices
        )

    shape = P.name_outside_faces(Glue([block, below, above]), mirrors=("x", "y"))
    nanoparticle.mark_faces(shape, [(under_the_block, None, settings["at_contact"] * SIDE)])
    regions = {"block": silicon(), "quartz": quartz(k_quartz), "oil": oil()}
    name = f"Duh 2020: a silicon block {SIDE * 1e3:g} x {SIDE * 1e3:g} x {HEIGHT * 1e3:g} nm on quartz in oil"
    return nanoparticle.quarter_model(shape, regions, settings["order"], OUTER / 4, name)


def start_heat() -> float:
    """The heat of the warm start, E = ρc_p V ΔT₀ of the whole block, in J.

    Returns
    -------
    float
        E in J.
    """
    return SILICON["density"] * SILICON["heat_capacity"] * SIDE**2 * HEIGHT * 1e-18 * RISE


def cooling(model: Model, times, along_curves: bool = True, order: int | None = None, backend: str = "auto"):
    """The block's mean rise as it cools from RISE, by `thermal.transient`.

    The start projected in C rings beyond the curves' data next to the jump (silicon's melting point, the quartz's
    100 K): there the constants are held at the data's ends, with a warning (module docstring).

    Parameters
    ----------
    model : Model
        From `build`.
    times : array_like of float
        The times, in s.
    along_curves : bool, default True
        Silicon's k along its curve; False: all at the bath.
    order : int, optional
        The element order.
    backend : str, default "auto"
        The direct solver.

    Returns
    -------
    means : ndarray of float
        The mean rise in the block, in K.
    result : Transient
        The stepped result.
    """
    from ..physics import thermal
    from ..physics.thermal import pulses

    source, nothing = thermal.uniform(model, ["block"]), pulses.Step(0.0)
    common = dict(order=order, fixed=["outer"], quiet=True, backend=backend)
    start = {"block": RISE}
    times = np.asarray(times, dtype=float)
    tolerance = 1e-4 if along_curves else 1e-6
    with warnings.catch_warnings():  # α above 1500 K is extrapolated, and the heat equation does not use it
        warnings.filterwarnings("ignore", message="The thermal curve of .* Silicon thermal expansion")
        result = thermal.transient(
            model, source, nothing, times, initial=start, along_curves=along_curves, tolerance=tolerance, **common
        )
    return model.mass_factor * (result.load @ result.values), result


def impulse(model: Model, times, order: int | None = None, backend: str = "auto"):
    """The block's mean rise after an impulse of the warm start's heat, by the reduced model.

    Parameters
    ----------
    model : Model
        From `build`.
    times : array_like of float
        The times, in s.
    order : int, optional
        The element order.
    backend : str, default "auto"
        The direct solver.

    Returns
    -------
    means : ndarray of float
        Σ_k (∫ q̂ φ_k) β_k E e^{-λ_k t}, in K.
    reduced : ReducedThermal
        The reduced model of the uniform source in the block.
    """
    from ..physics import thermal

    times = np.asarray(times, dtype=float)
    source = thermal.uniform(model, ["block"])
    reduced = thermal.reduce(
        model, source, times=(times.min() / 10, times.max()), order=order, fixed=["outer"], quiet=True, backend=backend
    )
    decay = reduced.weights[:, None] * start_heat() * np.exp(-np.outer(reduced.rates, times))
    return model.mass_factor * ((reduced.load @ reduced.vectors) @ decay), reduced


def _compare_routes(report: BenchmarkReport, model: Model, order: int, backend: str, tolerance: float) -> None:
    """With the constants at the bath: the stepper from the warm block against the reduced model's impulse."""
    checks = np.array(CHECK_TIMES)
    stepped, linear = cooling(model, checks, along_curves=False, order=order, backend=backend)
    by_impulse, reduced = impulse(model, checks, order=order, backend=backend)
    for t, a, b in zip(checks, stepped, by_impulse):
        report.comparisons.append(
            Comparison(
                f"the warm block's mean at {t * 1e9:g} ns, stepped (constants at {BATH:g} K)",
                a,
                b,
                tolerance,
                "reduced, impulse",
            )
        )
    report.notes["unknowns; reduced model; steps of the linear stepper"] = (
        f"{reduced.info['unknowns']:,}; {len(reduced.rates)} vectors; {linear.info['steps']}"
    )
    at_start = model.mass_factor * ((reduced.load @ reduced.vectors) @ (reduced.weights * start_heat()))
    report.notes[
        "the block's mean at t = 0 by the reduced model (K): below the start by what the projected jump spreads "
        "over the elements around the block, and by what is faster than the model's window"
    ] = f"{at_start:.1f} of {RISE:g}: about {1 - at_start / RISE:.1%}"


def _note_figure_4b(report: BenchmarkReport, model: Model, level: str, order: int, backend: str) -> None:
    """Their Fig. 4b beside ours along the curves, on Table 1's quartz and on crystalline quartz; silicon's k held."""
    read = sorted(FIG4B)  # ns
    every = sorted(set(read) | set(FIG4B_DSS))
    shown = [read.index(t) for t in FIG4B_SHOWN]
    theirs = np.array([FIG4B[t] for t in read])
    along, result = cooling(model, np.array(every) * 1e-9, order=order, backend=backend)
    ours = np.array([along[every.index(t)] for t in read])
    picks = np.array(read) * 1e-9
    constant, _ = cooling(model, picks, along_curves=False, order=order, backend=backend)
    report.notes["Fig. 4b: the block's mean ΔT (K) at t (ns), ours (theirs, read off the colours)"] = ", ".join(
        f"{t:g}: {a:.0f} ({b:.0f})" for t, a, b in zip(read, ours, theirs)
    )
    at = ", ".join(f"{t:g}" for t in FIG4B_SHOWN[:3])
    report.notes[f"silicon's k at {BATH:g} K throughout instead of along its curve: at {at} ns (K)"] = ", ".join(
        f"{constant[i]:.0f}" for i in shown[:3]
    )
    report.notes["steps along the curves; Newton steps"] = f"{result.info['steps']}; {result.info['newton']}"
    _note_colour_scale(report, dict(zip(every, along)), "Table 1's quartz")
    for k in QUARTZ_VARIANTS:
        variant, _ = cooling(build(level, k_quartz=k), np.array(every) * 1e-9, order=order, backend=backend)
        report.notes[f"Fig. 4b on {k} quartz: the block's mean ΔT (K) at t (ns), ours (theirs)"] = ", ".join(
            f"{t:g}: {variant[every.index(t)]:.0f} ({FIG4B[t]:.0f})" for t in read
        )
        _note_colour_scale(report, dict(zip(every, variant)), f"{k} quartz")


def colour_scale(ours: dict[float, float]) -> tuple[float, float, float]:
    """Fig. 4b's colours read as the data's range: their colour's ΔT = c (ours - m), by least squares.

    Parameters
    ----------
    ours : dict of float to float
        Our block's mean rise (K) at each time of FIG4B (ns).

    Returns
    -------
    c : float
        The scale.
    m : float
        The offset, in K: the rise their colour bar draws as 0.
    worst : float
        The largest misfit, in K.
    """
    read = sorted(FIG4B)
    mine = np.array([ours[t] for t in read])
    theirs = np.array([FIG4B[t] for t in read])
    (c, cm), *_ = np.linalg.lstsq(np.column_stack([mine, -np.ones_like(mine)]), theirs, rcond=None)
    return c, cm / c, float(np.max(np.abs(c * mine - cm - theirs)))


def _note_colour_scale(report: BenchmarkReport, ours: dict[float, float], label: str) -> None:
    """Fig. 4b's colours as the data's range; their ΔS/S over our ΔT and over their colours'."""
    c, m, worst = colour_scale(ours)
    report.notes[
        f"{label}: Fig. 4b's colours as their data's range, their ΔT = c (ours - m): c; m (K); largest misfit (K)"
    ] = f"{c:.3f}; {m:.0f} (ours at {max(FIG4B_DSS):g} ns, their last dot: {ours[max(FIG4B_DSS)]:.0f}); {worst:.0f}"
    at = ", ".join(f"{t:g}" for t in DSS_SHOWN)
    report.notes[f"{label}: their ΔS/S over our ΔT, and over their colours' ΔT (%/K), at {at} ns"] = "; ".join(
        f"{FIG4B_DSS[t] / ours[t]:.4f}, {FIG4B_DSS[t] / FIG4B[t]:.4f}" for t in DSS_SHOWN
    )


def run(level: str = "smoke", backend: str = "auto") -> BenchmarkReport:
    """Duh 2020: the block cooling on quartz by two routes; their Fig. 4b as context.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        Mesh, order and tolerances (LEVELS, references.toml).
    backend : str, default "auto"
        The direct solver.

    Returns
    -------
    BenchmarkReport
        The comparisons and notes listed in the module docstring.
    """
    settings, tolerances = LEVELS[level], references("duh2020")[level]
    order = settings["order"]
    report = BenchmarkReport("duh2020", level)
    model = build(level)
    _compare_routes(report, model, order, backend, tolerances["routes_rel_tol"])
    _note_figure_4b(report, model, level, order, backend)
    return report
