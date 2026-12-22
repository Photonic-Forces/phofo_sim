r"""Benchmark: a gold nanorod on crystalline quartz in air, cooling after a pulse, after
Park, Huang, Wang, Murphy & Cahill, J. Phys. Chem. C 116, 26335 (2012).

Their samples: CTAB-coated rods 11 × 44 nm on crystalline quartz, 5% coverage, pump and probe at the longitudinal
plasmon; in air the decay is a single exponential, fitted over 30-1500 ps with G_s = 140 ± 14 MW/(m² K) between rod
and quartz (G_f = 4 ± 4 to the air). Their model (§IV, Fig. 6) is not a rod on quartz: a cylinder 11 × 44 nm whose
axis holds a sink of 0.1 nm radius and infinite heat capacity, behind a layer standing for G_s on a contact strip of
width w = 5.5 nm (their Eq. 3); the quartz itself does not appear. So it cannot be rebuilt, and the comparison is
context: their fitted curve against a 3D rod on a quartz half-space with their G_s on a strip 5.5 nm wide.

Here a quarter of the rod (mirrors x, along the rod, and y) cut flat at the bottom to a strip of width w, on a
half-sphere of quartz (``Quartz()``, k = √(k∥ k⊥) = 8.7 W/(m K), c = 1.97 MJ/(m³ K)) held at the bath 1 µm away; c_Au
= 2.48 MJ/(m³ K) (theirs), k_Au 317; the air left out (G_f within 4 ± 4 of zero, and k_air 0.026). The rod is heated
by a flash of 1 fs (``nanoparticle.flash``), and its mean is over ΔT₀ = 1/(c_Au V), V the rod's volume on the mesh
(``nanoparticle.normalized_cooling``).

What is compared (``run``):

* **The isothermal rod on a sink, exact** (pass/fail): with k_Au 10³ times larger and h = G_s on the strip, the
  rod's mean is e^{-(t - FLASH/2)/τ₀}, τ₀ = c_Au V/(G_s w L), V the cut cylinder's volume.
* **Two routes** (pass/fail): the rod on quartz, its mean by the reduced model against the inverse Laplace transform.
* **Context** (notes): τ fitted to ours over their window against their Fig. 8a's fitted line (read off); how far
  ours is from one exponential; the G_s at which ours has their τ; the real gold on the sink against τ₀.
"""

from __future__ import annotations

import dataclasses
from typing import TYPE_CHECKING

import numpy as np

from . import BenchmarkReport, Comparison, nanoparticle, references, shared

if TYPE_CHECKING:
    from ..model import Model
    from ..physics.thermal import ReducedThermal

RADIUS, LENGTH, CONTACT = 0.0055, 0.044, 0.0055  # µm
G_S = 140e6  # W/(m² K)
C_AU = 2.48e6  # J/(m³ K)
K_AU, K_EXACT = 317.0, 317.0e3  # 10³ times: G_s r/k = 2.4e-6
QUARTZ_R = 1.0  # µm
WINDOW = (30e-12, 1500e-12)  # s, their fit
# Fig. 8a's fitted line (red), read at 400 dpi (152 px a decade, 0.3645 px a ps): ΔTr at t in ps
FIG8A = {186.6: 8.59e-4, 598.0: 2.91e-4, 1009.6: 1.016e-4, 1421.0: 3.68e-5}
FIG8A_TAU = 0.391e-9  # s, the line's slope over 187-1421 ps
FIG8A_TAU_HALVES = (0.381e-9, 0.402e-9)  # s, its slope before and after 600 ps
SINK_TIMES = (0.03e-9, 0.3e-9, 1e-9, 1.5e-9)  # s, where the exact and the two routes are compared
LEVELS = {
    #        order; elements in the rod over its radius, on the strip over its width
    "smoke": dict(order=3, in_rod=0.5, at_contact=0.25),
    "full": dict(order=4, in_rod=0.25, at_contact=0.125),
}


def depth() -> float:
    """How much of the cylinder is cut off to leave a flat strip of width CONTACT, in µm.

    Returns
    -------
    float
        The depth, r - √(r² - (w/2)²).
    """
    return RADIUS - np.sqrt(RADIUS**2 - (CONTACT / 2) ** 2)


def volume() -> float:
    """The cut cylinder's volume, in m³.

    Returns
    -------
    float
        L (πr² - the segment below the strip).
    """
    r, d = RADIUS * 1e-6, depth() * 1e-6
    segment = r**2 * np.arccos((r - d) / r) - (r - d) * np.sqrt(2 * r * d - d**2)
    return LENGTH * 1e-6 * (np.pi * r**2 - segment)


def tau0() -> float:
    """The lumped time c_Au V/(G_s w L), in s.

    Returns
    -------
    float
        The time τ₀.
    """
    return C_AU * volume() / (G_S * CONTACT * 1e-6 * LENGTH * 1e-6)


def build(level: str, quartz: bool = True, k_gold: float = K_AU) -> Model:
    """A quarter of the rod, cut flat to the strip at z = 0, on a quartz half-sphere or alone.

    Parameters
    ----------
    level : {"smoke", "full"}
        The element sizes and order (`LEVELS`).
    quartz : bool, default True
        False for the rod alone (its strip then "outer").
    k_gold : float, default K_AU
        The gold's conductivity, in W/(m K).

    Returns
    -------
    Model
        Regions "particle" (and "quartz"); faces "interface" (the strip, between them), "outer" (the quartz's
        half-sphere; the strip for the rod alone), "free", ``sym_x``, ``sym_y``.
    """
    from netgen.occ import Box, Cylinder, Glue, Pnt, Sphere, X

    from ..geom import primitives as P
    from ..materials import Gold, Quartz

    settings = LEVELS[level]
    centre = RADIUS - depth()
    big = 2 * QUARTZ_R
    rod = Cylinder(Pnt(0, 0, centre), X, RADIUS, LENGTH / 2) * Box(Pnt(0, 0, 0), Pnt(big, big, big))
    rod.mat("particle")
    rod.maxh = settings["in_rod"] * RADIUS
    gold = Gold(thermal="reference")
    gold = Gold(
        thermal=dataclasses.replace(
            gold.thermal,
            conductivity=k_gold,
            heat_capacity=C_AU / gold.thermal.density,
            name="park2012",
            source=f"k: {k_gold:g} W/(m K) ({'the reference' if k_gold == K_AU else '10³ times it: the isothermal rod'}); "
            f"ρ c_p {C_AU / 1e6:g} MJ/(m³ K): Park et al., J. Phys. Chem. C 116, 26335 (2012), at the reference ρ",
        )
    )
    at_contact = settings["at_contact"] * CONTACT

    def strip(face) -> bool:
        return abs(face.center.z) < 1e-12 and all(v.p.y < CONTACT / 2 * (1 + 1e-9) for v in face.vertices)

    def on_the_sphere(face) -> bool:
        return all(abs(np.sqrt(v.p.x**2 + v.p.y**2 + v.p.z**2) - QUARTZ_R) < 1e-9 for v in face.vertices)

    def under_the_rod(face) -> bool:
        return strip(face) and face.center.x < LENGTH / 2 + 1e-9

    if quartz:
        half = Sphere(Pnt(0, 0, 0), QUARTZ_R) * Box(Pnt(0, 0, -big), Pnt(big, big, 0))
        half.mat("quartz")
        shape = P.name_outside_faces(Glue([rod, half]), mirrors=("x", "y"), free="free")
        nanoparticle.mark_faces(shape, [(on_the_sphere, "outer", None), (under_the_rod, "interface", at_contact)])
        regions = {"particle": gold, "quartz": Quartz()}
        maxh = QUARTZ_R / 4
    else:
        shape = P.name_outside_faces(rod, mirrors=("x", "y"), free="free")
        nanoparticle.mark_faces(shape, [(strip, "outer", at_contact)])
        regions, maxh = {"particle": gold}, LENGTH / 4
    name = "Park 2012: a gold rod 11 x 44 nm" + (" on quartz" if quartz else " on a sink")
    return nanoparticle.quarter_model(shape, regions, settings["order"], maxh, name)


def reduced_rod(model: Model, order: int, conductance: float = G_S, backend: str = "auto") -> ReducedThermal:
    """The reduced model of the rod heated evenly, over 1 ps to 10 ns.

    Parameters
    ----------
    model : Model
        From `build`.
    order : int
        The element order.
    conductance : float, default G_S
        G_s on the strip, in W/(m² K): an interface conductance to the quartz, or h to the bath for the rod alone.
    backend : str, default "auto"
        The direct solver.

    Returns
    -------
    ReducedThermal
        The model.
    """
    if "quartz" in model.materials:
        kw = dict(fixed=["outer"], interfaces={"interface": conductance})
    else:
        kw = dict(fixed=[], convective={"outer": conductance})
    return nanoparticle.reduced_particle(model, (1e-12, 1e-8), order, backend, **kw)


def fitted_tau(model_r: ReducedThermal, window: tuple[float, float] = WINDOW) -> tuple[float, float, float]:
    """The τ of e^{-t/τ} fitted to the log of the mean over the window, and over its two halves.

    Parameters
    ----------
    model_r : ReducedThermal
        From `reduced_rod`.
    window : tuple of float, default WINDOW
        The fit's window, in s.

    Returns
    -------
    tuple of float
        The τ over the window, before its middle, after it (s).
    """
    times = np.linspace(*window, 201)
    log = np.log(nanoparticle.normalized_cooling(model_r, times))
    middle = len(times) // 2

    def slope(t, y):
        return -1 / np.polyfit(t, y, 1)[0]

    return slope(times, log), slope(times[: middle + 1], log[: middle + 1]), slope(times[middle:], log[middle:])


def _compare_sink(report: BenchmarkReport, level: str, order: int, backend: str, tolerance: float) -> None:
    """The isothermal rod on a sink against the exponential; the real gold on the sink as a note."""
    times = np.array(SINK_TIMES)
    with shared.StiffSolves("the isothermal rod (10³ k_Au)") as stiff:
        isothermal = reduced_rod(build(level, quartz=False, k_gold=K_EXACT), order, backend=backend)
    report.notes.update(stiff.note())
    exact = np.exp(-(times - nanoparticle.FLASH / 2) / tau0())
    for t, a, b in zip(times, nanoparticle.normalized_cooling(isothermal, times), exact):
        report.comparisons.append(
            Comparison(f"isothermal rod on a sink: ΔT/ΔT₀ at {t * 1e9:g} ns", a, b, tolerance, "exact")
        )
    real = reduced_rod(build(level, quartz=False), order, backend=backend)
    last = times[-1]
    over = nanoparticle.normalized_cooling(real, [last])[0] / np.exp(-(last - nanoparticle.FLASH / 2) / tau0())
    report.notes[f"τ₀ = c V/(G_s w L) (ns); the real gold on the sink over the exponential at {last * 1e9:g} ns"] = (
        f"{tau0() * 1e9:.4f}; {over - 1:+.2e}"
    )


def _compare_routes(report: BenchmarkReport, rod: ReducedThermal, order: int, backend: str, tolerance: float) -> None:
    """The rod on quartz: the reduced model against the inverse Laplace transform."""
    report.notes["unknowns on quartz; reduced model"] = f"{rod.info['unknowns']:,}; {len(rod.rates)} vectors"
    nanoparticle.compare_with_laplace(
        report,
        rod,
        np.array(SINK_TIMES),
        tolerance,
        "on quartz: the rod's mean at {:g} ns, reduced (K/J)",
        order,
        backend,
        fixed=["outer"],
        interfaces={"interface": G_S},
    )


def _note_figure_8a(report: BenchmarkReport, rod: ReducedThermal) -> None:
    """Their Fig. 8a's fitted line: its τ against ours over their window, and the curve at the points read off."""
    span = f"{WINDOW[0] * 1e12:g}-{WINDOW[1] * 1e12:g} ps"
    tau, early, late = fitted_tau(rod)
    theirs_early, theirs_late = FIG8A_TAU_HALVES
    report.notes[
        f"on quartz, G_s = {G_S / 1e6:g}: τ fitted over {span}, before and after {sum(WINDOW) / 2 * 1e12:g} ps (ns); "
        "theirs"
    ] = (
        f"{tau * 1e9:.3f}, {early * 1e9:.3f}, {late * 1e9:.3f}; "
        f"{FIG8A_TAU * 1e9:.3f} ({theirs_early * 1e9:.3f}, {theirs_late * 1e9:.3f})"
    )
    read = sorted(FIG8A)  # ps
    ours = nanoparticle.normalized_cooling(rod, np.array(read) * 1e-12)
    theirs = np.array([FIG8A[t] for t in read])
    report.notes[
        f"over the value at {read[0]:.0f} ps, at {', '.join(f'{t:.0f}' for t in read[1:])} ps: "
        "ours (their Fig. 8a line)"
    ] = ", ".join(f"{a / ours[0]:.4f} ({b / theirs[0]:.4f})" for a, b in zip(ours[1:], theirs[1:]))


def _note_fitted_conductance(report: BenchmarkReport, model: Model, order: int, backend: str) -> None:
    """The G_s at which our rod on quartz has their τ, between G_S/2 and 4 G_S (NaN if it is not there)."""
    from scipy.optimize import brentq

    taus = {}  # by G: brentq asks for its two ends again

    def miss(g: float) -> float:
        if g not in taus:
            taus[g] = fitted_tau(reduced_rod(model, order, conductance=g, backend=backend))[0]
        return taus[g] - FIG8A_TAU

    low, high = 0.5 * G_S, 4 * G_S
    g_fit = brentq(miss, low, high, xtol=1e5) if miss(high) < 0 < miss(low) else float("nan")
    report.notes[f"the G_s at which ours has their τ over {WINDOW[0] * 1e12:g}-{WINDOW[1] * 1e12:g} ps (MW/(m² K))"] = (
        f"{g_fit / 1e6:.0f}"
    )


def run(level: str = "smoke", backend: str = "auto") -> BenchmarkReport:
    """Park 2012: the isothermal rod on a sink, two routes on quartz; Park's τ in air as context.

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
    settings, tolerances = LEVELS[level], references("park2012")[level]
    order = settings["order"]
    report = BenchmarkReport("park2012", level)
    _compare_sink(report, level, order, backend, tolerances["sink_rel_tol"])
    model = build(level)
    rod = reduced_rod(model, order, backend=backend)
    _compare_routes(report, rod, order, backend, tolerances["routes_rel_tol"])
    _note_figure_8a(report, rod)
    _note_fitted_conductance(report, model, order, backend)
    return report
