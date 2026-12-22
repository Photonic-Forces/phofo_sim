r"""Benchmark: gold nanodisks on sapphire cooling after one pulse, after Rouxel,
Diego, Medeghini, Maioli, Rossella, Vallée, Banfi, Crut & Del Fatti, J. Phys. Chem. C 124, 15625 (2020).

Their model (Experimental and Theoretical Methods, p. 15627): finite elements, axisymmetric, in time with a 10 ps step;
a uniform ΔT₀ in the disk at t = 0; the sapphire "a half-sphere of 1 µm radius (large enough to ensure that the choice
of boundary conditions at its external border does not influence the computed dynamics)"; c_Au = 2.5, c_Al₂O₃ = 3.1
MJ/(m³ K), k_Au = 317, k_Al₂O₃ = 25 W/(m K) (``Gold(thermal="rouxel2020")``, ``Sapphire(thermal="rouxel2020")``);
perfect contact or an interface conductance G. The conditions on the outer sphere and the disk's free faces are not
stated: here T = 0 and insulated (``run`` notes what another outer condition changes). Their FEM results, plotted:
Fig. 4c, the normalized mean of four disks (h = 18, 40 nm; D = 80, 160 nm) at G = 70 MW/(m² K) to 2.7 ns, with the
limits of a sapphire that conducts without limit (e^{-t/τ}, τ = c_Au h/G) and of no interface; Fig. 4d, τ₁ of
"exponential fits of the FEM-simulated cooling dynamics" against D for G = 50, 60, 80, 100 MW/(m² K), with the measured
τ₁ (about 0.7 ns at h = 18 nm and 1.7 ns at 40 nm), which they fit with G = 75 ± 10 and 60 ± 10.

Here a quarter of the disk on a quarter of the half-sphere (mirrors x and y), heated by a flash of 1 fs
(``nanoparticle.flash``); the mean is over ΔT₀ = 1/(c_Au V), V the disk's volume on the mesh.

What is compared (``run``):

* **The disk on a perfect sink, exact** (pass/fail): the disk alone, h = G on its bottom face, insulated elsewhere: the
  problem is 1D in z, and its mean after a uniform start is Σ 2Bi²/(β²(β² + Bi² + Bi)) e^{-β²κt/h²},
  β tan β = Bi = Gh/k (Carslaw & Jaeger §3.10). Both heights.
* **Two routes** (pass/fail): the disk's mean on sapphire by the reduced model against the inverse Laplace transform.
* **Fig. 4c** (their FEM, read off the figure: one pixel is 1.4% of the value; pass/fail): the normalized mean of the
  four disks at G = 70 MW/(m² K), at three times each where the curve is clear of the others.
* **Fig. 4d** (their FEM, read off: one pixel is 0.012 ns at h = 40 nm, 0.006 ns at 18 nm; pass/fail): τ₁ of e^{-t/τ}
  fitted to the normalized mean over 0-2.5 ns (`fitted_tau`; their fit is not stated, this one reproduces them), at
  D = 100 and 140 nm and the four G.
* Notes: τ₁ at their fitted G against the measured 0.7 and 1.7 ns; Fig. 4c's two limits; the outer condition.
"""

from __future__ import annotations

import dataclasses
from typing import TYPE_CHECKING

import numpy as np

from . import BenchmarkReport, Comparison, nanoparticle, references

if TYPE_CHECKING:
    from typing import Any

    from ..materials import Gold, Sapphire
    from ..model import Model
    from ..physics.thermal import ReducedThermal

SUBSTRATE = 1.0  # µm, the sapphire half-sphere's radius
FITTED = {0.018: 75e6, 0.040: 60e6}  # W/(m² K): G fitted to the measured τ₁ for each height
MEASURED_TAU = {0.018: 0.7e-9, 0.040: 1.7e-9}  # s: "about 0.7 and 1.7 ns" beyond 500 ps
FIG4C_G = 70e6  # W/(m² K)
FIG4C = {  # (h, D) in µm: {t in ns: the normalized mean}, read off Fig. 4c at 400 dpi (log axis 167.5 px a decade)
    (0.018, 0.08): {1.0: 0.241, 2.0: 0.0593, 2.5: 0.0300},
    (0.018, 0.16): {1.0: 0.255, 2.0: 0.0729, 2.5: 0.0409},
    (0.040, 0.08): {1.5: 0.385, 2.0: 0.280, 2.5: 0.203},
    (0.040, 0.16): {1.0: 0.550, 2.0: 0.300, 2.5: 0.225},
}
FIG4D = {  # (h, G): {D in µm: τ₁ in ns}, read off Fig. 4d at 400 dpi (86.5 and 173 px a ns)
    (0.040, 50e6): {0.10: 2.139, 0.14: 2.173},
    (0.040, 60e6): {0.10: 1.809, 0.14: 1.850},
    (0.040, 80e6): {0.10: 1.387, 0.14: 1.434},
    (0.040, 100e6): {0.10: 1.139, 0.14: 1.185},
    (0.018, 50e6): {0.10: 0.971, 0.14: 0.991},
    (0.018, 60e6): {0.10: 0.809, 0.14: 0.832},
    (0.018, 80e6): {0.10: 0.624, 0.14: 0.642},
    (0.018, 100e6): {0.10: 0.512, 0.14: 0.529},
}
FIT_WINDOW = (0.0, 2.5e-9)  # s: Fig. 4c's range
SINK_TIMES = (0.1e-9, 0.5e-9, 1e-9, 3e-9)
LEVELS = {
    #        order; the elements in the disk over its height, at the interface over D, in the sapphire, in µm
    "smoke": dict(order=3, in_disk=0.5, at_interface=0.125, in_substrate=0.25),
    "full": dict(order=4, in_disk=0.25, at_interface=0.0625, in_substrate=0.125),
}


def materials() -> tuple[Gold, Sapphire]:
    """Gold and sapphire with Rouxel et al.'s constants.

    Returns
    -------
    tuple of Gold and Sapphire
        The two materials.
    """
    from ..materials import Gold, Sapphire

    return Gold(thermal="rouxel2020"), Sapphire(thermal="rouxel2020")


def build(diameter: float, height: float, level: str, substrate: float | None = SUBSTRATE) -> Model:
    """A quarter of the disk on a quarter of the sapphire half-sphere, mirrors x and y.

    Parameters
    ----------
    diameter, height : float
        The disk's D and h, in µm.
    level : {"smoke", "full"}
        The element sizes and order (`LEVELS`).
    substrate : float or None, default SUBSTRATE
        The half-sphere's radius, in µm; None for the disk alone.

    Returns
    -------
    Model
        Regions "particle" (and "substrate"); faces "interface" between them (the disk alone: its bottom face is
        "outer"), "outer" the half-sphere, "free" the other outside faces, ``sym_x``, ``sym_y``.
    """
    from netgen.occ import Box, Glue, Pnt, Sphere, Z
    from netgen.occ import Cylinder as OccCylinder

    from ..geom import primitives as P

    settings = LEVELS[level]
    radius = diameter / 2
    big = 4 * (substrate or diameter)
    quarter = Box(Pnt(0, 0, -big), Pnt(big, big, big))
    disk = OccCylinder(Pnt(0, 0, 0), Z, radius, height) * quarter
    disk.mat("particle")
    disk.maxh = settings["in_disk"] * height
    gold, sapphire = materials()
    name = f"Rouxel 2020: a gold disk D = {diameter * 1e3:g} nm, h = {height * 1e3:g} nm"

    def at_the_bottom(face) -> bool:
        return abs(face.center.z) < 1e-12

    if substrate is None:
        shape = P.name_outside_faces(disk, mirrors=("x", "y"), free="free")
        nanoparticle.mark_faces(shape, [(at_the_bottom, "outer", None)])
        regions = {"particle": gold}
        maxh = diameter / 2
    else:
        below = Sphere(Pnt(0, 0, 0), substrate) * Box(Pnt(0, 0, -substrate), Pnt(substrate, substrate, 0))
        below.mat("substrate")
        below.maxh = settings["in_substrate"] * substrate

        def distances(face) -> list[float]:
            return [np.sqrt(v.p.x**2 + v.p.y**2 + v.p.z**2) for v in face.vertices]

        def under_the_disk(face) -> bool:
            return at_the_bottom(face) and max(distances(face)) < radius * (1 + 1e-9)

        def on_the_sphere(face) -> bool:
            return face.name == "free" and all(abs(r - substrate) < 1e-9 for r in distances(face))

        shape = P.name_outside_faces(Glue([disk, below]), mirrors=("x", "y"), free="free")
        nanoparticle.mark_faces(
            shape,
            [(under_the_disk, "interface", settings["at_interface"] * diameter), (on_the_sphere, "outer", None)],
        )
        regions = {"particle": gold, "substrate": sapphire}
        maxh = substrate / 4
        name += f" on sapphire ({substrate:g} µm)"
    return nanoparticle.quarter_model(shape, regions, settings["order"], maxh, name)


def sink_mean(height: float, conductance: float, times) -> np.ndarray:
    """The exact mean of a slab after a uniform start, insulated on one face, h = G to T = 0 on the other.

    Parameters
    ----------
    height : float
        The slab's thickness, in µm.
    conductance : float
        G, in W/(m² K).
    times : array_like of float
        The times, in s.

    Returns
    -------
    ndarray of float
        The mean over its start, one per time.
    """
    from scipy.optimize import brentq

    gold, _ = materials()
    k, c = gold.thermal.conductivity, gold.volumetric_heat_capacity
    h = height * 1e-6
    biot = conductance * h / k
    betas = [
        brentq(lambda b: b * np.tan(b) - biot, n * np.pi + 1e-12, n * np.pi + np.pi / 2 - 1e-12) for n in range(60)
    ]
    betas = np.array(betas)
    weights = 2 * biot**2 / (betas**2 * (betas**2 + biot**2 + biot))
    times = np.asarray(times, dtype=float)
    return np.exp(-np.outer(times, betas**2 * k / (c * h**2))) @ weights


def _reduced_disk(
    model: Model, conductance: float | None, times, order: int, backend: str, kept: dict | None, **kw: Any
) -> ReducedThermal:
    """The reduced model of the disk for times up to the last of `times` (`cooling`), kept in `kept` if given."""
    kw.setdefault("fixed", ["outer"])
    interfaces = {} if conductance is None or "substrate" not in model.materials else {"interface": conductance}
    window = (1e-12, 3 * max(times))
    return nanoparticle.reduced_particle(model, window, order, backend, kept, interfaces=interfaces, **kw)


def cooling(model: Model, conductance: float | None, times, order: int, backend: str = "auto", **kw):
    """The disk's mean over ΔT₀ after a flash, by the reduced model.

    Parameters
    ----------
    model : Model
        From `build`.
    conductance : float or None
        G on "interface", in W/(m² K); None for none (perfect contact).
    times : array_like of float
        The times, in s.
    order : int
        The element order.
    backend : str, default "auto"
        The direct solver.
    **kw
        Passed to ``thermal.reduce`` (``convective``, ``fixed``).

    Returns
    -------
    tuple of ndarray and ReducedThermal
        The mean over ΔT₀ = 1/(c_Au V) at each time (``nanoparticle.normalized_cooling``); the reduced model, made
        for 1 ps to three times the last time.
    """
    reduced = _reduced_disk(model, conductance, times, order, backend, None, **kw)
    return nanoparticle.normalized_cooling(reduced, times), reduced


def fitted_tau(times, mean) -> float:
    """The τ of e^{-t/τ} fitted to the normalized mean by least squares, its amplitude held at 1.

    The fit that reproduces Rouxel's Fig. 4d (to 1.1% at all 16 points read) from curves that match their Fig. 4c:
    other fits move τ₁ by up to 19% (fitting the log over 0.5-2.5 ns) at large G, where the decay is least
    exponential. Inferred: the paper says only "exponential fits of the FEM-simulated cooling dynamics".

    Parameters
    ----------
    times, mean : array_like of float
        The times (s), evenly spaced over FIT_WINDOW, and the mean over ΔT₀.

    Returns
    -------
    float
        The fitted τ₁, in s.
    """
    from scipy.optimize import curve_fit

    times, mean = np.asarray(times), np.asarray(mean)
    guess = times[np.argmin(np.abs(mean - np.exp(-1)))]
    (tau,), _ = curve_fit(lambda t, tau: np.exp(-t / tau), times, mean, p0=(guess,))
    return float(tau)


@dataclasses.dataclass
class _Disks:
    """The disks on sapphire of one run: each mesh built once, and the reduced models at Fig. 4c's G kept."""

    level: str
    order: int
    backend: str
    tolerances: dict
    models: dict = dataclasses.field(default_factory=dict)
    kept: dict = dataclasses.field(default_factory=dict)

    def model(self, height: float, diameter: float) -> Model:
        """The disk of that height and diameter on the 1 µm half-sphere."""
        if (height, diameter) not in self.models:
            self.models[height, diameter] = build(diameter, height, self.level)
        return self.models[height, diameter]

    def reduced(self, height: float, diameter: float, conductance: float | None, times, **kw: Any) -> ReducedThermal:
        """Its reduced model through G for those times. Those at FIG4C_G are kept: two routes, Fig. 4c and the
        note on the outer condition ask for the same ones (the others are asked for once, and let go)."""
        kept = self.kept if conductance == FIG4C_G else None
        return _reduced_disk(self.model(height, diameter), conductance, times, self.order, self.backend, kept, **kw)

    def cooling(self, height: float, diameter: float, conductance: float | None, times, **kw: Any) -> np.ndarray:
        """Its mean over ΔT₀ at those times."""
        return nanoparticle.normalized_cooling(self.reduced(height, diameter, conductance, times, **kw), times)

    def tau(self, height: float, diameter: float, conductance: float) -> float:
        """τ₁ fitted to its mean over FIT_WINDOW, in s."""
        window = np.linspace(*FIT_WINDOW, 101)[1:]
        return fitted_tau(window, self.cooling(height, diameter, conductance, window))


def _compare_sink(report: BenchmarkReport, disks: _Disks) -> None:
    """The disk alone on a perfect sink against the exact series, both heights."""
    for height in sorted(FITTED):
        alone = build(0.08, height, disks.level, substrate=None)
        g = FITTED[height]
        ours, _ = cooling(alone, None, SINK_TIMES, disks.order, disks.backend, fixed=[], convective={"outer": g})
        exact = sink_mean(height, g, np.array(SINK_TIMES) - nanoparticle.FLASH / 2)
        for t, a, b in zip(SINK_TIMES, ours, exact):
            report.comparisons.append(
                Comparison(
                    f"h = {height * 1e3:g} nm on a sink, G = {g / 1e6:g} MW/(m² K): mean at {t * 1e9:g} ns",
                    a,
                    b,
                    disks.tolerances["sink_rel_tol"],
                    "exact",
                )
            )


def _compare_routes(report: BenchmarkReport, disks: _Disks) -> None:
    """The smallest disk on sapphire: the reduced model against the inverse Laplace transform."""
    height, diameter = 0.018, 0.08
    picks = np.array([0.1e-9, 1e-9, 2.5e-9])
    reduced = disks.reduced(height, diameter, FIG4C_G, picks)
    report.notes[f"unknowns (h = {height * 1e3:g} nm, D = {diameter * 1e3:g} nm)"] = f"{reduced.info['unknowns']:,}"
    nanoparticle.compare_with_laplace(
        report,
        reduced,
        picks,
        disks.tolerances["routes_rel_tol"],
        f"h = {height * 1e3:g} nm, D = {diameter * 1e3:g} nm, G = {FIG4C_G / 1e6:g}: mean at {{:g}} ns, reduced",
        disks.order,
        disks.backend,
        over=nanoparticle.flash_rise(reduced.model),
        fixed=["outer"],
        interfaces={"interface": FIG4C_G},
    )


def _compare_figure_4c(report: BenchmarkReport, disks: _Disks) -> None:
    """Fig. 4c: the normalized mean of the four disks at G = 70 MW/(m² K)."""
    for (height, diameter), values in FIG4C.items():
        paper = dict(sorted(values.items()))
        times = np.array(list(paper)) * 1e-9
        nanoparticle.compare_figure(
            report,
            f"Fig. 4c, h = {height * 1e3:g} nm, D = {diameter * 1e3:g} nm: ΔT/ΔT₀ at {{:g}} ns",
            disks.cooling(height, diameter, FIG4C_G, times),
            paper,
            disks.tolerances["figure_tol"],
            "Rouxel FEM (read off)",
        )


def _compare_figure_4d(report: BenchmarkReport, disks: _Disks) -> None:
    """Fig. 4d: τ₁ at two diameters and four G, both heights."""
    for (height, g), values in FIG4D.items():
        nanoparticle.compare_figure(
            report,
            f"Fig. 4d, h = {height * 1e3:g} nm, D = {{:g}} nm, G = {g / 1e6:g}: τ₁ (ns)",
            [disks.tau(height, diameter, g) * 1e9 for diameter in values],
            {diameter * 1e3: paper for diameter, paper in values.items()},
            disks.tolerances["figure_tol"],
            "Rouxel FEM (read off)",
        )


def _note_measured(report: BenchmarkReport, disks: _Disks) -> None:
    """τ₁ at the G they fitted, beside the measured τ₁."""
    for height, g in FITTED.items():
        row = [f"D {diameter * 1e3:g} nm {disks.tau(height, diameter, g) * 1e9:.3f}" for diameter in (0.08, 0.16)]
        report.notes[
            f"τ₁ (ns) at h = {height * 1e3:g} nm, G = {g / 1e6:g} (measured about {MEASURED_TAU[height] * 1e9:g})"
        ] = ", ".join(row)


def _note_limits(report: BenchmarkReport, disks: _Disks) -> None:
    """Fig. 4c's two limits: no interface, and a sapphire that takes all the heat."""
    gold, _ = materials()
    for height in sorted(FITTED):
        times = np.array([1.0, 2.5]) * 1e-9
        perfect = disks.cooling(height, 0.08, None, times)
        sink = np.exp(-times / (gold.volumetric_heat_capacity * height * 1e-6 / FIG4C_G))
        report.notes[f"Fig. 4c's limits, h = {height * 1e3:g} nm, D = 80 nm, at 1 and 2.5 ns"] = (
            f"no interface {perfect[0]:.4f}, {perfect[1]:.2e}; sapphire a sink {sink[0]:.4f}, {sink[1]:.4f}"
        )


def _note_outer(report: BenchmarkReport, disks: _Disks) -> None:
    """What another condition on the outer sphere, or a wider sphere, changes."""
    _, sapphire = materials()
    height, diameter = 0.018, 0.16
    times = np.array([1.0, 2.5]) * 1e-9
    base = disks.cooling(height, diameter, FIG4C_G, times)
    robin = {"outer": sapphire.thermal.conductivity / (SUBSTRATE * 1e-6)}
    other = disks.cooling(height, diameter, FIG4C_G, times, fixed=[], convective=robin)
    twice = build(diameter, height, disks.level, substrate=2 * SUBSTRATE)
    wider, _ = cooling(twice, FIG4C_G, times, disks.order, disks.backend)
    report.notes[
        f"the outer condition, h = {height * 1e3:g} nm, D = {diameter * 1e3:g} nm, G = {FIG4C_G / 1e6:g}: "
        f"the mean at 1, 2.5 ns over T = 0 at {SUBSTRATE:g} µm, - 1"
    ] = (
        f"h = k/r at {SUBSTRATE:g} µm {other[0] / base[0] - 1:+.1e}, {other[1] / base[1] - 1:+.1e}; "
        f"T = 0 at {2 * SUBSTRATE:g} µm {wider[0] / base[0] - 1:+.1e}, {wider[1] / base[1] - 1:+.1e}"
    )


def run(level: str = "smoke", backend: str = "auto") -> BenchmarkReport:
    """Rouxel 2020: the disk on a sink against the exact series, two routes, Rouxel's Fig. 4c and 4d.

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
    report = BenchmarkReport("rouxel2020", level)
    disks = _Disks(level, LEVELS[level]["order"], backend, references("rouxel2020")[level])
    _compare_sink(report, disks)
    _compare_routes(report, disks)
    _compare_figure_4c(report, disks)
    _compare_figure_4d(report, disks)
    _note_measured(report, disks)
    _note_limits(report, disks)
    _note_outer(report, disks)
    return report
