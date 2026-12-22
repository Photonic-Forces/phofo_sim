r"""Benchmark: a laser-heated silicon sphere on a 15 nm silicon nitride membrane in vacuum, after Fiedler, Monin,
Sugimoto, Fujii, Albrecht & Polman, ACS Photonics 12, 5668 (2025), and its SI.

Their model (SI, Table S1 and pp. S7-S9): a silicon sphere of R = 125 nm on a Si₃N₄ membrane 15 nm thick, 10 µm
square, its edges at 293 K, in vacuum (no radiation, no interface conductance); the heat σ_abs I spread evenly in the
sphere, σ_abs = 40,010 nm² at 442 nm (Mie in vacuum, Green's silicon); 80% of the laser's output reaching the sample,
a spot of radius 600 nm; Si k 148 W/(m K), ρ 2.33 g/cm³, c_p 0.71 J/(g K); Si₃N₄ k 32 (bulk: 3.2 gave
"unrealistic" temperatures), 3.44 g/cm³, 0.7 J/(g K); the sphere touching the membrane on a flat patch of 1-700 nm².
Their numbers at 9.6 mW (main text, p. 5672; SI Fig. S9): a rise "close to 670 °C" for 3 nm², at least 450 °C as
the contact grows to 2,827 nm²; the measured 585 ± 12 °C is matched by about 100 nm².

The model here: the problem is axisymmetric up to the square's corners, so the membrane is a disk of RIM = 0.5 µm
(a quarter, mirrors x = 0 and y = 0) whose rim carries what the rest of the square does: beyond a few sphere radii
the heat flows radially through the film, T = P ln(ρ/r)/(2π k t), with ρ = 0.539352 L the conformal radius of the
square of side L seen from its centre (`square_conformal_radius`), so that h = k/(RIM ln(ρ/RIM)) on the rim is exact
for it (the square's first other term, cos 4θ, is (RIM/L)⁴ ≈ 6e-6 smaller). The sphere is cut flat where it touches,
a disk of the contact's area; every other face is insulating (vacuum).

What is compared (``run``):

* **Exact** (pass/fail): the membrane's temperature at r = 0.25 and 0.4 µm against P ln(ρ/r)/(2π k t), for the
  smallest and the largest contact.
* **Fiedler's numbers** (context, in the notes): the rise (the largest in the mesh, in the sphere) at 2,827 nm²
  against their 450 K, at 3 nm² against their 670 K and at 100 nm² against the measured 565 K, with the constriction
  of two half-spaces joined by the disk, (1/k_Si + 1/k_N)/(4a), beside them (ours is 4.5 times their 670 K, and the
  closed form agrees with ours); σ_abs of Mie with `Silicon` against their 40,010 nm²; the lumped heating rate.
* **Their areas as π d²** (context, notes): their Fig. S9's areas are π r² for whole r in nm, and 2,827 nm² is "30 nm
  buried": read as π d² with d the depth the sphere is sunk into the membrane (`build_sunk`), whose contact circle
  is √(2Rd - d²) across, ours is their curve with a constant B ln 2 (VALIDATION.md, "Their area is the depth sunk").
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from . import BenchmarkReport, Comparison, nanoparticle, references

if TYPE_CHECKING:
    from ..materials import Material
    from ..model import Model
    from ..physics.thermal import HeatSource, ThermalResponse

RADIUS = 0.125  # µm, the sphere
THICKNESS = 0.015  # µm, the membrane
SIDE = 10.0  # µm, the square membrane (Table S1)
RIM = 0.5  # µm, the disk modelled
WAVELENGTH = 0.442  # µm
SIGMA = 40010e-18  # m², their σ_abs
OUTPUT = 9.6e-3  # W, the laser's output at the highest power
DELIVERED = 0.8  # of it reaching the sample
SPOT = 0.6e-6  # m, the spot's radius
PAPER = {3.0: 670.0, 100.0: 565.0, 2827.0: 450.0}  # nm² -> K at 9.6 mW: 670 and 450 simulated, 565 measured
MEASURED = 100.0  # nm², the contact of PAPER whose rise is the measured one
DEPTHS = (1.0, 30.0)  # nm, sunk: their 3 and 2,827 nm² read as π d²
AREAS = (3.0, 10.0, 30.0, 100.0, 300.0, 2827.0)  # nm², the contacts solved
PROBES = (0.25, 0.40)  # µm, where the membrane is compared with the radial law
LEVELS = {
    #        order; elements on the contact (as a fraction of its radius), in the sphere and in the membrane (µm)
    "smoke": dict(order=3, at_contact=0.5, in_sphere=0.04, in_membrane=0.015),
    "full": dict(order=4, at_contact=0.25, in_sphere=0.02, in_membrane=0.0075),
}


def materials() -> dict[str, Material]:
    """Silicon and silicon nitride with Fiedler et al.'s constants (Table S1).

    Returns
    -------
    dict of str to Material
        ``{"silicon", "nitride"}``.
    """
    from ..materials import Silicon, SiliconNitride, ThermalConstants

    source = "Fiedler et al., ACS Photonics 12, 5668 (2025), SI Table S1"
    silicon = ThermalConstants(148.0, 710.0, density=2330.0, name="fiedler2025", source=source)
    return {
        "silicon": Silicon(wavelength=WAVELENGTH, thermal=silicon),
        "nitride": SiliconNitride(WAVELENGTH, thermal="fiedler2025"),
    }


def square_conformal_radius(side: float = 1.0) -> float:
    """The conformal radius of a square seen from its centre: T = ln(ρ/r)/(2π) near a unit source, T = 0 on its edges.

    From the square's Green's function as a sine series in x (200,000 terms), read at r = side/100.

    Parameters
    ----------
    side : float, default 1.0
        The side of the square.

    Returns
    -------
    float
        The radius ρ, 0.539352 times the side.
    """
    m = np.arange(1, 200_001)
    k = m * np.pi
    x, r = 0.5, 0.01
    lo = hi = 0.5
    # sinh(k lo) sinh(k (1 - hi)) / (k sinh k), without overflow
    g = (
        0.5
        * (np.exp(-k * (hi - lo)) - np.exp(-k * (hi + lo)) - np.exp(-k * (2 - hi - lo)) + np.exp(-k * (2 - hi + lo)))
        / (k * (1 - np.exp(-2 * k)))
    )
    green = float(np.sum(2 * np.sin(k * (x + r)) * np.sin(k * x) * g))
    return side * r * float(np.exp(2 * np.pi * green))


def rim_coefficient(conductivity: float) -> float:
    """The coefficient h on the rim of the modelled disk that carries the radial flow out to the square's edges.

    Parameters
    ----------
    conductivity : float
        The membrane's k, in W/(m K).

    Returns
    -------
    float
        The h = k / (RIM ln(ρ/RIM)), in W/(m² K).
    """
    rho = square_conformal_radius(SIDE)
    return conductivity / (RIM * 1e-6 * np.log(rho / RIM))


def build(area: float, level: str) -> Model:
    """A quarter of the sphere on the membrane disk, touching on a flat patch of `area` nm².

    Parameters
    ----------
    area : float
        The contact's area, in nm².
    level : {"smoke", "full"}
        The element sizes and order (`LEVELS`).

    Returns
    -------
    Model
        Regions "particle" and "membrane"; faces "outer" (the rim), "free", ``sym_x``, ``sym_y``.
    """
    from netgen.occ import Box, Cylinder, Glue, Pnt, Sphere, Z

    from ..geom import primitives as P

    settings = LEVELS[level]
    contact = np.sqrt(area / np.pi) * 1e-3  # µm
    cap = RADIUS - np.sqrt(RADIUS**2 - contact**2)  # the height of the cap cut off
    big = 4 * RIM
    quarter = Box(Pnt(0, 0, -big), Pnt(big, big, big))
    above = Box(Pnt(0, 0, 0), Pnt(big, big, big))
    sphere = Sphere(Pnt(0, 0, RADIUS - cap), RADIUS) * above * quarter
    membrane = Cylinder(Pnt(0, 0, -THICKNESS), Z, RIM, THICKNESS) * quarter
    sphere.mat("particle")
    membrane.mat("membrane")
    sphere.maxh = settings["in_sphere"]
    membrane.maxh = settings["in_membrane"]

    def the_contact(face) -> bool:
        return abs(face.center.z) < 1e-9

    def on_the_rim(face) -> bool:  # every corner at r = RIM
        return face.name == "free" and all(abs(np.hypot(v.p.x, v.p.y) - RIM) < 1e-9 for v in face.vertices)

    nanoparticle.mark_faces(sphere, [(the_contact, None, settings["at_contact"] * contact)])
    shape = P.name_outside_faces(Glue([sphere, membrane]), mirrors=("x", "y"), free="free")
    nanoparticle.mark_faces(shape, [(on_the_rim, "outer", None)])
    m = materials()
    regions = {"particle": m["silicon"], "membrane": m["nitride"]}
    name = f"Fiedler 2025: a silicon sphere on a {THICKNESS * 1e3:g} nm membrane, contact {area:g} nm²"
    return nanoparticle.quarter_model(shape, regions, settings["order"], RIM / 4, name)


def build_sunk(depth: float, level: str) -> Model:
    """A quarter of the sphere sunk `depth` nm into the membrane disk: its cap below the membrane's top is silicon.

    Parameters
    ----------
    depth : float
        How far the sphere's bottom is below the membrane's top, in nm (less than THICKNESS).
    level : {"smoke", "full"}
        The element sizes and order (`LEVELS`).

    Returns
    -------
    Model
        As `build`; the sphere touches the membrane on its sunk cap, √(2Rd - d²) across at the top.
    """
    from netgen.occ import Box, Cylinder, Glue, Pnt, Sphere, Z

    from ..geom import primitives as P

    settings = LEVELS[level]
    d = depth * 1e-3  # µm
    rim = np.sqrt(2 * RADIUS * d - d * d)
    big = 4 * RIM
    quarter = Box(Pnt(0, 0, -big), Pnt(big, big, big))
    sphere = Sphere(Pnt(0, 0, RADIUS - d), RADIUS) * quarter
    membrane = Cylinder(Pnt(0, 0, -THICKNESS), Z, RIM, THICKNESS) * quarter - sphere
    sphere.mat("particle")
    membrane.mat("membrane")
    sphere.maxh = settings["in_sphere"]
    membrane.maxh = settings["in_membrane"]

    def the_bowl(face) -> bool:  # the cap shared with the membrane, below its top
        c = face.center
        return -THICKNESS + 1e-9 < c.z < -1e-9 and np.hypot(c.x, c.y) < RADIUS

    def on_the_rim(face) -> bool:
        return face.name == "free" and all(abs(np.hypot(v.p.x, v.p.y) - RIM) < 1e-9 for v in face.vertices)

    shape = P.name_outside_faces(Glue([sphere, membrane]), mirrors=("x", "y"), free="free")
    fine = min(settings["at_contact"] * rim, d, 0.002)
    nanoparticle.mark_faces(shape, [(the_bowl, None, fine), (on_the_rim, "outer", None)])
    m = materials()
    regions = {"particle": m["silicon"], "membrane": m["nitride"]}
    name = f"Fiedler 2025: a silicon sphere sunk {depth:g} nm into a {THICKNESS * 1e3:g} nm membrane"
    return nanoparticle.quarter_model(shape, regions, settings["order"], RIM / 4, name)


def _note_sunk(report: BenchmarkReport, level: str, power: float, **kw) -> None:
    """Their areas read as π d², d the depth sunk: the rise against theirs, and with B ln 2 added."""
    from ..physics import thermal

    b_ln2 = power * np.log(2) / (2 * np.pi * materials()["nitride"].thermal.conductivity * THICKNESS * 1e-6)
    for depth in DEPTHS:
        model = build_sunk(depth, level)
        rise = thermal.respond(model, thermal.uniform(model, ["particle"]), 0.0, **kw).maximum(0) * power
        area = np.pi * depth**2
        report.notes[f"sunk {depth:g} nm (their '{area:.0f} nm²' as π d²): the rise; with B ln 2; theirs (K)"] = (
            f"{rise:.0f}; {rise + b_ln2:.0f}; {PAPER[round(area)]:.0f}"
        )


def irradiance(kind: str = "flat") -> float:
    """The intensity at the sphere at 9.6 mW out of the laser, in W/m².

    Parameters
    ----------
    kind : {"flat", "gaussian"}, default "flat"
        80% of the power over π r² of the spot (r = 600 nm), or the peak of a Gaussian of that 1/e² radius (twice).

    Returns
    -------
    float
        The irradiance.
    """
    flat = DELIVERED * OUTPUT / (np.pi * SPOT**2)
    return flat if kind == "flat" else 2 * flat


def _solve_contacts(
    report: BenchmarkReport, level: str, rho: float, tolerance: float, **kw
) -> tuple[dict[float, float], tuple[Model, HeatSource, ThermalResponse]]:
    """The steady state for each contact of AREAS: the membrane against the radial law, for the smallest and the
    largest. Returns the largest rise per watt (at the vertices; K/W) by contact area, and the model, source and
    steady state of the smallest contact."""
    from ..physics import thermal

    k_n = materials()["nitride"].thermal.conductivity
    hottest, smallest = {}, None
    for area in AREAS:
        model = build(area, level)
        source = thermal.uniform(model, ["particle"])
        steady = thermal.respond(model, source, 0.0, **kw)
        hottest[area] = float(steady.maximum(0))  # K per W
        if area == AREAS[0]:
            smallest = model, source, steady
        if area in (AREAS[0], AREAS[-1]):
            for r in PROBES:
                point = (r / np.sqrt(2), r / np.sqrt(2), -THICKNESS / 2)
                exact = np.log(rho / r) / (2 * np.pi * k_n * THICKNESS * 1e-6)
                report.comparisons.append(
                    Comparison(
                        f"contact {area:g} nm²: the membrane at r = {r:g} µm (K/W)",
                        float(steady.at(point, 0).real),
                        exact,
                        tolerance,
                        "radial law",
                    )
                )
    return hottest, smallest


def _note_rises(report: BenchmarkReport, hottest: dict[float, float], power: float, rho: float, h_rim: float) -> None:
    """The rise at the laser's highest power against the contact's area, with Fiedler's numbers (context)."""
    m = materials()
    k_n = m["nitride"].thermal.conductivity
    at = f"at {OUTPUT * 1e3:g} mW"
    for area in PAPER:
        constriction = (1 / m["silicon"].thermal.conductivity + 1 / k_n) / (4 * np.sqrt(area / np.pi) * 1e-9)
        report.notes[f"contact {area:g} nm²: the rise {at} (K); Fiedler; two half-spaces through the disk"] = (
            f"{hottest[area] * power:.0f}; {PAPER[area]:.0f} ({'measured' if area == MEASURED else 'their model'}); "
            f"{constriction * power:.0f} + the film's spreading"
        )
    report.notes[f"the rise {at} against the contact, flat spot (K at nm²)"] = ", ".join(
        f"{hottest[a] * power:.0f} at {a:g}" for a in AREAS
    )
    report.notes["the same with the Gaussian's peak (twice the flat irradiance)"] = ", ".join(
        f"{2 * hottest[a] * power:.0f} at {a:g}" for a in AREAS
    )
    report.notes[f"irradiance {at}: flat, Gaussian peak (W/cm²); the paper's '1e6 W/cm²'"] = (
        f"{irradiance('flat') * 1e-4:.3g}, {irradiance('gaussian') * 1e-4:.3g}"
    )
    report.notes[f"ρ, the conformal radius of the {SIDE:g} µm square (µm); h on the rim (W/(m² K))"] = (
        f"{rho:.6f}; {h_rim:.4g}"
    )


def _sphere_capacity() -> float:
    """The heat capacity ρ c_p V of the whole sphere, in J/K."""
    return materials()["silicon"].volumetric_heat_capacity * 4 / 3 * np.pi * (RADIUS * 1e-6) ** 3


def _note_absorption(report: BenchmarkReport, power: float) -> None:
    """σ_abs by Mie with our silicon beside theirs, and the lumped heating rate."""
    from .mie_absorption import mie_efficiencies

    silicon = materials()["silicon"]
    size = 2 * np.pi * RADIUS / WAVELENGTH
    q_abs = mie_efficiencies(complex(silicon.permittivity), 1.0, size)[1]
    report.notes[f"σ_abs by Mie with Silicon (Green 2008) at {WAVELENGTH * 1e3:g} nm; theirs (nm²)"] = (
        f"{q_abs * np.pi * (RADIUS * 1e3) ** 2:.0f}; {SIGMA * 1e18:.0f}"
    )
    capacity = _sphere_capacity()
    report.notes[
        f"lumped heating rate σ_abs I/(ρ c_p V) at {OUTPUT * 1e3:g} mW (K/ns): flat, at 1e6 W/cm²; the paper's '350'"
    ] = f"{power / capacity * 1e-9:.1f}, {SIGMA * 1e10 / capacity * 1e-9:.1f}"


def _note_switch_on(report: BenchmarkReport, smallest: tuple[Model, HeatSource, ThermalResponse], **kw) -> None:
    """The smallest contact switched on: when the sphere's centre reaches 50%, 63% and 90% of its steady rise."""
    from ..physics import thermal

    model, source, steady = smallest
    reduced = thermal.reduce(model, source, times=(1e-12, 1e-5), **kw)
    times = np.geomspace(1e-11, 1e-5, 121)
    centre = (0.0, 0.0, RADIUS)
    rise = reduced.at(centre, thermal.pulses.Step(1.0), times)
    final = float(steady.at(centre, 0).real)
    reached = {share: float(np.interp(share, rise / final, times)) for share in (0.5, 1 - np.exp(-1), 0.9)}
    report.notes[f"contact {AREAS[0]:g} nm², switched on: the sphere at 50%, 63%, 90% (ns)"] = ", ".join(
        f"{t * 1e9:.3g}" for t in reached.values()
    )
    report.notes["lumped: ρ c_p V × the steady rise per W (ns)"] = f"{_sphere_capacity() * final * 1e9:.3g}"


def run(level: str = "smoke", backend: str = "auto") -> BenchmarkReport:
    """Fiedler 2025: the membrane against the radial law; the rise against the contact, their numbers as context.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        Mesh, order and tolerances (LEVELS, references.toml).
    backend : str, default "auto"
        The direct solver.

    Returns
    -------
    BenchmarkReport
        The membrane at two radii against P ln(ρ/r)/(2π k t), for the smallest and largest contact; in the notes,
        the rise against the contact's area beside Fiedler's 670, 565 and 450 K.
    """
    settings, tolerances = LEVELS[level], references("fiedler2025")[level]
    report = BenchmarkReport("fiedler2025", level)
    rho = square_conformal_radius(SIDE)
    h_rim = rim_coefficient(materials()["nitride"].thermal.conductivity)
    kw = dict(fixed=[], convective={"outer": h_rim}, order=settings["order"], quiet=True, backend=backend)
    power = SIGMA * irradiance("flat")  # W absorbed at 9.6 mW
    hottest, smallest = _solve_contacts(report, level, rho, tolerances["membrane_rel_tol"], **kw)
    _note_rises(report, hottest, power, rho, h_rim)
    _note_sunk(report, level, power, **kw)
    _note_absorption(report, power)
    _note_switch_on(report, smallest, **kw)
    return report
