r"""Benchmark: a silicon sphere on glass heated by light, on and off its Mie resonances, after Zograf, Petrov,
Zuev, Dmitriev, Milichko, Makarov & Belov, Nano Lett. 17, 2945 (2017).

Their model (Methods): crystalline silicon spheres 100-400 nm across on glass in air, a plane wave of 632.8 nm from
above at I₀ = 2 mW/µm²; ε_Si = 15.072 + 0.152i, ε_Au = -11.573 + 1.259i, ε_glass = 2.123; k of air 0.022 and of
glass 0.8 W/(m K) (silicon's and gold's not stated: bulk here, `Silicon`, `Gold`); a domain 2 µm across with
q = h (T_ext - T), h = 2k/D on each hemisphere (that is k/r, exact for the 1/r tail); and a segment 20 nm thick cut
off the bottom of every sphere, where it rests on the glass. Their Fig. 6b (read at 600 dpi, 1 px per K): their
model's curve peaks at 150 K at the magnetic dipole (D = 159.5 nm) and 543 K at the magnetic quadrupole (229.6 nm);
gold reaches 135 K by 300 nm and 136 K at 360 nm, where their axis ends. The text's "about 100 K" and "about 600 K"
are their measured circles (about 95 and 615 K), compared here until 14 December. Their Eq. 1 is the closed form
in a homogeneous medium, ΔT = I₀ σ_abs / (2π k D).

The model here: a quarter (mirrors x = 0, y = 0) with the particle's centre at the origin, so that the Robin
condition k/r on the outer face is the exact one for the monopole; the substrate below z = -(R - 20 nm); a shell of
air and glass to λ/4 beyond the particle, then a radial PML 3λ/4 thick (``mie_absorption``'s sizes and its
`sphere_structure`), given the air's and the glass's heat. On the outer face h = k/r of the air above the glass's
top and of the glass below it (a CoefficientFunction), as their two hemispheres. The optics and the heat on one
mesh: σ_abs and the absorbed power density (``driven.heat_source``), then the steady rise (``thermal.respond``).

What is compared (``run``):

* **Exact** (pass/fail): the same model with a "substrate" of air and the sphere whole, 10 nm above it: σ_abs and
  σ_ext against Mie at the magnetic quadrupole, and the steady rise of the optical source averaged over the air
  around it against the monopole P/(4πk r).
* **Zograf's Fig. 6b** (context, ``paper_tol`` wide): the largest rise of the particle on glass at 2 mW/µm² near
  each resonance (a bounded search over D, to 0.2 nm) and where it is, against their curve's 150 K at 159.5 nm and
  543 K at 229.6 nm; the most a gold sphere rises over D = 100-350 nm, against their curve's 135 K; Eq. 1 in air
  and in glass on either side, in the notes. Ours is 9-15% below their curve on both peaks; silicon's Im ε 1.2
  times the 0.152 they quote gives both within 2% (VALIDATION.md, "Fig. 6b: the curve, not the circles").
* **The time to the steady state** (notes): the rise at the quadrupole on glass by the reduced model. The late
  times are this model's: k/r on the outer face is exact for the steady state only, and the heat reaches that face,
  0.75 µm out, after about 30 ns in the air and 1 µs in the glass; in an unbounded medium the last percent takes
  far longer.

Units: diameters, the cut and the meshes in µm; rises in K at I₀; ``heated``'s steady field in K/W.
"""

from __future__ import annotations

import dataclasses
import gc
import warnings
from typing import TYPE_CHECKING

import numpy as np

from .. import units
from . import BenchmarkReport, Comparison, references, spheres

if TYPE_CHECKING:
    from collections.abc import Callable

    from netgen.occ import TopoDS_Shape

    from ..materials import Material
    from ..model import Model

WAVELENGTH = 0.6328  # µm, HeNe
INTENSITY = 2e9  # W/m², 2 mW/µm²
SILICON = 15.072 + 0.152j  # their ε at 632.8 nm
GOLD = -11.573 + 1.259j
GLASS = 2.123
AIR_K = 0.022  # W/(m K)
CUT = 0.02  # µm, the segment cut off the bottom
GAP = 0.01  # µm, the whole sphere above the air "substrate" of the exact case
FIG6B = {"magnetic dipole": (0.1595, 150.0), "magnetic quadrupole": (0.2296, 543.0)}  # D (µm), ΔT (K): their curve
FIG6B_GOLD = 135.0  # K, their gold curve from D = 300 to 350 nm (136 at 360 nm, where their axis ends)
WINDOWS = {"magnetic dipole": (0.150, 0.170), "magnetic quadrupole": (0.220, 0.240)}  # µm, searched on glass
INSIDE = (1e-6, 1e-6, 1e-6)  # µm: the particle's centre, just off the edge the two mirror planes share
GOLD_DIAMETERS = (0.10, 0.15, 0.20, 0.25, 0.30, 0.35)  # µm, their axis's range (to 360 nm)
LEVELS = {
    #         element order; elements in the particle and in the medium, as fractions of its radius
    "smoke": dict(order=3, in_sphere=0.3, in_medium=1.0),
    "full": dict(order=4, in_sphere=0.15, in_medium=0.6),
}


def materials() -> dict[str, Material]:
    """Silicon, gold, glass and air with Zograf et al.'s permittivities at 632.8 nm and their k for air and glass.

    Returns
    -------
    dict of str to Material
        ``{"silicon", "gold", "glass", "air"}``. Silicon and gold have their bulk thermal constants (Zograf et al.
        do not state them); air has the ρ and c_p of ``materials.AIR_THERMAL`` (293 K) with their k.
    """
    from ..materials import AIR_THERMAL, FusedSilica, Gold, Material, Silicon

    source = "Zograf et al., Nano Lett. 17, 2945 (2017), Methods"
    with warnings.catch_warnings():  # dn/dT is extrapolated at 632.8 nm, and nothing here uses it
        warnings.filterwarnings("ignore", message="Silicon's dn/dT")
        silicon = Silicon(wavelength=WAVELENGTH, permittivity=SILICON)
    air = dataclasses.replace(
        AIR_THERMAL, conductivity=AIR_K, name="zograf2017", source=f"k: {source}; ρ, c_p: {AIR_THERMAL.source}"
    )
    return {
        "silicon": silicon.cite("permittivity", source),
        "gold": Gold(WAVELENGTH, permittivity=GOLD).cite("permittivity", source),
        "glass": FusedSilica(WAVELENGTH, permittivity=GLASS, thermal="zograf2017").cite("permittivity", source),
        "air": Material("air", 1.0, thermal=air),
    }


def outer_radii(radius: float) -> tuple[float, float]:
    """Where the PML starts and ends: λ/4 beyond the particle, then 3λ/4 (λ in air).

    Parameters
    ----------
    radius : float
        The particle's radius, in µm.

    Returns
    -------
    tuple of float
        The two radii, in µm.
    """
    from .mie_absorption import MEDIUM_WAVELENGTHS, PML_WAVELENGTHS

    start = radius + MEDIUM_WAVELENGTHS * WAVELENGTH
    return start, start + PML_WAVELENGTHS * WAVELENGTH


def geometry(radius: float, interface: float, in_sphere: float, start: float, end: float) -> TopoDS_Shape:
    """A quarter (x, y ≥ 0) of a sphere centred at the origin over a substrate below z = `interface`, with a PML.

    Parameters
    ----------
    radius : float
        The sphere's radius, in µm.
    interface : float
        The top of the substrate, in µm: above -`radius` the sphere is cut off flat there.
    in_sphere : float
        The element size set on the sphere, in µm.
    start, end : float
        Where the PML starts and ends, in µm from the origin.

    Returns
    -------
    netgen.occ.TopoDS_Shape
        Regions "sphere", "medium", "substrate", "pml_medium", "pml_substrate"; faces "outer", ``sym_x``,
        ``sym_y``.
    """
    from netgen.occ import Box, Glue, Pnt, Sphere

    from ..geom import primitives as P

    origin, big = Pnt(0, 0, 0), 2 * end
    up = Box(Pnt(0, 0, interface), Pnt(big, big, big))
    down = Box(Pnt(0, 0, -big), Pnt(big, big, interface))
    ball = Sphere(origin, radius) * up
    sphere = ball.mat("sphere")
    sphere.maxh = in_sphere
    inner = Sphere(origin, start)
    outside = Sphere(origin, end)
    outside.faces.name = "outer"
    parts = [
        sphere,
        (inner * up - ball).mat("medium"),
        (inner * down).mat("substrate"),
        ((outside - inner) * up).mat("pml_medium"),
        ((outside - inner) * down).mat("pml_substrate"),
    ]
    return P.name_outside_faces(Glue(parts), mirrors=("x", "y"))


def build(particle: Material, diameter: float, substrate: Material, level: str, cut: float = CUT) -> Model:
    """The meshed quarter model of `geometry` in air, for the optics and the heat.

    Parameters
    ----------
    particle : Material
        The sphere's material.
    diameter : float
        Its diameter, in µm.
    substrate : Material
        The substrate's material.
    level : {"smoke", "full"}
        The element sizes (`LEVELS`).
    cut : float, default CUT
        The segment cut off the bottom, in µm; 0 sets the whole sphere GAP above the substrate.

    Returns
    -------
    Model
        The model.
    """
    from ..mesh.meshing import preset
    from .mie_absorption import sphere_structure

    air = materials()["air"]
    radius = diameter / 2
    settings = LEVELS[level]
    in_sphere, in_medium = settings["in_sphere"] * radius, settings["in_medium"] * radius
    start, end = outer_radii(radius)
    structure = sphere_structure(
        geometry(radius, interface_height(diameter, cut), in_sphere, start, end),
        {"sphere": particle, "medium": air, "substrate": substrate, "pml_medium": air, "pml_substrate": substrate},
        in_sphere,
        in_medium,
        start,
        end - start,
        units.SPEED_OF_LIGHT / (WAVELENGTH * 1e-6),
        f"Zograf 2017: a sphere {diameter * 1e3:g} nm across on a substrate",
    )
    return structure.mesh("smoke", settings=preset("medium", order=settings["order"]), quiet=True)


def interface_height(diameter: float, cut: float = CUT) -> float:
    """The top of the substrate in the model of `build`, in µm.

    Parameters
    ----------
    diameter : float
        The sphere's diameter, in µm.
    cut : float, default CUT
        As in `build`.

    Returns
    -------
    float
        The z of the interface.
    """
    radius = diameter / 2
    return -(radius - cut) if cut > 0 else -(radius + GAP)


def heated(model: Model, diameter: float, substrate: Material, cut: float, backend: str = "auto") -> dict:
    """The optics and the steady heat of one model, lit from above at I₀.

    Parameters
    ----------
    model : Model
        From `build`.
    diameter : float
        The sphere's diameter, in µm.
    substrate : Material
        The substrate's material (its ε and k).
    cut : float
        As in `build`.
    backend : str, default "auto"
        The direct solver.

    Returns
    -------
    dict
        ``sigma`` (σ_abs, σ_ext in µm²), ``response`` (the optics), ``source`` (1 W), ``steady`` (K per W),
        ``rise`` (the particle's largest rise at I₀, K), ``kw`` (the thermal keywords), ``power`` (σ_abs I₀, W).
        It holds the whole optical and thermal solution: let it go when its numbers are taken.
    """
    from ngsolve import IfPos, z

    from ..physics import thermal
    from ..solve import driven

    order = model_order(model)
    air = materials()["air"]
    frequency = units.SPEED_OF_LIGHT / (WAVELENGTH * 1e-6)
    wave = driven.plane_wave(
        (0, 0, -1),
        (1, 0, 0),
        background=1.0,
        substrate=complex(substrate.permittivity).real,
        interface=interface_height(diameter, cut),
    )
    response = driven.solve(model, wave, [frequency], order=order, quiet=True, backend=backend)
    sigma = {key: float(value[0]) for key, value in driven.cross_sections(response).items()}
    end = outer_radii(diameter / 2)[1] * 1e-6
    above, below = air.thermal.conductivity / end, substrate.thermal.conductivity / end
    convective = {"outer": IfPos(z - interface_height(diameter, cut), above, below)}  # k/r on each side
    kw = dict(fixed=[], convective=convective, order=order, quiet=True, backend=backend)
    source = driven.heat_source(response, 0)
    steady = thermal.respond(model, source, 0.0, **kw)
    power = sigma["absorption"] * 1e-12 * INTENSITY
    rise = float(steady.maximum(0)) * power
    return dict(sigma=sigma, response=response, source=source, steady=steady, rise=rise, kw=kw, power=power)


def model_order(model: Model) -> int:
    """The element order the model was meshed for.

    Parameters
    ----------
    model : Model
        From `build`.

    Returns
    -------
    int
        The order.
    """
    return int(model.settings.order)


def eq1(permittivity: complex, diameter: float, medium: float, conductivity: float) -> float:
    """Zograf's Eq. 1 with Mie's σ_abs: the rise of a sphere in a homogeneous medium at I₀, in K.

    Parameters
    ----------
    permittivity : complex
        The sphere's ε.
    diameter : float
        Its diameter, in µm.
    medium : float
        The medium's ε.
    conductivity : float
        The medium's k, in W/(m K).

    Returns
    -------
    float
        ΔT = I₀ σ_abs / (2π k D).
    """
    from .mie_absorption import mie_efficiencies

    size = np.sqrt(medium) * np.pi * diameter / WAVELENGTH
    q_abs = mie_efficiencies(permittivity, medium, size)[1]
    sigma = q_abs * np.pi * (diameter / 2 * 1e-6) ** 2
    return INTENSITY * sigma / (2 * np.pi * conductivity * diameter * 1e-6)


def peak_diameter(rise: Callable[[float], float], window: tuple[float, float]) -> tuple[float, float, int]:
    """The largest rise over a window of diameters: a bounded search to 0.2 nm.

    Parameters
    ----------
    rise : callable
        The rise (K) of a sphere of diameter D (µm).
    window : tuple of float
        The diameters searched, in µm.

    Returns
    -------
    tuple
        The diameter (µm), the rise (K) and the number of solves. The diameter is one `rise` was called at, and the
        rise the largest it returned (at equal rises, the later call).
    """
    from scipy.optimize import minimize_scalar

    solves = 0

    def lower(d):
        nonlocal solves
        solves += 1
        return -rise(d)

    best = minimize_scalar(lower, bounds=window, method="bounded", options=dict(xatol=2e-4))
    return float(best.x), float(-best.fun), solves


def switching_on(diameter: float, chain: dict) -> dict[str, str]:
    """The notes on the time to the steady state: the centre of a lit particle after the light is switched on.

    Parameters
    ----------
    diameter : float
        The sphere's diameter, in µm.
    chain : dict
        From `heated`, for that sphere.

    Returns
    -------
    dict of str to str
        When the centre reaches 50%, 63%, 90% and 99% of its steady rise (NaN for a share not reached by 10 µs),
        and the size of the reduced model. The late times are set by the model's outer radius (module docstring).
    """
    from ..physics import thermal

    model = chain["steady"].model
    reduced = thermal.reduce(model, chain["source"], times=(1e-12, 1e-5), **chain["kw"])
    times = np.geomspace(1e-11, 1e-5, 121)
    centre = reduced.at(INSIDE, thermal.pulses.Step(chain["power"]), times)
    steady = float(chain["steady"].at(INSIDE, 0).real) * chain["power"]
    shares = (0.5, 1 - np.exp(-1), 0.9, 0.99)
    reached = [float(np.interp(share, centre / steady, times, right=np.nan)) for share in shares]
    outer = outer_radii(diameter / 2)[1]
    return {
        f"silicon on glass at D = {diameter * 1e3:g} nm, switched on: the centre at 50%, 63%, 90%, 99% (ns; the late "
        f"ones are this model's, set by its outer face at {outer:.2f} µm)": ", ".join(
            f"{t * 1e9:.3g}" for t in reached
        ),
        "the reduced model: vectors, error": f"{len(reduced)}, {reduced.error:.1e}",
    }


def run(level: str = "smoke", backend: str = "auto") -> BenchmarkReport:
    """Zograf 2017: the chain on a silicon sphere against Mie and the monopole; Zograf's Fig. 6b on glass as context.

    Each solve's optics and heat are let go as soon as its numbers are taken (the report keeps floats): a sweep that
    held them all ran the office desktop out of memory.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        Mesh, order and tolerances (LEVELS, references.toml).
    backend : str, default "auto"
        The direct solver.

    Returns
    -------
    BenchmarkReport
        The cross sections and the steady rise over an air "substrate" against Mie and the monopole; the largest rise
        near each resonance and of gold on glass against Fig. 6b.

    Raises
    ------
    RuntimeError
        If the solve kept from a search is not the one the search returned.
    """
    from .mie_absorption import mie_efficiencies

    tolerances = references("zograf2017")[level]
    order = LEVELS[level]["order"]
    report = BenchmarkReport("zograf2017", level)
    m = materials()
    air_k = m["air"].thermal.conductivity

    # exact: the whole sphere over a "substrate" of air, at the magnetic quadrupole
    diameter = FIG6B["magnetic quadrupole"][0]
    radius = diameter / 2
    model = build(m["silicon"], diameter, m["air"], level, cut=0.0)
    chain = heated(model, diameter, m["air"], 0.0, backend)
    q_ext, q_abs = mie_efficiencies(SILICON, 1.0, np.pi * diameter / WAVELENGTH)
    area = np.pi * radius**2
    for name, ours, exact in (
        ("σ_abs", chain["sigma"]["absorption"], q_abs),
        ("σ_ext", chain["sigma"]["extinction"], q_ext),
    ):
        report.comparisons.append(
            Comparison(
                f"D = {diameter * 1e3:g} nm over air: {name} (µm²)",
                ours,
                exact * area,
                tolerances["optics_rel_tol"],
                "Mie",
            )
        )
    field = chain["steady"].temperature(0)
    ours, exact = spheres.monopole_integrals(model, field, ("medium", "substrate"), air_k, order)
    report.comparisons.append(
        Comparison(
            "steady, the optical source: T integrated over the air around it (K µm³/W)",
            ours,
            exact,
            tolerances["steady_rel_tol"],
            "monopole",
        )
    )
    report.notes["over air: the particle's largest rise at I₀ (K); Eq. 1 with Mie"] = (
        f"{chain['rise']:.1f}; {eq1(SILICON, diameter, 1.0, air_k):.1f}"
    )
    report.notes["unknowns of the heat, over air"] = chain["steady"].info.get("unknowns", "")
    del chain, model, field
    gc.collect()

    # Zograf's Fig. 6b: on glass, cut 20 nm, around each resonance
    quadrupole_rise, later = None, {}
    for resonance, window in WINDOWS.items():
        kept = {}

        def rise(d, kept=kept):
            chain = heated(build(m["silicon"], d, m["glass"], level), d, m["glass"], CUT, backend)
            value = chain["rise"]
            if not kept or value >= kept["chain"]["rise"]:
                kept["chain"] = chain  # the best so far, the one the search returns; the one before it is let go
            del chain
            gc.collect()
            return value

        best, top, solves = peak_diameter(rise, window)
        chain = kept.pop("chain")
        if chain["rise"] != top:
            raise RuntimeError(f"The solve kept from the search ({chain['rise']} K) is not its optimum ({top} K).")
        paper_d, paper_rise = FIG6B[resonance]
        report.comparisons.append(
            Comparison(
                f"silicon on glass, the {resonance}: largest rise at 2 mW/µm² (K)",
                top,
                paper_rise,
                tolerances["paper_tol"],
                "paper",
            )
        )
        report.comparisons.append(
            Comparison(
                f"silicon on glass, the {resonance}: where (D, µm)", best, paper_d, tolerances["paper_d_tol"], "paper"
            )
        )
        report.notes[f"silicon on glass, {resonance}: σ_abs at the peak (µm²); solves"] = (
            f"{chain['sigma']['absorption']:.5f}; {solves}"
        )
        report.notes[f"Eq. 1 at D = {best * 1e3:.1f} nm in air, in glass (K)"] = (
            f"{eq1(SILICON, best, 1.0, air_k):.0f}, {eq1(SILICON, best, GLASS, m['glass'].thermal.conductivity):.1f}"
        )
        if resonance == "magnetic quadrupole":
            quadrupole_rise = top
            later = switching_on(best, chain)  # now, while this one solve is held; its notes come last
        del chain
        gc.collect()
    golds = {}
    for d in GOLD_DIAMETERS:
        golds[d] = heated(build(m["gold"], d, m["glass"], level), d, m["glass"], CUT, backend)["rise"]
        gc.collect()
    most = max(golds, key=golds.get)
    report.comparisons.append(
        Comparison(
            f"gold on glass, the most over D = 100-350 nm (at {most * 1e3:g} nm): rise (K)",
            golds[most],
            FIG6B_GOLD,
            tolerances["paper_tol"],
            "paper",
        )
    )
    report.notes["gold on glass: rise (K) at D (nm)"] = ", ".join(f"{v:.0f} at {d * 1e3:g}" for d, v in golds.items())
    report.notes["silicon at the quadrupole over gold's most (Zograf: about 4)"] = (
        f"{quadrupole_rise / golds[most]:.2f}"
    )
    report.notes.update(later)  # the time to the steady state, at the quadrupole on glass
    return report
