r"""Benchmark: a gold sphere on a substrate under CW light, steady, after
Setoura, Okada, Werner & Hashimoto, ACS Nano 7, 7874 (2013) and its Supporting Information.

Their system: a gold sphere d = 100 nm on borosilicate glass, CaF₂ or sapphire, in air, glycerol or water, heated by
C_abs I at 488 nm; k (SI Table S1) air 0.024, glycerol 0.28, water 0.6, glass 1.0, CaF₂ 9.72, sapphire 42.0, Au 314
W/(m K). Their Eq. 1, ΔT_p = C_abs I/(4π k a), with k the mean (k_med + k_sub)/2 (Eq. 2) or an effective k_eff
(Table 1: from their measurements and from a finite-element model). Their model (main text, Eqs. 3-7; SI S8) is "2-D
(x-z plane)": a disk of 100 nm in rectangles of 800 × 1600 nm (medium) and 600 × 1600 nm (substrate) whose outer edges
are at 293 K, a planar cut and not a sphere; so their simulated k_eff is not that of a sphere, and here it is context
only. Their contacts (Scheme 2): a point, the sphere sunk 0.3 nm, or 0.3 nm above the substrate with medium between.

What is compared (``run``):

* **The half-embedded sphere, exact** (pass/fail): an isothermal sphere centred on the interface; the field outside
  is C/r on both sides (its flux is radial, along the interface), so 2π(k_med + k_sub) C = P: Eq. 1 with Eq. 2's mean,
  exactly. Only for an isothermal sphere: the flux leaving it is k_med C/a² on top and k_sub C/a² below, which a
  sphere heated evenly carries inside only if k_Au is much larger than k_sub - k_med. So the gold here has K_EXACT
  (10⁴ times theirs; the error goes as (k_sub - k_med)/k_Au). Outer face at R_out with h = k/R_out on each side (exact
  for C/r). For water/glass, glycerol/CaF₂, air/sapphire (k up to 1,750 apart). With their k_Au (a note), the mean
  departs from Eq. 1 as their T(a) = T(r < a) assumption does.
* **The sphere sunk 0.3 nm** (Scheme 2b; a contact 5.5 nm in radius): k_eff = 1/(4π a R) from the sphere's mean rise R
  per watt, for the nine pairs; notes against their Table 1 (measured and simulated) and Eq. 2's mean.
* **Notes**: their SI Fig. S13-1, the half-embedded sphere on sapphire at I = 28.2 mW/µm² (T_p 361, 350, 353 K in air,
  glycerol, water), against the exact value with their C_abs (Table S4).
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from . import BenchmarkReport, Comparison, references, shared
from .spheres import thermal_material

if TYPE_CHECKING:
    from ..materials import Material
    from ..model import Model

DIAMETER = 0.1  # µm
OUTER = 1.0  # µm, the radius of the outer face
SUNK = 0.0003  # µm, Scheme 2b
K_AU = 314.0
K_EXACT = 314.0e4  # an isothermal sphere: (k_sub - k_med)/k_Au below 1.4e-5
MEDIA = {"air": 0.024, "glycerol": 0.28, "water": 0.6}  # W/(m K), SI Table S1
SUBSTRATES = {"glass": 1.0, "CaF2": 9.72, "sapphire": 42.0}
EXACT_PAIRS = (("water", "glass"), ("glycerol", "CaF2"), ("air", "sapphire"))
TABLE1 = {  # k_eff (W/(m K)): measured, simulated (their 2-D model)
    ("air", "glass"): (0.2, 0.23),
    ("air", "CaF2"): (0.6, 0.54),
    ("air", "sapphire"): (1.1, 0.60),
    ("water", "glass"): (0.8, 0.80),
    ("water", "CaF2"): (2.7, 3.25),
    ("water", "sapphire"): (3.9, 5.43),
    ("glycerol", "glass"): (0.6, 0.55),
    ("glycerol", "CaF2"): (2.5, 2.44),
    ("glycerol", "sapphire"): (3.7, 3.85),
}
C_ABS = {"air": 1.75e-14, "glycerol": 1.46e-14, "water": 1.54e-14}  # m², on sapphire (SI Table S4)
FIG_S13 = {"air": 361.0, "glycerol": 350.0, "water": 353.0}  # K, half-embedded in sapphire, at 28.2 mW/µm²
FIG_S13_INTENSITY = 28.2e9  # W/m²
AMBIENT = 293.0  # K
LEVELS = {
    #        order; elements in the sphere over a, at the contact over its radius
    "smoke": dict(order=3, in_sphere=0.3, at_contact=0.5),
    "full": dict(order=4, in_sphere=0.15, at_contact=0.25),
}


def material(name: str, conductivity: float) -> Material:
    """A material with only the conductivity that matters in the steady state.

    Parameters
    ----------
    name : str
        Its name.
    conductivity : float
        The conductivity k, in W/(m K).

    Returns
    -------
    Material
        The material (ρ and c_p those of air: unused in the steady state).
    """
    from ..materials import AIR_THERMAL

    # Every material here, gold and sapphire too, gets air's ρ and c_p and no bath temperature: only k is in the
    # paper's table, and only k enters the steady state. Not for anything in time.
    return thermal_material(
        name,
        conductivity,
        AIR_THERMAL.heat_capacity,
        AIR_THERMAL.density,
        temperature=None,
        label="setoura2013",
        source="Setoura et al., ACS Nano 7, 7874 (2013), SI Table S1",
    )


def build(medium: str, substrate: str, level: str, sunk: float | None = None, k_gold: float = K_AU) -> Model:
    """A quarter of the sphere on the substrate in the medium, inside a half-sphere of radius OUTER each side.

    Parameters
    ----------
    medium, substrate : str
        Keys of MEDIA and SUBSTRATES.
    level : {"smoke", "full"}
        The element sizes and order (`LEVELS`).
    sunk : float, optional
        How far the sphere's bottom is below the substrate's top, in µm; None for half-embedded (the interface
        through the centre).
    k_gold : float, default K_AU
        The gold's conductivity, in W/(m K).

    Returns
    -------
    Model
        Regions "sphere", "medium", "substrate"; faces "outer", ``sym_x``, ``sym_y``. The sphere's centre at the
        origin.
    """
    from netgen.occ import Box, Glue, OCCGeometry, Pnt, Sphere
    from ngsolve import Mesh

    from ..geom import primitives as P
    from ..mesh.meshing import preset
    from ..model import Model

    settings = LEVELS[level]
    radius = DIAMETER / 2
    interface = 0.0 if sunk is None else -(radius - sunk)
    big = 2 * OUTER
    up = Box(Pnt(0, 0, interface), Pnt(big, big, big))
    down = Box(Pnt(0, 0, -big), Pnt(big, big, interface))
    ball = Sphere(Pnt(0, 0, 0), radius)
    outside = Sphere(Pnt(0, 0, 0), OUTER)
    outside.faces.name = "outer"
    above = (ball * up).mat("sphere")
    above.maxh = settings["in_sphere"] * radius
    below = (ball * down).mat("sphere")  # half the sphere, or the cap sunk into the substrate
    contact = np.sqrt(radius**2 - interface**2)
    below.maxh = min(settings["in_sphere"] * radius, settings["at_contact"] * contact)
    parts = [above, below, (outside * up - ball).mat("medium"), (outside * down - ball).mat("substrate")]
    shape = P.name_outside_faces(Glue(parts), mirrors=("x", "y"))
    mesh = Mesh(OCCGeometry(shape).GenerateMesh(maxh=OUTER / 4, grading=0.3))
    mesh.Curve(settings["order"])
    gold = material("gold", k_gold)
    return Model.from_mesh(
        mesh,
        {
            "sphere": gold,
            "medium": material(medium, MEDIA[medium]),
            "substrate": material(substrate, SUBSTRATES[substrate]),
        },
        mirrors=("x", "y"),
        name=f"Setoura 2013: a gold sphere {DIAMETER * 1e3:g} nm across, {medium} on {substrate}",
        settings=preset("medium", order=settings["order"]),
    )


def exact_mean(medium: str, substrate: str) -> float:
    """The half-embedded isothermal sphere's rise per watt, exact: Eq. 1 with Eq. 2's mean k.

    Parameters
    ----------
    medium, substrate : str
        Keys of MEDIA and SUBSTRATES.

    Returns
    -------
    float
        1/(2π(k_med + k_sub) a), in K/W.
    """
    a = DIAMETER / 2 * 1e-6
    return 1 / (2 * np.pi * (MEDIA[medium] + SUBSTRATES[substrate]) * a)


def mean_rise(model: Model, medium: str, substrate: str, interface: float, order: int, backend: str = "auto") -> float:
    """The sphere's mean steady rise per watt absorbed evenly in it.

    Parameters
    ----------
    model : Model
        From `build`.
    medium, substrate : str
        Keys of MEDIA and SUBSTRATES.
    interface : float
        The substrate's top, in µm (where h on the outer face changes from the medium's to the substrate's).
    order : int
        The element order.
    backend : str, default "auto"
        The direct solver.

    Returns
    -------
    float
        In K/W.
    """
    from ngsolve import IfPos, z

    from ..physics import thermal

    end = OUTER * 1e-6
    convective = {"outer": IfPos(z - interface, MEDIA[medium] / end, SUBSTRATES[substrate] / end)}
    steady = thermal.respond(
        model,
        thermal.uniform(model, ["sphere"]),
        0.0,
        fixed=[],
        convective=convective,
        order=order,
        quiet=True,
        backend=backend,
    )
    return shared.region_mean(model, steady.temperature(0), "sphere")


def run(level: str = "smoke", backend: str = "auto") -> BenchmarkReport:
    """Setoura 2013: the half-embedded sphere against the exact answer; k_eff sunk 0.3 nm against Table 1.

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
    tolerances = references("setoura2013")[level]
    order = LEVELS[level]["order"]
    report = BenchmarkReport("setoura2013", level)
    notes = {}
    a = DIAMETER / 2 * 1e-6

    real = []
    stiff = shared.StiffSolves("the isothermal sphere (10⁴ k_Au)")
    for medium, substrate in EXACT_PAIRS:
        model = build(medium, substrate, level, k_gold=K_EXACT)
        with stiff:
            ours = mean_rise(model, medium, substrate, 0.0, order, backend)
        gold = mean_rise(build(medium, substrate, level), medium, substrate, 0.0, order, backend)
        inside = a**2 / (15 * K_AU * 4 / 3 * np.pi * a**3)  # what an isolated sphere adds inside
        real.append(f"{medium}/{substrate} {gold / (exact_mean(medium, substrate) + inside) - 1:+.2e}")
        report.comparisons.append(
            Comparison(
                f"half-embedded, {medium} on {substrate}: the sphere's mean (K/W)",
                ours,
                exact_mean(medium, substrate),
                tolerances["exact_rel_tol"],
                "exact (Eq. 1 with Eq. 2)",
            )
        )
        if medium == "water":
            notes["elements, half-embedded"] = f"{model.mesh.ne:,}"

    notes.update(stiff.note())
    notes["half-embedded with k_Au = 314: the mean over Eq. 1 with Eq. 2 (+ a²/(15 k_Au V))"] = ", ".join(real)
    rows = []
    interface = -(DIAMETER / 2 - SUNK)
    for (medium, substrate), (measured, simulated) in TABLE1.items():
        model = build(medium, substrate, level, sunk=SUNK)
        rise = mean_rise(model, medium, substrate, interface, order, backend)
        k_eff = 1 / (4 * np.pi * a * rise)
        mean = (MEDIA[medium] + SUBSTRATES[substrate]) / 2
        rows.append(f"{medium}/{substrate} {k_eff:.3g} ({measured}, {simulated}, {mean:.3g})")
    notes["sunk 0.3 nm: k_eff, ours (measured, their simulation, Eq. 2's mean), W/(m K)"] = "; ".join(rows)

    exact = []
    for medium, t_p in FIG_S13.items():
        rise = C_ABS[medium] * FIG_S13_INTENSITY * exact_mean(medium, "sapphire")
        exact.append(f"{medium} {AMBIENT + rise:.0f} ({t_p:.0f})")
    notes["Fig. S13-1, half-embedded in sapphire at 28.2 mW/µm²: T_p exact (theirs), K"] = ", ".join(exact)
    report.notes = notes
    return report
