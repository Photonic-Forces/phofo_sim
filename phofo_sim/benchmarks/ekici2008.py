r"""Benchmark: a gold rod in water against the sphere of its volume after a pulse, after Ekici, Harrison, Durr,
Eversole, Lee & Ben-Yakar, J. Phys. D 41, 185501 (2008).

Their rod is 48 nm long and 14 nm across, in water, heated by a femtosecond pulse, with G = 105 MW/(m² K) to the
water (k 0.61 W/(m K), ρ 1,000 kg/m³, c_p 4,184 J/(kg K); gold k 320: ``Gold(thermal="ekici2008")``,
``Water(thermal="ekici2008")``). Their Fig. 10: the sphere of the same volume (R = 12.08 nm) is within 5% of the rod
while heating and within 15% while cooling (read off the figure, at 4.80 J/m²). Their Fig. 10a is in absolute K
from 300 K, its rise to about 990 K, and its error curve (13.5% near 250 ps, 8% at 620 ps) is on those absolute K:
on the rise their own curves differ by 25-33% at 600 ps, as ours (VALIDATION.md, "Ekici's error is on absolute
K"). Their rod is lumped with a
two-temperature model and their water solved in 2D; here both are 3D and heated as Baffou & Rigneault's lattice,
E e^{-t/τ_e}/(V τ_e) with τ_e = 1.7 ps, the same for rod and sphere: the comparison is of the shapes.

What is compared (``run``):

* **The sphere of the rod's volume, exact** (pass/fail): its mean temperature after the pulse by the FEM (through G,
  ``interfaces``) against the exact Laplace solution (``spheres.sphere_temperature``).
* **The rod, two routes** (pass/fail): its mean by the reduced model against the inverse Laplace transform
  (``thermal.invert``), which has no reduction. (The reduced model's energy balance is not the check here: with the
  far face held by a Robin condition, the heat stored early is a small difference of slow modes, and the balance is
  good to about 1e-4 while the temperatures are good to 1e-6.)
* **The rod against the sphere** (context): the largest ``|rod/sphere - 1|`` of their mean temperatures while heating
  (before the sphere's peak) and while cooling (to 2 ns), against Ekici's 5% and 15%; and as their Fig. 10a's error,
  ``|rod - sphere|`` / sphere in absolute K (their peak rise EKICI_PEAK above EKICI_AMBIENT), to 620 ps.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from . import BenchmarkReport, Comparison, references, shared, spheres

if TYPE_CHECKING:
    from ..materials import Gold, Water
    from ..model import Model

LENGTH, DIAMETER = 0.048, 0.014  # µm, the rod (a cylinder, as their heat model)
CONDUCTANCE = 105e6  # W/(m² K), rod to water
TAU_E = 1.7e-12  # s, the lattice heated as e^{-t/τ_e} (Baffou & Rigneault 2011, Eq. 43)
EKICI_HEATING, EKICI_COOLING = 0.05, 0.15  # Fig. 10: the sphere within 5% while heating, 15% while cooling
EKICI_PEAK, EKICI_AMBIENT = 990.0, 300.0  # K: Fig. 10a's rise at its peak (about 1290 K) and its ambient
EKICI_ERROR = {250e-12: 0.135, 620e-12: 0.08}  # Fig. 10a's error curve (on absolute K), read off
TIMES = (0.3e-12, 2e-9)  # s, the times compared, 200 of them spaced in log
LEVELS = {
    #        order; the elements in the rod and in the sphere, in µm
    "smoke": dict(order=3, in_rod=0.003, in_sphere=0.004),
    "full": dict(order=4, in_rod=0.0015, in_sphere=0.002),
}


def materials() -> tuple[Gold, Water]:
    """Gold and water with Ekici et al.'s thermal constants.

    Returns
    -------
    tuple of Gold and Water
        The two materials.
    """
    from ..materials import Gold, Water

    return Gold(thermal="ekici2008"), Water(thermal="ekici2008")


def equal_radius() -> float:
    """The radius of the sphere of the rod's volume.

    Returns
    -------
    float
        R, in µm.
    """
    volume = np.pi * (DIAMETER / 2) ** 2 * LENGTH
    return float((3 * volume / (4 * np.pi)) ** (1 / 3))


def build_rod(size: float, order: int) -> Model:
    """An octant of the rod (along z) in a sphere of water of ``spheres.FAR`` equal radii, mirrors x, y and z.

    Parameters
    ----------
    size : float
        The elements in the rod, in µm.
    order : int
        The order of the curved elements, and of the solves.

    Returns
    -------
    Model
        Regions "particle" and "medium"; faces "surface" between them, "outer", ``sym_x``, ``sym_y``, ``sym_z``.
    """
    from netgen.occ import Cylinder, Pnt, Z

    gold, water = materials()
    return spheres.build_in_medium(
        lambda: Cylinder(Pnt(0, 0, -LENGTH / 2), Z, DIAMETER / 2, LENGTH),
        spheres.FAR * equal_radius(),
        size,
        {"particle": gold, "medium": water},
        order,
        "Ekici's rod in water",
    )


def _means(model: Model, reduced, pulse, times) -> np.ndarray:
    return np.array([shared.region_mean(model, reduced.temperature(pulse, t)) for t in times])


def run(level: str = "smoke", backend: str = "auto") -> BenchmarkReport:
    """Ekici 2008: the sphere of the rod's volume against the exact solution, the rod by two routes, the rod against it.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        Mesh, order and tolerances (LEVELS, references.toml).
    backend : str, default "auto"
        The direct solver.

    Returns
    -------
    BenchmarkReport
        The sphere's mean at four times against the exact solution; the rod's by two routes; the largest
        rod/sphere - 1 while heating and while cooling against Ekici's Fig. 10 (context).
    """
    from ..physics import thermal
    from ..physics.thermal import pulses

    settings, tolerances = LEVELS[level], references("ekici2008")[level]
    order = settings["order"]
    report = BenchmarkReport("ekici2008", level)
    gold, water = materials()
    k_w = water.thermal.conductivity
    radius = equal_radius()
    pulse = pulses.Exponential(1.0, TAU_E)
    times = np.geomspace(*TIMES, 200)
    exact = spheres.sphere_temperature(times, pulse, radius * 1e-6, gold, water, CONDUCTANCE, "mean")

    sphere = spheres.build_sphere(radius, gold, water, settings["in_sphere"] / radius, order)
    kw = dict(fixed=[], interfaces={"surface": CONDUCTANCE}, order=order, quiet=True, backend=backend)
    robin = {"outer": k_w / (spheres.FAR * radius * 1e-6)}  # the same outer radius for the sphere and for the rod
    reduced = thermal.reduce(sphere, thermal.uniform(sphere, ["particle"]), times=(1e-13, 1e-8), convective=robin, **kw)
    picks = [np.argmin(np.abs(times - t)) for t in (3e-12, 30e-12, 300e-12, 2e-9)]
    ours = _means(sphere, reduced, pulse, times[picks])
    for i, a in zip(picks, ours):
        report.comparisons.append(
            Comparison(
                f"the equal sphere's mean at {times[i] * 1e12:.3g} ps (K/J)",
                a,
                exact[i],
                tolerances["sphere_rel_tol"],
                "exact",
            )
        )

    rod = build_rod(settings["in_rod"], order)
    reduced = thermal.reduce(rod, thermal.uniform(rod, ["particle"]), times=(1e-13, 1e-8), convective=robin, **kw)
    rods = _means(rod, reduced, pulse, times)
    inverted = thermal.invert(rod, thermal.uniform(rod, ["particle"]), pulse, times[picks], convective=robin, **kw)
    for j, i in enumerate(picks):
        laplace = shared.region_mean(rod, inverted.temperature(j))
        report.comparisons.append(
            Comparison(
                f"the rod's mean at {times[i] * 1e12:.3g} ps, reduced (K/J)",
                rods[i],
                laplace,
                tolerances["routes_rel_tol"],
                "Laplace",
            )
        )
    ratio = rods / exact - 1
    top = int(np.argmax(exact))
    heating, cooling = np.max(np.abs(ratio[: top + 1])), np.max(np.abs(ratio[top:]))
    fig10 = f"Ekici Fig. 10: {EKICI_HEATING:.0%}, {EKICI_COOLING:.0%}"
    report.notes[f"the rod against the sphere, largest |rod/sphere - 1| heating, cooling ({fig10})"] = (
        f"{heating:.1%}, {cooling:.1%}"
    )
    kelvin = EKICI_PEAK / exact.max()  # K per K/J: their peak rise
    absolute = np.abs(rods - exact) * kelvin / (EKICI_AMBIENT + exact * kelvin)
    early = times <= 6.2e-10
    worst = int(np.argmax(np.where(early, absolute, 0.0)))
    at = ", ".join(f"{absolute[np.argmin(np.abs(times - t))]:.1%} at {t * 1e12:g} ps" for t in EKICI_ERROR)
    theirs = ", ".join(f"{e:.1%}" for e in EKICI_ERROR.values())
    report.notes[
        f"their Fig. 10a's error, |rod - sphere| / sphere in absolute K (from {EKICI_AMBIENT:g} K, the peak "
        f"{EKICI_PEAK:g} K above): the largest to 620 ps; at their two readings ({theirs})"
    ] = f"{absolute[worst]:.1%} at {times[worst] * 1e12:.0f} ps; {at}"
    report.notes["rod/sphere - 1 at 3, 10, 30, 100, 300, 1000 ps"] = ", ".join(
        f"{ratio[np.argmin(np.abs(times - t))]:+.1%}" for t in (3e-12, 1e-11, 3e-11, 1e-10, 3e-10, 1e-9)
    )
    surface = np.pi * DIAMETER * LENGTH + 2 * np.pi * (DIAMETER / 2) ** 2
    report.notes["surface of the rod over the sphere's"] = f"{surface / (4 * np.pi * radius**2):.3f}"
    report.notes["the equal sphere's radius (nm); the peaks of rod and sphere (K/J), when (ps)"] = (
        f"{radius * 1e3:.2f}; {rods.max():.4g} at {times[np.argmax(rods)] * 1e12:.1f}, "
        f"{exact.max():.4g} at {times[top] * 1e12:.1f}"
    )
    report.notes["unknowns of the rod"] = reduced.info["unknowns"]
    return report
