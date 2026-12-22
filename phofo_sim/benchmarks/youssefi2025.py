r"""Benchmark: an aluminium drum over a trench in silicon, tensioned by its cooldown, against Youssefi et al. 2025.

Youssefi, Chegnizadeh, Scigliuzzo & Kippenberg, "Compact superconducting vacuum-gap capacitors with low microwave
loss and high mechanical coherence for scalable quantum circuits", arXiv 2501.03211 (2025): the top plate of each
capacitor is a 200 nm aluminium drum over a trench in a silicon wafer, clamped where it lands on the silicon at
the trench's edge, its fundamental mode 1.5-2.5 MHz at 10 mK for trench radii of 60-100 µm. The drums' frequencies
against their radii fit the membrane Ω = (j₀₁ / R) √(σ/ρ) with σ = 350 MPa (±10 %) (their Fig. 13b, Eq. 2); 103
drums of 70 µm average 2 MHz (Fig. 14, SI Fig. S1). Their estimate (SI 7.2, Eq. 1): the room-temperature stress
of the film, measured by wafer bow ("minor tensile" for the Plassys films of the drums, not given), plus the
thermal mismatch with silicon from 300 K to 10 mK, about 300 MPa, which they take as E (α_Al − α_Si) integrated,
without the 1/(1 − ν) of a film held in its plane.

The model here: the drum alone, a quarter of a disk of radius R and 200 nm thick in prisms (``mesh.film``), clamped
at its rim (the trench's edge: the silicon holds it there), cooled from 293.15 K to 10 mK (``mechanics.Cooldown``:
the aluminium's α(T) against silicon's) with the aluminium stress-free at room temperature (its room-temperature
stress, small and not given, left out), released, and its fundamental mode solved on the released stress
(``mechanics.solve(prestress=...)``).

Compared:

* exact: the released drum carries −E/(1 − ν) ε* in its plane, none across, ε* the mismatch. The clamp also
  holds the rim's vertical displacement, against the film's thinning: a boundary layer as wide as the film is thick,
  which 10 µm triangles don't resolve and which leaves 1 % in the stress of the whole drum (0.8 % with 4 µm);
* exact to the bending of the clamped rim: its fundamental frequency, against the membrane's of that stress (the
  rim's bending raises it by about 2 √(D / σh) / R, 2 % here);
* the measurement: the stress against their 350 MPa, and the frequency of the 70 µm drum against their 2 MHz.
  Two things are not known well enough to call a difference of 20 % a disagreement: an evaporated film's E (15-30 %
  below the bulk's 70 GPa: ``electrode_metal``; the bulk's here) and the film's room-temperature stress; and their
  "clamp ratio" tapers the plate at its rim, which a clamped disk leaves out.

References
----------
Youssefi, Chegnizadeh, Scigliuzzo and Kippenberg, "Compact superconducting vacuum-gap capacitors with low microwave
loss and high mechanical coherence for scalable quantum circuits", arXiv 2501.03211 (2025).

Examples
--------
>>> from phofo_sim.benchmarks import youssefi2025
>>> print(youssefi2025.run("smoke").table())
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np
from scipy.special import jn_zeros

from . import BenchmarkReport, Comparison, references

if TYPE_CHECKING:
    from ..model import Model

THICKNESS = 0.200  # µm (Sec. 3: 200 nm typical)
COLD = 0.01  # K
J01 = float(jn_zeros(0, 1)[0])
LEVELS = {
    "smoke": dict(order=3, radii=(70.0,), triangles=10.0),
    "full": dict(order=3, radii=(60.0, 70.0, 80.0, 100.0), triangles=5.0),
}


def build_model(radius: float, triangles: float, order: int, thickness: float = THICKNESS) -> Model:
    """A quarter of the drum, in prisms through half its thickness: mirror planes x, y and z = 0, its rim clamped.

    Parameters
    ----------
    radius : float
        The trench's radius, in µm.
    triangles : float
        The triangles' size, in µm.
    order : int
        The element order.
    thickness : float, default THICKNESS
        The drum's thickness, in µm.

    Returns
    -------
    Model
        Region "al" (``electrode_metal("Al")``, with its α(T)).
    """
    from netgen.occ import WorkPlane

    from ..materials import electrode_metal
    from ..mesh.film import extrude_film
    from ..mesh.meshing import preset
    from ..model import Model

    disk = WorkPlane().Circle(0, 0, radius).Face() * WorkPlane().Rectangle(radius, radius).Face()
    disk.name = "al"
    for edge in disk.edges:
        centre = edge.center
        if abs(centre.x) < 1e-9:
            edge.name = "sym_x"
        elif abs(centre.y) < 1e-9:
            edge.name = "sym_y"
        else:
            edge.name = "outer"
    mesh = extrude_film(disk, thickness, triangles)
    mesh.Curve(order)
    return Model.from_mesh(
        mesh, {"al": electrode_metal("Al")}, mirrors=("x", "y", "z"), name=f"Al drum, R = {radius:g} µm",
        settings=preset("medium", order=order), nominal={"mechanics": 2e6},
    )  # fmt: skip


def membrane_frequency(radius: float, stress: float, density: float) -> float:
    """The fundamental frequency of a clamped circular membrane, in Hz: j₀₁ / (2π R) √(σ / ρ).

    Parameters
    ----------
    radius : float
        In µm.
    stress : float
        The tension, in Pa.
    density : float
        In kg/m³.

    Returns
    -------
    float
        The frequency.
    """
    return J01 / (2 * np.pi * radius * 1e-6) * np.sqrt(stress / density)


def run(level: str = "smoke", backend: str = "auto") -> BenchmarkReport:
    """Each drum cooled to 10 mK: its stress and fundamental frequency against the exact ones and the measured.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        The radii and the mesh (`LEVELS`).
    backend : str, default "auto"
        The direct solver.

    Returns
    -------
    BenchmarkReport
        The comparisons; ``results``: the release and modes of each radius.
    """
    from ..physics import mechanics

    settings = LEVELS[level]
    reference = references("youssefi2025")
    tolerances = reference[level]
    measured_stress = reference["measured_stress_MPa"] * 1e6  # Pa, ±10 % (Fig. 13b)
    measured_frequency = {reference["measured_radius_um"]: reference["measured_frequency_MHz"] * 1e6}  # Hz (Fig. 14)
    report = BenchmarkReport("youssefi2025", level)
    cooldown = mechanics.Cooldown(to=COLD)
    flexural = {"x": "symmetric", "y": "symmetric", "z": "antisymmetric"}
    results = {}
    for radius in settings["radii"]:
        model = build_model(radius, settings["triangles"], settings["order"])
        aluminium = model.materials["al"]
        c11, c12 = aluminium.stiffness[0, 0], aluminium.stiffness[0, 1]
        held = -(c11 + c12 - 2 * c12**2 / c11) * cooldown.mismatch("al", aluminium)[0]  # E/(1 - ν) ε*
        released = mechanics.release(model, order=settings["order"], cooldown=cooldown, backend=backend, quiet=True)
        stress = released.stress_at((radius / 3, radius / 4, THICKNESS / 4))
        guess = membrane_frequency(radius, held, aluminium.density)
        modes = mechanics.solve(
            model, near=guess, n_modes=2, symmetry=flexural, order=settings["order"], prestress=released,
            backend=backend, quiet=True,
        )  # fmt: skip
        frequency = float(np.sort(modes.frequencies.real)[0])
        label = f"R = {radius:g} µm"
        report.comparisons += [
            Comparison(f"{label}: σ_rr = σ_θθ (MPa)", stress[0] / 1e6, held / 1e6, tolerances["stress_rel_tol"],
                       "exact: -E/(1 - ν) ε*"),
            Comparison(f"{label}: σ_zz (MPa)", stress[2] / 1e6, 0.0, tolerances["stress_abs_tol"], "exact"),
            Comparison(f"{label}: fundamental (MHz)", frequency / 1e6,
                       membrane_frequency(radius, stress[0], aluminium.density) / 1e6, tolerances["membrane_rel_tol"],
                       "membrane of the released stress"),
        ]  # fmt: skip
        if radius in measured_frequency:
            report.comparisons.append(
                Comparison(f"{label}: fundamental against the measured (MHz)", frequency / 1e6,
                           measured_frequency[radius] / 1e6, tolerances["measured_frequency_rel_tol"],
                           "Youssefi 2025, Fig. 14 (mean of 103 drums)")
            )  # fmt: skip
        results[radius] = {"release": released, "modes": modes, "frequency": frequency}
    radius = settings["radii"][0]
    released_stress = results[radius]["release"].stress_at((radius / 3, radius / 4, THICKNESS / 4))[0]
    report.comparisons.append(
        Comparison("released stress against the fit to the drums (MPa)", released_stress / 1e6, measured_stress / 1e6,
                   tolerances["measured_stress_rel_tol"], "Youssefi 2025, Fig. 13b, Eq. 2 (±10 %)")
    )  # fmt: skip
    if len(settings["radii"]) > 1:
        product = [results[r]["frequency"] * r for r in settings["radii"]]
        report.comparisons.append(
            Comparison("f R spread over the radii (max/min - 1)", max(product) / min(product) - 1, 0.0,
                       tolerances["one_over_r_abs_tol"], "membrane: f ∝ 1/R")
        )  # fmt: skip
    report.notes = {
        "mismatch Al - Si, 293 K → 10 mK": float(cooldown.mismatch("al", model.materials["al"])[0]),
        "their Eq. 1, E ε* without 1/(1 - ν) (MPa)": float(
            -reference["their_E_GPa"] * 1e9 * cooldown.mismatch("al", model.materials["al"])[0] / 1e6
        ),
        "unknowns (last radius)": results[settings["radii"][-1]]["release"].info["unknowns"],
    }
    report.results = results
    return report
