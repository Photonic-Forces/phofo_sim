r"""Benchmark: silicon nitride strings as bolometers, against Kanellopulos et al., Microsyst. Nanoeng. 11, 28 (2025),
arXiv:2406.03295.

Strings 50 nm thick and 5 µm wide, 10 to 100 µm long, clamped at both ends to a frame at the bath temperature T₀,
heated at their centre by a Gaussian beam (waist w₀ = 1 µm), losing heat by conduction to the clamps and by radiation
from their faces (ε = 0.05). Their inputs (Fig. 2 caption): ρ = 3000 kg/m³, c_p = 700 J/(kg K), k = 3 W/(m K). T₀ is
not given; 300 K here. Their model of the thermal time (Eq. 3 with Eqs. 14, 15 and Table 1, a string heated at its
centre)::

    τ = C / G,    C = ρc_p whL,    G = 8whk/L + 8wLεσT₀³,

which their FEM (an exponential fitted to a transient, Fig. 2d) follows over four decades of L; its numbers
are only plotted. A film this thin is meshed in prisms (``mesh.film.extrude_film``: the quarter string's outline in
triangles, finer under the beam, one layer through the half thickness).

What is compared:

* **The slowest thermal mode, exact** (pass/fail): T = cos(πx/L) cos(βz), uniform across the width, with
  β tan(βh/2) = h_rad/k on the faces (h_rad = 4εσT₀³; ``radiating_plate.radiating_beta``, as for its plate), so
  1/τ₁ = κ(π²/L² + β²) + 2h_rad/(ρc_p w): the last term is the side faces (50 nm high), which radiate too (1% of
  the area). ``thermal.modes`` with ``radiating``.
* **Eq. 3** (context): against the time the string's mean temperature takes to 1 - 1/e of its rise after the beam is
  switched on (``thermal.reduce``). A bolometer reads the mean: the tension, and so the frequency, follows ∫ ΔT dx.
  Eq. 3 is a lumped model: for short strings its 8 is π² in the slowest mode, so τ₁ is 19% below it, and the mean
  rises a few percent slower than τ₁.

Longer strings (1 mm and more, where radiation takes over) mesh as easily, and their slowest mode is as exact. The
conduction matrix of a string 2·10⁴ times longer than it is thick has a condition number near 10⁹, and the linear
solves stop at a relative residual of 1e-8 to 4e-8: on a film the thermal solvers warn only above
``linalg.linear.FILM_RESIDUAL_LIMIT`` (1e-6) for that (VALIDATION.md).

Units: the lengths these functions take (L, the sizes of the mesh) are in µm; the times they return in s.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np
from scipy import optimize
from scipy.constants import Stefan_Boltzmann

from . import BenchmarkReport, Comparison, references
from .radiating_plate import radiating_beta
from .spheres import thermal_material

if TYPE_CHECKING:
    from ..materials import Isotropic
    from ..model import Model

DENSITY, HEAT_CAPACITY, CONDUCTIVITY, EMISSIVITY = 3000.0, 700.0, 3.0, 0.05  # kg/m³, J/(kg K), W/(m K), -
WIDTH, THICKNESS, WAIST = 5.0, 0.05, 1.0  # µm
BATH = 300.0  # K: not given in the paper
LENGTHS = (10.0, 20.0, 50.0, 100.0)  # µm
SPOT = 3.0  # µm: the part of the string under the beam, meshed finer
LEVELS = {
    "smoke": dict(order=3, spot_size=0.25, layers=1),
    "full": dict(order=4, spot_size=0.15, layers=2),
}


def silicon_nitride() -> Isotropic:
    """The strings' silicon nitride, thermal only, its bath at BATH.

    Returns
    -------
    Isotropic
        The material, with the constants of Kanellopulos et al. (Fig. 2).
    """
    return thermal_material(
        "SiN", CONDUCTIVITY, HEAT_CAPACITY, DENSITY, temperature=BATH, source="Kanellopulos et al. 2025, Fig. 2 caption"
    )


def exact_tau(length: float) -> float:
    """The exact time of the slowest thermal mode of a string, its faces and sides radiating (linear h_rad).

    Parameters
    ----------
    length : float
        The length L, in µm.

    Returns
    -------
    float
        The time τ₁, in s: 1/τ₁ = κ(π²/L² + β²) + 2h_rad/(ρc_p w), β tan(βh/2) = h_rad/k.
    """
    from ..physics.thermal.forms import radiative_coefficient

    h, h_rad, rho_c = THICKNESS * 1e-6, radiative_coefficient(EMISSIVITY, BATH), DENSITY * HEAT_CAPACITY
    beta = radiating_beta(h, CONDUCTIVITY, h_rad)
    rate = CONDUCTIVITY / rho_c * (np.pi**2 / (length * 1e-6) ** 2 + beta**2) + 2 * h_rad / (rho_c * WIDTH * 1e-6)
    return 1 / rate


def lumped_tau(length: float) -> float:
    """The thermal time of Eq. 3 for a string heated at its centre: C/G, C = ρc_p whL, G = 8whk/L + 8wLεσT₀³.

    Parameters
    ----------
    length : float
        The length L, in µm.

    Returns
    -------
    float
        The time τ, in s.
    """
    L, w, h = length * 1e-6, WIDTH * 1e-6, THICKNESS * 1e-6
    conduction = 8 * w * h * CONDUCTIVITY / L
    radiation = 8 * w * L * EMISSIVITY * Stefan_Boltzmann * BATH**3
    return DENSITY * HEAT_CAPACITY * w * h * L / (conduction + radiation)


def build_string(length: float, order: int, spot_size: float, layers: int = 1) -> Model:
    """A quarter of a string as a film of prisms: x from 0 to L/2, y from 0 to w/2, z from 0 to h/2.

    Regions "spot" (x < SPOT, under the beam, triangles of `spot_size`) and "sin" (the rest), both silicon nitride;
    faces "outer" (the clamp, x = L/2), "free" (the top and the side y = w/2), ``sym_x``, ``sym_y``, ``sym_z``.

    Parameters
    ----------
    length : float
        The length L, in µm.
    order : int
        The element order.
    spot_size : float
        The triangles under the beam, in µm.
    layers : int, default 1
        The prisms through the half thickness.

    Returns
    -------
    Model
        The model, with its three mirror planes.
    """
    from netgen.occ import Glue, WorkPlane

    from ..mesh.film import extrude_film
    from ..mesh.meshing import preset
    from ..model import Model

    half, spot_end = length / 2, min(SPOT, length / 4)
    spot = WorkPlane().Rectangle(spot_end, WIDTH / 2).Face()
    spot.name, spot.maxh = "spot", spot_size
    rest = WorkPlane().MoveTo(spot_end, 0).Rectangle(half - spot_end, WIDTH / 2).Face()
    rest.name = "sin"
    outline = Glue([spot, rest])
    for edge in outline.edges:
        centre = edge.center
        if abs(centre.x) < 1e-9:
            edge.name = "sym_x"
        elif abs(centre.x - half) < 1e-9:
            edge.name = "outer"
        elif abs(centre.y) < 1e-9:
            edge.name = "sym_y"
        else:
            edge.name = "free"
    # triangles no larger than 1000 layer heights: flatter prisms condition the matrix worse
    largest = min(max(WIDTH / 2, length / 40), 1000 * THICKNESS / 2 / layers)
    mesh = extrude_film(outline, THICKNESS, largest, layers=layers)
    mesh.Curve(order)
    material = silicon_nitride()
    return Model.from_mesh(
        mesh,
        {"spot": material, "sin": material},
        mirrors=("x", "y", "z"),
        name=f"SiN string {length:g} µm",
        settings=preset("medium", order=order),
    )


def run(level: str = "smoke", lengths: tuple[float, ...] = LENGTHS, backend: str = "auto") -> BenchmarkReport:
    """Kanellopulos 2025: the slowest thermal mode of each string against the exact one; Eq. 3 against its mean's rise.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        Mesh, order and tolerances (LEVELS, references.toml).
    lengths : tuple of float, default LENGTHS
        The lengths of the strings, in µm.
    backend : str, default "auto"
        The direct solver.

    Returns
    -------
    BenchmarkReport
        For each length: τ₁ against the exact mode, and the 1 - 1/e time of the mean temperature against Eq. 3.
    """
    from ngsolve import exp, x, y

    from ..physics import thermal

    settings, tolerances = LEVELS[level], references("kanellopulos2025")[level]
    report = BenchmarkReport("kanellopulos2025", level)
    radiating = {"free": EMISSIVITY}
    step = thermal.pulses.Step(1.0)
    notes, results = {}, {}
    for length in lengths:
        model = build_string(length, settings["order"], settings["spot_size"], settings["layers"])
        modes = thermal.modes(model, 2, fixed=["outer"], radiating=radiating, quiet=True, backend=backend)
        tau = exact_tau(length)
        report.comparisons.append(
            Comparison(f"τ₁ of the {length:g} µm string (s)", modes.taus[0], tau, tolerances["tau_rel_tol"], "exact")
        )
        beam = exp(-2 * (x**2 + y**2) / WAIST**2)
        source = thermal.from_density(model, beam, ["spot", "sin"], label="Gaussian beam at the centre")
        reduced = thermal.reduce(
            model,
            source,
            times=(tau / 100, 30 * tau),
            fixed=["outer"],
            radiating=radiating,
            quiet=True,
            backend=backend,
        )
        volume = length * WIDTH * THICKNESS * 1e-18

        def mean(t, reduced=reduced, volume=volume):
            stored = reduced.energy_balance(step, np.atleast_1d(t))["stored"]
            return stored / (DENSITY * HEAT_CAPACITY * volume)

        final = float(mean(30 * tau)[0])
        rise = optimize.brentq(
            lambda t, mean=mean, final=final: mean(t)[0] / final - (1 - 1 / np.e), tau / 100, 10 * tau
        )
        lumped = lumped_tau(length)
        report.comparisons.append(
            Comparison(
                f"mean T to 1 - 1/e, {length:g} µm string (s)", rise, lumped, tolerances["lumped_rel_tol"], "Eq. 3"
            )
        )
        notes[f"{length:g} µm"] = (
            f"{modes.info['unknowns']:,} unknowns; τ₁ {modes.taus[0]:.5g} s, the mean's 1 - 1/e {rise / tau - 1:+.1%} "
            f"on τ₁, Eq. 3 {lumped / tau - 1:+.1%} on τ₁; reduced model error {reduced.error:.1e}"
        )
        results[f"{length:g}"] = {"modes": modes, "reduced": reduced}
    report.notes = notes
    report.results = results
    return report
