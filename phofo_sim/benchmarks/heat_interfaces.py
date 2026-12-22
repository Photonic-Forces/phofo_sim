r"""Benchmark: heat across interfaces, against exact solutions.

An interface conductance G (W/(m² K)) on a named face between two regions lets the temperature jump there,
-k₁ ∂T₁/∂n₁ = G (T₁ - T₂) (``thermal`` ``interfaces``, physics/thermal/parts.py).

``run_spheres``
    A sphere of radius R heated uniformly in an infinite medium (an octant meshed, the medium out to 20 R, where the
    Robin condition h = k/R_far holds the steady 1/r tail exactly), against its exact solution for any G and any
    power P(t): the Laplace solution taken along its branch cut, ``spheres.sphere_temperature`` (spheres.py, with
    the mesh, ``spheres.build_sphere``, and the steady closed forms, ``spheres.sphere_steady``).

    * The sphere in a medium, perfect contact (Goldenberg & Tranter, Br. J. Appl. Phys. 3, 296 (1952), solve this
      problem): K₁ = 2K₂ and K₁ = K₂/2, the diffusivities different too, switched on (``thermal.reduce``) and
      steady (``thermal.respond``): inside A(R² - r²)/(6K₁) + AR²/(3K₂), outside AR³/(3K₂r), A = P/V. Then the
      same through an interface with GR/K₂ = 1000: the compound space against the exact answer at that G (steady: an
      added P/(4πR²G)).
    * The nanosphere, gold-like and 10 nm in radius, in a water-like medium, cooling through G = 1e8 and 1e7
      W/(m² K) after a flash: the particle's mean temperature by the reduced model, the inverse Laplace transform
      (``thermal.invert``) and the stepper (``thermal.transient``). Context: Baffou & Rigneault's limits (PRB 84,
      035415 (2011), Eqs. 33-34), τ = Rρc_p/(3G) limited by the interface and R²ρc_p/(3k_m) by the medium.

``run_stack``
    A metal film 100 nm thick on a glass-like substrate 4 µm thick (T = 0 below it), heated on its face by a Gaussian
    spot of 1/e² radius w₀ = 1 µm modulated at Ω (``thermal.respond``), meshed in prisms (``mesh.film.extrude_stack``,
    a quarter, 8 µm wide). Between the two: an interface G = 1e8 W/(m² K), or Cahill's alternative, a layer 2 nm
    thick with k = G d. Exact: Feldman's recursion in Hankel space (Cahill, Rev. Sci. Instrum. 75, 5119 (2004),
    Eqs. 9 and 14-18), per layer

    .. math::

        \begin{pmatrix} T \\ F \end{pmatrix}_{\text{bottom}} =
        \begin{pmatrix} \cosh qd & -\sinh(qd)/(kq) \\ -kq \sinh qd & \cosh qd \end{pmatrix}
        \begin{pmatrix} T \\ F \end{pmatrix}_{\text{top}}, \qquad q^2 = \kappa^2 - i\Omega\rho c_p/k,

    the interface [[1, -1/G], [0, 1]], here with T = 0 below the substrate (the mesh's bottom) where Cahill has a
    half-space; the surface θ(κ) = T/F = -B/A, and at the centre T = ∫ θ (P/2π) e^{-κ²w₀²/8} κ dκ, weighted by a
    probe of the same w₀ T = ∫ θ (P/2π) e^{-κ²w₀²/4} κ dκ (Cahill's Eq. 18 with w₁ = w₀). The time convention is
    ours, e^{-iΩt}. Ω such that the heat stays within the mesh: 0.17 µm into the glass at 10 MHz, and laterally
    the 8 µm hold it to 1e-5.

The materials are made up for the tests (the gold and water values are typical, not from a paper).

Units: the exact solutions here (`stack_surface`, `juve_cooling`) take SI, as those of spheres.py: thicknesses,
radii and the spot in m, Ω in rad/s, G in W/(m² K). The builders (`build_stack`, ``spheres.build_sphere``) and the
constants of the geometry (SPHERE_RADIUS, STACK_*) are in µm, as the meshes.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np
from scipy import integrate, optimize

from . import BenchmarkReport, Comparison, references, shared, spheres

if TYPE_CHECKING:
    from collections.abc import Sequence

    from numpy.typing import ArrayLike, NDArray

    from ..materials import Isotropic, Material
    from ..model import Model

LEVELS = {
    "smoke": dict(order=2, sphere_size=1 / 3, stack_size=0.2, glass_layers=12),
    "full": dict(order=3, sphere_size=1 / 5, stack_size=0.1, glass_layers=18),
}
"""The element order; the particle's element size over its radius; the triangles at the spot (µm), and the prisms
through the glass."""

SPHERE_RADIUS, NANOSPHERE_RADIUS = 1.0, 0.01  # µm
SPHERE_CONTACT = 1000.0  # G R / k_medium of the sphere through an interface
NANOSPHERE_CONDUCTANCES = (1e8, 1e7)  # W/(m² K)
# A sphere in an unbounded medium has a continuous spectrum: 1e-6 took over 200 solves before the reduced model's
# fix of 12 December 2026. Since then 1e-6 finishes at smoke without a warning (9 s); not tried at full, so the
# tolerances of references.toml still belong to 1e-5.
REDUCED_TOLERANCE = 1e-5

STACK_METAL, STACK_GLASS, STACK_SIDE = 0.1, 4.0, 8.0  # µm: the film, the substrate, the quarter's side
STACK_SPOT = 1.0  # µm, w₀
STACK_CONDUCTANCE = 1e8  # W/(m² K)
STACK_LAYER = 0.002  # µm, Cahill's layer
STACK_FREQUENCIES = (10e6, 30e6)  # Hz


def material(name: str, conductivity: float, density: float, heat_capacity: float) -> Isotropic:
    """A thermal-only material made up for a test.

    Parameters
    ----------
    name : str
        Its name.
    conductivity : float
        The conductivity k, in W/(m K).
    density : float
        The density ρ, in kg/m³.
    heat_capacity : float
        The specific heat c_p, in J/(kg K).

    Returns
    -------
    Isotropic
        The material, its bath at 300 K.
    """
    return spheres.thermal_material(name, conductivity, heat_capacity, density)


MEDIUM = material("medium", 1.0, 1000.0, 1000.0)
CONDUCTING = material("conducting", 2.0, 1500.0, 2000.0)  # K₁ = 2K₂, κ₁ = 2κ₂/3
INSULATING = material("insulating", 0.5, 1000.0, 1000.0)  # K₁ = K₂/2, κ₁ = κ₂/2
GOLD = material("gold-like", 317.0, 19300.0, 129.0)
WATER = material("water-like", 0.6, 1000.0, 4180.0)
METAL = material("metal", 200.0, 2700.0, 900.0)
GLASS = material("glass", 1.4, 2200.0, 730.0)


def juve_cooling(
    times: ArrayLike, start: float, radius: float, particle: Material, medium: Material, conductance: float
) -> NDArray[np.floating]:
    """Juvé et al. 2009, Eq. 6: a particle at T₀ that conducts without limit, cooling through G into a medium.

    T_p(t) = (2kR²g²T₀/π) ∫₀^∞ u² e^{-u²κt/R²} du / {[u²(1 + Rg) - kRg]² + (u³ - kRg u)²}, k = 3c_m/c_p,
    g = G/k_m. The limit of ``spheres.sphere_temperature`` for a particle of infinite conductivity.

    Parameters
    ----------
    times : array_like of float
        The times, in s.
    start : float
        T₀, in K.
    radius : float
        R, in m.
    particle, medium : Material
        The particle's material (its heat capacity) and the medium's.
    conductance : float
        G, in W/(m² K).

    Returns
    -------
    ndarray of float
        T_p, in K.
    """
    km, cm = medium.thermal.conductivity, medium.volumetric_heat_capacity
    ratio, g, kappa = 3 * cm / particle.volumetric_heat_capacity, conductance / km, km / cm
    rg = radius * g
    values = []
    for t in np.atleast_1d(np.asarray(times, dtype=float)):

        def integrand(u, t=t):
            return (
                u**2
                * np.exp(-(u**2) * kappa * t / radius**2)
                / ((u**2 * (1 + rg) - ratio * rg) ** 2 + (u**3 - ratio * rg * u) ** 2)
            )

        values.append(integrate.quad(integrand, 0, np.inf, limit=500, epsrel=1e-12)[0])
    return 2 * ratio * radius**2 * g**2 * start / np.pi * np.array(values)


def run_spheres(level: str = "smoke", backend: str = "auto") -> BenchmarkReport:
    """A sphere heated in a medium (perfect contact and G R/k = 1000) and a nanosphere cooling through G.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        Mesh, order and tolerances (LEVELS, references.toml).
    backend : str, default "auto"
        The direct solver.

    Returns
    -------
    BenchmarkReport
        The sphere in a medium: the particle's steady mean rise, and its mean switched on at three times, against the
        exact solution, for K₁ = 2K₂ and K₁ = K₂/2, without and with the interface; in perfect contact also the
        steady rise at the centre and at 2R. The nanosphere: its mean temperature after a flash at four times, by
        three routes, for two G.
    """
    settings, tolerances = LEVELS[level], references("heat_interfaces")[level]
    report = BenchmarkReport("heat_interfaces_spheres", level)
    notes = {}
    _heated_spheres(report, notes, settings, tolerances, backend)
    _cooling_nanosphere(report, notes, settings, tolerances, backend)
    report.notes = notes
    return report


def _heated_spheres(report: BenchmarkReport, notes: dict, settings: dict, tolerances: dict, backend: str) -> None:
    """The sphere in a medium: its comparisons and notes added to the report's (`run_spheres`)."""
    from ..physics import thermal
    from ..physics.thermal import pulses

    tol, order = tolerances["sphere_rel_tol"], settings["order"]
    radius = SPHERE_RADIUS * 1e-6
    kappa = MEDIUM.thermal.conductivity / MEDIUM.volumetric_heat_capacity
    scale = radius**2 / kappa
    times = scale * np.array([0.1, 0.3, 1.0])
    step = pulses.Step(1.0)
    for particle, ratio in ((CONDUCTING, "K₁ = 2K₂"), (INSULATING, "K₁ = K₂/2")):
        model = spheres.build_sphere(SPHERE_RADIUS, particle, MEDIUM, settings["sphere_size"], order)
        source = thermal.uniform(model, ["particle"])
        robin = {"outer": MEDIUM.thermal.conductivity / (spheres.FAR * radius)}
        through = SPHERE_CONTACT * MEDIUM.thermal.conductivity / radius
        for interfaces, label in (({}, "perfect contact"), ({"surface": through}, f"G R/k₂ = {SPHERE_CONTACT:g}")):
            kw = dict(fixed=[], convective=robin, interfaces=interfaces, order=order, quiet=True, backend=backend)
            g = interfaces.get("surface", np.inf)
            steady = thermal.respond(model, source, 0.0, **kw)
            static = steady.temperature(0)
            near = SPHERE_RADIUS * 1e-3 / np.sqrt(3)
            outside = 2 * SPHERE_RADIUS / np.sqrt(3)
            exact = spheres.sphere_steady(1.0, radius, particle, MEDIUM, g)
            cases = [("mean", shared.region_mean(model, static), exact)]
            if not interfaces:
                cases += [
                    (
                        "centre",
                        steady.at((near,) * 3, 0).real,
                        spheres.sphere_steady(1.0, radius, particle, MEDIUM, g, "in"),
                    ),
                    (
                        "at 2R",
                        steady.at((outside,) * 3, 0).real,
                        spheres.sphere_steady(1.0, radius, particle, MEDIUM, g, "out", 2 * radius),
                    ),
                ]
            for place, ours, exact in cases:
                report.comparisons.append(
                    Comparison(
                        f"sphere in a medium, {ratio}, {label}: steady {place} (K/W)", ours, exact, tol, "closed form"
                    )
                )
            window = (times[0] / 10, times[-1] * 3)
            reduced = thermal.reduce(model, source, times=window, tolerance=REDUCED_TOLERANCE, **kw)
            exact = spheres.sphere_temperature(times, step, radius, particle, MEDIUM, g)
            for t, e in zip(times, exact):
                ours = shared.region_mean(model, reduced.temperature(step, t))
                report.comparisons.append(
                    Comparison(
                        f"sphere in a medium, {ratio}, {label}: mean switched on, t = {t:.3g} s (K/W)",
                        ours,
                        e,
                        tol,
                        "exact",
                    )
                )
        notes[f"sphere in a medium, {ratio}"] = (
            f"{reduced.info['unknowns']} unknowns, reduced model of {len(reduced)} vectors"
        )


def _cooling_nanosphere(report: BenchmarkReport, notes: dict, settings: dict, tolerances: dict, backend: str) -> None:
    """The nanosphere: its comparisons and notes added to the report's (`run_spheres`)."""
    from ..physics import thermal
    from ..physics.thermal import pulses

    tol, stepped_tol = tolerances["sphere_rel_tol"], tolerances["sphere_stepped_tol"]
    order = settings["order"]
    radius = NANOSPHERE_RADIUS * 1e-6
    model = spheres.build_sphere(NANOSPHERE_RADIUS, GOLD, WATER, settings["sphere_size"], order)
    source = thermal.uniform(model, ["particle"])
    robin = {"outer": WATER.thermal.conductivity / (spheres.FAR * radius)}
    cp, km = GOLD.volumetric_heat_capacity, WATER.thermal.conductivity
    for g in NANOSPHERE_CONDUCTANCES:
        kw = dict(fixed=[], convective=robin, interfaces={"surface": g}, order=order, quiet=True, backend=backend)
        tau = radius * cp / (3 * g)
        flash = pulses.Exponential(1.0, tau / 100)
        times = tau * np.array([0.3, 1.0, 3.0, 10.0])
        exact = spheres.sphere_temperature(times, flash, radius, GOLD, WATER, g)
        window = (times[0] / 10, times[-1] * 3)
        reduced = thermal.reduce(model, source, times=window, tolerance=REDUCED_TOLERANCE, **kw)
        inverted = thermal.invert(model, source, flash, times, **kw)
        stepped = thermal.transient(model, source, flash, times, tolerance=tolerances["stepper_tolerance"], **kw)
        routes = (
            ("reduced", [shared.region_mean(model, reduced.temperature(flash, t)) for t in times], tol),
            ("Laplace", [shared.region_mean(model, inverted.temperature(i)) for i in range(len(times))], tol),
            ("stepped", [shared.region_mean(model, stepped.temperature(i)) for i in range(len(times))], stepped_tol),
        )
        for route, ours, limit in routes:
            for t, a, b in zip(times, ours, exact):
                report.comparisons.append(
                    Comparison(
                        f"nanosphere, G = {g:.0e}, {route}: mean at t = {t / tau:.3g} τ_G (K/J)", a, b, limit, "exact"
                    )
                )
        instant = pulses.Exponential(1.0, tau * 1e-6)  # stands for Juvé's initial temperature
        conducting = material("lumped", 1e9, GOLD.thermal.density, GOLD.thermal.heat_capacity)
        lumped = spheres.sphere_temperature(times, instant, radius, conducting, WATER, g)
        start = 1 / (4 / 3 * np.pi * radius**3 * cp)
        juve = juve_cooling(times, start, radius, GOLD, WATER, g)
        one_over_e = _one_over_e(radius, GOLD, WATER, g)
        notes[f"nanosphere, G = {g:.0e}"] = (
            f"τ_G = Rρc_p/(3G) {tau:.3g} s, medium-limited R²ρc_p/(3k_m) {radius**2 * cp / (3 * km):.3g} s; the exact "
            f"mean falls to 1/e at {one_over_e:.3g} s; lumped exact against Juvé Eq. 6 "
            f"{np.max(np.abs(lumped / juve - 1)):.1e}; stepped {stepped.info['steps']} steps"
        )
    notes["nanosphere: unknowns"] = reduced.info["unknowns"]


def _one_over_e(radius: float, particle: Material, medium: Material, conductance: float) -> float:
    """When the exact mean of a particle cooling from a flash falls to 1/e of its start (context for the nanosphere)."""
    from ..physics.thermal import pulses

    cp = particle.volumetric_heat_capacity
    start = 1 / (4 / 3 * np.pi * radius**3 * cp)
    flash = pulses.Exponential(1.0, radius * cp / (3 * conductance) * 1e-4)

    def gap(log_t):
        rise = spheres.sphere_temperature([np.exp(log_t)], flash, radius, particle, medium, conductance)[0]
        return rise / start - np.exp(-1)

    tau = radius * cp / (3 * conductance) + radius**2 * cp / (3 * medium.thermal.conductivity)
    return float(np.exp(optimize.brentq(gap, np.log(tau / 30), np.log(tau * 30), xtol=1e-6)))


# ---------------------------------------------------------------------------------------------------- the stack


def stack_surface(
    omega: float,
    layers: Sequence[tuple[Material, float]],
    conductances: Sequence[float],
    spot: float,
    probe: float | None = None,
    power: float = 1.0,
) -> complex:
    """The exact surface temperature of a stack on a fixed bottom under a Gaussian spot modulated at Ω.

    Parameters
    ----------
    omega : float
        Ω, in rad/s (time convention e^{-iΩt}).
    layers : sequence of (Material, float)
        From the top down: each layer's material and thickness, in m.
    conductances : sequence of float
        The interface conductances between consecutive layers, in W/(m² K); inf for perfect contact.
    spot : float
        The 1/e² radius w₀ of the heated spot, in m.
    probe : float, optional
        The 1/e² radius of a Gaussian probe that weights the surface temperature; None for the centre.
    power : float, default 1
        The absorbed power, in W.

    Returns
    -------
    complex
        T̂, in K (per watt for `power` 1).
    """

    def theta(kappa):
        total = np.eye(2, dtype=complex)
        for number, (layer, thickness) in enumerate(layers):
            k, c = layer.thermal.conductivity, layer.volumetric_heat_capacity
            q = np.sqrt(kappa**2 - 1j * omega * c / k)
            ch, sh = np.cosh(q * thickness), np.sinh(q * thickness)
            total = np.array([[ch, -sh / (k * q)], [-k * q * sh, ch]]) @ total
            if number < len(conductances) and np.isfinite(conductances[number]):
                total = np.array([[1, -1 / conductances[number]], [0, 1]]) @ total
        return -total[0, 1] / total[0, 0]  # T = 0 at the bottom

    width = spot**2 + (probe or 0.0) ** 2

    def part(kappa, which):
        value = theta(kappa) * power / (2 * np.pi) * np.exp(-(kappa**2) * width / 8) * kappa
        return value.real if which == 0 else value.imag

    end = 12 / np.sqrt(width)
    real, imag = (integrate.quad(part, 0, end, args=(which,), limit=400, epsrel=1e-12)[0] for which in (0, 1))
    return complex(real, imag)


def build_stack(size: float, order: int, glass_layers: int, thin_layer: bool) -> Model:
    """A quarter of the metal-on-glass stack in prisms: glass (4 µm) and metal (100 nm), through G or Cahill's layer.

    Between the two a face "contact", or Cahill's layer 2 nm thick ("layer") in its place. Faces: "free" the top and
    the far sides, "outer" the bottom (T = 0), ``sym_x`` and ``sym_y``.

    Parameters
    ----------
    size : float
        The triangles near the spot, in µm (eight times larger at the far sides).
    order : int
        The element order (the prisms are straight).
    glass_layers : int
        The prisms through the glass, thinner towards the metal (a ratio of 1.4).
    thin_layer : bool
        Cahill's layer instead of the interface.

    Returns
    -------
    Model
        The model.
    """
    from netgen.occ import Glue, MoveTo

    from ..mesh.film import extrude_stack
    from ..mesh.meshing import preset
    from ..model import Model

    near = MoveTo(0, 0).Rectangle(2.5 * STACK_SPOT, 2.5 * STACK_SPOT).Face()
    whole = MoveTo(0, 0).Rectangle(STACK_SIDE, STACK_SIDE).Face()
    rest = whole - near
    near.maxh = size
    outline = Glue([near, rest])
    for edge in outline.edges:  # both squares have edges on the mirror lines: Min(X) would name only one
        centre = edge.center
        if abs(centre.x) < 1e-9:
            edge.name = "sym_x"
        elif abs(centre.y) < 1e-9:
            edge.name = "sym_y"
    grading = 1.4 ** np.arange(glass_layers)[::-1]
    layers = [("glass", STACK_GLASS, grading)]
    if thin_layer:
        layers.append(("layer", STACK_LAYER, 1))
    layers.append(("metal", STACK_METAL, 2))
    between = ["glass_layer", "layer_metal"] if thin_layer else ["contact"]
    mesh = extrude_stack(outline, layers, 8 * size, between=between, bottom="outer")
    materials = {"glass": GLASS, "metal": METAL}
    if thin_layer:
        materials["layer"] = _cahill_layer()
    return Model.from_mesh(
        mesh,
        materials,
        mirrors=("x", "y"),
        name="stack" + (" with a layer" if thin_layer else ""),
        settings=preset("medium", order=order),
    )


def _cahill_layer() -> Isotropic:
    """Cahill's interface layer: k = G d, and the glass's heat capacity (a 2 nm layer of it barely counts)."""
    k = STACK_CONDUCTANCE * STACK_LAYER * 1e-6
    return material("layer", k, GLASS.thermal.density, GLASS.thermal.heat_capacity)


def run_stack(level: str = "smoke", backend: str = "auto") -> BenchmarkReport:
    """A metal film on glass under a modulated Gaussian spot, through G and through Cahill's layer.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        Mesh, order and tolerances (LEVELS, references.toml).
    backend : str, default "auto"
        The direct solver.

    Returns
    -------
    BenchmarkReport
        The in-phase and out-of-phase surface temperature at the centre and weighted by a probe of the same w₀, at
        two frequencies, for both stacks, against Feldman's recursion.
    """
    from ngsolve import BND, Integrate, exp, x, y

    from ..physics import thermal

    settings, tolerances = LEVELS[level], references("heat_interfaces")[level]
    tol = tolerances["stack_rel_tol"]
    report = BenchmarkReport("heat_interfaces_stack", level)
    omegas = 2 * np.pi * np.array(STACK_FREQUENCIES)
    spot = STACK_SPOT * 1e-6
    notes = {}
    for thin_layer in (False, True):
        top = STACK_GLASS + STACK_METAL + (STACK_LAYER if thin_layer else 0.0)
        model = build_stack(settings["stack_size"], settings["order"], settings["glass_layers"], thin_layer)
        gauss = exp(-2 * (x**2 + y**2) / STACK_SPOT**2)
        source = thermal.HeatSource(model, surface={"free": gauss}, label="Gaussian spot")
        interfaces = {} if thin_layer else {"contact": STACK_CONDUCTANCE}
        response = thermal.respond(
            model,
            source,
            omegas,
            order=settings["order"],
            fixed=["outer"],
            interfaces=interfaces,
            quiet=True,
            backend=backend,
        )
        if thin_layer:
            layers = [
                (METAL, STACK_METAL * 1e-6),
                (_cahill_layer(), STACK_LAYER * 1e-6),
                (GLASS, STACK_GLASS * 1e-6),
            ]
            conductances, label = [np.inf, np.inf], "Cahill's layer"
        else:
            layers = [(METAL, STACK_METAL * 1e-6), (GLASS, STACK_GLASS * 1e-6)]
            conductances, label = [STACK_CONDUCTANCE], "interface G"
        weight = Integrate(gauss, model.mesh, BND, definedon=model.mesh.Boundaries("free"))
        for index, (f, omega) in enumerate(zip(STACK_FREQUENCIES, omegas)):
            field = response.temperature(index)
            centre = response.at((1e-4, 1e-4, top - 1e-6), index)
            probed = (
                complex(Integrate(field * gauss, model.mesh, BND, definedon=model.mesh.Boundaries("free"))) / weight
            )
            for place, ours, probe in (("centre", centre, None), ("probed", probed, spot)):
                exact = stack_surface(omega, layers, conductances, spot, probe)
                for part, a, b in (("in phase", ours.real, exact.real), ("out of phase", ours.imag, exact.imag)):
                    report.comparisons.append(
                        Comparison(
                            f"metal on glass, {label}, {f / 1e6:g} MHz, {place} {part} (K/W)", a, b, tol, "Feldman"
                        )
                    )
        notes[label] = f"{response.info['unknowns']} unknowns"
    report.notes = notes
    return report
