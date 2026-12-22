r"""Benchmark: heat in time against exact solutions.

Each case is solved twice, by the reduced model (``thermal.reduce``) and by the inverse Laplace transform
(``thermal.invert``), and both are compared with the exact solution of the continuous problem; ``run_stepped`` steps
two of them in time (``thermal.transient``). The plate that radiates is in ``radiating_plate``.

``run_bar``
    The heated bar of ``heated_bar`` (4 µm, T = 0 at both ends, insulated sides, uniform source), switched on (a step)
    and for a rectangular pulse, against the exact series::

        T(x, t) = Σ_n a_n cos((2n + 1)πx/L) (1 - e^{-t/τ_n}),   a_n = (q/2k) (8L²/π³) (-1)ⁿ/(2n + 1)³,

    τ_n = ρc_p L²/(kπ²(2n + 1)²); a rectangle of width w is the step minus the step at w.
``run_slab``
    A slab 8 µm deep, heated through its face x = 0 (T = 0 at x = 8 µm, insulated sides): one dimension, so the
    solutions of the half-space hold while the heat stays well inside (√(κt) ≤ 1 µm here). A constant flux F₀ from
    t = 0 (Carslaw & Jaeger, ch. II)::

        T(x, t) = (2F₀/k) √(κt) ierfc(x / 2√(κt)),   at the face 2F₀ √(κt/π) / k;

    and a Gaussian pulse of fluence F, q(t) = F/(√π τ) e^{-(t - t₀)²/τ²}: at the face T(0, t) = (1/√(π kρc_p))
    ∫ q(t') (t - t')^{-1/2} dt' (computed here by quadrature), whose peak Shayduk & Gaal (J. Appl. Phys. 2020,
    doi:10.1063/1.5143717, Eq. 16) give as T_max ≈ 2.15 F/(π √(kρc_p τ)) at t - t₀ ≈ 0.54 τ. The reference of the
    peak is the quadrature's own (`surface_peak`: 2.1524 at 0.5409 τ); their two digits are in the notes.
``run_spot``
    A Gaussian spot e^{-r²/d²} on the face of a half-space (a quarter box with the mirrors x = 0 and y = 0, T = 0 on
    its far faces), heated by a Gaussian pulse, against the exact temperature at the centre of the spot::

        T(0, 0, t) = (1/(ρc_p √(πκ))) ∫₀ᵗ q₀(t - s) s^{-1/2} d²/(d² + 4κs) ds,   q₀ = P/(πd²),

    the point source on a half-space (2Q/(ρc (4πκs)^{3/2}) e^{-r²/4κs}) integrated over the spot; the 1D limit for
    d² ≫ κs (Bechtel 1975 gives the same problem in other forms).

``run_stepped``
    The bar under the rectangle and the face of the slab under the Gaussian pulse, stepped by ``thermal.transient``
    (the constants at the bath), against the same exact answers; and the insulated bar, whose heat ∫ ρc_p T dV must
    be what it absorbed.

The inverse Laplace transform is compared only at times where the power is constant or the pulse is over
(laplace.py). Material: ``Silicon()`` at room temperature.

Units: the positions and radii that the exact solutions take (`bar_step`, `slab_flux`, `spot_centre`) are in µm, as
the meshes; times in s, powers in W, fluxes in W/m², and they return K.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np
from scipy import integrate, optimize, special

from ..materials import Silicon
from . import BenchmarkReport, Comparison, heated_bar, references

if TYPE_CHECKING:
    from collections.abc import Callable

    from ngsolve import CoefficientFunction
    from numpy.typing import ArrayLike, NDArray

    from ..materials import Material
    from ..model import Model

SLAB_DEPTH, SLAB_WIDTH = 8.0, 0.2  # µm: the depth along x, and the full side of the square cross-section
SPOT_RADIUS = 1.0  # µm, d of e^{-r²/d²}
SPOT_BOX, SPOT_CORE = 8.0, 2.5  # µm: the quarter box and the finer region around the spot

LEVELS = {
    "smoke": dict(order=3, bar_size=0.25, face_size=0.03, slab_size=0.4, core_size=0.35, box_size=2.0),
    "full": dict(order=4, bar_size=0.15, face_size=0.015, slab_size=0.25, core_size=0.2, box_size=1.2),
}

POWER = 1e-3  # W, the step and the rectangle
SHAYDUK_TAU = 1e-9  # s, τ of the Gaussian pulse in the slab
SLAB_COMPARED = {0.0: 0, 0.5: 3}  # depth (µm): the first of run_slab's five times compared there (√(κt) ≥ depth)
PEAK_TIME_SLACK = 4  # the tolerance of the peak's time over that of its height (run_slab)
SPOT_TAU = 10e-9  # s, τ of the Gaussian pulse on the spot: √(κτ) ≈ d, so the spot is neither 1D nor a point


def diffusivity(material: Material) -> float:
    """The thermal diffusivity κ = k / ρc_p, in m²/s.

    Parameters
    ----------
    material : Material
        A material with thermal constants.

    Returns
    -------
    float
        The thermal diffusivity, in m²/s.
    """
    return material.thermal.conductivity / material.volumetric_heat_capacity


def bar_step(material: Material, x: float, times: ArrayLike, power: float = POWER, terms: int = 4000) -> NDArray:
    """The exact rise of the heated bar at x after a uniform power is switched on at t = 0.

    Parameters
    ----------
    material : Material
        The bar's material.
    x : float
        The position along the bar, in µm from its centre.
    times : array_like of float
        The times, in s.
    power : float, default POWER
        The absorbed power, in W.
    terms : int, default 4000
        The terms of the series.

    Returns
    -------
    ndarray of float
        T in K at each time.
    """
    k, rho_c = material.thermal.conductivity, material.volumetric_heat_capacity
    L, area = heated_bar.LENGTH * 1e-6, heated_bar.WIDTH * heated_bar.THICKNESS * 1e-12
    q = power / (area * L)
    n = np.arange(terms)
    a = q / (2 * k) * 8 * L**2 / np.pi**3 * (-1.0) ** n / (2 * n + 1) ** 3
    tau = rho_c * L**2 / (k * np.pi**2 * (2 * n + 1) ** 2)
    shape = a * np.cos((2 * n + 1) * np.pi * x * 1e-6 / L)
    t = np.atleast_1d(np.asarray(times, dtype=float))
    return np.array([np.sum(shape * -np.expm1(-max(ti, 0.0) / tau)) for ti in t])


def slab_flux(material: Material, x: float, times: ArrayLike, flux: float) -> NDArray:
    """The exact rise in a half-space under a constant flux F₀ on its face from t = 0.

    Parameters
    ----------
    material : Material
        The material.
    x : float
        The depth below the face, in µm.
    times : array_like of float
        The times, in s.
    flux : float
        F₀, in W/m².

    Returns
    -------
    ndarray of float
        T in K at each time: (2F₀/k) √(κt) ierfc(x / 2√(κt)).
    """
    k, kappa = material.thermal.conductivity, diffusivity(material)
    t = np.asarray(times, dtype=float)
    root = np.sqrt(kappa * t)
    u = x * 1e-6 / (2 * root)
    ierfc = np.exp(-(u**2)) / np.sqrt(np.pi) - u * special.erfc(u)
    return 2 * flux / k * root * ierfc


def surface_under_pulse(material: Material, times: ArrayLike, flux: Callable, start: float = 0.0) -> NDArray:
    """The exact rise of the face of a half-space under a flux q(t) through it.

    T(0, t) = (1/√(π kρc_p)) ∫ q(t') (t - t')^{-1/2} dt'.

    Parameters
    ----------
    material : Material
        The material.
    times : array_like of float
        The times, in s.
    flux : callable
        The flux q(t) in W/m², zero before `start`.
    start : float, default 0
        The earliest time q can be nonzero, in s.

    Returns
    -------
    ndarray of float
        T in K at each time (by quadrature in w = √(t - t'), which removes the singularity).
    """
    effusivity = np.sqrt(material.thermal.conductivity * material.volumetric_heat_capacity)
    out = []
    for t in np.atleast_1d(np.asarray(times, dtype=float)):
        upper = np.sqrt(max(t - start, 0.0))
        value = integrate.quad(lambda w, t=t: 2 * flux(t - w**2), 0, upper, limit=400, epsabs=0, epsrel=1e-12)[0]
        out.append(value / (np.sqrt(np.pi) * effusivity))
    return np.array(out)


def surface_peak(material: Material, flux: Callable, between: tuple[float, float]) -> tuple[float, float]:
    """The largest exact rise of the face of a half-space under a flux q(t), and when it is reached.

    Parameters
    ----------
    material : Material
        The material.
    flux : callable
        The flux q(t) in W/m², zero before t = 0.
    between : tuple of float
        Two times that hold the one peak between them, in s.

    Returns
    -------
    tuple of float
        The largest of `surface_under_pulse` between the two times, in K, and its time, in s (a bounded search).
    """
    start, span = between[0], between[1] - between[0]
    best = optimize.minimize_scalar(
        lambda u: -surface_under_pulse(material, [start + u * span], flux)[0],
        bounds=(0.0, 1.0),
        method="bounded",
        options={"xatol": 1e-7},
    )
    return float(-best.fun), float(start + best.x * span)


def spot_centre(material: Material, times: ArrayLike, power: Callable, radius: float = SPOT_RADIUS) -> NDArray:
    """The exact rise at the centre of a Gaussian spot e^{-r²/d²} on the face of a half-space.

    Parameters
    ----------
    material : Material
        The material.
    times : array_like of float
        The times, in s.
    power : callable
        The absorbed power P(t) of the whole spot, in W (zero before t = 0).
    radius : float, default SPOT_RADIUS
        The radius d of the spot, in µm.

    Returns
    -------
    ndarray of float
        T in K at each time: (1/(ρc_p √(πκ))) ∫₀ᵗ q₀(t - s) s^{-1/2} d²/(d² + 4κs) ds, q₀ = P/(πd²).
    """
    rho_c, kappa, d = material.volumetric_heat_capacity, diffusivity(material), radius * 1e-6
    out = []
    for t in np.atleast_1d(np.asarray(times, dtype=float)):

        def integrand(w, t=t):  # s = w²
            return 2 * power(t - w**2) / (np.pi * d**2) * d**2 / (d**2 + 4 * kappa * w**2)

        value = integrate.quad(integrand, 0, np.sqrt(t), limit=400, epsabs=0, epsrel=1e-12)[0]
        out.append(value / (rho_c * np.sqrt(np.pi * kappa)))
    return np.array(out)


def heated_face() -> CoefficientFunction:
    """The density of the flux through the slab: 1 on its face x = 0, 0 on the other "free" faces (its sides).

    Returns
    -------
    ngsolve.CoefficientFunction
        1 where the outward normal points along -x.
    """
    from ngsolve import IfPos, specialcf

    return IfPos(-specialcf.normal(3)[0] - 0.5, 1.0, 0.0)


def build_slab(face_size: float, size: float, order: int, material: Material | None = None) -> Model:
    """A quarter of the square slab, heated through its face x = 0.

    Region "si"; faces "outer" (x = SLAB_DEPTH), ``sym_y``, ``sym_z``, "free" (x = 0 and the sides: `heated_face`
    picks out x = 0).

    Parameters
    ----------
    face_size : float
        The element size at the heated face, in µm.
    size : float
        The largest element size, in µm.
    order : int
        The order of the curved elements.
    material : Material, optional
        Default: ``Silicon()``.

    Returns
    -------
    Model
        The model, with its two mirror planes.
    """
    from netgen.occ import OCCGeometry, X
    from ngsolve import Mesh

    from ..geom import primitives as P
    from ..mesh.meshing import preset
    from ..model import Model

    slab = P.box((0, 0, 0), (SLAB_DEPTH, SLAB_WIDTH / 2, SLAB_WIDTH / 2)).mat("si")
    P.name_outside_faces(slab, mirrors=("y", "z"), outer={"x": SLAB_DEPTH}, free="free")
    slab.faces.Min(X).maxh = face_size
    mesh = Mesh(OCCGeometry(slab).GenerateMesh(maxh=size, grading=0.2))
    mesh.Curve(order)
    return Model.from_mesh(
        mesh, {"si": material or Silicon()}, mirrors=("y", "z"), name="slab", settings=preset("medium", order=order)
    )


def build_spot(core_size: float, size: float, order: int, material: Material | None = None) -> Model:
    """A quarter of a box below a heated face, finer around the spot.

    Regions "core" (the box of side SPOT_CORE at the spot) and "si", both of the material; faces "free" (z = 0, the
    only one), "outer" (x, y = SPOT_BOX and z = -SPOT_BOX), ``sym_x``, ``sym_y``.

    Parameters
    ----------
    core_size : float
        The element size in the core, in µm.
    size : float
        The largest element size, in µm.
    order : int
        The order of the curved elements.
    material : Material, optional
        Default: ``Silicon()``.

    Returns
    -------
    Model
        The model, with its two mirror planes.
    """
    from netgen.occ import Glue, OCCGeometry
    from ngsolve import Mesh

    from ..geom import primitives as P
    from ..mesh.meshing import preset
    from ..model import Model

    whole = P.box((0, 0, -SPOT_BOX), (SPOT_BOX, SPOT_BOX, 0))
    core = P.box((0, 0, -SPOT_CORE), (SPOT_CORE, SPOT_CORE, 0)).mat("core")
    core.maxh = core_size
    shape = Glue([core, (whole - core).mat("si")])
    for face in shape.faces:  # the faces between core and the rest are inside: name them, so "free" stays the top
        face.name = "interface"
    P.name_outside_faces(shape, mirrors=("x", "y"), outer={"x": SPOT_BOX, "y": SPOT_BOX, "z": -SPOT_BOX})
    for face in shape.faces:
        if abs(face.center.z) < 1e-9:
            face.name = "free"
    mesh = Mesh(OCCGeometry(shape).GenerateMesh(maxh=size, grading=0.3))
    mesh.Curve(order)
    material = material or Silicon()
    return Model.from_mesh(
        mesh,
        {"core": material, "si": material},
        mirrors=("x", "y"),
        name="spot",
        settings=preset("medium", order=order),
    )


def _compare_in_time(report, label, ours, exact, tol, source, times):
    for t, a, b in zip(times, ours, exact):
        report.comparisons.append(Comparison(f"{label} at t = {t:.3g} s (K)", float(a), float(b), tol, source))


def run_bar(level: str = "smoke", backend: str = "auto") -> BenchmarkReport:
    """The heated bar switched on, and under a rectangular pulse, against the exact series.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        Mesh, order and tolerances (LEVELS, references.toml).
    backend : str, default "auto"
        The direct solver.

    Returns
    -------
    BenchmarkReport
        T at two points and five times for the step (reduced model and inverse Laplace transform) and four times for
        the rectangle (reduced model), against the series; the energy balance of the reduced model.
    """
    from ..physics import thermal

    settings, tolerances = LEVELS[level], references("heat_in_time")[level]
    model = heated_bar.build_model(settings["bar_size"], settings["order"])
    material = model.materials["si"]
    source = thermal.uniform(model, ["si"])
    tau = heated_bar.exact_taus(material, 1)[0]
    reduced = thermal.reduce(model, source, times=(tau / 1000, 5 * tau), quiet=True, backend=backend)
    step = thermal.pulses.Step(POWER)
    times = tau * np.array([0.003, 0.03, 0.3, 1.0, 3.0])
    inverted = thermal.invert(model, source, step, times, quiet=True, backend=backend)
    report = BenchmarkReport("heat_in_time_bar", level)
    for x in (0.0, 1.2):
        point = (x, heated_bar.WIDTH / 4, heated_bar.THICKNESS / 4)
        exact = bar_step(material, x, times)
        tol = tolerances["bar_rel_tol"]
        _compare_in_time(
            report, f"step, reduced, x = {x} µm", reduced.at(point, step, times), exact, tol, "series", times
        )
        _compare_in_time(report, f"step, Laplace, x = {x} µm", inverted.at(point), exact, tol, "series", times)
    rectangle = thermal.pulses.Rectangle(POWER, width=tau / 10)
    late = tau * np.array([0.05, 0.1, 0.2, 1.0])
    exact = bar_step(material, 0.0, late) - bar_step(material, 0.0, late - rectangle.width)
    point = (0.0, heated_bar.WIDTH / 4, heated_bar.THICKNESS / 4)
    ours = reduced.at(point, rectangle, late)
    _compare_in_time(report, "rectangle, reduced, x = 0", ours, exact, tolerances["bar_rel_tol"], "series", late)
    balance = reduced.energy_balance(step, times)["error"].max()
    report.comparisons.append(Comparison("energy balance error, step", balance, 0.0, tolerances["balance_tol"], ""))
    report.notes = {
        "unknowns": reduced.info["unknowns"],
        "reduced model": f"{len(reduced)} vectors from {reduced.info['solves']} solves, error {reduced.error:.1e}",
        "inverse Laplace transform": f"{inverted.info['solves']} solves",
        "τ_0 (s)": f"{tau:.4g}",
    }
    report.results = {"reduced": reduced, "laplace": inverted}
    return report


def run_slab(level: str = "smoke", backend: str = "auto") -> BenchmarkReport:
    """In 1D: a constant flux and a Gaussian pulse through the face of a slab, against the half-space.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        Mesh, order and tolerances (LEVELS, references.toml).
    backend : str, default "auto"
        The direct solver.

    Returns
    -------
    BenchmarkReport
        T at the face (five times) and 0.5 µm deep (the last two: SLAB_COMPARED) under the flux, reduced and
        inverse Laplace; T at the face under the pulse (reduced, and inverse Laplace once the power has stopped
        changing), against quadrature; the pulse's peak and its time against the quadrature's own (Shayduk &
        Gaal's 2.15 and 0.54 in the notes).

    Raises
    ------
    ValueError
        If, with the material's diffusivity, √(κt) has not reached a depth at the first time compared there.
    """
    from ..physics import thermal

    settings, tolerances = LEVELS[level], references("heat_in_time")[level]
    model = build_slab(settings["face_size"], settings["slab_size"], settings["order"])
    material = model.materials["si"]
    source = thermal.HeatSource(model, surface={"free": heated_face()}, label="flux through x = 0")
    area = SLAB_WIDTH**2 * 1e-12  # the full face, m²
    kappa = diffusivity(material)
    times = np.array([0.1, 0.3, 1.0, 3.0, 10.0]) * 1e-9
    reduced = thermal.reduce(model, source, times=(SHAYDUK_TAU / 20, 10e-9), quiet=True, backend=backend)
    report = BenchmarkReport("heat_in_time_slab", level)

    step = thermal.pulses.Step(POWER)
    inverted = thermal.invert(model, source, step, times, quiet=True, backend=backend)
    tol = tolerances["slab_rel_tol"]
    for depth, first in SLAB_COMPARED.items():
        point = (max(depth, 1e-6), SLAB_WIDTH / 8, SLAB_WIDTH / 8)
        when = times[first:]
        if np.sqrt(kappa * when[0]) * 1e6 < depth:  # deeper, T is the far front of the profile, ~1e-4 of the face
            raise ValueError(
                f"At t = {when[0]:.3g} s the heat has reached √(κt) = {np.sqrt(kappa * when[0]) * 1e6:.3g} µm, not the "
                f"{depth} µm compared from then on (SLAB_COMPARED): the material's diffusivity has changed."
            )
        exact = slab_flux(material, depth, when, POWER / area)
        ours = reduced.at(point, step, when)
        _compare_in_time(report, f"flux, reduced, x = {depth} µm", ours, exact, tol, "ierfc", when)
        _compare_in_time(
            report, f"flux, Laplace, x = {depth} µm", inverted.at(point)[first:], exact, tol, "ierfc", when
        )

    sigma = SHAYDUK_TAU / np.sqrt(2)  # e^{-t²/τ²} = e^{-t²/2σ²}
    fluence = 1.0  # J/m²
    pulse = thermal.pulses.Gaussian(energy=fluence * area, fwhm=sigma * thermal.pulses.FWHM_PER_SIGMA, center=6 * sigma)
    face = (1e-6, SLAB_WIDTH / 8, SLAB_WIDTH / 8)
    shifted = pulse.center + SHAYDUK_TAU * np.array([-1.0, 0.0, 0.54, 2.0, 5.0])

    def flux(t):
        return pulse.at(t) / area

    exact = surface_under_pulse(material, shifted, flux)
    _compare_in_time(
        report, "pulse, reduced, face", reduced.at(face, pulse, shifted), exact, tol, "quadrature", shifted
    )
    # two times at which the power has stopped changing: τ after the pulse's end (12.3 ns), and 10 ns, 8σ after its
    # centre (e⁻³³ of its peak; the pulse's nominal end, 10σ, is at 11.3 ns)
    settled = np.array([pulse.end + SHAYDUK_TAU, 10e-9])
    inverted_settled = thermal.invert(model, source, pulse, settled, quiet=True, backend=backend)
    exact_settled = surface_under_pulse(material, settled, flux)
    _compare_in_time(
        report, "pulse, Laplace, face", inverted_settled.at(face), exact_settled, tol, "quadrature", settled
    )

    fine = pulse.center + SHAYDUK_TAU * np.linspace(0.3, 0.8, 401)
    curve = reduced.at(face, pulse, fine)
    peak = int(np.argmax(curve))
    effusivity = np.sqrt(material.thermal.conductivity * material.volumetric_heat_capacity)
    scaled = curve[peak] * np.pi * effusivity * np.sqrt(SHAYDUK_TAU) / fluence
    exact_peak, exact_time = surface_peak(material, flux, (fine[0], fine[-1]))
    exact_scaled = exact_peak * np.pi * effusivity * np.sqrt(SHAYDUK_TAU) / fluence
    exact_delay = (exact_time - pulse.center) / SHAYDUK_TAU
    report.comparisons.append(
        Comparison("T_max π √(kρc_p τ)/F", scaled, exact_scaled, tolerances["shayduk_tol"], "quadrature")
    )
    # The time of a maximum is known less well than its height. Here T''/T = -1/τ² at the peak, so an error δ of
    # the curve that varies over τ moves it by δτ, 1.9 δ of 0.54 τ; and `fine` is 0.00125 τ apart, 0.12% of it.
    report.comparisons.append(
        Comparison(
            "(t_max - t₀)/τ",
            (fine[peak] - pulse.center) / SHAYDUK_TAU,
            exact_delay,
            tolerances["shayduk_tol"] * PEAK_TIME_SLACK,
            "quadrature",
        )
    )
    report.notes = {
        "unknowns": reduced.info["unknowns"],
        "reduced model": f"{len(reduced)} vectors from {reduced.info['solves']} solves, error {reduced.error:.1e}",
        "√(κ t_max) (µm)": f"{np.sqrt(kappa * times[-1]) * 1e6:.2f} of {SLAB_DEPTH} deep",
        "the peak by quadrature (Shayduk & Gaal 2020, Eq. 16, print 2.15 at 0.54 τ)": (
            f"{exact_scaled:.5g} at {exact_delay:.4g} τ"
        ),
    }
    report.results = {"reduced": reduced, "laplace": inverted}
    return report


def run_spot(level: str = "smoke", backend: str = "auto") -> BenchmarkReport:
    """In 3D: a Gaussian pulse on a Gaussian spot, the centre of the spot against the exact integral.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        Mesh, order and tolerances (LEVELS, references.toml).
    backend : str, default "auto"
        The direct solver.

    Returns
    -------
    BenchmarkReport
        T at the centre of the spot at six times, from the reduced model (and the inverse Laplace transform after the
        pulse), against the exact integral.
    """
    from ngsolve import exp, x, y

    from ..physics import thermal

    settings, tolerances = LEVELS[level], references("heat_in_time")[level]
    model = build_spot(settings["core_size"], settings["box_size"], settings["order"])
    material = model.materials["si"]
    density = exp(-(x**2 + y**2) / SPOT_RADIUS**2)
    source = thermal.HeatSource(model, surface={"free": density}, label="Gaussian spot", order=8)
    sigma = SPOT_TAU / np.sqrt(2)
    pulse = thermal.pulses.Gaussian(energy=1e-9, fwhm=sigma * thermal.pulses.FWHM_PER_SIGMA, center=6 * sigma)
    times = pulse.center + SPOT_TAU * np.array([-1.0, 0.0, 0.5, 1.0, 2.0])
    reduced = thermal.reduce(model, source, times=(SPOT_TAU / 10, 10 * SPOT_TAU), quiet=True, backend=backend)
    centre = (1e-6, 1e-6, -1e-6)
    exact = spot_centre(material, times, pulse.at)
    tol = tolerances["spot_rel_tol"]
    report = BenchmarkReport("heat_in_time_spot", level)
    _compare_in_time(
        report, "spot centre, reduced", reduced.at(centre, pulse, times), exact, tol, "exact integral", times
    )
    after = np.array([pulse.end + SPOT_TAU])
    inverted = thermal.invert(model, source, pulse, after, quiet=True, backend=backend)
    exact_after = spot_centre(material, after, pulse.at)
    _compare_in_time(report, "spot centre, Laplace", inverted.at(centre), exact_after, tol, "exact integral", after)
    report.notes = {
        "unknowns": reduced.info["unknowns"],
        "reduced model": f"{len(reduced)} vectors from {reduced.info['solves']} solves, error {reduced.error:.1e}",
        "√(κ t_max) (µm)": f"{np.sqrt(diffusivity(material) * times[-1]) * 1e6:.2f} in a box of {SPOT_BOX}",
    }
    report.results = {"reduced": reduced, "laplace": inverted}
    return report


def run_stepped(level: str = "smoke", backend: str = "auto") -> BenchmarkReport:
    """The bar and the 1D Gaussian pulse stepped by ``thermal.transient`` (linear), against the exact answers.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        Mesh, order and tolerances (LEVELS, references.toml).
    backend : str, default "auto"
        The direct solver.

    Returns
    -------
    BenchmarkReport
        The bar under a rectangle at four times against the series, the face of the slab under a Gaussian pulse at
        five times against quadrature, and the heat held by the insulated bar against what it absorbed.
    """
    from ..physics import thermal

    settings, tolerances = LEVELS[level], references("heat_in_time")[level]
    tolerance = tolerances["stepper_tolerance"]
    report = BenchmarkReport("heat_in_time_stepped", level)

    bar = heated_bar.build_model(settings["bar_size"], settings["order"])
    material = bar.materials["si"]
    source = thermal.uniform(bar, ["si"])
    tau = heated_bar.exact_taus(material, 1)[0]
    rectangle = thermal.pulses.Rectangle(POWER, width=tau / 10)
    late = tau * np.array([0.05, 0.1, 0.2, 1.0])
    stepped_bar = thermal.transient(
        bar, source, rectangle, late, tolerance=tolerance, along_curves=False, quiet=True, backend=backend
    )
    exact = bar_step(material, 0.0, late) - bar_step(material, 0.0, late - rectangle.width)
    point = (0.0, heated_bar.WIDTH / 4, heated_bar.THICKNESS / 4)
    tol = tolerances["bar_rel_tol"]
    _compare_in_time(report, "rectangle, stepped, x = 0", stepped_bar.at(point), exact, tol, "series", late)
    insulated = thermal.transient(
        bar, source, rectangle, late, fixed=[], tolerance=tolerance, along_curves=False, quiet=True, backend=backend
    )
    held = np.abs(insulated.heat / rectangle.absorbed(late) - 1).max()
    report.comparisons.append(
        Comparison("heat held / absorbed - 1, insulated bar", held, 0.0, tolerances["balance_tol"])
    )

    slab = build_slab(settings["face_size"], settings["slab_size"], settings["order"])
    material = slab.materials["si"]
    source = thermal.HeatSource(slab, surface={"free": heated_face()}, label="flux through x = 0")
    area = SLAB_WIDTH**2 * 1e-12
    sigma = SHAYDUK_TAU / np.sqrt(2)
    fluence = 1.0  # J/m², as in run_slab
    pulse = thermal.pulses.Gaussian(energy=fluence * area, fwhm=sigma * thermal.pulses.FWHM_PER_SIGMA, center=6 * sigma)
    shifted = pulse.center + SHAYDUK_TAU * np.array([-1.0, 0.0, 0.54, 2.0, 5.0])
    stepped_slab = thermal.transient(
        slab, source, pulse, shifted, tolerance=tolerance, along_curves=False, quiet=True, backend=backend
    )
    exact = surface_under_pulse(material, shifted, lambda t: pulse.at(t) / area)
    face = (1e-6, SLAB_WIDTH / 8, SLAB_WIDTH / 8)
    tol = tolerances["slab_rel_tol"]
    _compare_in_time(report, "pulse, stepped, face", stepped_slab.at(face), exact, tol, "quadrature", shifted)

    def steps(result):
        info = result.info
        return f"{info['steps']} steps ({info['rejected']} rejected), {info['factorizations']} factorizations"

    report.notes = {
        "tolerance per step": f"{tolerance:.0e}",
        "bar": steps(stepped_bar),
        "slab": steps(stepped_slab),
    }
    report.results = {"bar": stepped_bar, "insulated": insulated, "slab": stepped_slab}
    return report
