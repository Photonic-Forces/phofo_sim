r"""Benchmark: the heating of a cold silicon resonator, whose thermal constants change steeply with temperature, against
Hauer, Clark, Kim, Doolin & Davis, PRA 99, 053803 (2019), Appendix E.

The device is the "claw" of their Fig. 7: an arc of silicon (radius R_c = 5.26 µm to its centre line, width w₃ =
151 nm, opening θ = 92.7°) around a microdisk, held at the middle of the arc by a stem (w₂ = 177 nm, l₂ = 1.53 µm),
a round pad (R_d = 595 nm) and a short beam (w₁ = 177 nm, l₁ = 143 nm) to the anchor; 250 nm thick (Table I). Their
finite element model: the bath at T₀ = 4.2 K, a uniform heat load P_abs = 6 µW on the inner face of the arc (the one
facing the disk), and the constants of a boundary-limited phonon gas (Eqs. E2, E3)::

    C_p = 2π² k_B⁴ T³ / (5 ħ³ c_s³)            (Debye, J/(m³ K))
    k   = C_p c_s Λ / 3                          (Casimir), Λ = 1.12 √(w₃ d) = 218 nm, c_s = 5718 m/s

What they report: the arc heats to T_f = 43 to 49 K at seven equally spaced points along it (48 in the arXiv
version), and reaches T₀ + (T_f - T₀)(1 - e⁻¹) after τ = 9.5 ± 0.2 ns at every point (Fig. 16).

Both C_p and k grow as T³, so the diffusivity D = k / C_p = c_s Λ / 3 is constant, and Kirchhoff's transform
U = ∫ k dT = a (T⁴ - T₀⁴) / 4 (k = a T³) makes the heat equation linear in U: ∂U/∂t = D ∇²U + D q. So:

* the steady state of thermal.heat (Newton, with k(T) along the curve) can be checked against the linear solve for
  U, T = (T₀⁴ + 4 U / a)^(1/4): an internal check, independent of the paper;
* the step response at each point is U(t) = Σ_k U_k b_k τ_k (1 - e^{-t/τ_k}) from the thermal modes of the linear
  problem (k = 1 W/(m K), ρ c_p = 1/D), and τ follows from T(t) exactly, without stepping in time.

The anchor (T = T₀) is the end face of the short beam l₁; the paper does not show how the anchor meets the chip, so
this is the boundary condition of the model, not of the device. Not modelled, as in the paper: the exchange gas.

``run("smoke")``
    T_f at the seven points and τ, against the paper; T_f against the Kirchhoff transform.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from ..materials import Isotropic, ThermalConstants
from ..materials.silicon import SILICON_PHONON_SPEED, casimir_length
from ..units import BOLTZMANN, HBAR
from . import BenchmarkReport, Comparison, references

if TYPE_CHECKING:
    from ngsolve import CoefficientFunction, Mesh

    from ..model import Model

R_C, W3, THETA = 5.26, 0.151, np.radians(92.7)  # µm, µm, rad
L2, W2, R_D, L1, W1, THICKNESS = 1.53, 0.177, 0.595, 0.143, 0.177, 0.250  # µm
BATH, POWER = 4.2, 6e-6  # K, W
MEAN_FREE_PATH = casimir_length(W3, THICKNESS)  # µm: 1.12 √(w₃ d) = 0.218
DENSITY = 2329.0  # kg/m³: only to turn the volumetric C_p into c_p per mass (the heat equation multiplies back)
LEVELS = {"smoke": dict(size=0.06, order=2, n_modes=30), "full": dict(size=0.03, order=3, n_modes=60)}


def heat_capacity(T: float) -> float:
    """The Debye heat capacity of Eq. E2, J/(m³ K).

    Parameters
    ----------
    T : float
        The temperature, in K.

    Returns
    -------
    float
        C_p, per volume, in J/(m³ K).
    """
    return 2 * np.pi**2 * BOLTZMANN**4 * T**3 / (5 * HBAR**3 * SILICON_PHONON_SPEED**3)


def conductivity_coefficient() -> float:
    """The coefficient a of k = a T³, Eq. E3 with Λ = 218 nm.

    Returns
    -------
    float
        The coefficient a, in W/(m K⁴).
    """
    return heat_capacity(1.0) * SILICON_PHONON_SPEED * MEAN_FREE_PATH * 1e-6 / 3


def diffusivity() -> float:
    """The diffusivity D = k / C_p = c_s Λ / 3, the same at every temperature.

    Returns
    -------
    float
        D, in m²/s.
    """
    return SILICON_PHONON_SPEED * MEAN_FREE_PATH * 1e-6 / 3


def thermal_constants(T: float = BATH) -> ThermalConstants:
    """The constants of Eqs. E2 and E3 at T, along their curve.

    Parameters
    ----------
    T : float, default BATH
        The temperature, in K.

    Returns
    -------
    ThermalConstants
        The conductivity k = a T³ and the heat capacity per mass, C_p / ρ, at `T`, with this function as their curve.
    """
    return ThermalConstants(
        conductivity_coefficient() * T**3,
        heat_capacity(T) / DENSITY,
        name=f"Hauer 2019, Eqs. E2-E3 at {T:g} K",
        source="Debye heat capacity and Casimir conductivity, Λ = 1.12 √(w₃ d) = 218 nm, c_s = 5718 m/s",
        temperature=T,
        curve=thermal_constants,
    )


def effective_length(tau: float) -> float:
    """The effective length l_eff = π √(c_s Λ τ / 3) of Eq. E6.

    The length of the uniform beam (clamped at one end) whose Zener time τ = l² C_p / (π² k) is `tau`.

    Parameters
    ----------
    tau : float
        The time τ, in s.

    Returns
    -------
    float
        The length l_eff, in m.
    """
    return np.pi * np.sqrt(SILICON_PHONON_SPEED * MEAN_FREE_PATH * 1e-6 * tau / 3)


def material(thermal: ThermalConstants | None = None) -> Isotropic:
    """Silicon as the paper's thermal model sees it (the mechanics only marks it as a solid to clamp).

    Parameters
    ----------
    thermal : ThermalConstants, optional
        Its thermal constants. Default: ``thermal_constants()``, those of Eqs. E2 and E3 at the bath temperature.

    Returns
    -------
    Isotropic
        Isotropic silicon with these thermal constants.
    """
    source = (
        "not Hauer 2019's (only the heat is compared): silicon's n at 1.55 µm, E along [110], a common ν, ρ at "
        "25 °C (Hall 1967)"
    )
    return Isotropic(
        "Si (Hauer 2019)", n=3.48, E=169e9, nu=0.28, rho=DENSITY, source=source, thermal=thermal or thermal_constants()
    )


def structure_mesh(size: float) -> Mesh:
    """The quarter y > 0, z > 0 of the claw: an OCC mesh.

    Its faces are named ``sym_y``, ``sym_z``, "outer" (the anchor) and "free" (the inner face of the arc, where the
    heat goes in, is picked out by `heated_face`).

    Parameters
    ----------
    size : float
        The largest element size, in µm.

    Returns
    -------
    ngsolve.Mesh
        The mesh, not curved yet.
    """
    from netgen.occ import Axis, Box, Cylinder, OCCGeometry, Pnt, Z
    from ngsolve import Mesh

    from ..geom import primitives as P

    half = THICKNESS / 2
    outer_r, inner_r = R_C + W3 / 2, R_C - W3 / 2
    ring = Cylinder(Pnt(0, 0, 0), Z, outer_r, half) - Cylinder(Pnt(0, 0, -1), Z, inner_r, half + 2)
    # the sector |φ| < θ/2 of the upper half: a wedge cut by a box rotated to φ = θ/2
    far = 3 * R_C
    sector = Box(Pnt(0, 0, -1), Pnt(far, far, half + 1)) - Box(Pnt(0, 0, -1), Pnt(far, far, half + 1)).Rotate(
        Axis(Pnt(0, 0, 0), Z), np.degrees(THETA / 2)
    )
    arc = ring * sector
    stem_start = outer_r - 0.02
    stem_end = outer_r + L2
    stem = Box(Pnt(stem_start, 0, 0), Pnt(stem_end + 0.02, W2 / 2, half))
    pad = Cylinder(Pnt(stem_end + R_D, 0, 0), Z, R_D, half)
    anchor = stem_end + 2 * R_D + L1
    beam = Box(Pnt(stem_end + 2 * R_D - 0.02, 0, 0), Pnt(anchor, W1 / 2, half))
    quarter = (arc + stem + pad + beam) * Box(Pnt(-1, 0, 0), Pnt(anchor, far, half))
    quarter = quarter.mat("si")
    P.name_outside_faces(quarter, mirrors=("y", "z"), outer={"x": anchor}, free="free")
    mesh = Mesh(OCCGeometry(quarter).GenerateMesh(maxh=size))
    return mesh


def heated_face() -> CoefficientFunction:
    """The density of the heat load: 1 on the inner face of the arc, 0 on the other "free" faces.

    The inner face is the one at the inner radius, its outward normal towards the centre of curvature.

    Returns
    -------
    ngsolve.CoefficientFunction
        The density, for the "free" faces of a ``HeatSource``.
    """
    from ngsolve import IfPos, specialcf, sqrt, x, y

    radius = sqrt(x * x + y * y)
    normal = specialcf.normal(3)
    inward = -(normal[0] * x + normal[1] * y) / radius  # n · (-r̂)
    return IfPos(R_C - W3 / 2 + 0.01 - radius, 1.0, 0.0) * IfPos(inward - 0.9, 1.0, 0.0)


def model(level: str = "smoke", thermal: ThermalConstants | None = None) -> Model:
    """The claw as a Model: the mesh of its quarter (`structure_mesh`), curved, with the mirror planes y and z.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        The element size and the order of the curved elements: 0.06 µm and 2 at ``"smoke"``, 0.03 µm and 3 at
        ``"full"``.
    thermal : ThermalConstants, optional
        The thermal constants of the silicon, as for `material`.

    Returns
    -------
    Model
        The model, of the one region "si".
    """
    from ..model import Model

    settings = LEVELS[level]
    mesh = structure_mesh(settings["size"])
    mesh.Curve(settings["order"])
    return Model.from_mesh(mesh, {"si": material(thermal)}, mirrors=("y", "z"), name="Hauer 2019 claw")


def probe_points() -> list[tuple[float, float, float]]:
    """The points along the arc's centre line (mid-thickness) where the temperature is read.

    Of the seven equally spaced points, the four with φ ≥ 0, which the quarter holds, the middle one first; their
    images at -φ have the same temperature.

    Returns
    -------
    list of tuple of float
        The four points (x, y, z), in µm.
    """
    angles = THETA / 2 * np.arange(4) / 3
    angles[-1] *= 0.98  # just inside the tip
    return [(R_C * np.cos(a), R_C * np.sin(a), THICKNESS / 4) for a in angles]


def run(level: str = "smoke", quiet: bool = True) -> BenchmarkReport:
    """T_f along the arc and τ, against the paper and against the Kirchhoff transform.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        Element size, element order and the number of thermal modes: 0.06 µm, 2 and 30 at ``"smoke"``; 0.03 µm, 3 and
        60 at ``"full"``. Also the tolerances.
    quiet : bool, default True
        No progress lines.

    Returns
    -------
    BenchmarkReport
        The coolest and the hottest T_f and the mean τ against the paper, and T_f by Newton against Kirchhoff's
        transform; the results under "heating", "modes" and "model".
    """
    from ..physics import thermal
    from ..physics.thermal import HeatSource

    settings, ref = LEVELS[level], references("hauer2019_claw")
    tol = ref[level]
    claw = model(level)
    source = HeatSource(claw, surface={"free": heated_face()}, label="uniform on the inner face of the arc")
    heating = thermal.heat(claw, source, POWER, order=settings["order"], quiet=quiet)
    points = probe_points()
    final = np.array([BATH + heating.at(p) for p in points])

    # the same problem, linear in U = ∫ k dT: k = 1 W/(m K), ρ c_p = 1/D
    linear_material = ThermalConstants(1.0, 1.0 / (diffusivity() * DENSITY), name="Kirchhoff U")
    linear_model = model(level, thermal=linear_material)
    linear_source = HeatSource(linear_model, surface={"free": heated_face()}, label="the same")
    response = thermal.respond(linear_model, linear_source, 0.0, order=settings["order"], quiet=quiet)
    a = conductivity_coefficient()
    u_final = np.array([POWER * response.at(p).real for p in points])
    kirchhoff = (BATH**4 + 4 * u_final / a) ** 0.25

    # the step response from the thermal modes of the linear problem
    modes = thermal.modes(
        linear_model, n_modes=settings["n_modes"], source=linear_source, order=settings["order"], quiet=quiet
    )
    times = np.geomspace(1e-12, 1e-6, 4000)
    taus = []
    for p in points:
        u_t = POWER * modes.step_response(p, times)
        t_t = (BATH**4 + 4 * u_t / a) ** 0.25
        target = BATH + (t_t[-1] - BATH) * (1 - np.exp(-1))
        taus.append(np.interp(target, t_t, times))
    taus = np.array(taus)

    report = BenchmarkReport("hauer2019_claw", level)
    t_tol, low, high = tol["temperature_rel_tol"], ref["final_temperature_low_K"], ref["final_temperature_high_K"]
    newton_over_kirchhoff = 1 + np.abs(final / kirchhoff - 1).max()
    report.comparisons += [
        Comparison("T_f, coolest of the 7 points (K)", final.min(), low, t_tol, "App. E"),
        Comparison("T_f, hottest of the 7 points (K)", final.max(), high, t_tol, "App. E"),
        Comparison(
            "τ to 1 - 1/e (ns), mean of the points",
            taus.mean() * 1e9,
            ref["tau_ns"],
            tol["tau_rel_tol"],
            "App. E, Fig. 16",
        ),
        Comparison(
            "T_f by Newton / by Kirchhoff, worst point",
            newton_over_kirchhoff,
            1.0,
            tol["kirchhoff_rel_tol"],
            "internal",
        ),
    ]
    report.notes = {
        "T_f along the arc (K), middle to tip": ", ".join(f"{t:.2f}" for t in final),
        "τ at each point (ns)": ", ".join(f"{t * 1e9:.2f}" for t in taus),
        "Newton steps": heating.iterations,
        "thermal unknowns": heating.info["unknowns"],
        "slowest thermal mode τ_1 (ns)": f"{modes.taus[0] * 1e9:.3f}",
        "effective length π √(c_s Λ τ / 3) (Eq. E6; paper 6.24 µm of l_tot 7.06)": (
            f"{effective_length(taus.mean()) * 1e6:.2f} µm"
        ),
    }
    report.results = {"heating": heating, "modes": modes, "model": claw}
    return report


def run_transient(level: str = "smoke", tolerance: float = 1e-4, quiet: bool = True) -> BenchmarkReport:
    """The claw switched on, stepped in time along its curves (``thermal.transient``).

    With k and C_p both ∝ T³, the problem in U = ∫ k dT is linear: its reduced model (``thermal.reduce``) gives T(t)
    at every point without stepping, the exact answer for this mesh up to the different discretization of T and U.
    The stepped T(t) at three points along the arc is compared with it at 13 times from 0.1 to 100 ns, and the time
    to 1 - 1/e of the final rise (from the same transform at 1 µs) with the paper's τ.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        Element size and order, as for `run`, and the tolerances.
    tolerance : float, default 1e-4
        ``thermal.transient``'s error per step.
    quiet : bool, default True
        No progress lines.

    Returns
    -------
    BenchmarkReport
        T(t) stepped against the transform, the worst point and time; τ from the stepped curve against the paper.
    """
    from ..physics import thermal
    from ..physics.thermal import HeatSource

    settings, ref = LEVELS[level], references("hauer2019_claw")
    tol = ref[level]
    claw = model(level)
    source = HeatSource(claw, surface={"free": heated_face()}, label="uniform on the inner face of the arc")
    times = np.geomspace(1e-10, 1e-7, 13)
    stepped = thermal.transient(
        claw, source, thermal.pulses.Step(POWER), times, order=settings["order"], tolerance=tolerance, quiet=quiet
    )
    linear_material = ThermalConstants(1.0, 1.0 / (diffusivity() * DENSITY), name="Kirchhoff U")
    linear_model = model(level, thermal=linear_material)
    linear_source = HeatSource(linear_model, surface={"free": heated_face()}, label="the same")
    reduced = thermal.reduce(linear_model, linear_source, times=(times[0], 1e-6), order=settings["order"], quiet=quiet)
    a = conductivity_coefficient()
    points = probe_points()
    worst, taus = 0.0, []
    fine = np.geomspace(1e-10, 1e-7, 400)
    for p in (points[0], points[len(points) // 2], points[-1]):
        u = POWER * reduced.at(p, thermal.pulses.Step(1.0), np.append(times, 1e-6))
        kirchhoff = (BATH**4 + 4 * u / a) ** 0.25
        worst = max(worst, float(np.abs((BATH + stepped.at(p)) / kirchhoff[:-1] - 1).max()))
        curve = BATH + np.interp(np.log(fine), np.log(times), stepped.at(p))
        target = BATH + (kirchhoff[-1] - BATH) * (1 - np.exp(-1))
        taus.append(np.interp(target, curve, fine))
    report = BenchmarkReport("hauer2019_transient", level)
    report.comparisons += [
        Comparison(
            "T stepped / T by Kirchhoff - 1, worst of 3 points × 13 times",
            worst,
            0.0,
            tol["stepped_kirchhoff_tol"],
            "internal (U = ∫ k dT is linear)",
        ),
        Comparison(
            "τ to 1 - 1/e (ns), stepped, mean of 3 points",
            float(np.mean(taus)) * 1e9,
            ref["tau_ns"],
            tol["tau_rel_tol"],
            "App. E, Fig. 16",
        ),
    ]
    info = stepped.info
    report.notes = {
        "stepping": f"{info['steps']} steps ({info['rejected']} rejected), {info['newton']} Newton steps, "
        f"{info['factorizations']} factorizations, {info['seconds']:.0f} s",
        "τ at the 3 points (ns), from the stepped curve on a log grid": ", ".join(f"{t * 1e9:.2f}" for t in taus),
        "thermal unknowns": info["unknowns"],
    }
    report.results = {"stepped": stepped, "reduced": reduced, "model": claw}
    return report
