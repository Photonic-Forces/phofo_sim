r"""Benchmark: a plate that radiates from its faces, against exact solutions.

A square plate (side L, thickness h, an eighth of it meshed) whose faces z = ±h/2 radiate, εσ[(T₀ + ΔT)⁴ - T₀⁴], to
surroundings at T₀ = 300 K. Three cases (``run_radiating``; the report is "heat_in_time_radiating" and its tolerances
are those of "heat_in_time" in references.toml):

* held at T₀ on its edges: the slowest thermal mode (``thermal.modes``, h_rad = 4εσT₀³) is
  cos(πx/L) cos(πy/L) cos(βz), with β tan(βh/2) = h_rad/k (`radiating_beta`), so 1/τ = κ (2π²/L² + β²), exact for
  the linear h_rad; Piller et al. 2020 (Eq. 4) give its thin limit, β² → 2h_rad/(kh). The conductivity is chosen so
  that radiation and conduction share the rate equally.
* insulated edges, heated uniformly (q, W/m³) to a steady state (``thermal.heat``, the full T⁴): T depends on z
  only, each face lets out qh/2, so εσ[(T₀ + ΔT_s)⁴ - T₀⁴] = qh/2 at the face and ΔT = ΔT_s + q(h²/4 - z²)/2k
  inside. Heated by 300 K, where the linearized h_rad would give 1,125 K. Compared twice: the rise in the middle
  plane, and the profile, ΔT(0) - ΔT(h/2) = qh²/8k: 3.4e-5 K of the 300 K, which the rise alone does not show
  unless it is right to 1e-7.
* the same switched on (``thermal.transient``) and well conducting (Biot number h_rad h/k ~ 1e-7), against the
  lumped ρc_p h dT/dt = qh - 2εσ[(T₀ + T)⁴ - T₀⁴] integrated by scipy.

The held plate and the steady state are also solved on a mesh of prisms, one layer through the half thickness
(``mesh.film.extrude_film``), as the strings of ``kanellopulos2025`` (which shares `radiating_beta`) are meshed.

Units: the lengths these functions take (a side, a thickness, a height z) are in µm, as the meshes; conductivities
in W/(m K), heatings in W/m³, times in s. Material: made up for the test (ρ = 3000 kg/m³, c_p = 700 J/(kg K), ε = 1;
k chosen as above for the held plate, 100 W/(m K) for the heated piece).
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np
from scipy import integrate, optimize
from scipy.constants import Stefan_Boltzmann

from . import BenchmarkReport, Comparison, references, shared
from .spheres import thermal_material

if TYPE_CHECKING:
    from numpy.typing import ArrayLike, NDArray

    from ..materials import Isotropic
    from ..model import Model

LEVELS = {
    "smoke": dict(order=3, plate_size=1.0),
    "full": dict(order=4, plate_size=0.5),
}
"""The element order, and the element size in µm."""

PLATE_SIDE, PLATE_THICKNESS, PLATE_PIECE = 20.0, 2.0, 4.0  # µm: the held plate's side and thickness; the heated piece
PLATE_BATH, PLATE_EMISSIVITY, PLATE_RHO, PLATE_CP = 300.0, 1.0, 3000.0, 700.0  # K, -, kg/m³, J/(kg K)
PLATE_CONDUCTING = 100.0  # W/(m K): the heated piece, lumped
PLATE_RISE = 300.0  # K, the steady rise of the heated piece's faces


def radiating_beta(thickness: float, conductivity: float, h_rad: float) -> float:
    """The β of the profile cos(βz) through a plate whose two faces lose h_rad (T - T₀): β tan(βh/2) = h_rad/k.

    Parameters
    ----------
    thickness : float
        The thickness h, in m.
    conductivity : float
        The conductivity k, in W/(m K).
    h_rad : float
        The loss of each face, in W/(m² K): for radiation 4εσT₀³ (``thermal.radiative_coefficient``).

    Returns
    -------
    float
        The first root β, in 1/m (below π/h).
    """
    h = thickness
    return optimize.brentq(lambda b: b * np.tan(b * h / 2) - h_rad / conductivity, 0.0, np.pi / h * (1 - 1e-12))


def _h_rad() -> float:
    """The linearized radiative loss of the plate's faces at the bath, h_rad = 4εσT₀³, in W/(m² K)."""
    from ..physics.thermal.forms import radiative_coefficient

    return radiative_coefficient(PLATE_EMISSIVITY, PLATE_BATH)


def plate_material(conductivity: float) -> Isotropic:
    """The made-up material of the plate, its bath temperature PLATE_BATH.

    Parameters
    ----------
    conductivity : float
        The conductivity k, in W/(m K).

    Returns
    -------
    Isotropic
        A thermal-only material (no mechanics), ρ = PLATE_RHO, c_p = PLATE_CP.
    """
    return thermal_material(
        "plate",
        conductivity,
        PLATE_CP,
        PLATE_RHO,
        temperature=PLATE_BATH,
        label="radiating plate",
        source="made up for the radiating plate",
    )


def balanced_conductivity() -> float:
    """The conductivity at which the held plate loses its slowest mode as fast by radiation as by conduction.

    Returns
    -------
    float
        The conductivity k = h_rad L² / (π² h), in W/(m K): then 2π²κ/L² = 2h_rad/(ρc_p h).
    """
    return _h_rad() * (PLATE_SIDE * 1e-6) ** 2 / (np.pi**2 * PLATE_THICKNESS * 1e-6)


def plate_tau(conductivity: float, thickness: float = PLATE_THICKNESS, thin: bool = False) -> float:
    """The exact τ of the slowest mode of the held plate with radiating faces (linear h_rad).

    Parameters
    ----------
    conductivity : float
        The conductivity k, in W/(m K).
    thickness : float, default PLATE_THICKNESS
        The thickness h, in µm.
    thin : bool, default False
        Piller's thin limit, β² = 2h_rad/(kh), instead of β tan(βh/2) = h_rad/k.

    Returns
    -------
    float
        The time τ, in s.
    """
    h, side, h_rad = thickness * 1e-6, PLATE_SIDE * 1e-6, _h_rad()
    if thin:
        beta2 = 2 * h_rad / (conductivity * h)
    else:
        beta2 = radiating_beta(h, conductivity, h_rad) ** 2
    return PLATE_RHO * PLATE_CP / (conductivity * (2 * np.pi**2 / side**2 + beta2))


def plate_steady(z: float, rise: float = PLATE_RISE) -> tuple[float, float]:
    """The exact steady rise of the uniformly heated, insulated piece of plate, and its heating q.

    Parameters
    ----------
    z : float
        The height from the middle of the plate, in µm.
    rise : float, default PLATE_RISE
        The rise of the faces, in K: sets q.

    Returns
    -------
    rise : float
        ΔT at z, in K.
    q : float
        The heating, in W/m³: 2εσ[(T₀ + ΔT_s)⁴ - T₀⁴]/h.
    """
    h, T0 = PLATE_THICKNESS * 1e-6, PLATE_BATH
    q = 2 * PLATE_EMISSIVITY * Stefan_Boltzmann * ((T0 + rise) ** 4 - T0**4) / h
    return rise + q / (2 * PLATE_CONDUCTING) * (h**2 / 4 - (z * 1e-6) ** 2), q


def plate_profile(low: float, high: float, rise: float = PLATE_RISE) -> float:
    """The exact difference ΔT(low) - ΔT(high) of the steady rise of the heated piece between two heights.

    Parameters
    ----------
    low, high : float
        The two heights from the middle of the plate, in µm.
    rise : float, default PLATE_RISE
        The rise of the faces, in K: sets q (`plate_steady`).

    Returns
    -------
    float
        The difference q (high² - low²)/2k, in K: qh²/8k from the middle to a face.
    """
    _, q = plate_steady(0.0, rise)
    return q / (2 * PLATE_CONDUCTING) * ((high * 1e-6) ** 2 - (low * 1e-6) ** 2)


def plate_lumped(times: ArrayLike, q: float) -> NDArray:
    """The lumped rise of the piece of plate switched on at t = 0: ρc_p h dT/dt = qh - 2εσ[(T₀ + T)⁴ - T₀⁴].

    Parameters
    ----------
    times : array_like of float
        The times, in s.
    q : float
        The heating, in W/m³.

    Returns
    -------
    ndarray of float
        T in K at each time.
    """
    h, T0, rho_c = PLATE_THICKNESS * 1e-6, PLATE_BATH, PLATE_RHO * PLATE_CP
    sigma = PLATE_EMISSIVITY * Stefan_Boltzmann

    def rate(t, T):
        return (q * h - 2 * sigma * ((T0 + T) ** 4 - T0**4)) / (rho_c * h)

    times = np.asarray(times, dtype=float)
    solution = integrate.solve_ivp(rate, (0, times.max()), [0.0], t_eval=times, rtol=1e-12, atol=1e-12, method="LSODA")
    return solution.y[0]


def build_plate(side: float, size: float, order: int, conductivity: float, prisms: bool = False) -> Model:
    """An eighth of a square plate PLATE_THICKNESS thick: the mirrors x, y and z = 0.

    Region "plate"; faces "free" (z = h/2, the radiating face), "outer" (x, y = side/2), ``sym_x``, ``sym_y``,
    ``sym_z``.

    Parameters
    ----------
    side : float
        The full side of the plate, in µm.
    size : float
        The element size, in µm.
    order : int
        The order of the curved elements.
    conductivity : float
        The conductivity k, in W/(m K) (``plate_material``).
    prisms : bool, default False
        Mesh the plate as a film: its square in triangles, extruded into one layer of prisms (``mesh.film``).

    Returns
    -------
    Model
        The model, with its three mirror planes.
    """
    from netgen.occ import OCCGeometry, WorkPlane, X, Y
    from ngsolve import Mesh

    from ..geom import primitives as P
    from ..mesh.film import extrude_film
    from ..mesh.meshing import preset
    from ..model import Model

    material = {"plate": plate_material(conductivity)}
    if prisms:
        square = WorkPlane().Rectangle(side / 2, side / 2).Face()
        square.name = "plate"
        square.edges.Min(X).name, square.edges.Min(Y).name = "sym_x", "sym_y"
        square.edges.Max(X).name = square.edges.Max(Y).name = "outer"
        mesh = extrude_film(square, PLATE_THICKNESS, size)
        mesh.Curve(order)
        return Model.from_mesh(
            mesh, material, mirrors=("x", "y", "z"), name="plate (prisms)", settings=preset("medium", order=order)
        )
    shape = P.box((0, 0, 0), (side / 2, side / 2, PLATE_THICKNESS / 2)).mat("plate")
    P.name_outside_faces(shape, mirrors=("x", "y", "z"), outer={"x": side / 2, "y": side / 2}, free="free")
    mesh = Mesh(OCCGeometry(shape).GenerateMesh(maxh=size))
    mesh.Curve(order)
    return Model.from_mesh(
        mesh, material, mirrors=("x", "y", "z"), name="plate", settings=preset("medium", order=order)
    )


def run_radiating(level: str = "smoke", backend: str = "auto") -> BenchmarkReport:
    """A plate radiating from its faces, held at its edges (its slowest mode), and insulated (heated, switched on).

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        Mesh, order and tolerances (LEVELS; "heat_in_time" in references.toml).
    backend : str, default "auto"
        The direct solver.

    Returns
    -------
    BenchmarkReport
        On tetrahedra and on prisms: the τ of the slowest mode against the exact separable one, the steady rise in
        the middle plane against the exact one, and its drop from there to the face against qh²/8k. Then the
        switched-on rise (tetrahedra) at five times against the lumped equation. The results by mesh:
        ``{"tetrahedra": {"modes", "heating"}, "prisms": {"modes", "heating"}, "stepped"}``.
    """
    from ..physics import thermal

    settings, tolerances = LEVELS[level], references("heat_in_time")[level]
    report = BenchmarkReport("heat_in_time_radiating", level)
    radiating = {"free": PLATE_EMISSIVITY}

    k, tol = balanced_conductivity(), tolerances["radiating_rel_tol"]
    exact, thin = plate_tau(k), plate_tau(k, thin=True)
    _, q = plate_steady(0.0)
    power = q * PLATE_PIECE**2 * PLATE_THICKNESS * 1e-18
    corner = PLATE_PIECE / 8
    in_middle, at_face = (corner, corner, 1e-6), (corner, corner, PLATE_THICKNESS / 2 - 1e-6)  # just inside the mesh
    unknowns, results = {}, {}
    stiff = shared.StiffSolves(f"the heated piece (k = {PLATE_CONDUCTING:g} W/(m K))")
    for prisms, elements in ((False, "tetrahedra"), (True, "prisms")):
        held = build_plate(PLATE_SIDE, settings["plate_size"], settings["order"], k, prisms=prisms)
        modes = thermal.modes(held, 2, fixed=["outer"], radiating=radiating, quiet=True, backend=backend)
        report.comparisons.append(
            Comparison(f"τ of the slowest mode, held plate, {elements} (s)", modes.taus[0], exact, tol, "β")
        )
        piece = build_plate(PLATE_PIECE, settings["plate_size"], settings["order"], PLATE_CONDUCTING, prisms=prisms)
        source = thermal.uniform(piece, ["plate"])
        with stiff:
            heating = thermal.heat(piece, source, power, fixed=[], radiating=radiating, quiet=True, backend=backend)
        middle_rise, face_rise = heating.at(in_middle), heating.at(at_face)
        report.comparisons.append(
            Comparison(f"steady ΔT at z = 0.0 µm, {elements} (K)", middle_rise, plate_steady(0.0)[0], tol, "quartic")
        )
        report.comparisons.append(
            Comparison(
                f"steady ΔT(0) - ΔT(h/2), {elements} (K)",
                middle_rise - face_rise,
                plate_profile(in_middle[2], at_face[2]),
                tolerances["radiating_profile_tol"],
                "q h²/8k",
            )
        )
        unknowns[elements] = f"{modes.info['unknowns']} (held), {len(heating.problem.free)} (piece)"
        results[elements] = {"modes": modes, "heating": heating}
        if not prisms:
            switched = piece, source, heating
    piece, source, heating = switched  # the tetrahedra's, switched on below

    times = np.array([0.02, 0.1, 0.3, 1.0, 3.0])
    stepped = thermal.transient(
        piece,
        source,
        thermal.pulses.Step(power),
        times,
        fixed=[],
        radiating=radiating,
        tolerance=tolerances["stepper_tolerance"],
        quiet=True,
        backend=backend,
    )
    rises = stepped.at((corner, corner, PLATE_THICKNESS / 4))
    for t, ours, lumped in zip(times, rises, plate_lumped(times, q)):
        report.comparisons.append(
            Comparison(
                f"switched on, stepped at t = {t:.3g} s (K)",
                float(ours),
                float(lumped),
                tolerances["radiating_stepped_tol"],
                "lumped",
            )
        )
    report.notes = {
        **stiff.note(),
        "held plate": f"k {k:.4g} W/(m K), Biot number {_h_rad() * PLATE_THICKNESS * 1e-6 / k:.3g}, "
        f"Piller's thin limit τ {thin:.6g} s ({thin / exact - 1:+.2%})",
        "linear h_rad would heat the piece by": f"{q * PLATE_THICKNESS * 1e-6 / 2 / _h_rad():.4g} K",
        "Newton steps (heat, tetrahedra)": heating.iterations,
        "stepped": f"{stepped.info['steps']} steps ({stepped.info['rejected']} rejected), "
        f"{stepped.info['newton']} Newton steps",
        "unknowns": "; ".join(f"{elements} {value}" for elements, value in unknowns.items()),
    }
    report.results = {**results, "stepped": stepped}
    return report
