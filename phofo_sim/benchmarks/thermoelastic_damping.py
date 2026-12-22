r"""Benchmark: thermoelastic damping of a clamped-clamped beam, against Lifshitz & Roukes.

A bending mode strains the beam: compression heats and tension cools, the heat flows across the thickness, and the
temperature lags the strain. The thermal stress then does work on the mode: a loss. This is the photothermal chain
run backwards (strain heats, heat pushes), with the same thermal response and the same overlap integral, and it has
an exact complex answer for a thin beam::

    Q⁻¹ = Δ_E [6/ξ² - 6/ξ³ (sinh ξ + sin ξ)/(cosh ξ + cos ξ)],   ξ = h √(Ω ρ c_p / (2k)),   Δ_E = E α² T₀ / (ρ c_p)

(Lifshitz & Roukes, PRB 61, 5600 (2000), eq. 11), with Zener's single-mode form Δ_E Ωτ / (1 + Ω²τ²), τ = ρ c_p h²
/ (π² k), beside it.

How it is computed: the mode ``U = x u / max|u|`` heats with q = iΩ T₀ β tr S(U), β = α (3λ + 2μ) (the e^{-iΩt}
form of ρc_p ∂T/∂t - k ΔT = -T₀ β ∂tr S/∂t). thermal.respond gives T per metre of x; the force of that T on the
mode, optomechanics.thermal_force, is a complex stiffness K_th; then Q⁻¹ = Im K_th / (m Ω²). The temperature of a
bending mode is odd about the beam's mid-plane, so T = 0 there (fixed= "sym_z").

The material is isotropic silicon with its conductivity lowered 100 times (1.48 W/(m K)): that puts Ωτ = 1 at a
beam of 26 µm, slender enough for the thin-beam theory, instead of 0.66 µm. Three lengths give Ωτ ≈ 3, 1 and 0.3.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from ..materials import Isotropic, ThermalConstants
from . import BenchmarkReport, Comparison, references

if TYPE_CHECKING:
    from ..model import Model
    from ..results import Mode

E, NU, RHO = 130e9, 0.25, 2329.0
THERMAL = ThermalConstants(1.48, 712.0, 2.6e-6, name="slow silicon", source="Si at 295 K with k / 100 (benchmark)")
T0 = 295.0
THICKNESS, WIDTH = 0.5, 0.4  # µm; bending across the thickness (z)
LEVELS = {
    "smoke": dict(order=3, element_size=0.25, lengths=(15.0, 26.0, 45.0)),
    "full": dict(order=3, element_size=0.15, lengths=(15.0, 26.0, 45.0)),
}
BENDING = {"x": "symmetric", "y": "symmetric", "z": "antisymmetric"}


def material() -> Isotropic:
    """Isotropic silicon with its conductivity lowered 100 times (module docstring).

    Returns
    -------
    Isotropic
        The material of the beam, with the thermal constants THERMAL.
    """
    return Isotropic(
        "slow isotropic Si",
        n=3.48,
        E=E,
        nu=NU,
        rho=RHO,
        source="a test material: silicon-like E (along [100]), ν and ρ, rounded",
        thermal=THERMAL,
    )


def build_model(length: float, element_size: float, order: int) -> Model:
    """The octant of a beam of this length, clamped ("outer") at x = L/2, "free" on its other outer faces.

    Parameters
    ----------
    length : float
        The length L of the full beam, in µm.
    element_size : float
        The largest element size, in µm.
    order : int
        The order of the curved elements.

    Returns
    -------
    Model
        The model, with its three mirror planes.
    """
    from netgen.occ import OCCGeometry
    from ngsolve import Mesh

    from ..geom import primitives as P
    from ..model import Model

    shape = P.box((0, 0, 0), (length / 2, WIDTH / 2, THICKNESS / 2)).mat("beam")
    P.name_outside_faces(shape, mirrors=("x", "y", "z"), outer={"x": length / 2}, free="free")
    mesh = Mesh(OCCGeometry(shape).GenerateMesh(maxh=element_size))
    mesh.Curve(order)
    return Model.from_mesh(mesh, {"beam": material()}, mirrors=("x", "y", "z"), name=f"beam {length} µm")


def lifshitz_roukes(omega: float) -> float:
    """Q⁻¹ of the thin beam at Ω (rad/s).

    Parameters
    ----------
    omega : float
        The angular frequency Ω of the bending mode, in rad/s.

    Returns
    -------
    float
        The exact Q⁻¹ of the module docstring.
    """
    xi = THICKNESS * 1e-6 * np.sqrt(omega * RHO * THERMAL.heat_capacity / (2 * THERMAL.conductivity))
    delta = E * THERMAL.expansion**2 * T0 / (RHO * THERMAL.heat_capacity)
    return delta * (6 / xi**2 - 6 / xi**3 * (np.sinh(xi) + np.sin(xi)) / (np.cosh(xi) + np.cos(xi)))


def zener(omega: float) -> tuple[float, float]:
    """Zener's single-mode form of Q⁻¹ at Ω: Δ_E Ωτ / (1 + Ω²τ²), with τ = ρ c_p h² / (π² k).

    Parameters
    ----------
    omega : float
        The angular frequency Ω of the bending mode, in rad/s.

    Returns
    -------
    q_inverse : float
        Zener's Q⁻¹.
    omega_tau : float
        The product Ωτ.
    """
    tau = RHO * THERMAL.heat_capacity * (THICKNESS * 1e-6) ** 2 / (np.pi**2 * THERMAL.conductivity)
    delta = E * THERMAL.expansion**2 * T0 / (RHO * THERMAL.heat_capacity)
    return delta * omega * tau / (1 + (omega * tau) ** 2), omega * tau


def damping(model: Model, mode: Mode, order: int) -> tuple[float, float, int]:
    """Q⁻¹ of a mechanical mode from its own thermoelastic heating (module docstring).

    Parameters
    ----------
    model : Model
        The beam (`build_model`).
    mode : Mode
        A bending mode of it, antisymmetric about the mid-plane z = 0.
    order : int
        The element order of the thermal solve.

    Returns
    -------
    q_inverse : float
        The damping Q⁻¹ = Im K_th / (m Ω²).
    omega : float
        The angular frequency Ω of the mode, in rad/s.
    unknowns : int
        The number of unknowns of the thermal solve.
    """
    from ..physics import thermal
    from ..physics.mechanics.forms import voigt_strain
    from ..physics.optomechanics.g0 import effective_mass, largest_displacement
    from ..physics.optomechanics.photothermal import thermal_force

    largest = largest_displacement(model.mesh, mode.field)
    omega = 2 * np.pi * mode.frequency.real
    lam = E * NU / ((1 + NU) * (1 - 2 * NU))
    beta = THERMAL.expansion * (3 * lam + 2 * E / (2 * (1 + NU)))
    strain = voigt_strain(tuple(mode.field.components))
    trace = strain[0] + strain[1] + strain[2]
    heating = 1j * omega * T0 * beta * trace * 1e6 / largest  # W/m³ per metre of x
    source = thermal.HeatSource(model, volume={"beam": heating}, label="thermoelastic heating", normalize=False)
    response = thermal.respond(model, source, omegas=[omega], order=order, fixed=["outer", "sym_z"], quiet=True)
    stiffness, _ = thermal_force(model, response.temperature(0), mode, odd_planes=("z",))  # N/m
    mass, _ = effective_mass(model, mode, order=2 * order)
    return stiffness.imag / (mass * omega**2), omega, response.info["unknowns"]


def run(level: str = "smoke", backend: str = "auto") -> BenchmarkReport:
    """Q⁻¹ of the fundamental bending mode of three beams against Lifshitz-Roukes.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        The element size: 0.25 µm at ``"smoke"``, 0.15 µm at ``"full"``; order 3 and beams of 15, 26 and 45 µm at
        both. Also the tolerance.
    backend : str, default "auto"
        Not used.

    Returns
    -------
    BenchmarkReport
        Q⁻¹ of each beam against the exact one, with the frequency, Zener's value and the thermal unknowns as notes.
    """
    from ..physics import mechanics

    settings = LEVELS[level]
    tolerance = references("thermoelastic_damping")[level]["q_inverse_rel_tol"]
    report = BenchmarkReport("thermoelastic_damping", level)
    for length in settings["lengths"]:
        model = build_model(length, settings["element_size"], settings["order"])
        guess = 22.37 / (2 * np.pi) * THICKNESS * 1e-6 / (np.sqrt(12) * (length * 1e-6) ** 2) * np.sqrt(E / RHO)
        modes = mechanics.solve(
            model, near=0.8 * guess, n_modes=2, symmetry=BENDING, order=settings["order"], q_min=0, quiet=True
        )
        q_inverse, omega, unknowns = damping(model, modes[0], settings["order"])
        exact = lifshitz_roukes(omega)
        zener_value, omega_tau = zener(omega)
        report.comparisons.append(
            Comparison(f"L = {length:g} µm (Ωτ = {omega_tau:.2f}): Q⁻¹", q_inverse, exact, tolerance, "Lifshitz-Roukes")
        )
        report.notes[f"L = {length:g} µm"] = (
            f"f = {omega / 2 / np.pi / 1e6:.3f} MHz (Euler {guess / 1e6:.3f}), Zener {zener_value:.4g}, "
            f"{unknowns:,} thermal unknowns"
        )
    report.notes["Δ_E"] = f"{E * THERMAL.expansion**2 * T0 / (RHO * THERMAL.heat_capacity):.4g}"
    return report
