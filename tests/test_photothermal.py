"""The photothermal force (physics/optomechanics/photothermal.py) against exact identities and closed forms.

* The static thermal displacement of a heated bar, projected on each mechanical mode n,
  is F_n / (m_n Ω_n²), with F_n the photothermal force ∫ S(u_n*) : C : α T dV. This holds exactly in the discrete
  problem, so it checks the overlap with its surface term, the units, the normalization to the largest
  displacement and the effective mass. The volume force alone, -∫ u*·div(C : αT I), does not reproduce it (Primo
  2021, Fig. 1c, on their disk).
* The sum over thermal modes of their forces converges to the direct force at Ω.
* backaction(): radiation pressure alone is the textbook δΓ = n g0² κ [...] and cools on the red side; with a
  single thermal time, f_pt = f0 / (1 - iΩτ), the photothermal damping in the unresolved-sideband limit is
  -2Δ/(Δ² + κ²/4) G_x n f0 τ / (m (1 + Ω²τ²)) (Metzger & Karrai 2004; Favero & Karrai 2009), G_x = -dω_c/dx.
  Its sign against a derivation from the photon number n(Δ) alone, which needs no convention for G.
* dressing(): at Ω = 0, 1 + D is the slope by which thermo_optic.steady_states calls a state stable; and a laser
  whose detuning is modulated at Ω around a heated state moves the cavity by D / (1 + D) of it in thermo_optic.scan,
  integrated in time (Carmon 2004's cavity at its triplet).
"""

import numpy as np
import pytest
from ngsolve import Conj

from phofo_sim import mechanics, thermal
from phofo_sim.benchmarks import heated_bar
from phofo_sim.physics.optomechanics import backaction, dressing, thermal_force, thermal_mode_forces
from phofo_sim.physics.optomechanics.g0 import effective_mass, largest_displacement
from phofo_sim.solve.eigen.modes import integrate
from phofo_sim.units import HBAR

SYMMETRIC = {"x": "symmetric", "y": "symmetric", "z": "symmetric"}


@pytest.fixture(scope="module")
def heated():
    """The heated bar of benchmarks.heated_bar, its static temperature per watt, the thermal release for 1 W and its
    mechanical modes of the symmetric class (the only class the even temperature can push)."""
    model = heated_bar.build_model(0.25, 2)
    source = thermal.uniform(model, ["si"])
    response = thermal.respond(model, source, omegas=[0.0], order=2, quiet=True)
    released = mechanics.release(model, order=2, temperature=response.static_temperature(1.0), quiet=True)
    modes = mechanics.solve(model, near=1.5e9, n_modes=5, symmetry=SYMMETRIC, order=2, q_min=0, quiet=True)
    return model, source, response, released, modes


def projection(model, released, mode):
    """The amplitude (m of its largest displacement) of a mode in the static displacement: ∫ρ u_s·u* / ∫ρ |u|²."""
    rho = model.materials["si"].density
    u = mode.vector()
    largest = largest_displacement(model.mesh, mode.field)
    overlap = integrate(rho * (released.vector() * Conj(u)), model.mesh, order=6)
    norm = integrate(rho * (u * Conj(u)), model.mesh, order=6)
    return complex(overlap / norm) * largest * 1e-6  # u_s in µm


def modal_amplitude(model, force, mode):
    """F / (m Ω²) for a force per metre of the largest displacement."""
    mass, _ = effective_mass(model, mode)
    return force / (mass * (2 * np.pi * mode.frequency.real) ** 2)


def test_the_photothermal_force_reproduces_the_static_thermal_displacement(heated):
    """For each mode the heat pushes; an antisymmetric mode feels no force."""
    model, _, response, released, modes = heated
    pushed = 0
    for mode in modes:
        total, volume = thermal_force(model, response.temperature(0), mode)
        expected = projection(model, released, mode)
        if abs(expected) < 1e-6 * released.largest_displacement * 1e-6:
            continue  # a mode the heat does not push (its overlap is zero by its shape)
        pushed += 1
        assert modal_amplitude(model, total, mode) == pytest.approx(expected, rel=1e-6)
        # the volume force alone misses the traction on the free surfaces
        assert abs(modal_amplitude(model, volume, mode) / expected - 1) > 0.1
    assert pushed >= 2
    odd = mechanics.solve(
        model,
        near=1.5e9,
        n_modes=2,
        symmetry={"x": "antisymmetric", "y": "symmetric", "z": "symmetric"},
        order=2,
        q_min=0,
        quiet=True,
    )
    assert thermal_force(model, response.temperature(0), odd[0]) == (0j, 0j)


def test_the_thermal_modes_sum_to_the_direct_force(heated):
    """On this small mesh (about 150 unknowns) nearly every thermal mode can be found: their sum then is the direct
    solve. At GHz, Ωτ_k ~ 1 for many modes, so the sum converges slowly: 30 modes leave a few %."""
    model, source, response, _, modes = heated
    mode = max(modes, key=lambda m: abs(thermal_force(model, response.temperature(0), m)[0]))
    omega = 2 * np.pi * mode.frequency.real
    direct = thermal.respond(model, source, omegas=[omega], order=2, quiet=True)
    force, _ = thermal_force(model, direct.temperature(0), mode)
    unknowns = direct.info["unknowns"]
    tm = thermal.modes(model, n_modes=unknowns - 3, source=source, order=2, quiet=True)
    totals, _ = thermal_mode_forces(model, tm, mode, omega)
    assert totals.sum() == pytest.approx(force, rel=1e-4)
    assert abs(totals[:30].sum() / force - 1) > 10 * abs(totals.sum() / force - 1)
    # the slowest mode alone: Im / Re of its part is Ωτ_1
    assert totals[0].imag / totals[0].real == pytest.approx(omega * tm.taus[0], rel=1e-9)


# ---------------------------------------------------------------------------------------------- backaction


KAPPA, OMEGA, MASS, G0 = 2 * np.pi * 4e9, 2 * np.pi * 5.5e6, 4.4e-15, 2 * np.pi * 130e3


def test_radiation_pressure_alone_is_the_textbook_damping_and_cools_on_the_red_side():
    x_zpf = np.sqrt(HBAR / (2 * MASS * OMEGA))
    g_x = G0 / x_zpf
    for detuning in (-KAPPA / 2, -KAPPA / 5, KAPPA / 3):
        _, gamma = backaction(OMEGA, MASS, g_x, KAPPA, detuning, n_photons=100)["radiation_pressure"]
        textbook = (
            100
            * G0**2
            * KAPPA
            * (1 / ((detuning + OMEGA) ** 2 + KAPPA**2 / 4) - 1 / ((detuning - OMEGA) ** 2 + KAPPA**2 / 4))
        )
        assert gamma == pytest.approx(textbook, rel=1e-12)
        assert (gamma > 0) == (detuning < 0)  # red cools


def test_the_photothermal_damping_of_a_single_thermal_time_and_its_sign():
    """A single thermal time gives the unresolved-sideband photothermal damping, whatever the phase of the mode.

    Its sign is that of the photon number argument: ω_c(x) = ω_c + (dω_c/dx) x moves the detuning Δ = ω_L - ω_c by
    -(dω_c/dx) x, so the photon number changes by δn = -(dω_c/dx) (dn/dΔ) x, and the delayed force f_pt δn has the
    stiffness K = f_pt (dω_c/dx) dn/dΔ: δΓ = -Im K / (m Ω), with dn/dΔ = -2Δ n / (Δ² + κ²/4). No convention for G
    enters."""
    x_zpf = np.sqrt(HBAR / (2 * MASS * OMEGA))
    g_x, tau, f0 = G0 / x_zpf, 300e-9, 1e-15
    f_pt = f0 / (1 - 1j * OMEGA * tau)
    detuning = KAPPA / 2
    _, gamma = backaction(OMEGA, MASS, g_x, KAPPA, detuning, n_photons=1, f_pt=f_pt)["photothermal"]
    limit = -2 * detuning / (detuning**2 + KAPPA**2 / 4) * g_x * f0 * tau / (MASS * (1 + (OMEGA * tau) ** 2))
    assert gamma == pytest.approx(limit, rel=1e-2)  # to O(Ω/κ) and O(1/Ωτ)... of the neglected Im Ψ term
    # the phase of the mode cancels: both g_x and f_pt carry it (conjugated mode)
    phase = np.exp(0.7j)
    turned = backaction(OMEGA, MASS, g_x * phase, KAPPA, detuning, n_photons=1, f_pt=f_pt * phase)["photothermal"]
    assert turned[1] == pytest.approx(gamma, rel=1e-12)

    dw_dx, n = 2 * np.pi * 1e18, 3.0  # rad/s per m: the cavity frequency rises with x
    f_pt = f0 / (1 - 1j * OMEGA * tau)
    for detuning in (KAPPA / 2, -KAPPA / 3):
        dn = -2 * detuning * n / (detuning**2 + KAPPA**2 / 4)
        expected = -(f_pt * dw_dx * dn).imag / (MASS * OMEGA)
        _, gamma = backaction(OMEGA, MASS, -dw_dx, KAPPA, detuning, n_photons=n, f_pt=f_pt)["photothermal"]
        assert gamma == pytest.approx(expected, rel=2e-2)  # the unresolved-sideband limit: Ω / κ = 1e-3


# ------------------------------------------------------------------------------------------- the dressing


@pytest.fixture(scope="module")
def triplet():
    """Carmon 2004's cavity at Q = 1.2e5 and +0.56 Å: three steady states, the middle one unstable."""
    from phofo_sim.benchmarks import carmon2004
    from phofo_sim.physics.thermal import thermo_optic

    curve, options = carmon2004.cavity(carmon2004.FIGURE_Q)
    options = dict(options)
    power = options.pop("input_power")
    laser = carmon2004.detuning(carmon2004.PUMP_OFFSET)
    states = thermo_optic.steady_states(curve, power, [laser], **options).states[0]
    return carmon2004, curve, power, options, laser, sorted(states, key=lambda s: s["absorbed"])


def test_at_zero_frequency_one_plus_the_dressing_is_the_stability_slope(triplet):
    from phofo_sim.physics.thermal import thermo_optic

    _, _, power, options, laser, states = triplet
    w0, kappa, kappa_abs = options["omega0"], options["kappa"], options["kappa_abs"]
    shift = -w0 * 6e-6  # the straight line of Carmon's cavity: rad/s per W (K = 1 W/K)

    def balance(p):  # P - P_abs(P): its slope is positive at a stable state
        n = thermo_optic.photon_number(laser, laser - shift * p, power, w0, kappa, options["kappa_e"])
        return p - HBAR * w0 * kappa_abs * n

    for state in states:
        p = state["absorbed"]
        slope = (balance(p * (1 + 1e-7)) - balance(p * (1 - 1e-7))) / (2e-7 * p)
        d = dressing(0.0, kappa, state["detuning"], state["photons"], w0, kappa_abs, shift)
        assert 1 + d == pytest.approx(slope, rel=1e-6)
        assert (1 + d.real > 0) == state["stable"]


def test_a_modulated_laser_moves_the_heated_cavity_by_d_over_one_plus_d(triplet):
    """Up-scan slowly to the warm state, then modulate the laser's detuning by ε sin Ωt: the shift follows with the
    complex amplitude D / (1 + D) of the laser's (D = 3 + 3i at Ωτ = 1)."""
    from phofo_sim.physics.thermal import thermo_optic

    carmon2004, curve, power, options, _, states = triplet
    tau, start = carmon2004.TAU, -0.2e-10
    speed = 0.2e-10 / (10 * tau)
    stop = (carmon2004.PUMP_OFFSET - start) / speed
    epsilon, omega = 1e-4 * options["kappa"], 1 / tau
    settled, end = stop + 10 * tau, stop + 10 * tau + 20 * 2 * np.pi / omega

    def laser(t):
        modulation = epsilon * np.sin(omega * (t - stop)) if t > stop else 0.0
        return carmon2004.detuning(start + speed * min(t, stop)) + modulation

    scan = thermo_optic.scan(curve, power, laser, (0.0, end), tau=tau, points=100001, **options)
    kept = scan.times >= settled
    t, shifts = scan.times[kept] - stop, scan.shifts[kept]
    # ε sin Ωt = Re(iε e^{-iΩt}): the response's amplitude of e^{-iΩt} over that of the laser
    response = 2 * np.trapezoid((shifts - shifts.mean()) * np.exp(1j * omega * t), t) / (t[-1] - t[0]) / (1j * epsilon)
    warm = states[2]
    w0 = options["omega0"]
    d = dressing(
        omega, options["kappa"], warm["detuning"], warm["photons"], w0, options["kappa_abs"], -w0 * 6e-6 / (1 - 1j)
    )
    assert abs(d) > 3
    assert response == pytest.approx(d / (1 + d), rel=1e-4)
