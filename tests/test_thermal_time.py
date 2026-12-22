"""Heat in time: the pulse shapes, the inverse Laplace transform and the reduced model.

The pulses and the Talbot rule are checked on scalars against quadrature; the reduced model on the smoke mesh of the
heated bar (152 unknowns, under a second) against the modes, the static response and a long pulse train. The
benchmarks against exact solutions are in tests/test_benchmarks.py (the bar and the slab) and tests/manual (the
3D spot).
"""

import importlib
import warnings

import numpy as np
import pytest
import scipy.linalg
from scipy import integrate

from phofo_sim import thermal
from phofo_sim.benchmarks import heated_bar
from phofo_sim.messages import SimulationWarning
from phofo_sim.physics.thermal import pulses
from phofo_sim.physics.thermal.laplace import inverse_laplace_scalar, pulse_response

SHAPES = {
    "step": pulses.Step(power=2.0, start=0.5),
    "rectangle": pulses.Rectangle(power=2.0, width=1.5, start=0.5),
    "gaussian": pulses.Gaussian(energy=3.0, fwhm=0.6, center=2.0),
    "exponential": pulses.Exponential(energy=3.0, tau=0.7, start=0.5),
    "train": pulses.Train(pulses.Rectangle(power=1.0, width=0.2, start=0.1), rate=2.0, count=3),
}
RATES = [0.0, 0.3, 1 / 0.7, 5.0, 400.0]  # 1/0.7: the exponential's own rate, where its formula has a limit
TIMES = [0.3, 0.9, 1.7, 2.4, 6.0]


def quadrature_response(pulse, rate, t):
    """∫₀ᵗ P(t') e^{-λ(t - t')} dt' by quadrature, split at the pulse's corners."""
    corners = [c for c in (0.5, 0.6, 1.1, 1.6, 2.0, 2.1, 2.6) if c < t]
    value, _ = integrate.quad(
        lambda tp: pulse.at(tp) * np.exp(-rate * (t - tp)), 0, t, points=corners or None, limit=400, epsabs=1e-14
    )
    return value


def test_each_pulse_response_is_the_quadrature_of_its_power():
    """Each shape's response against quadrature; the absorbed energy is its response at rate zero; a train is its
    pulses shifted; no response overflows for fast rates and long times."""
    for name, pulse in SHAPES.items():
        ours = pulse.response(RATES, TIMES)
        for i, rate in enumerate(RATES):
            for j, t in enumerate(TIMES):
                assert ours[i, j] == pytest.approx(quadrature_response(pulse, rate, t), rel=1e-9, abs=1e-12), name
        assert pulse.absorbed(TIMES) == pytest.approx(pulse.response([0.0], TIMES)[0], rel=1e-12, abs=1e-14)
        assert np.all(np.isfinite(pulse.response([1e12], [1e3])))
    train = SHAPES["train"]
    by_hand = sum(train.pulse.shifted(m / train.rate).response(RATES, TIMES) for m in range(train.count))
    assert train.response(RATES, TIMES) == pytest.approx(by_hand)
    assert train.end == pytest.approx(0.1 + 0.2 + 2 / 2.0)


def test_the_inverse_laplace_transform_of_a_decay_and_of_each_pulse_gives_its_response():
    """The Talbot rule on a decay and its step response: the 2×10⁻¹² of laplace.py's docstring, at N = 24. Each
    piece of a pulse on a contour of its own, through 1/(s + λ): the closed-form response, to 10⁻⁹, at times where
    the power is constant or the pulse is over (inside a Gaussian the rule converges as 1/N only)."""
    for rate in (0.0, 1.0, 1e3, 1e6):
        for t in (1e-6, 1e-3, 1.0, 5.0):
            assert inverse_laplace_scalar(lambda s, r=rate: 1 / (s + r), t) == pytest.approx(
                np.exp(-rate * t), abs=3e-12
            )
            step = t if rate == 0 else -np.expm1(-rate * t) / rate
            got = inverse_laplace_scalar(lambda s, r=rate: 1 / (s * (s + r)), t)
            assert got == pytest.approx(step, rel=3e-12)
    for name, pulse in SHAPES.items():
        for rate in (0.0, 0.3, 5.0):
            for t in TIMES:
                if pulse.changing(t):
                    continue
                got = pulse_response(pulse, t, lambda s, r=rate: 1 / (s + r))
                expected = pulse.response([rate], [t])[0, 0]
                assert got == pytest.approx(expected, rel=1e-9, abs=1e-9), name  # abs: a Gaussian's far tail


@pytest.fixture(scope="module")
def bar():
    model = heated_bar.build_model(0.25, 2)  # order 2: the solves these tests were set at (a box: no curving)
    source = thermal.uniform(model, ["si"])
    tau = heated_bar.exact_taus(model.materials["si"], 1)[0]
    reduced = thermal.reduce(model, source, times=(tau / 1000, 5 * tau), quiet=True)
    return model, source, tau, reduced


def test_the_reduced_model_meets_its_tolerance_and_keeps_heat_in_balance(bar):
    """Within its tolerance, in balance, and at s = 0 its transfer function is the static response."""
    model, source, tau, reduced = bar
    assert reduced.info["complete"] and reduced.error < reduced.info["tolerance"]
    times = tau * np.array([0.01, 0.1, 1.0, 4.0])
    balance = reduced.energy_balance(pulses.Step(1e-3), times)
    assert balance["error"].max() < 1e-6
    assert balance["absorbed"] == pytest.approx(1e-3 * times, rel=1e-6)  # the field 1 picks up the whole watt
    static = thermal.respond(model, source, 0.0, quiet=True)
    assert reduced.transfer(0.0).real == pytest.approx(static.values[0].real, rel=1e-5, abs=1e-5 * static.maximum(0))


def test_the_reduced_space_keeps_a_direction_as_small_as_a_tolerance():
    from scipy import sparse

    from phofo_sim.physics.thermal.reduced import _orthonormal

    rng = np.random.default_rng(0)
    c_matrix = sparse.diags(np.geomspace(1e-8, 1.0, 60))  # a mass diagonal of order-4 elements spans as much
    a, b = rng.standard_normal((2, 60))
    basis = _orthonormal(np.column_stack([a, a + 1e-7 * b, 2 * a]), c_matrix)
    assert basis.shape[1] == 2  # the second adds 1e-7 of itself, the third nothing
    assert basis.T @ (c_matrix @ basis) == pytest.approx(np.eye(2), abs=1e-12)


@pytest.mark.slow  # 2-3 s; the default run keeps the cause, the direction as small as a tolerance (above)
def test_a_reduced_model_at_order_4_finishes_and_balances():
    from phofo_sim.benchmarks import heat_in_time

    model = heated_bar.build_model(heat_in_time.LEVELS["full"]["bar_size"], 4)  # 3,200 unknowns
    tau = heated_bar.exact_taus(model.materials["si"], 1)[0]
    with warnings.catch_warnings():
        warnings.simplefilter("error", SimulationWarning)
        reduced = thermal.reduce(model, thermal.uniform(model, ["si"]), times=(tau / 1000, 5 * tau), quiet=True)
    assert reduced.info["complete"] and reduced.info["solves"] < 50  # was 80 solves, incomplete, before 12 December
    times = tau * np.array([0.003, 0.03, 0.3, 1.0, 3.0])
    assert reduced.energy_balance(pulses.Step(1e-3), times)["error"].max() < 1e-9  # was 5.2e-7


def test_the_reduced_model_matches_the_thermal_modes(bar):
    """The slowest Ritz value is the slowest thermal mode, and the step response is that of the modes."""
    model, source, tau, reduced = bar
    modes = thermal.modes(model, n_modes=12, source=source, quiet=True)
    assert reduced.taus[0] == pytest.approx(modes.taus[0], rel=1e-5)
    point = (0.4, heated_bar.WIDTH / 4, heated_bar.THICKNESS / 4)
    times = tau * np.array([1.0, 3.0])  # late enough for 12 modes to hold the response (2.5e-4 off at 0.3 τ)
    ours = reduced.at(point, pulses.Step(1.0), times)
    assert ours == pytest.approx(modes.step_response(point, times), rel=1e-4)


def test_an_insulated_model_has_a_rate_of_exactly_zero_whatever_the_rounding(bar, monkeypatch):
    """The uniform rise never decays, also where rounding leaves its rate just above zero (as Accelerate does)."""
    model, source, _, _ = bar
    eigh = scipy.linalg.eigh
    monkeypatch.setattr(scipy.linalg, "eigh", lambda a: (eigh(a)[0] + 1e-6, eigh(a)[1]))
    insulated = thermal.reduce(model, source, times=(1e-11, 1e-7), fixed=[], quiet=True)
    assert insulated.rates[0] == 0 and np.isinf(insulated.taus[0])
    with pytest.raises(ValueError, match="loses no heat"):
        insulated.periodic_source_weighted(pulses.Rectangle(1e-3, width=1e-9), rate=1e8, times=[0.0])


def test_the_periodic_steady_state_is_a_long_train(bar):
    """At a point and weighted by the source; a pulse longer than its period, or a model that loses no heat, has
    no periodic state."""
    model, source, tau, reduced = bar
    pulse = pulses.Rectangle(power=1e-3, width=tau / 10)
    period = 2 * tau
    point = (0.0, heated_bar.WIDTH / 4, heated_bar.THICKNESS / 4)
    phases = tau * np.array([0.05, 0.1, 0.5, 1.5])
    steady = reduced.periodic_at(point, pulse, 1 / period, phases)
    train = pulses.Train(pulse, rate=1 / period, count=80)
    assert steady == pytest.approx(reduced.at(point, train, phases + 79 * period), rel=1e-10)

    pulse, rate = pulses.Rectangle(power=1.0, width=tau / 20), 2 / tau
    times = np.array([0.01, 0.2, 0.45]) / rate
    count = 80  # e^{-λ₁ 40 τ}: the first copies have died out
    train = reduced.source_weighted(pulses.Train(pulse, rate=rate, count=count), times + (count - 1) / rate)
    assert reduced.periodic_source_weighted(pulse, rate, times) == pytest.approx(train, rel=1e-10)

    with pytest.raises(ValueError, match="beyond its period"):
        reduced.periodic_at((0, 0.1, 0.1), pulses.Rectangle(1.0, width=tau), 1 / (tau / 2), [0.0])
    insulated = thermal.reduce(model, source, times=(1e-11, 1e-7), fixed=[], quiet=True)
    with pytest.raises(ValueError, match="loses no heat"):
        insulated.periodic_source_weighted(pulses.Rectangle(1e-3, width=1e-9), rate=1e8, times=[0.0])


def test_the_inverse_laplace_transform_warns_inside_a_gaussian(bar):
    model, source, tau, reduced = bar
    pulse = pulses.Gaussian(energy=1e-12, fwhm=tau / 100, center=tau / 20)
    with pytest.warns(SimulationWarning, match="inside a Gaussian"):
        thermal.invert(model, source, pulse, [pulse.center], quiet=True)
    with warnings.catch_warnings():
        warnings.simplefilter("error", SimulationWarning)
        after = thermal.invert(model, source, pulse, [pulse.end + tau], quiet=True)
    point = (0.0, heated_bar.WIDTH / 4, heated_bar.THICKNESS / 4)
    assert after.at(point) == pytest.approx(reduced.at(point, pulse, [pulse.end + tau]), rel=1e-5)


def test_times_and_pulses_that_are_not_positive_or_not_ordered_are_refused(bar):
    """The window of the reduced model must be ordered, the times of a transient above 0, and a pulse's width,
    time and rate positive."""
    model, source, tau, reduced = bar
    with pytest.raises(ValueError, match="0 < t_min < t_max"):
        thermal.reduce(model, source, times=(1e-6, 1e-9), quiet=True)
    with pytest.raises(ValueError, match="above 0"):
        thermal.transient(model, source, pulses.Step(1.0), [0.0, 1e-9], quiet=True)
    one = pulses.Rectangle(1.0, width=1.0)
    for make in (
        lambda: pulses.Rectangle(1.0, width=-1.0),
        lambda: pulses.Gaussian(1.0, fwhm=0.0, center=1.0),
        lambda: pulses.Exponential(1.0, tau=0.0),
        lambda: pulses.Train(one, rate=0.0, count=3),
        lambda: pulses.Train(one, rate=1.0, count=0),
    ):
        with pytest.raises(ValueError, match="above 0|at least 1"):
            make()


# ---- thermal.transient, adaptive ESDIRK in the enthalpy

TRANSIENT = importlib.import_module("phofo_sim.physics.thermal.transient")


def stability(z, weights):
    a = TRANSIENT.TABLEAU["a"]
    return 1 + z * weights @ np.linalg.solve(np.eye(4) - z * a, np.ones(4))


def test_the_esdirk_tableau_has_its_orders_and_is_l_stable():
    """ESDIRK3(2)4L[2]SA: b of order 3, b̂ of order 2, both A-stable, b L-stable; γ solves the L-stability cubic."""
    a, b_hat, c = TRANSIENT.TABLEAU["a"], TRANSIENT.TABLEAU["b_embedded"], TRANSIENT.TABLEAU["c"]
    b, g = a[-1], TRANSIENT.GAMMA
    assert 6 * g**3 - 18 * g**2 + 9 * g - 1 == pytest.approx(0, abs=1e-14)
    assert a.sum(axis=1) == pytest.approx(c, abs=1e-15) and np.allclose(np.diag(a)[1:], g)
    for weights, order in ((b, 3), (b_hat, 2)):
        conditions = [weights.sum() - 1, weights @ c - 1 / 2, weights @ c**2 - 1 / 3, weights @ a @ c - 1 / 6]
        assert np.abs(conditions[: 1 + (order > 1) + 2 * (order > 2)]).max() < 1e-14
    assert abs(b_hat @ c**2 - 1 / 3) > 1e-3  # the embedded one is not third order: the difference is the error
    ys = np.geomspace(1e-4, 1e6, 500)
    assert max(abs(stability(1j * y, b)) for y in ys) <= 1 + 1e-12
    assert max(abs(stability(1j * y, b_hat)) for y in ys) <= 1 + 1e-12
    assert abs(stability(-1e6, b)) < 1e-5  # L-stable: R(z) → 0 as 1/z (far out, the coefficients' 13 digits show)


def test_the_breaks_are_where_the_power_jumps_or_bends():
    """And a Gaussian is still changing inside, not after ten widths."""
    expected = {
        "step": [0.5],
        "rectangle": [0.5, 2.0],
        "gaussian": [2.0 + k * SHAPES["gaussian"].sigma for k in pulses.GAUSSIAN_BREAKS],
        "exponential": [0.5],
        "train": [0.1, 0.3, 0.6, 0.8, 1.1, 1.3],
    }
    for name, pulse in SHAPES.items():
        breaks = pulse.breaks
        assert breaks == sorted(breaks) and all(t >= 0 for t in breaks)
        assert breaks == pytest.approx(expected[name]), name
    gaussian = SHAPES["gaussian"]
    assert gaussian.changing(gaussian.center) and gaussian.changing(gaussian.center + 4 * gaussian.sigma)
    assert not gaussian.changing(gaussian.end) and not SHAPES["rectangle"].changing(1.0)


def test_a_curve_goes_on_below_its_samples_as_a_constant_and_its_integral_along_it():
    """An NGSolve BSpline is 0 before its first knot: a dip below the sampled range saw k = ρc_p = 0."""
    from phofo_sim.physics.thermal.curves import spline

    rate = spline([1.0, 2.0, 3.0], [10.0, 20.0, 40.0])
    integral = spline([1.0, 2.0, 3.0], [0.0, 15.0, 45.0], slope_below=10.0)
    assert [rate(t) for t in (-0.5, 0.5, 1.0, 1.5, 3.5)] == pytest.approx([10, 10, 10, 15, 50])
    assert [integral(t) for t in (-0.5, 0.5, 1.5)] == pytest.approx([-15, -5, 7.5])
    assert rate.Differentiate()(0.5) == 0


def test_a_repeated_shift_is_not_factorized_again():
    from scipy import sparse

    from phofo_sim.linalg.linear import ShiftedSolver
    from phofo_sim.linalg.pardiso import mkl_available

    if not mkl_available():
        pytest.skip("the kept factorization is MKL PARDISO's")
    k = sparse.diags([-1.0, 2.0, -1.0], [-1, 0, 1], shape=(50, 50), format="csr")
    c = sparse.identity(50, format="csr")
    solver = ShiftedSolver(k, c, "real_symmetric")
    b = np.ones(50)
    x1, info1 = solver.solve(-2.0, b)
    x2, info2 = solver.solve(-2.0, 2 * b)
    x3, info3 = solver.solve(-3.0, b)
    solver.close()
    assert info2["refactorizations"] == info1["refactorizations"] and info3["refactorizations"] == 1
    assert x2 == pytest.approx(2 * x1) and np.abs((k + 3 * c) @ x3.real - b).max() < 1e-12


def test_a_convective_coefficient_may_vary_over_its_face(bar):
    """h on a convective face as an NGSolve CoefficientFunction: a constant one gives what the number gives, one
    that differs along the bar lies between the two numbers (as zograf2017 uses on an outer sphere cut by glass)."""
    from ngsolve import CoefficientFunction, IfPos, x

    model, source, _, _ = bar
    point = (0.0, heated_bar.WIDTH / 4, heated_bar.THICKNESS / 4)

    def centre(h):
        response = thermal.respond(model, source, 0.0, fixed=[], convective={"outer": h, "free": h}, quiet=True)
        return response.at(point, 0).real

    low, high = centre(1e5), centre(1e6)
    assert centre(CoefficientFunction(1e5)) == pytest.approx(low, rel=1e-12)
    varying = centre(IfPos(x - heated_bar.LENGTH / 4, 1e5, 1e6))
    assert high < varying < low


@pytest.fixture(scope="module")
def stepped_bar(bar):
    model, source, tau, reduced = bar
    times = tau * np.array([0.01, 0.1, 1.0, 3.0])
    rectangle = pulses.Rectangle(1e-3, width=tau / 10)
    result = thermal.transient(model, source, rectangle, times, tolerance=1e-6, along_curves=False, quiet=True)
    return result, rectangle, times


def test_stepping_the_linear_bar_gives_the_reduced_model(bar, stepped_bar):
    model, source, tau, reduced = bar
    result, rectangle, times = stepped_bar
    point = (0.0, heated_bar.WIDTH / 4, heated_bar.THICKNESS / 4)
    assert result.info["linear"] and result.info["rejected"] == 0
    assert result.at(point) == pytest.approx(reduced.at(point, rectangle, times), rel=2e-5)
    assert rectangle.breaks[-1] in set(result.steps.tolist())  # it landed on the end of the rectangle


def test_an_insulated_bar_holds_all_the_heat_it_absorbed_also_along_the_curve():
    """The enthalpy form: ∫ H dV = ∫ P dt with nothing let out, while c_p of Silicon changes along its curve."""
    model = heated_bar.build_model(0.25, 2)
    source = thermal.uniform(model, ["si"])
    pulse = pulses.Rectangle(1e-3, width=4e-8)
    times = np.array([1e-8, 4e-8, 8e-8])
    stepped = thermal.transient(model, source, pulse, times, fixed=[], quiet=True)
    assert not stepped.info["linear"]
    assert stepped.maximum()[-1] > 20  # heated by tens of kelvin: c_p changes by percents
    assert stepped.heat == pytest.approx(pulse.absorbed(times), rel=1e-6)
    linear = thermal.transient(model, source, pulse, times, fixed=[], along_curves=False, quiet=True)
    assert linear.heat == pytest.approx(pulse.absorbed(times), rel=1e-9)
    assert stepped.maximum()[-1] != pytest.approx(linear.maximum()[-1], rel=1e-3)  # the curve made a difference


def test_the_forms_at_the_quadrature_points_are_the_forms_of_the_splines(monkeypatch):
    """The residuals and tangents of the stepper and of thermal.heat's Newton, with k, k', ρc_p and H looked up at
    the quadrature points, are the forms of ``thermal.forms`` with the curves' splines in them; held off its curve,
    a material gives C and K."""
    from phofo_sim.physics.thermal.curves import ThermalState

    model = heated_bar.build_model(0.25, 2)
    check_forms_of_the_splines(model, along=True)
    monkeypatch.setattr(ThermalState, "follows", lambda self, region: False)
    check_forms_of_the_splines(model, along=False)


def check_forms_of_the_splines(model, along):
    from ngsolve import H1, GridFunction, LinearForm, TaskManager, dx, x

    from phofo_sim.linalg.operators import to_scipy
    from phofo_sim.physics.problem import quadrature_rule
    from phofo_sim.physics.thermal.curves import ThermalState
    from phofo_sim.physics.thermal.solve import _problem

    base = _problem(model, 2, None, None)
    space = H1(
        model.mesh, order=2, definedon=model.mesh.Materials("|".join(base.regions)), dirichlet="|".join(base.fixed)
    )
    rise = GridFunction(space)
    equation = TRANSIENT._Nonlinear(model, base, rise, base.free, "auto")
    rise.Set(30 * (x / 1.2) ** 2 - 0.5)  # 0 to 30 K, and just below the bath at the fixed end
    values = rise.vec.FV().NumPy()[base.free].copy()
    rise.vec[:] = 0
    stored, flow = equation.stored(values), equation.flow(values)
    gh = 1e-9
    equation._renew(gh)
    jacobian = to_scipy(equation._jacobian.mat, base.free).real.toarray()
    equation.close()

    state = ThermalState(model, base.regions, rise)
    state.cover()
    expected = _problem(model, 2, None, None, state=state if along else None, tangent=along)
    for form in (expected.k, expected.c):
        with TaskManager():
            form.Assemble()
    k, c = (to_scipy(form.mat, base.free).real.toarray() for form in (expected.k, expected.c))
    heat = LinearForm(base.space)
    v = base.space.TestFunction()
    for region in base.regions:
        heat += (
            state.enthalpy(region)
            * 1e-18
            * v
            * dx(definedon=model.mesh.Materials(region), intrules=quadrature_rule(base.quadrature_order))
        )
    with TaskManager():
        heat.Assemble()
    assert stored == pytest.approx(heat.vec.FV().NumPy()[base.free].real, rel=1e-12, abs=1e-12 * np.abs(stored).max())
    if along:  # K(T) x is the flow; the tangent adds k' T ∇T·∇v
        secant = _problem(model, 2, None, None, state=state, tangent=False)
        with TaskManager():
            secant.k.Assemble()
        k_secant = to_scipy(secant.k.mat, base.free).real.toarray()
    else:
        k_secant = k
    assert flow == pytest.approx(k_secant @ values, rel=1e-12, abs=1e-12 * np.abs(flow).max())
    assert np.abs(jacobian - (c + gh * k)).max() < 1e-12 * np.abs(jacobian).max()
    # the same for the Newton of thermal.heat: K(ΔT) ΔT and K + the k' term
    conduction = importlib.import_module("phofo_sim.physics.thermal.solve")._Conduction(state, base)
    flow = conduction.flow()
    assert flow == pytest.approx(k_secant @ values, rel=1e-12, abs=1e-12 * np.abs(flow).max())
    tangent = to_scipy(conduction.tangent(), base.free).real.toarray()
    assert np.abs(tangent - k).max() < 1e-12 * np.abs(k).max()


def test_radiating_faces_lose_the_full_t4_flux_with_the_tangent_of_thermal_forms():
    """On a radiating face both Newtons let out εσ[(T₀ + ΔT)⁴ - T₀⁴] and differentiate it to 4εσ(T₀ + ΔT)³, the h_rad
    that ``thermal.forms`` puts into K at the same state; at the bath K gets 4εσT₀³. On a piece of the radiating
    plate whose conductivity is low enough that radiation is not lost in the round-off of conduction."""
    from ngsolve import H1, BilinearForm, GridFunction, LinearForm, TaskManager, ds, x
    from scipy.constants import Stefan_Boltzmann

    from phofo_sim.benchmarks import radiating_plate
    from phofo_sim.linalg.operators import to_scipy
    from phofo_sim.physics.thermal.curves import ThermalState
    from phofo_sim.physics.thermal.solve import _Conduction, _problem

    model = radiating_plate.build_plate(4.0, 0.7, 2, 5e-6)
    emissivity, bath = 0.7, radiating_plate.PLATE_BATH
    plain, base = _problem(model, 2, None, None), _problem(model, 2, None, None, radiating={"free": emissivity})
    assert base.radiating == {"free": (emissivity, bath)}
    space = H1(
        model.mesh, order=2, definedon=model.mesh.Materials("|".join(base.regions)), dirichlet="|".join(base.fixed)
    )
    rise = GridFunction(space)
    u, v = space.TnT()
    on = ds(definedon=model.mesh.Boundaries("free"))
    radiated, tangent = LinearForm(space), BilinearForm(space)
    radiated += emissivity * Stefan_Boltzmann * ((bath + rise) ** 4 - bath**4) * 1e-12 * v * on
    tangent += 4 * emissivity * Stefan_Boltzmann * (bath + rise) ** 3 * 1e-12 * u * v * on

    def matrix(form):
        with TaskManager():
            form.Assemble()
        return to_scipy(form.mat, base.free).real.toarray()

    at_bath = matrix(tangent)  # rise = 0: h_rad at T₀
    k_plain, k_base = (to_scipy(p.k.mat, base.free).real.toarray() for p in (plain, base))
    assert np.abs(k_base - k_plain - at_bath).max() < 1e-12 * np.abs(k_base).max()

    rise.Set(300 * (x / 2) ** 2)  # up to 300 K above the bath: T⁴ far from its tangent
    values = rise.vec.FV().NumPy()[base.free].copy()
    with TaskManager():
        radiated.Assemble()
    loss, h_matrix = radiated.vec.FV().NumPy()[base.free].copy(), matrix(tangent)
    state = ThermalState(model, base.regions, rise)
    flows = {}
    for name, problem in (("plain", plain), ("radiating", base)):
        conduction = _Conduction(state, problem)
        flows[name] = conduction.flow(), to_scipy(conduction.tangent(), base.free).real.toarray()
    scale = np.abs(loss).max()
    assert flows["radiating"][0] - flows["plain"][0] == pytest.approx(loss, rel=1e-10, abs=1e-10 * scale)
    assert np.abs(flows["radiating"][1] - flows["plain"][1] - h_matrix).max() < 1e-12 * np.abs(h_matrix).max()
    heated = (
        _problem(model, 2, None, None, state, radiating={"free": emissivity}),
        _problem(model, 2, None, None, state),
    )
    k_heated = [to_scipy(p.k.mat, base.free).real.toarray() for p in heated]
    assert np.abs(k_heated[0] - k_heated[1] - h_matrix).max() < 1e-12 * np.abs(h_matrix).max()

    gh = 0.1  # the stepper (the plate's τ is 0.3 s): the flow, and C + γh K_T with the same h_rad
    for name, problem in (("plain", plain), ("radiating", base)):
        equation = TRANSIENT._Nonlinear(model, problem, rise, base.free, "auto")
        rise.vec[:] = 0
        flow = equation.flow(values)
        equation._renew(gh)
        flows[name] = flow, to_scipy(equation._jacobian.mat, base.free).real.toarray()
        equation.close()
    assert flows["radiating"][0] - flows["plain"][0] == pytest.approx(loss, rel=1e-10, abs=1e-10 * scale)
    difference = flows["radiating"][1] - flows["plain"][1]
    assert np.abs(gh * h_matrix).max() > 0.1 * np.abs(flows["plain"][1]).max()  # radiation is not lost in C
    assert np.abs(difference - gh * h_matrix).max() < 1e-12 * np.abs(flows["plain"][1]).max()


def test_radiating_faces_need_a_bath_temperature_and_cannot_be_fixed():
    from phofo_sim.benchmarks import radiating_plate
    from phofo_sim.materials import Isotropic, ThermalConstants
    from phofo_sim.model import Model

    plate = radiating_plate.build_plate(4.0, 1.0, 1, 1.0)
    with pytest.raises(ValueError, match="both fixed and radiating"):
        thermal.forms(plate.mesh, plate.materials, fixed=["free"], radiating={"free": 1.0})
    no_bath = Isotropic("plate", thermal=ThermalConstants(1.0, 700.0, density=3000.0))
    unknown = Model.from_mesh(plate.mesh, {"plate": no_bath}, mirrors=("x", "y", "z"), name="plate")
    with pytest.raises(ValueError, match="no temperature"):
        thermal.forms(unknown.mesh, unknown.materials, fixed=["outer"], radiating={"free": 1.0})
    assert thermal.radiative_coefficient(1.0, 300.0) == pytest.approx(6.1236, rel=1e-4)


def test_a_film_warns_at_the_film_limit_and_a_singular_film_still_warns():
    """On a film meshed in prisms the thermal solves warn above FILM_RESIDUAL_LIMIT, not RESIDUAL_LIMIT: a string
    10 mm long and 50 nm thick leaves |A x - b| / |b| = 4e-8 at round-off. Insulated, its static matrix is singular,
    and that still warns."""
    from phofo_sim.benchmarks import kanellopulos2025
    from phofo_sim.linalg.linear import FILM_RESIDUAL_LIMIT, RESIDUAL_LIMIT
    from phofo_sim.mesh.film import is_film

    string = kanellopulos2025.build_string(10000.0, 2, 1.0)
    assert is_film(string.mesh) and is_film(string.mesh, ["sin"])
    assert not is_film(heated_bar.build_model(0.25, 2).mesh)
    beam = thermal.from_density(string, 1.0, ["spot", "sin"])
    radiating = {"free": kanellopulos2025.EMISSIVITY}
    with warnings.catch_warnings():
        warnings.simplefilter("error", SimulationWarning)
        response = thermal.respond(string, beam, 0.0, fixed=["outer"], radiating=radiating, quiet=True)
    assert response.problem.residual_limit == FILM_RESIDUAL_LIMIT
    assert RESIDUAL_LIMIT < response.info["solves"][0]["residual"] < FILM_RESIDUAL_LIMIT
    with pytest.warns(SimulationWarning, match="inaccurate"):
        thermal.respond(string, beam, 0.0, fixed=[], quiet=True)
    bar = heated_bar.build_model(0.25, 2)
    assert thermal.forms(bar.mesh, bar.materials).residual_limit == RESIDUAL_LIMIT


def test_a_bar_that_starts_warm_cools_as_the_response_to_an_impulse_of_its_heat(bar):
    """A uniform rise at t = 0, projected in C, is C⁻¹ b E for the uniform source b and the heat E = ρc_p V ΔT:
    the state an impulse of energy E leaves. It then cools as the reduced model's impulse response, Σ φ_k β_k E
    e^{-λ_k t}, also when stepped on from a state on the way. Insulated and along the curves, it keeps its heat."""
    model, source, tau, reduced = bar
    silicon = model.materials["si"]
    rise = 50.0
    volume = heated_bar.LENGTH * heated_bar.WIDTH * heated_bar.THICKNESS * 1e-18
    energy = silicon.volumetric_heat_capacity * volume * rise
    times = tau * np.array([0.01, 0.1, 1.0, 3.0])
    nothing = pulses.Step(0.0)
    cooled = thermal.transient(
        model, source, nothing, times, initial={"si": rise}, tolerance=1e-6, along_curves=False, quiet=True
    )
    point = (0.0, heated_bar.WIDTH / 4, heated_bar.THICKNESS / 4)
    impulse = reduced._row(point) @ (reduced.weights[:, None] * energy * np.exp(-np.outer(reduced.rates, times)))
    assert cooled.at(point) == pytest.approx(impulse, rel=2e-5)
    assert cooled.at(point)[0] == pytest.approx(rise, rel=1e-3)  # still uniform away from the fixed end
    # going on from a state: the rest of the cooling from t = 0.1 τ
    rest = thermal.transient(
        model,
        source,
        nothing,
        times[2:] - times[1],
        initial=cooled.values[:, 1],
        tolerance=1e-6,
        along_curves=False,
        quiet=True,
    )
    assert rest.at(point) == pytest.approx(impulse[2:], rel=2e-5)
    with pytest.raises(ValueError, match="DOF"):
        thermal.transient(model, source, nothing, times, initial=cooled.values[:-1, 1], quiet=True)
    insulated = thermal.transient(model, source, nothing, times, fixed=[], initial={"si": rise}, quiet=True)
    assert not insulated.info["linear"]
    assert insulated.heat == pytest.approx(insulated.heat[0], rel=1e-7)
    with pytest.raises(ValueError, match="No thermal region"):
        thermal.transient(model, source, nothing, times, initial={"glass": rise}, quiet=True)


def test_a_particle_in_time_heats_as_its_reduced_model_and_settles_where_its_absorption_crosses_its_heating(bar):
    """With σ constant, P = I σ is a step: the rise is the reduced model's step response weighted by the source. With
    σ = σ₀ + σ₁ (T - T₀) it settles at ΔT = R I σ₀ / (1 - R I σ₁) (R = Σ R_k, the static resistance), more slowly:
    the feedback lengthens the time to 63% by 1 / (1 - R I σ₁) when one mode carries the heat."""
    from phofo_sim.physics.thermal import particle

    model, source, tau, reduced = bar
    bath, temperatures = 300.0, np.linspace(300.0, 2000.0, 1701)
    resistance = reduced.thermal_resistances().sum()
    times = np.linspace(0.0, 30 * tau, 3001)
    arguments = (reduced.taus, reduced.thermal_resistances())
    sigma0, intensity = 1e-12, 1e7  # m², W/m²: 1e-5 W
    flat = particle.particle_transient(
        temperatures, np.full_like(temperatures, sigma0), *arguments, intensity, times, bath
    )
    step = reduced.source_weighted(pulses.Step(intensity * sigma0), times)
    assert flat.rises == pytest.approx(step, rel=1e-5, abs=1e-8 * step.max())  # 2e-6 at the first step
    sigma1 = 0.5 / (resistance * intensity)  # R I σ₁ = 1/2
    sloped = particle.particle_transient(
        temperatures, sigma0 + sigma1 * (temperatures - bath), *arguments, intensity, times, bath
    )
    assert sloped.rises[-1] == pytest.approx(resistance * intensity * sigma0 / 0.5, rel=1e-6)
    assert sloped.time_to(1 - np.exp(-1)) == pytest.approx(2 * flat.time_to(1 - np.exp(-1)), rel=0.05)
    with pytest.raises(ValueError, match="finite and positive"):
        particle.particle_transient(temperatures, temperatures * 0, [np.inf], [1.0], intensity, times, bath)


def test_the_time_before_a_late_gaussian_takes_few_steps(bar):
    """The error floor of transient.NEGLIGIBLE: 1,228 steps before -5σ without it, resolving a rise of 1e-100 K."""
    model, source, tau, reduced = bar
    sigma, centre = tau / 100, 24
    gaussian = pulses.Gaussian(energy=1e-9, fwhm=sigma * pulses.FWHM_PER_SIGMA, center=centre * sigma)
    times = (centre + np.array([0.0, 10.0])) * sigma
    stepped = thermal.transient(model, source, gaussian, times, along_curves=False, quiet=True)
    assert np.sum(stepped.steps < (centre - 5) * sigma) < 60
    point = (0.0, heated_bar.WIDTH / 4, heated_bar.THICKNESS / 4)
    assert stepped.at(point) == pytest.approx(reduced.at(point, gaussian, times), rel=2e-4)


def test_a_rise_beyond_a_curves_data_holds_its_constants_there_samples_once_and_warns_once():
    """A projected start rings below 1 K next to the jump: the curve is held at its data's ends there, sampled
    over the clipped range once (no new sampling at every stage), with one warning; a mean beyond the data
    raises. Above the top of the data the constants are held too, in the splines and the lookup alike."""
    from ngsolve import GridFunction, x

    from phofo_sim.physics.thermal.curves import ThermalCurve, ThermalState
    from phofo_sim.physics.thermal.solve import _problem

    model = heated_bar.build_model(0.25, 2)
    silicon = model.materials["si"]
    base = _problem(model, 2, None, None)
    rise = GridFunction(base.parts.space(base.order, base.fixed, complex=False))
    state = ThermalState(model, base.regions, rise)
    bath, end = silicon.thermal.temperature, max(abs(v.point[0]) for v in model.mesh.vertices)
    rise.Set(-(bath + 100) * (x / end) ** 8)  # 100 K below absolute zero at the ends, the mean near the bath
    with pytest.warns(SimulationWarning, match="held at the data's ends"):
        assert state.cover()
    assert state.clipped("si")[0] == 1.0
    with warnings.catch_warnings():
        warnings.simplefilter("error", SimulationWarning)
        assert not state.cover()  # covered as clipped: not sampled again, and not warned again
    rise.Set(-(bath + 100) + 0 * x)
    with pytest.raises(ValueError, match="its mean"):
        state.cover()

    curve = ThermalCurve(silicon, bath, 5000.0)
    top = silicon.thermal.limits[1]
    assert curve.high == top and curve.held_above
    k, dk, rho_cp, heat = curve.lookup([2500.0 - bath])
    assert k[0] == pytest.approx(curve.k_values[-1]) and dk[0] == 0.0
    assert curve.k(2500.0) == pytest.approx(curve.k_values[-1])
    assert heat[0] == pytest.approx(curve.enthalpy_values[-1] + curve.rho_cp_values[-1] * (2500.0 - top))
    assert curve.enthalpy(2500.0) == pytest.approx(heat[0])


def test_a_bounded_start_stays_between_the_bath_and_the_rise_and_holds_the_heat_of_the_projected_one():
    """Duh's block at smoke: the projected start rings hundreds of K below the bath next to the block; the lumped
    one stays within [0, ΔT] and holds the same heat, its front spread over the elements on either side."""
    from phofo_sim.benchmarks import duh2020

    model = duh2020.build("smoke")
    source, nothing = thermal.uniform(model, ["block"]), pulses.Step(0.0)
    common = dict(along_curves=False, order=int(model.settings.order), fixed=["outer"], quiet=True)
    starts = {
        start: thermal.transient(model, source, nothing, [1e-15], initial={"block": 1200.0}, start=start, **common)
        for start in ("projected", "bounded")
    }
    problem = starts["bounded"].problem
    vertices = problem.parts.vertices(problem.space)  # their coefficients are the temperatures there
    projected, bounded = (starts[s].values[vertices, 0] for s in ("projected", "bounded"))
    assert projected.min() < -200.0
    assert bounded.min() > -1.0 and bounded.max() < 1201.0  # a step of 1 fs leaves it within 1 K of [0, ΔT]
    assert starts["bounded"].info["start heat"] == pytest.approx(1.0, abs=1e-12)
    held = [starts[s].heat[0] for s in ("projected", "bounded")]
    assert held[1] == pytest.approx(held[0], rel=1e-6)
    with pytest.raises(ValueError, match="start is"):
        thermal.transient(model, source, nothing, [1e-15], initial={"block": 1.0}, start="lumped", **common)


def test_a_start_or_a_step_that_is_not_finite_is_not_stepped_on(bar, monkeypatch):
    """A direct solver that breaks down returns NaN. NaN compares as below every tolerance, so the start was taken and
    the first step raised "between nan and nan K"; now the start is refused by name, and a step whose error estimate
    is not finite is rejected like one whose stages did not converge."""
    transient = importlib.import_module("phofo_sim.physics.thermal.transient")  # the package has the function
    model, source, tau, _ = bar
    times, nothing = tau * np.array([0.01, 0.1]), pulses.Step(0.0)
    genuine = transient._initial_rise
    monkeypatch.setattr(transient, "_initial_rise", lambda *args: np.full_like(genuine(*args), np.nan))
    with pytest.raises(FloatingPointError, match="the temperature at the start is not finite"):
        thermal.transient(model, source, nothing, times, initial={"si": 50.0}, quiet=True)
    monkeypatch.setattr(transient, "_initial_rise", genuine)

    monkeypatch.setattr(transient._Linear, "filtered", lambda self, gh, error: np.full_like(error, np.nan))
    with pytest.warns(SimulationWarning, match="the step fell below 1e-9 of the last time"):
        stopped = thermal.transient(model, source, nothing, times, initial={"si": 50.0}, along_curves=False, quiet=True)
    assert stopped.info["steps"] == 0 and np.all(np.isnan(stopped.values))
