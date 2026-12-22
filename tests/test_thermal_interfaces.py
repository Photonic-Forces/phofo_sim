"""An interface conductance G between two regions (physics/thermal/parts.py).

On two blocks 1 µm long end to end, heated uniformly in the first, T = 0 at the far end of the second: T is linear
in the second block, jumps by the flux over G at the face between them, and is a parabola in the first. Every route
(respond, heat, modes, reduce, invert, transient) on the compound space, the Newton paths with radiating faces and
with curves, the errors, and a heating with an interface saved and loaded. The benchmarks against exact
solutions (benchmarks/heat_interfaces.py) are in tests/test_benchmarks.py (slow).
"""

import warnings

import numpy as np
import pytest
from netgen.occ import Box, Glue, OCCGeometry, Pnt, X, Y, Z
from ngsolve import CF, Mesh

import phofo_sim as ps
from phofo_sim import thermal
from phofo_sim.materials import Isotropic, Silicon, ThermalConstants
from phofo_sim.messages import SimulationWarning
from phofo_sim.model import Model
from phofo_sim.physics.thermal import pulses

KA, KB, G = 20.0, 150.0, 1e8  # W/(m K), W/(m² K)
FLUX = 1 / 1e-12  # W/m²: 1 W through the full cross-section, 1 µm² (four images of the quarter, 0.25 µm²)


def material(name, k):
    return Isotropic(name, thermal=ThermalConstants(k, 2000.0, density=1000.0, temperature=300.0, name=name))


def blocks_mesh(maxh=0.25, order=2, middle="gap"):
    a, b = Box(Pnt(0, 0, 0), Pnt(1, 0.5, 0.5)), Box(Pnt(1, 0, 0), Pnt(2, 0.5, 0.5))
    a.mat("a")
    b.mat("b")
    for shape in (a, b):
        shape.faces.name = "free"
        shape.faces.Min(Y).name, shape.faces.Min(Z).name = "sym_y", "sym_z"
    a.faces.Max(X).name = b.faces.Min(X).name = middle
    b.faces.Max(X).name = "outer"
    mesh = Mesh(OCCGeometry(Glue([a, b])).GenerateMesh(maxh=maxh))
    mesh.Curve(order)
    return mesh


def exact(x):
    """The steady rise (K) for 1 W: linear in b, the jump FLUX/G, the parabola of the uniform source in a."""
    if x >= 1:
        return FLUX * (2 - x) * 1e-6 / KB
    q = FLUX / 1e-6  # W/m³
    return FLUX * 1e-6 / KB + FLUX / G + q * (1 - x**2) * 1e-12 / (2 * KA)


POINTS = [(0.0, 0.2, 0.2), (0.5, 0.1, 0.3), (0.999, 0.2, 0.2), (1.001, 0.2, 0.2), (1.5, 0.2, 0.2)]
KW = dict(fixed=["outer"], interfaces={"gap": G}, quiet=True)


@pytest.fixture(scope="module")
def blocks():
    materials = {"a": material("A", KA), "b": material("B", KB)}
    model = Model.from_mesh(blocks_mesh(), materials, mirrors=("y", "z"), name="two blocks")
    return model, thermal.uniform(model, ["a"])


def test_the_temperature_jumps_by_the_flux_over_g_and_heat_is_respond(blocks):
    model, source = blocks
    response = thermal.respond(model, source, 0.0, **KW)
    assert response.problem.parts.groups == [["a"], ["b"]]
    for point in POINTS:
        assert response.at(point, 0).real == pytest.approx(exact(point[0]), rel=1e-10)
    assert response.maximum(0) == pytest.approx(exact(0.0), rel=1e-10)
    heating = thermal.heat(model, source, 1.0, **KW)
    assert heating.maximum() == pytest.approx(exact(0.0), rel=1e-10)
    assert heating.at(POINTS[3]) == pytest.approx(exact(1.001), rel=1e-10)
    assert heating.thermal_resistance() == pytest.approx(response.thermal_resistance(0).real, rel=1e-12)


def test_every_route_in_time_agrees_across_the_interface(blocks):
    model, source = blocks
    modes = thermal.modes(model, 2, source=source, **KW)
    window = (modes.taus[0] / 1000, 10 * modes.taus[0])
    reduced = thermal.reduce(model, source, times=window, **KW)
    assert reduced.info["complete"]
    assert reduced.taus[0] == pytest.approx(modes.taus[0], rel=1e-8)
    step, times = pulses.Step(1.0), modes.taus[0] * np.array([0.3, 1.0, 30.0])
    balance = reduced.energy_balance(step, times)
    assert balance["error"].max() < 1e-5  # the interface lets no heat out: the field 1 crosses it unchanged
    want = reduced.at(POINTS[0], step, times)
    assert want[-1] == pytest.approx(exact(0.0), rel=1e-6)  # 30 τ: steady
    inverted = thermal.invert(model, source, step, times, **KW)
    assert inverted.at(POINTS[0]) == pytest.approx(want, rel=1e-5)
    with warnings.catch_warnings():
        warnings.simplefilter("error", SimulationWarning)  # the general factorization: no residual warnings
        stepped = thermal.transient(model, source, step, times, tolerance=1e-7, **KW)
    assert stepped.at(POINTS[0]) == pytest.approx(want, rel=1e-5)
    assert stepped.at(POINTS[3]) == pytest.approx(reduced.at(POINTS[3], step, times), rel=1e-5)


def test_the_newton_paths_couple_the_parts_with_radiation_and_with_curves():
    """thermal.heat's Newton (radiating faces: the full T⁴; cold silicon: its curves at the quadrature points) on two
    parts: at a small power the linear answer, and the stepper's own Newton to the same steady state."""
    materials = {"a": material("A", KA), "b": material("B", KB)}
    model = Model.from_mesh(blocks_mesh(), materials, mirrors=("y", "z"), name="two blocks")
    source = thermal.uniform(model, ["a"])
    radiating = {"free": 1.0}
    linear = thermal.respond(model, source, 0.0, radiating=radiating, **KW)
    power = 1e-6  # 0.04 K: the T⁴ term differs from its tangent by 2e-4
    heating = thermal.heat(model, source, power, radiating=radiating, **KW)
    assert heating.iterations > 0
    assert heating.at(POINTS[3]) == pytest.approx(power * linear.at(POINTS[3], 0).real, rel=1e-3)
    jump = exact(POINTS[2][0]) - exact(POINTS[3][0])  # FLUX/G and 0.5% from the parabola and the line beside it
    assert heating.at(POINTS[2]) - heating.at(POINTS[3]) == pytest.approx(power * jump, rel=1e-3)

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", SimulationWarning)  # its photoelastic constants at room temperature
        cold = {"a": Silicon(T=30, casimir_length=0.3), "b": Silicon(T=30, casimir_length=0.3)}
    model = Model.from_mesh(blocks_mesh(), cold, mirrors=("y", "z"), name="two cold blocks")
    source = thermal.uniform(model, ["a"])
    kw = dict(KW, fixed=None)  # silicon is solid: "outer" is clamped
    linear = thermal.respond(model, source, 0.0, **kw)
    power = 1e-3 / linear.maximum(0)  # 1 mK at 30 K
    heating = thermal.heat(model, source, power, **kw)
    assert heating.iterations > 0
    assert heating.maximum() == pytest.approx(power * linear.maximum(0), rel=1e-3)
    times = 40 * thermal.modes(model, 1, **kw).taus[:1]  # e^{-40}: steady
    # The default step tolerance (1e-4): 48 steps in 1 s, 4.0e-7 from the steady state (1e-7: 476 steps, 1.6e-7, 9 s)
    stepped = thermal.transient(model, source, pulses.Step(power), times, **kw)
    assert stepped.at(POINTS[0])[0] == pytest.approx(heating.at(POINTS[0]), rel=1e-6)


def test_an_interface_needs_two_thermal_regions_it_separates_and_g_above_zero(blocks):
    """Nor may its sides be joined elsewhere: three blocks a | b | a, the faces a-b named "gap" at x = 1 and "other"
    at x = 2; with only "gap" an interface, a and b are still one part through "other"."""
    model, source = blocks
    with pytest.raises(ValueError, match="between two thermal regions"):
        thermal.respond(model, source, 0.0, fixed=["outer"], interfaces={"free": G}, quiet=True)
    with pytest.raises(ValueError, match="above 0"):
        thermal.respond(model, source, 0.0, fixed=["outer"], interfaces={"gap": 0.0}, quiet=True)
    with pytest.raises(ValueError, match="both interfaces and fixed"):
        thermal.respond(model, source, 0.0, fixed=["outer", "gap"], interfaces={"gap": G}, quiet=True)
    with pytest.raises(ValueError, match="not in the mesh"):
        thermal.respond(model, source, 0.0, fixed=["outer"], interfaces={"nothing": G}, quiet=True)
    on_face = thermal.HeatSource(model, surface={"gap": CF(1.0)})
    with pytest.raises(ValueError, match="lies on an interface"):
        thermal.respond(model, on_face, 0.0, **KW)
    a1, b, a2 = (Box(Pnt(x, 0, 0), Pnt(x + 1, 0.5, 0.5)) for x in (0, 1, 2))
    for shape, name in ((a1, "a"), (b, "b"), (a2, "a")):
        shape.mat(name)
        shape.faces.name = "free"
    a1.faces.Max(X).name = b.faces.Min(X).name = "gap"
    b.faces.Max(X).name = a2.faces.Min(X).name = "other"
    a2.faces.Max(X).name = "outer"
    mesh = Mesh(OCCGeometry(Glue([a1, b, a2])).GenerateMesh(maxh=0.5))
    model = Model.from_mesh(mesh, {"a": material("A", KA), "b": material("B", KB)}, name="three blocks")
    source = thermal.uniform(model, ["a"])
    with pytest.raises(ValueError, match="which other faces join"):
        thermal.respond(model, source, 0.0, fixed=["outer"], interfaces={"gap": G}, quiet=True)
    both = thermal.respond(model, source, 0.0, fixed=["outer"], interfaces={"gap": G, "other": G}, quiet=True)
    assert both.problem.parts.groups == [["a"], ["b"]]


def test_a_heating_with_an_interface_saves_and_loads(blocks, tmp_path):
    model, source = blocks
    heating = thermal.heat(model, source, 1.0, **KW)
    run = ps.load(ps.save(tmp_path / "heat", state=heating.state), quiet=True)
    state = run["state"]
    assert state.parts.interfaces == {"gap": G}
    assert np.array_equal(state.field.vec.FV().NumPy(), heating.state.field.vec.FV().NumPy())
    assert state.rise(run.model.mesh(*POINTS[3])) == pytest.approx(exact(1.001), rel=1e-10)


def test_the_exact_sphere_solution_holds_at_small_rates_and_during_a_short_pulse():
    """spheres.sphere_temperature: inside the sphere its transform along the cut has no cancellation left
    (Im H ∝ √u down to u = 1e-24 /s, and the inside meets the outside at r = R), and during a 1.7 ps pulse on a
    50 nm gold sphere its mean is what the cut integral gives without the steady part taken out (it was 17 times
    too large at 0.3 ps before 11 December 2026)."""
    from phofo_sim.benchmarks import spheres as hi
    from phofo_sim.materials import Gold, Water

    gold, water = Gold(thermal="baffou2011"), Water(thermal="baffou2011")
    radius = 50e-9
    u = np.geomspace(1e-24, 1.0, 13)
    for where in ("mean", "centre"):
        cut = hi._sphere_cut(u, radius, gold, water, np.inf, where, None).imag / np.sqrt(u)
        assert cut == pytest.approx(cut[-1], rel=1e-6)
    u = np.geomspace(1e-4, 1e14, 19)
    inside = hi._sphere_cut(u, radius, gold, water, np.inf, "in", radius)
    assert inside == pytest.approx(hi._sphere_cut(u, radius, gold, water, np.inf, "out", radius), rel=1e-11)
    pulse = pulses.Exponential(1.0, 1.7e-12)
    early = hi.sphere_temperature([3e-13], pulse, radius, gold, water, np.inf, "mean")[0]
    heat = 4 / 3 * np.pi * radius**3 * gold.volumetric_heat_capacity
    assert early == pytest.approx(1.2209763e14, rel=1e-6)  # the plain cut integral to 1e6/t (VALIDATION.md)
    assert 0.98 < early * heat / pulse.absorbed([3e-13])[0] < 1  # most of what has arrived is still in the sphere
