"""Plane waves on periodic cells: the layer stack (solve/driven/layers.py), the orders and the solve
(solve/driven/periodic.py) and the cell builder (geom/metasurface.py).

The published gratings (Li & Haggans 1993, Li 1997) are checked by separate scripts (not included); here only
the exact answers, on cells that mesh in a second.
"""

import numpy as np
import pytest

from phofo_sim import SimulationWarning, driven
from phofo_sim.geom import metasurface
from phofo_sim.geom import primitives as P
from phofo_sim.materials import Isotropic, Vacuum
from phofo_sim.solve.driven.layers import Stack
from phofo_sim.solve.driven.periodic import PMLSide, reciprocal_vectors, travelling_orders
from phofo_sim.units import SPEED_OF_LIGHT

K0 = 2 * np.pi  # λ = 1 µm


def fresnel(n1, n2, theta, polarization):
    ci = np.cos(theta)
    ct = np.sqrt(1 - (n1 / n2 * np.sin(theta)) ** 2)
    if polarization == "s":
        return (n1 * ci - n2 * ct) / (n1 * ci + n2 * ct), 2 * n1 * ci / (n1 * ci + n2 * ct)
    return (n2 * ci - n1 * ct) / (n2 * ci + n1 * ct), 2 * n1 * ci / (n2 * ci + n1 * ct)


def test_stack_gives_fresnel_on_one_interface():
    """Air on glass at 40°, the plane of incidence at an azimuth: r and t as Fresnel's, R + T = 1, s and p."""
    theta, phi = np.radians(40), 0.3
    k_par = K0 * np.sin(theta) * np.array([np.cos(phi), np.sin(phi)])
    for index, polarization in enumerate("sp"):
        amplitudes = (1, 0) if polarization == "s" else (0, 1)
        field = Stack((0.0,), (2.25, 1.0)).field(K0, k_par, amplitudes, "above", phi)
        r, t = fresnel(1.0, 1.5, theta, polarization)
        assert field.specular()["r"][index] == pytest.approx(r, abs=1e-12)
        assert field.specular()["t"][index] == pytest.approx(t, abs=1e-12)
        assert sum(field.efficiencies().values()) == pytest.approx(1.0, abs=1e-12)


def test_stack_field_is_continuous_and_conserves_energy():
    """Four lossless layers at 25°, lit from either side: tangential E and normal D continuous, R + T = 1."""
    stack = Stack((-0.3, 0.0, 0.25, 0.4), (2.1, 12.0, 1.0, 4.0, 1.0))
    k_par = K0 * np.sin(np.radians(25)) * np.array([1.0, 0.0])
    for side in ("above", "below"):
        field = stack.field(K0, k_par, (0.6, 0.8j), side)
        assert sum(field.efficiencies().values()) == pytest.approx(1.0, abs=1e-12)
        for zi in stack.interfaces:
            below, above = field.at([[0.1, 0.2, zi - 1e-10]])[0], field.at([[0.1, 0.2, zi + 1e-10]])[0]
            eps_below = stack.permittivities[field.medium_at(zi - 1e-10)]
            eps_above = stack.permittivities[field.medium_at(zi + 1e-10)]
            assert np.abs(below[:2] - above[:2]).max() < 1e-7
            assert abs(eps_below * below[2] - eps_above * above[2]) < 1e-7


def test_stack_on_a_metal_has_no_transmission():
    """A metal half-space takes no orders: T is nan, and the wave cannot come from it."""
    stack = Stack((0.0,), ((0.22 + 6.71j) ** 2, 1.0))
    assert stack.transparent("above") and not stack.transparent("below")
    field = stack.field(K0, (0.0, 0.0), (1, 0), "above")
    assert np.isnan(field.efficiencies()["T"])
    assert 0.9 < field.efficiencies()["R"] < 1.0
    with pytest.raises(ValueError, match="not transparent"):
        stack.field(K0, (0.0, 0.0), (1, 0), "below")


def test_incidence_checks_its_arguments():
    wave = driven.incidence(30, 45, (1, 1j))
    assert np.allclose(wave.polarization, (1 / np.sqrt(2), 1j / np.sqrt(2)))
    assert np.allclose(wave.k_parallel_at(SPEED_OF_LIGHT / 1e-6, 1.0), K0 * 0.5 * np.array([1, 1]) / np.sqrt(2))
    with pytest.raises(ValueError, match="theta"):
        driven.incidence(95)
    with pytest.raises(ValueError, match="polarization"):
        driven.incidence(0, polarization="te")
    with pytest.raises(ValueError, match="side"):
        driven.incidence(0, side="left")
    with pytest.raises(ValueError, match="not both"):
        driven.incidence(30, k_parallel=(1.0, 0.0))
    assert driven.incidence().theta == 0.0 and driven.incidence(k_parallel=(1.0, 0.0)).theta is None


def test_reciprocal_lattice_and_orders():
    """b of a hexagonal lattice: aᵢ·bⱼ = 2π δᵢⱼ; the orders of a square lattice that travel at normal incidence.
    A hexagonal lattice 30 wavelengths wide, and one at 30°: every order inside the light circle, as a search over
    a range far wider than needed finds them (the bound from the reciprocal vectors alone missed 132 and 50)."""
    a1, a2 = np.array([0.5, 0, 0]), np.array([0.25, 0.25 * np.sqrt(3), 0])
    b = reciprocal_vectors([a1, a2])
    assert np.allclose(np.array([a1[:2], a2[:2]]) @ b.T, 2 * np.pi * np.eye(2))
    square = reciprocal_vectors([(1.5, 0, 0), (0, 1.5, 0)])
    orders = travelling_orders((0.0, 0.0), square, 1.0, K0)  # |(m, n)| < 1.5: 9 orders
    assert len(orders) == 9 and orders[0][:2] == (0, 0)
    for period, angle in ((30.0, 60.0), (10.0, 30.0)):
        a1 = np.array([period, 0.0, 0.0])
        a2 = period * np.array([np.cos(np.radians(angle)), np.sin(np.radians(angle)), 0.0])
        b = reciprocal_vectors([a1, a2])
        k_par = np.array([0.3, -0.2]) * K0
        found = {(m, n) for m, n, *_ in travelling_orders(k_par, b, 1.0, K0)}
        wide = 3 * int(period / np.sin(np.radians(angle))) + 5
        m, n = np.meshgrid(np.arange(-wide, wide + 1), np.arange(-wide, wide + 1), indexing="ij")
        k = k_par + m[..., None] * b[0] + n[..., None] * b[1]
        inside = (k**2).sum(axis=-1) < K0**2
        assert found == set(zip(m[inside].tolist(), n[inside].tolist()))


def test_the_pml_returns_of_a_travelling_and_an_evanescent_order():
    """exp(-2 Im α k_z d) for a travelling order (the default PML: λ thick, α = 2i, so exp(-8π k_z / k₀)), and
    exp(-2κ (gap + d)) for an evanescent one, which the PML does not damp."""
    pml = PMLSide(gap=0.5, thickness=1.0, strength=2j)
    assert pml.returned(0.265 * K0) == pytest.approx(np.exp(-8 * np.pi * 0.265), rel=1e-12)  # about 1.3e-3
    assert pml.returned(1j * 2.0) == pytest.approx(np.exp(-2 * 2.0 * 1.5), rel=1e-12)
    assert pml.returned(1j * pml.decay_reach(1e-3)) == pytest.approx(1e-3, rel=1e-12)


@pytest.fixture(scope="module")
def film_cell():
    """A uniform film (n = 2, 0.3 µm) drawn as an inclusion that fills its layer, on glass: the stack is exact."""
    layer = metasurface.Layer(
        0.3, Vacuum(), "layer", [metasurface.Inclusion([P.rectangle(5, 5)], Isotropic(n=2.0), "film")]
    )
    structure = metasurface.cell({"x": 0.6, "y": 0.5}, [layer], 1.0, substrate=Isotropic(n=1.5))
    return structure.mesh("smoke", order=3, quiet=True)


def test_film_cell_matches_the_transfer_matrix(film_cell):
    """The periodic solve on a pattern that is no pattern: R, T and r00 as the stack's own, at smoke order 3 (order
    2 is 2% off), for p light at an azimuth. Lit from below at 40°, near the glass's critical angle, the wave
    transmitted into the air has k_z / k₀ = 0.265, and comes back from the default PML with 1.3e-3 of its amplitude.
    The PML sees the scattered field, the film's wave minus that of the stack without the film: 3.9 times the
    incident amplitude there, so 5.0e-3 of it comes back, and that is flagged. (Normal incidence:
    test_normal_incidence_is_solved_as_complex_symmetric.)"""
    wave = driven.incidence(40, 20, "p", "below")
    with pytest.warns(SimulationWarning, match=r"5\.0e-03, for order \(0, 0\) above \(travelling"):
        response = driven.solve(film_cell, wave, [SPEED_OF_LIGHT / 1e-6], quiet=True)
    exact = Stack((0.0, 0.3), (2.25, 4.0, 1.0)).field(
        K0, response.k_parallel[0], wave.polarization, "below", np.radians(20)
    )
    empty = Stack((0.0, 0.3), (2.25, 1.0, 1.0)).field(
        K0, response.k_parallel[0], wave.polarization, "below", np.radians(20)
    )
    (back,) = response.pml_returns()
    assert (back.m, back.n, back.side) == (0, 0, "above") and back.returned == pytest.approx(1.27e-3, rel=1e-2)
    scattered = np.linalg.norm(exact.up[-1] - empty.up[-1]) / np.linalg.norm(exact.incident)
    assert back.amplitude == pytest.approx(scattered, rel=5e-3) and back.error == back.amplitude * back.returned
    assert response.reflectance[0] == pytest.approx(exact.efficiencies()["R"], abs=5e-3)
    assert response.transmittance[0] == pytest.approx(exact.efficiencies()["T"], abs=5e-3)
    assert response.balance[0] == pytest.approx(1.0, abs=5e-3)
    assert abs(response.amplitude("below", 0, 0)[0] - exact.specular()["r"][1]) < 1e-2  # of the wave's polarization
    assert "R+T+A" in response.table() and "(0, 0)" in response.orders_table(0)


def test_an_order_the_film_does_not_excite_is_not_flagged(film_cell):
    """Lit from above at 25° and an azimuth of 60°, the order (-1, 0) in the glass is evanescent and decays over
    3.5 µm: the PML would send back 0.47 of it. A film excites no such order (the mesh leaves 1e-3 of the incident
    amplitude in it), so nothing comes back and nothing is flagged."""
    import warnings

    wave = driven.incidence(25, 60, (1, 1j), "above")
    with warnings.catch_warnings():
        warnings.simplefilter("error", SimulationWarning)
        response = driven.solve(film_cell, wave, [SPEED_OF_LIGHT / 1e-6], quiet=True)
    (back,) = response.pml_returns()
    assert (back.m, back.n, back.side) == (-1, 0, "below") and back.kz.imag > 0
    assert back.returned == pytest.approx(0.471, rel=1e-2) and back.amplitude < 2e-3 and back.error < 1e-3


def test_normal_incidence_is_solved_as_complex_symmetric(film_cell):
    """At k∥ = 0 every Bloch phase is 1, and the PML's matrices stay complex symmetric: declared so, the sweep keeps
    one symmetric factorization (no fallback warning), and its solution is the general solver's. Off the normal the
    phases are complex, and the problem is general. At element order 2: the symmetry does not depend on it."""
    import warnings

    from phofo_sim.linalg import linear
    from phofo_sim.linalg.operators import shifted_matrix
    from phofo_sim.solve.driven import periodic

    oblique = periodic._assemble(film_cell, np.array([0.3 * K0, 0.1 * K0]), 2, "auto")
    assert oblique.problem.symmetry == "general"
    oblique.close()
    assembled = periodic._assemble(film_cell, np.zeros(2), 2, "auto")
    try:
        assert assembled.problem.symmetry == "complex_symmetric"
        rhs = np.random.default_rng(0).standard_normal(len(assembled.free)) + 0j
        with warnings.catch_warnings():
            warnings.simplefilter("error", SimulationWarning)
            for k0 in (K0, 0.9 * K0):  # two shifts: the sweep keeps its symmetric factorization
                x, info = assembled.solver.solve(k0**2, rhs)
                assert info["symmetry"] == "complex_symmetric"
                problem = assembled.problem
                matrix = shifted_matrix(problem.a.mat, problem.m.mat, k0**2)
                general, _ = linear.solve(matrix, rhs, "general", assembled.free)
                assert np.linalg.norm(x - general) < 1e-10 * np.linalg.norm(general)
    finally:
        assembled.close()


def test_a_sweep_is_checked_before_it_is_solved(film_cell):
    """No frequency, or a fixed k∥ that does not travel in the medium at one of them: an error before any solve.
    A wave of two polarizations has no default component of its amplitudes."""
    with pytest.raises(ValueError, match="No frequencies"):
        driven.solve(film_cell, driven.incidence(), [], quiet=True)
    wave = driven.incidence(k_parallel=(1.2 * K0, 0.0))  # travels in the air above at λ = 0.8 µm, not at 1 µm
    with pytest.raises(ValueError, match="does not travel"):
        driven.solve(film_cell, wave, [SPEED_OF_LIGHT / 0.8e-6, SPEED_OF_LIGHT / 1e-6], quiet=True)


def test_cell_wraps_an_inclusion_across_its_edge():
    """A disk centred on the cell's corner is cut into four quarters that make up the whole disk."""
    from ngsolve import CF, Integrate

    disk = metasurface.Inclusion([P.circle(0.3, 0.25, 0.15)], Isotropic(n=3.0), "disk")
    structure = metasurface.cell({"x": 0.6, "y": 0.5}, [metasurface.Layer(0.2, Vacuum(), "layer", [disk])], 1.5)
    model = structure.mesh("smoke", quiet=True)
    volume = Integrate(CF(1.0), model.mesh, definedon=model.mesh.Materials("disk"))
    assert volume == pytest.approx(np.pi * 0.15**2 * 0.2, rel=2e-3)
    assert sorted(model.periodic_boundaries()) == ["periodic_x", "periodic_y"]
    assert model.structure.stack.interfaces == (0.0, 0.2)


def test_grating_is_a_thin_periodic_slice_and_impossible_cells_are_refused():
    """A layer may not take a reserved name; a thin slanted strip across four cells would lose its parts two cells
    away."""
    bar = metasurface.Inclusion([metasurface.bar(0.0, 0.3)], Isotropic(n=2.0), "ridge")
    structure = metasurface.grating(1.0, [metasurface.Layer(0.4, Vacuum(), "groove", [bar])], 1.0)
    assert structure.lattice["x"][0] == 1.0 and structure.lattice["y"][1] == pytest.approx(0.05)
    with pytest.raises(ValueError, match="reserved"):
        metasurface.cell({"x": 1.0, "y": 1.0}, [metasurface.Layer(0.1, Vacuum(), "substrate")], 1.0)
    strip = P.polygon([(-1.2, -0.05), (1.2, 0.0), (1.2, 0.05), (-1.2, 0.0)])
    layer = metasurface.Layer(0.2, Vacuum(), "layer", [metasurface.Inclusion([strip], Isotropic(n=2.0), "strip")])
    with pytest.raises(ValueError, match="further than the neighbouring cells"):
        metasurface.cell({"x": 0.6, "y": 0.5}, [layer], 1.0)
