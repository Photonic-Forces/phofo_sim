"""Thin films (phofo_sim.physics.mechanics.film): the plane-stress release, the modes of the stressed plate and their dilution,
against exact answers.

  - a ribbon (the string of test_prestress.py as a film): σ (1 − ν) after release, and the modes and dilution of
    the Euler-Bernoulli beam under tension
  - a clamped circular plate without stress: the exact Kirchhoff frequencies
  - a clamped square membrane under a uniform stress: the membrane frequency, and the dilution of Yu, Purdy and
    Regal, PRL 108, 083603 (2012)
"""

import numpy as np
import pytest
from small_models import NITRIDE_E as E
from small_models import NITRIDE_FILM as FILM
from small_models import NITRIDE_NU as NU
from small_models import NITRIDE_RHO as RHO
from small_models import STRING
from small_models import STRING_LENGTH as LENGTH
from small_models import STRING_THICKNESS as THICKNESS
from small_models import STRING_WIDTH as WIDTH

from phofo_sim.benchmarks import stressed_beam
from phofo_sim.materials import Isotropic, Silicon
from phofo_sim.messages import SimulationWarning
from phofo_sim.physics.mechanics import film

EVEN = {"x": "symmetric", "y": "symmetric"}


def quarter(shape, material, thickness, held=True, **options):
    """A film from the quarter x, y > 0 of an outline that is symmetric in both: the edges on x = 0 and y = 0 are
    mirror lines, the others held ("outer") or free."""
    film.name_mirror_edges(shape, ("x", "y"))
    for edge in shape.edges:
        if not edge.name:
            points = [vertex.p for vertex in edge.vertices]
            edge.name = held(points) if callable(held) else ("outer" if held else "free")
    return film.from_face(shape, material, thickness, mirrors=("x", "y"), **options)


def nitride(film_stress=FILM):
    return Isotropic("SiN", n=2.0, E=E, nu=NU, rho=RHO, film_stress=film_stress)


@pytest.fixture(scope="module")
def ribbon():
    """A quarter of the doubly clamped string of test_prestress.py as a film, and its release."""
    from netgen.occ import Rectangle

    ends = lambda points: "outer" if all(abs(p[0] - LENGTH / 2) < 1e-9 for p in points) else "free"  # noqa: E731
    sheet = quarter(Rectangle(LENGTH / 2, WIDTH / 2).Face(), nitride(), THICKNESS, held=ends, size=0.2)
    return sheet, film.release(sheet, quiet=True)


def test_the_plane_stress_stiffness_of_an_isotropic_and_of_a_cubic_material():
    q = film.plane_stress_stiffness(nitride().stiffness)
    assert q[0, 0] == pytest.approx(E / (1 - NU**2), rel=1e-12)
    assert q[0, 1] == pytest.approx(NU * E / (1 - NU**2), rel=1e-12)
    assert q[2, 2] == pytest.approx(E / (2 * (1 + NU)), rel=1e-12)
    c11, c12, c44 = 166e9, 64e9, 80e9
    q = film.plane_stress_stiffness(Silicon(stiffness=(c11, c12, c44)).stiffness)
    assert q[0, 0] == pytest.approx(c11 - c12**2 / c11, rel=1e-12) and q[2, 2] == pytest.approx(c44, rel=1e-12)


def test_the_modes_of_a_released_ribbon_are_those_of_a_beam_under_tension(ribbon):
    """The released ribbon keeps its stress along it, σ (1 − ν), and none across; its modes and their dilution are
    those of the Euler-Bernoulli beam under that tension."""
    sheet, released = ribbon
    stress = released.stress_at((0.5, 0.02))
    assert stress[0] == pytest.approx(FILM * (1 - NU), rel=3e-3)  # the clamped ends raise it a little
    assert np.abs(stress[1:]).max() < 1e-6 * FILM
    assert released.info["residual"] < 1e-8
    assert 0 < released.largest_displacement < 1e-3
    assert "mean, after" in released.table()
    assert sheet.mass == pytest.approx(RHO * LENGTH * WIDTH * THICKNESS * 1e-18, rel=1e-9)
    stress = stress[0]
    modes = film.solve(sheet, near=20e6, n_modes=3, symmetry=EVEN, prestress=released, quiet=True)
    for mode, n in zip(modes, (1, 3)):
        assert mode.frequency.real == pytest.approx(stressed_beam.frequency(n, stress, **STRING), rel=2e-3)
        assert mode.dilution == pytest.approx(stressed_beam.dilution(n, stress, **STRING), rel=1e-2)
    assert modes[0].effective_mass == pytest.approx(0.4 * sheet.mass, rel=0.1)  # a clamped beam's first mode
    assert "D_Q" in modes.table() and modes.prestress is released
    uniform = film.solve(sheet, near=20e6, n_modes=3, symmetry=EVEN, prestress=(stress, 0, 0), quiet=True)
    assert uniform.frequencies.real[:2] == pytest.approx(modes.frequencies.real[:2], rel=1e-3)
    plain = film.solve(sheet, near=5e6, n_modes=2, symmetry=EVEN, quiet=True)
    assert plain[0].frequency.real < 0.4 * modes[0].frequency.real and plain[0].dilution is None


def test_a_free_square_shrinks_as_the_green_lagrange_strain_says_when_released_nonlinearly():
    """A film held only by its mirror lines relaxes all of its stress. Linear: u = ε x with Q ε = −σ0, so
    ε = −σ0 (1 − ν) / E. Nonlinear: the Green-Lagrange strain takes that value, u' + u'² / 2 = ε."""
    from netgen.occ import Rectangle

    side = 10.0
    sheet = quarter(Rectangle(side, side).Face(), nitride(), THICKNESS, held=False, size=2.0)
    strain = -FILM * (1 - NU) / E
    linear = film.release(sheet, nonlinear=False, quiet=True)
    nonlinear = film.release(sheet, quiet=True)
    assert linear.displacement_at((side, side)) == pytest.approx([strain * side] * 2, rel=1e-9)
    exact = (np.sqrt(1 + 2 * strain) - 1) * side
    assert nonlinear.displacement_at((side, side)) == pytest.approx([exact] * 2, rel=1e-9)
    assert abs(exact / (strain * side) - 1) > 1e-3  # the two differ by about the strain
    for released in (linear, nonlinear):
        assert np.abs(released.stress_at((side / 2, side / 3))).max() < 1e-6 * FILM
    assert nonlinear.nonlinear and len(nonlinear.info["newton"]) <= 5 and "nonlinear" in nonlinear.table()


def test_a_ribbon_released_nonlinearly_keeps_the_linear_stress(ribbon):
    """A clamped string does not rotate in its plane: the nonlinear release leaves the same stress and modes."""
    sheet, released = ribbon
    linear_release = film.release(sheet, nonlinear=False, quiet=True)
    assert released.nonlinear and not linear_release.nonlinear
    assert released.stress_at((0.5, 0.02)) == pytest.approx(linear_release.stress_at((0.5, 0.02)), rel=1e-4, abs=1e-3)
    modes = film.solve(sheet, near=20e6, n_modes=1, symmetry=EVEN, prestress=released, quiet=True)
    linear = film.solve(sheet, near=20e6, n_modes=1, symmetry=EVEN, prestress=linear_release, quiet=True)
    assert modes[0].frequency.real == pytest.approx(linear[0].frequency.real, rel=5e-5)  # 848.52 → 848.54 MPa
    assert modes[0].dilution == pytest.approx(linear[0].dilution, rel=1e-4)


def test_a_mindlin_ribbon_is_closer_to_the_beam_than_a_kirchhoff_one(ribbon):
    """Mode 1 against the beam under tension: Kirchhoff +0.10%, Mindlin +0.008%, the 3D solid +0.016%
    (VALIDATION.md, "Stressed films: Mindlin plates and a nonlinear release")."""
    sheet, released = ribbon
    stress = released.stress_at((0.5, 0.02))[0]
    beam = stressed_beam.frequency(1, stress, **STRING)
    kirchhoff = film.solve(sheet, near=20e6, n_modes=1, symmetry=EVEN, prestress=released, quiet=True)[0]
    modes = film.solve(sheet, near=20e6, n_modes=1, symmetry=EVEN, prestress=released, plate="mindlin", quiet=True)
    mindlin = modes[0]
    assert abs(mindlin.frequency.real / beam - 1) < 3e-4 < abs(kirchhoff.frequency.real / beam - 1)
    assert mindlin.dilution == pytest.approx(stressed_beam.dilution(1, stress, **STRING), rel=1e-2)
    assert mindlin.dilution == pytest.approx(kirchhoff.dilution, rel=1e-2)
    assert mindlin.effective_mass == pytest.approx(kirchhoff.effective_mass, rel=1e-2)
    assert abs(mindlin.field(sheet.mesh(0.01, 0.01))) == pytest.approx(1, rel=1e-2)  # w, largest in the middle
    assert "Mindlin" in modes.table()
    with pytest.raises(ValueError, match="locks"):
        film.solve(sheet, near=20e6, symmetry=EVEN, order=2, plate="mindlin", quiet=True)
    with pytest.raises(ValueError, match="plate is one of"):
        film.solve(sheet, near=20e6, symmetry=EVEN, plate="reissner", quiet=True)


def test_a_clamped_circular_plate_without_stress():
    """f = λ² / (2π a²) √(D / ρh), with λ² = 10.2158 for the first mode and 34.877 for the one with two nodal
    diameters: the two lowest that are even in x and in y."""
    from netgen.occ import Circle, Rectangle

    radius, thickness = 5.0, 0.1
    shape = Circle((0, 0), radius).Face() * Rectangle(2 * radius, 2 * radius).Face()
    sheet = quarter(shape, nitride(None), thickness, size=0.5)
    modes = film.solve(sheet, near=10e6, n_modes=2, symmetry=EVEN, quiet=True)
    bending = np.sqrt(E * (thickness * 1e-6) ** 2 / (12 * (1 - NU**2) * RHO))
    exact = np.array([10.2158, 34.877]) / (2 * np.pi * (radius * 1e-6) ** 2) * bending
    assert modes.frequencies.real == pytest.approx(exact, rel=1e-3)


def test_a_clamped_square_membrane_under_a_uniform_stress():
    """Side a = 60 µm, 50 nm thick, 1 GPa: f_11 = √(σ/ρ) / (√2 a) but for 2% of bending at the edge, and
    D_Q = 1 / (λ + π² λ² / 2) with λ = (h/a) √(E / 3σ(1 − ν²)) (Yu 2012, Eq. 3 for the 1,1 mode). Along the clamp
    elements of the boundary layer, twice from_face's default, growing faster: D_Q 0.5% off (0.7% with the
    defaults, which take 2.5 times as long)."""
    from netgen.occ import Rectangle

    side, thickness, stress = 60.0, 0.05, 1e9
    material = nitride(stress)
    sheet = quarter(Rectangle(side / 2, side / 2).Face(), material, thickness, size=6.0,
                    clamp_size=film.boundary_layer(material, thickness), grading=0.5)  # fmt: skip
    modes = film.solve(sheet, near=6e6, n_modes=1, symmetry=EVEN, prestress=(stress, stress, 0), quiet=True)
    small = thickness / side * np.sqrt(E / (3 * stress * (1 - NU**2)))
    membrane = np.sqrt(stress / RHO) / (np.sqrt(2) * side * 1e-6)
    assert modes[0].frequency.real == pytest.approx(membrane * (1 + small), rel=2e-3)
    assert modes[0].dilution == pytest.approx(1 / (small + np.pi**2 * small**2 / 2), rel=3e-2)
    assert modes[0].effective_mass == pytest.approx(sheet.mass / 4, rel=2e-2)


def test_a_film_is_checked(ribbon):
    """Refused: a release without film stress, a prestress of another film, undeclared or unnamed mirror lines, a
    film that nothing holds. Under 2 GPa of compression the ribbon buckles: ω² < 0, and a warning says so."""
    from netgen.occ import Rectangle

    sheet, released = ribbon
    with pytest.raises(ValueError, match="has no film stress"):
        film.release(film.Plate(sheet.mesh, nitride(None), THICKNESS, mirrors=("x", "y")), quiet=True)
    with pytest.raises(ValueError, match="made on another film"):
        other = film.Plate(sheet.mesh, nitride(), THICKNESS, mirrors=("x", "y"))
        film.solve(other, near=20e6, symmetry=EVEN, prestress=released, quiet=True)
    with pytest.raises(ValueError, match="declares the mirror lines"):
        film.Plate(sheet.mesh, nitride(), THICKNESS)
    with pytest.raises(ValueError, match="names each mirror line"):
        film.solve(sheet, near=20e6, symmetry={"x": "symmetric"}, quiet=True)
    loose = film.from_face(Rectangle(1.0, 1.0).Face(), nitride(), THICKNESS)
    with pytest.raises(ValueError, match="Nothing holds this film"):
        film.release(loose, quiet=True)
    with pytest.warns(SimulationWarning, match="negative eigenvalue"):
        film.solve(sheet, near=1e6, n_modes=2, symmetry=EVEN, prestress=(-2e9, 0, 0), quiet=True)
