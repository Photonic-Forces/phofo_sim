"""The thin-film model (phofo_sim.physics.mechanics.film) against exact answers, as recorded in VALIDATION.md
("Thin films against exact answers").

1. A ribbon, the 10 µm string of the prestress checks as a film: the released stress, and the frequencies and
   dilution of its modes against the Euler-Bernoulli beam under tension and against the same string as a solid,
   over element orders, element sizes and the penalty of the plate form.
2. A clamped circular plate without stress: the exact Kirchhoff frequencies.
3. A clamped square membrane, 50 nm thick, under 1 GPa: the membrane frequency and the dilution of Yu, Purdy and
   Regal, PRL 108, 083603 (2012), against how finely the mesh resolves the bending at the clamped edge.

Under a minute on an office computer (4 threads); the fast ones of these are tests/test_film.py. It writes
what it prints to validation/film/results/film_<arguments>_<computer>_<date>.txt.

Run from the repository root, in the phofo_sim conda environment::

    python validation/film/run_film_checks.py
"""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tests"))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # validation/: run_output

import conftest  # noqa: E402, F401  (it puts the package on the path)
from run_output import start_output  # noqa: E402
from small_models import STRING  # noqa: E402
from test_film import EVEN, nitride, quarter  # noqa: E402
from test_prestress import FILM, LENGTH, NU, RHO, THICKNESS, WIDTH, E  # noqa: E402

from phofo_sim.benchmarks import stressed_beam  # noqa: E402
from phofo_sim.physics.mechanics import film  # noqa: E402

SOLID = {1: (29.3889, 7.478), 3: (95.9758, 3.570), 5: (182.322, 2.198)}  # the string as a solid, order 3: MHz, D_Q


def ribbon():
    """Part 1: the ribbon's released stress and modes 1, 3 and 5 against the beam under tension and the solid."""
    from netgen.occ import Rectangle

    print("1. Ribbon 10 µm x 200 nm x 100 nm, released from 1.1 GPa: modes 1, 3, 5 against the beam under tension")
    print(
        f"   {'order':>5} {'size':>5} {'at clamp':>8} {'penalty':>7} {'unknowns':>8} {'σ_xx mid':>9}   "
        + "   ".join(f"n={n}: f (MHz)  vs beam     D_Q  vs beam" for n in (1, 3, 5))
    )
    ends = lambda points: "outer" if all(abs(p[0] - LENGTH / 2) < 1e-9 for p in points) else "free"  # noqa: E731
    for order, size, clamp, penalty in (
        (2, 0.2, None, 8),
        (3, 0.2, None, 8),
        (4, 0.2, None, 8),
        (3, 0.1, 0.05, 8),
        (3, 0.2, None, 4),
        (3, 0.2, None, 32),
    ):
        shape = Rectangle(LENGTH / 2, WIDTH / 2).Face()
        sheet = quarter(shape, nitride(), THICKNESS, held=ends, size=size, clamp_size=clamp)
        released = film.release(sheet, quiet=True)
        stress = released.stress_at((0.5, 0.02))[0]
        modes = film.solve(
            sheet, near=20e6, n_modes=4, symmetry=EVEN, order=order, prestress=released, penalty=penalty, quiet=True
        )
        columns = [
            f"{mode.frequency.real / 1e6:>12.4f} "
            f"{mode.frequency.real / stressed_beam.frequency(n, stress, **STRING) - 1:>+8.3%} "
            f"{mode.dilution:>7.3f} {mode.dilution / stressed_beam.dilution(n, stress, **STRING) - 1:>+8.2%}"
            for mode, n in zip(modes, (1, 3, 5))
        ]
        at_clamp = f"{sheet.boundary_layer() / 2:.3f}" if clamp is None else f"{clamp:.3f}"
        print(
            f"   {order:>5} {size:>5} {at_clamp:>8} {penalty:>7} {modes.runs[0]['unknowns']:>8,} {stress / 1e6:>9.2f}   "
            + "   ".join(columns)
        )
    print(
        "   the same string as a solid (order 3): "
        + ", ".join(f"n={n}: {f} MHz, D_Q {d}" for n, (f, d) in SOLID.items())
    )
    print(f"   boundary layer of the film stress: {sheet.boundary_layer():.3f} µm; film stress {FILM / 1e6:.0f} MPa")


def circular_plate(radius=5.0, thickness=0.1):
    """Part 2: the first three modes of a clamped circular plate without stress against the exact Kirchhoff ones.

    Parameters
    ----------
    radius : float, default 5.0
        The radius of the plate, in µm.
    thickness : float, default 0.1
        Its thickness, in µm.
    """
    from netgen.occ import Circle, Rectangle

    print(f"\n2. Clamped circular plate, radius {radius:g} µm, {thickness * 1e3:g} nm thick, no stress")
    bending = np.sqrt(E * (thickness * 1e-6) ** 2 / (12 * (1 - NU**2) * RHO))
    exact = np.array([10.2158, 34.877, 39.771]) / (2 * np.pi * (radius * 1e-6) ** 2) * bending
    print(f"   exact (λ² = 10.2158, 34.877, 39.771): {', '.join(f'{f / 1e6:.4f}' for f in exact)} MHz")
    for order, size in ((3, 1.0), (3, 0.5), (4, 0.5), (3, 0.25)):
        shape = Circle((0, 0), radius).Face() * Rectangle(2 * radius, 2 * radius).Face()
        sheet = quarter(shape, nitride(None), thickness, size=size)
        modes = film.solve(sheet, near=20e6, n_modes=3, symmetry=EVEN, order=order, quiet=True)
        differences = ", ".join(f"{d:+.1e}" for d in modes.frequencies.real / exact - 1)
        print(f"   order {order}, size {size:>4}: {modes.runs[0]['unknowns']:>6,} unknowns, difference {differences}")


def square_membrane(side=60.0, thickness=0.05, stress=1e9):
    """Part 3: the fundamental of a clamped square membrane against the membrane frequency and Yu 2012's dilution.

    Over the size of the elements at the clamped edge, from 4 to 1/4 of the boundary layer.

    Parameters
    ----------
    side : float, default 60.0
        The side of the square, in µm.
    thickness : float, default 0.05
        Its thickness, in µm.
    stress : float, default 1e9
        The uniform stress in x and y, in Pa.
    """
    from netgen.occ import Rectangle

    print(
        f"\n3. Clamped square membrane, side {side:g} µm, {thickness * 1e3:g} nm thick, {stress / 1e9:g} GPa in x and y"
    )
    small = thickness / side * np.sqrt(E / (3 * stress * (1 - NU**2)))
    membrane = np.sqrt(stress / RHO) / (np.sqrt(2) * side * 1e-6)
    dilution = 1 / (small + np.pi**2 * small**2 / 2)
    layer = thickness * np.sqrt(E / (12 * (1 - NU**2) * stress))
    print(
        f"   λ = {small:.5f}: f_11 = {membrane / 1e6:.4f} MHz as a membrane, (1 + λ) more with the clamped edge; "
        f"D_Q = 1 / (λ + π² λ² / 2) = {dilution:.2f} (Yu 2012); boundary layer {layer:.3f} µm"
    )
    print(f"   {'elements at the clamp':>22} {'elements':>9} {'f (MHz)':>9} {'vs (1 + λ)':>11} {'D_Q':>8} {'vs Yu':>8}")
    for clamp in (4 * layer, 2 * layer, layer, layer / 2, layer / 4):
        sheet = quarter(Rectangle(side / 2, side / 2).Face(), nitride(stress), thickness, size=6.0, clamp_size=clamp)
        mode = film.solve(sheet, near=6e6, n_modes=1, symmetry=EVEN, prestress=(stress, stress, 0), quiet=True)[0]
        print(
            f"   {clamp / layer:>13.2f} layers {sheet.mesh.ne:>9,} {mode.frequency.real / 1e6:>9.4f} "
            f"{mode.frequency.real / (membrane * (1 + small)) - 1:>+11.3%} {mode.dilution:>8.2f} "
            f"{mode.dilution / dilution - 1:>+8.2%}"
        )


if __name__ == "__main__":
    start_output("film", __file__)
    ribbon()
    circular_plate()
    square_membrane()
