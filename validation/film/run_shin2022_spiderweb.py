"""The spiderweb of Shin, Cupertino, de Jong, Steeneken, Bessa and Norte, Adv. Mater. 34, 2106248 (2022), on the
thin-film model, against the paper's simulation and measurement (VALIDATION.md, "Shin 2022 spiderweb").

The optimised design of the paper's Table I: a square web 3 mm from corner to corner, 50 nm of silicon nitride.
Four radial beams run from the centre to the corners (1 µm wide up to the inner ring, 1.05 µm between the rings,
4 µm from the outer ring to the frame); two rings of straight lateral beams join them, the inner one 1 µm wide at
1.21 mm from the centre, the outer one 2.46 µm wide at 1.48 mm; a strip of 2 µm of nitride overhangs the frame and
is fixed on its outer edge; every corner of a junction is rounded with 1 µm. E = 250 GPa, ν = 0.23,
ρ = 3100 kg/m³, film stress 1.07 GPa, intrinsic Q_0 = 6900 · t / 100 nm = 3450.

The paper's own model is built as ours: plate elements, a static release of the film stress, then the modes, and
Q_m / Q_0 = W_tension / W_bending. Its optimised mode (the inner ring's beams move, the radial beams twist, the
centre and the frame stand still): 134.9 kHz with Q_m = 1.75e9 simulated, 133.6 kHz with 1.82e9 measured, so
D_Q = 5.1e5 and 5.3e5. The fundamental: 81.8 kHz with Q = 2.8e7 measured (D_Q = 8.1e3); simulated only in a plot,
about 82.6 kHz and 1.9e7.

What the paper does not say, and this script chooses: the 3 mm run to the fixed edge of the overhang, and l1 and
l2 to where the centre lines of the beams cross. Both are 1 to 2 µm in more than a millimetre.

The model is a quarter, the radial beams along the x and y axes, which are mirror lines. The optimised mode is
odd in both (a radial beam that twists has w = 0 on its centre line); the fundamental is even in both.

The base case takes about a minute on an office computer (4 threads), the whole script about fifteen. It writes
what it prints to validation/film/results/shin2022_<arguments>_<computer>_<date>.txt.

Run from the repository root, in the phofo_sim conda environment::

    python validation/film/run_shin2022_spiderweb.py
"""

import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tests"))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # validation/: run_output

import conftest  # noqa: E402, F401  (it puts the package on the path)
from run_output import start_output  # noqa: E402

from phofo_sim.geom import primitives as P  # noqa: E402
from phofo_sim.materials import Isotropic  # noqa: E402
from phofo_sim.physics.mechanics import film  # noqa: E402

SPAN, THICKNESS = 3000.0, 0.05  # µm: corner to corner; the film
INNER_RADIAL, RADIAL, OUTER_RADIAL = 1.0, 1.05, 4.0  # µm: widths of a radial beam, from the centre outwards
INNER_RING, OUTER_RING = (1.0, 1210.0), (2.46, 1480.0)  # µm: width of a ring's beams, its distance from the centre
OVERHANG, FILLET = 2.0, 1.0  # µm
E, NU, RHO, STRESS = 250e9, 0.23, 3100.0, 1.07e9
Q_INTRINSIC = 6900 * THICKNESS / 0.1
FREQUENCY_WINDOW = (60e3, 200e3)  # Hz
FINE_NEAR_CORNER = 30.0  # µm of the fixed edge beside a radial beam's end that gets the fine elements

# kHz and Q: the paper's simulation and measurement (BENCHMARK_DATA.md)
OPTIMISED = dict(simulated=(134.9, 1.75e9), measured=(133.6, 1.824e9))
FUNDAMENTAL = dict(simulated=(82.6, 1.9e7), measured=(81.8, 2.8e7))  # simulated: read off Fig. 6B


def spiderweb(size=1.0, joint=0.3, fillet=FILLET, span=SPAN, clamp=None):
    """A quarter of the web as a Film, the radial beams along the x and y axes.

    Parameters
    ----------
    size : float, default 1.0
        The largest element, in µm.
    joint : float, default 0.3
        The element size along the fillets of the junctions, in µm.
    fillet : float, default FILLET
        The radius of the fillets, in µm.
    span : float, default SPAN
        Corner to corner of the fixed edge, in µm.
    clamp : float, optional
        The element size on the fixed edge beside the radial beams' ends, in µm. Default: half the boundary layer.

    Returns
    -------
    Film
        The quarter, fixed ("outer") on the outer edge of the overhang, with the x and y axes as mirror lines.
    """
    reach, root2 = span / 2, np.sqrt(2)
    (w1, l1), (w2, l2) = INNER_RING, OUTER_RING
    edge_in = reach - OVERHANG * root2  # x + y on the inner edge of the overhang
    a, b, c = INNER_RADIAL / 2, RADIAL / 2, OUTER_RADIAL / 2
    low1, high1 = l1 - w1 / root2, l1 + w1 / root2  # x + y on the two edges of the inner ring's beam
    low2, high2 = l2 - w2 / root2, l2 + w2 / root2
    near = FINE_NEAR_CORNER / root2
    outline = P.polygon([(0, 0), (reach, 0), (reach - near, near), (near, reach - near), (0, reach)]).face()
    openings = [
        P.polygon([(a, a), (low1 - a, a), (a, low1 - a)], fillet),  # inside the inner ring
        P.polygon([(high1 - b, b), (low2 - b, b), (b, low2 - b), (b, high1 - b)], fillet),  # between the rings
        P.polygon([(high2 - c, c), (edge_in - c, c), (c, edge_in - c), (c, high2 - c)], fillet),  # outside them
    ]
    shape = outline
    for opening in openings:
        shape = shape - opening.face()
    nitride = Isotropic("SiN", n=2.0, E=E, nu=NU, rho=RHO, film_stress=STRESS)
    layer = THICKNESS * np.sqrt(E / (12 * (1 - NU**2) * STRESS))
    film.name_mirror_edges(shape, ("x", "y"))
    for edge in shape.edges:
        if edge.name:  # on a mirror line
            continue
        points = np.array([[vertex.p[0], vertex.p[1]] for vertex in edge.vertices])
        length = np.linalg.norm(points[0] - points[1])
        if np.all(np.abs(points.sum(axis=1) - reach) < 1e-6):
            edge.name = "outer"
            if length < 1.5 * FINE_NEAR_CORNER:
                edge.maxh = clamp or layer / 2
        else:
            edge.name = "free"
            if length < 2.5 * fillet:  # a fillet: its ends are at most √2 radii apart, in a corner of 45° 1.85
                edge.maxh = joint
    return film.from_face(shape, nitride, THICKNESS, mirrors=("x", "y"), size=size, clamp_size=size, name="spiderweb")


def solve(order=3, release_order=3, window=FREQUENCY_WINDOW, **geometry):
    """A web, its release and its modes in the window, all four classes.

    Parameters
    ----------
    order : int, default 3
        The element order of the modes.
    release_order : int, default 3
        The element order of the release.
    window : (float, float), default FREQUENCY_WINDOW
        (f_low, f_high) in Hz: every mode in it.
    **geometry
        For `spiderweb`.

    Returns
    -------
    sheet : Film
        The web.
    released : FilmRelease
        Its release (film.release).
    modes : FilmModes
        Its modes in the window.
    """
    sheet = spiderweb(**geometry)
    released = film.release(sheet, order=release_order, quiet=True)
    modes = film.solve(sheet, window=window, n_modes=12, order=order, prestress=released, quiet=True)
    return sheet, released, modes


def the_two(modes):
    """The fundamental and the optimised mode among a web's modes.

    Parameters
    ----------
    modes : iterable of FilmMode
        Modes of the web, such as a FilmModes, with modes even in both mirror lines and modes odd in both.

    Returns
    -------
    fundamental : FilmMode
        The lowest mode that is even in both mirror lines.
    optimised : FilmMode
        The mode of the highest dilution among those odd in both.
    """
    even = [m for m in modes if set(m.symmetry.values()) == {"symmetric"}]
    odd = [m for m in modes if set(m.symmetry.values()) == {"antisymmetric"}]
    return min(even, key=lambda m: m.frequency.real), max(odd, key=lambda m: m.dilution)


def base_case():
    """Part 1: the web, its release and its modes, the fundamental and the optimised mode against the paper."""
    print(
        f"1. Spiderweb, {SPAN / 1e3:g} mm, {THICKNESS * 1e3:g} nm thick, film stress {STRESS / 1e9:g} GPa, released; "
        f"Q_0 = {Q_INTRINSIC:.0f}"
    )
    started = time.perf_counter()
    sheet, released, modes = solve()
    (_, l1), (_, l2) = INNER_RING, OUTER_RING
    print(
        f"   {sheet.mesh.ne:,} elements, {modes.runs[0]['unknowns']:,} unknowns per class; mass {sheet.mass * 1e12:.3f} ng"
    )
    print("   " + released.table().replace("\n", "\n   "))
    along = lambda point: released.stress_at(point)  # noqa: E731
    diagonal = lambda s: (s / 2, s / 2)  # noqa: E731  the middle of a ring's beam, on its centre line x + y = s
    ring1, ring2 = along(diagonal(l1)), along(diagonal(l2))
    tension = lambda s: (s[0] + s[1]) / 2 - s[2]  # noqa: E731  the stress along a beam at 135°
    print(
        f"   stress along the beams (MPa): radial {along((l1 / 2, 0.2))[0] / 1e6:.0f} inside the inner ring, "
        f"{along(((l1 + l2) / 2, 0.2))[0] / 1e6:.0f} between the rings, {along((l2 + 8, 0.5))[0] / 1e6:.0f} outside; "
        f"inner ring {tension(ring1) / 1e6:.0f}, outer ring {tension(ring2) / 1e6:.0f}"
    )
    fundamental, optimised = the_two(modes)
    print(
        f"   {'':12} {'f (kHz)':>9} {'paper, sim.':>12} {'difference':>10} {'measured':>9} {'difference':>10} {'D_Q':>10} {'Q = D_Q Q_0':>12} {'paper, sim.':>12} {'ratio':>6} {'measured':>9} {'ratio':>6}"
    )
    for name, mode, paper in (("fundamental", fundamental, FUNDAMENTAL), ("optimised", optimised, OPTIMISED)):
        f, q = mode.frequency.real / 1e3, mode.dilution * Q_INTRINSIC
        (fs, qs), (fm, qm) = paper["simulated"], paper["measured"]
        print(
            f"   {name:12} {f:>9.2f} {fs:>12.1f} {f / fs - 1:>+10.2%} {fm:>9.1f} {f / fm - 1:>+10.2%} {mode.dilution:>10.4g} "
            f"{q:>12.3g} {qs:>12.3g} {q / qs:>6.2f} {qm:>9.3g} {q / qm:>6.2f}"
        )
    print(
        f"   all modes from {FREQUENCY_WINDOW[0] / 1e3:g} to {FREQUENCY_WINDOW[1] / 1e3:g} kHz (class in x, y: s even, a odd; f in kHz; Q = D_Q Q_0):"
    )
    for mode in modes:
        label = "".join(kind[0] for kind in mode.symmetry.values())
        print(
            f"     {label}  {mode.frequency.real / 1e3:>8.2f}  D_Q {mode.dilution:>10.4g}  Q {mode.dilution * Q_INTRINSIC:>9.3g}  "
            f"m_eff {mode.effective_mass * 1e15:>8.1f} pg"
        )
    print(f"   ({time.perf_counter() - started:.0f} s)")


def convergence():
    """Part 2: the fundamental and the optimised mode over the mesh and the element orders."""
    print("\n2. Mesh and element order: the fundamental and the optimised mode")
    print(
        f"   {'order':>5} {'release':>7} {'largest':>7} {'joints':>6} {'elements':>9} {'fundamental (kHz)':>18} {'D_Q':>9} "
        f"{'optimised (kHz)':>16} {'D_Q':>10}"
    )
    odd = {"x": "antisymmetric", "y": "antisymmetric"}
    even = {"x": "symmetric", "y": "symmetric"}
    for order, release_order, size, joint in (
        (3, 3, 2.0, 0.3),
        (3, 3, 1.0, 0.3),
        (3, 3, 0.5, 0.3),
        (3, 3, 1.0, 0.6),
        (3, 3, 1.0, 0.15),
        (4, 3, 1.0, 0.3),
        (3, 4, 1.0, 0.3),
        (3, 2, 1.0, 0.3),
    ):
        sheet = spiderweb(size=size, joint=joint)
        released = film.release(sheet, order=release_order, quiet=True)
        low = film.solve(sheet, near=82e3, n_modes=2, symmetry=even, order=order, prestress=released, quiet=True)
        high = film.solve(
            sheet, window=(125e3, 145e3), n_modes=6, symmetry=odd, order=order, prestress=released, quiet=True
        )
        fundamental, optimised = min(low, key=lambda m: m.frequency.real), max(high, key=lambda m: m.dilution)
        print(
            f"   {order:>5} {release_order:>7} {size:>7g} {joint:>6g} {sheet.mesh.ne:>9,} {fundamental.frequency.real / 1e3:>18.3f} "
            f"{fundamental.dilution:>9.0f} {optimised.frequency.real / 1e3:>16.3f} {optimised.dilution:>10.4g}",
            flush=True,
        )
    print("   largest: the largest element (µm); joints: the element size along the fillets (µm)")


def variants():
    """Part 3: what the choices (fillets, where the 3 mm end) do to the fundamental and the optimised mode."""
    print("\n3. What the choices do")
    print(f"   {'':46} {'fundamental (kHz)':>18} {'D_Q':>9} {'optimised (kHz)':>16} {'D_Q':>10}")
    odd = {"x": "antisymmetric", "y": "antisymmetric"}
    even = {"x": "symmetric", "y": "symmetric"}
    cases = {
        "as above": {},
        "fillets of 0.5 µm": dict(fillet=0.5, joint=0.15),
        "fillets of 2 µm": dict(fillet=2.0),
        "3 mm to the inner edge of the overhang": dict(span=SPAN + 2 * OVERHANG * np.sqrt(2)),
    }
    for name, changes in cases.items():
        sheet = spiderweb(**changes)
        released = film.release(sheet, quiet=True)
        low = film.solve(sheet, near=82e3, n_modes=2, symmetry=even, prestress=released, quiet=True)
        high = film.solve(sheet, window=(125e3, 145e3), n_modes=6, symmetry=odd, prestress=released, quiet=True)
        fundamental, optimised = min(low, key=lambda m: m.frequency.real), max(high, key=lambda m: m.dilution)
        print(
            f"   {name:46} {fundamental.frequency.real / 1e3:>18.3f} {fundamental.dilution:>9.0f} "
            f"{optimised.frequency.real / 1e3:>16.3f} {optimised.dilution:>10.4g}",
            flush=True,
        )


if __name__ == "__main__":
    start_output("shin2022", __file__)
    base_case()
    convergence()
    variants()
