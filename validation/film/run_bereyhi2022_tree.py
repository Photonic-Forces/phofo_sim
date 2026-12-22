"""The binary-tree beam of Bereyhi et al., Nat. Commun. 13, 3097 (2022), Fig. 3, on the thin-film model, against the
authors' own simulation, the measured spectrum and the printed Q (VALIDATION.md, "Bereyhi 2022 tree").

Two binary trees joined at their trunk, in 20 nm of silicon nitride: a central segment of 2 l0 = 2000 µm, then four
generations of branches of 600, 360, 216 and 129.6 µm, each at 60° from the continuation of its parent, all 2 µm
wide; 32 tips, each held by a pad. With 60° and one width the tension is the same in every segment, so the release
leaves σ_dep (1 − ν) everywhere and no junction moves; the mode's slope halves at every junction (the paper's
"soft clamping" by hierarchy). ρ = 3100 kg/m³, E = 250 GPa, ν = 0.23, σ_dep = 1.03 GPa (Methods; 1.0 GPa in the main
text), Q_int = 2600.

The dimensions are those of the mask in the paper's data set (Zenodo, DOI 10.5281/zenodo.5873961,
MJB_FR14_20201127.gds; BENCHMARK_DATA.md): the junctions are drawn with sharp corners, and each tip is taken as
clamped where it reaches its pad. The references:

- the authors' simulated table of the same data set (N4_Theta_60_L0_1000um_Eigenfrequencies.txt): the out-of-plane
  modes below 300 kHz with their effective masses. Its stress is not stated; its frequencies are those of
  1.0 GPa (part 1)
- six peaks of the measured spectrum, read off Fig. 3d
- printed: predicted 82.5 kHz and Q = 3.0e8, measured 82 kHz and Q = 2.8e8: D_Q = 1.15e5 and 1.08e5

The model is a quarter: the trunk along the x axis, which is a mirror line, as is the y axis through its middle.

A few minutes on an office computer (4 threads). It writes what it prints to
validation/film/results/bereyhi2022_<arguments>_<computer>_<date>.txt.

Run from the repository root, in the phofo_sim conda environment::

    python validation/film/run_bereyhi2022_tree.py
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

HALF_TRUNK, RATIO, ANGLE, GENERATIONS, WIDTH, THICKNESS = 1000.0, 0.6, np.radians(60), 4, 2.0, 0.02  # µm
E, NU, RHO, Q_INTRINSIC = 250e9, 0.23, 3100.0, 2600.0
STRESS_METHODS, STRESS_TEXT = 1.03e9, 1.0e9  # σ_dep: the paper's Methods, and its main text
FREQUENCY_WINDOW = (60e3, 300e3)  # Hz

# the authors' simulated table, out of plane, below 300 kHz: f (kHz), m_eff (pg)
TABLE = [(80.78, 226.7), (127.59, 41.3), (132.34, 383.9), (175.31, 565.0), (225.25, 431.0), (225.25, 431.0)]
TABLE += [(237.48, 243.2), (255.17, 41.3), (285.94, 441.3)]
PEAKS = [81.7, 134.4, 178.1, 229.4, 241.3, 290.9]  # kHz, the measured spectrum of Fig. 3d, read off
PRINTED = dict(predicted=(82.5, 3.0e8), measured=(82.0, 2.8e8))


def centre_lines():
    """The centre line of every segment of the whole tree, and the tips' end points.

    Returns
    -------
    lines : list of (ndarray, ndarray, int)
        (start, end, generation) of each segment: its end points (x, y) in µm, and its generation, 0 for the trunk.
    tips : ndarray of float, shape (32, 2)
        The end point of each tip, in µm.
    """
    lines, tips = [(np.array([-HALF_TRUNK, 0.0]), np.array([HALF_TRUNK, 0.0]), 0)], []

    def grow(start, direction, generation):
        for sign in (1, -1):
            angle = direction + sign * ANGLE
            end = start + HALF_TRUNK * RATIO**generation * np.array([np.cos(angle), np.sin(angle)])
            lines.append((start, end, generation))
            if generation == GENERATIONS:
                tips.append(end)
            else:
                grow(end, angle, generation + 1)

    grow(lines[0][1], 0.0, 1)
    grow(lines[0][0], np.pi, 1)
    return lines, np.array(tips)


def outline(fillet):
    """The quarter x, y > 0 of the tree's outline.

    Parameters
    ----------
    fillet : float
        The fillet radius at the corners of the junctions, in µm; 0 for sharp corners.

    Returns
    -------
    points : ndarray of float, shape (N, 2)
        The corner points of the quarter, anticlockwise, in µm.
    radii : list of float
        The fillet radius of each: `fillet` at the corners of the junctions and 0 elsewhere.
    at_junction : ndarray of bool, shape (N,)
        Which of them are junction corners.
    whole : gdstk.Polygon
        The outline of the whole tree.
    """
    import gdstk

    lines, _ = centre_lines()
    over = WIDTH / 2 * np.tan(np.radians(30))  # a strip runs this far past a junction, into the other two
    strips = []
    for start, end, generation in lines:
        along = (end - start) / np.linalg.norm(end - start)
        across = np.array([-along[1], along[0]]) * WIDTH / 2
        a = start - along * over if generation else start
        b = end + along * over if generation < GENERATIONS else end
        strips.append(gdstk.Polygon([a - across, b - across, b + across, a + across]))
    whole = gdstk.boolean(strips, [], "or", precision=1e-6)
    assert len(whole) == 1, f"the tree is not one piece: {len(whole)}"
    reach = 3 * HALF_TRUNK
    quarter = gdstk.boolean(whole, gdstk.rectangle((0, 0), (reach, reach)), "and", precision=1e-6)
    assert len(quarter) == 1, f"the quarter is not one piece: {len(quarter)}"
    points = np.array(quarter[0].points)
    if np.sum(points[:, 0] * np.roll(points[:, 1], -1) - np.roll(points[:, 0], -1) * points[:, 1]) < 0:
        points = points[::-1]
    kept = []  # without repeated points and points on a straight line
    for i, point in enumerate(points):
        before, after = points[i - 1] - point, points[(i + 1) % len(points)] - point
        if np.linalg.norm(before) > 1e-6 and abs(before[0] * after[1] - before[1] * after[0]) > 1e-9:
            kept.append(point)
    points = np.array(kept)
    at_junction = []
    for i, point in enumerate(points):
        before, after = point - points[i - 1], points[(i + 1) % len(points)] - point
        reflex = before[0] * after[1] - before[1] * after[0] < 0  # the film turns inwards: a junction's corner
        at_junction.append(bool(reflex and point[0] > 1e-6 and point[1] > 1e-6))
    radii = [fillet if junction else 0.0 for junction in at_junction]
    return points, radii, np.array(at_junction), whole[0]


def tree(film_stress=STRESS_METHODS, size=2.0, corner=0.03, fillet=0.0, clamp=None):
    """A quarter of the tree as a Film.

    Parameters
    ----------
    film_stress : float, default STRESS_METHODS
        The film stress σ_dep of the nitride before release, in Pa.
    size : float, default 2.0
        The largest element, in µm.
    corner : float, default 0.03
        The element size at the corners of the junctions (sharp, or along their fillets of radius `fillet`), in µm.
    fillet : float, default 0.0
        The fillet radius at the corners of the junctions, in µm; 0 for sharp corners.
    clamp : float, optional
        The element size at the tips, where they reach their pads, in µm. Default: half the boundary layer.

    Returns
    -------
    Film
        The quarter, clamped ("outer") at the tips, with the x and y axes as mirror lines.
    """
    points, radii, at_junction, _ = outline(fillet)
    shape = P.polygon([tuple(point) for point in points], radii).face()
    _, tips = centre_lines()
    nitride = Isotropic("SiN", n=2.0, E=E, nu=NU, rho=RHO, film_stress=film_stress)
    layer = THICKNESS * np.sqrt(E / (12 * (1 - NU**2) * film_stress))
    film.name_mirror_edges(shape, ("x", "y"))
    for edge in shape.edges:
        if edge.name:  # on a mirror line
            continue
        ends = np.array([[vertex.p[0], vertex.p[1]] for vertex in edge.vertices])
        length = np.linalg.norm(ends[0] - ends[1])
        if np.min(np.linalg.norm(tips - ends.mean(axis=0), axis=1)) < 1e-3:
            edge.name = "outer"  # the end of a tip: where it reaches its pad
            edge.maxh = clamp or layer / 2
        else:
            edge.name = "free"
            if fillet and length < 2.5 * fillet:
                edge.maxh = corner
    if not fillet:  # sharp corners: fine elements around each
        for vertex in shape.vertices:
            position = np.array([vertex.p[0], vertex.p[1]])
            if np.min(np.linalg.norm(points[at_junction] - position, axis=1)) < 1e-6:
                vertex.maxh = corner
    return film.from_face(shape, nitride, THICKNESS, mirrors=("x", "y"), size=size, clamp_size=size, name="tree")


def solve(order=3, release_order=3, window=FREQUENCY_WINDOW, **geometry):
    """A tree, its release and its modes in the window, all four classes.

    Parameters
    ----------
    order : int, default 3
        The element order of the modes.
    release_order : int, default 3
        The element order of the release.
    window : (float, float), default FREQUENCY_WINDOW
        (f_low, f_high) in Hz: every mode in it.
    **geometry
        For `tree`.

    Returns
    -------
    sheet : Film
        The tree.
    released : FilmRelease
        Its release (film.release).
    modes : FilmModes
        Its modes in the window.
    """
    sheet = tree(**geometry)
    released = film.release(sheet, order=release_order, quiet=True)
    modes = film.solve(sheet, window=window, n_modes=10, order=order, prestress=released, quiet=True)
    return sheet, released, modes


def label(mode):
    """The symmetry class of a mode in its mirror lines, as one letter per line.

    Parameters
    ----------
    mode : FilmMode
        A mode of the tree.

    Returns
    -------
    str
        "e" (even) or "o" (odd) for each mirror line, x then y: "ee", "eo", "oe" or "oo".
    """
    return "".join("e" if kind == "symmetric" else "o" for kind in mode.symmetry.values())


def base_case():
    """Part 1: the tree at 1.03 and 1.0 GPa, its release and its out-of-plane modes, against the references."""
    print(
        f"1. Tree: trunk {2 * HALF_TRUNK:g} µm, {GENERATIONS} generations at 60°, ratio {RATIO}, {WIDTH:g} µm wide, "
        f"{THICKNESS * 1e3:g} nm thick; sharp junctions; Q_int = {Q_INTRINSIC:g}"
    )
    lines, _ = centre_lines()
    whole = outline(0.0)[3]
    print(
        f"   the outline: {len(whole.points)} vertices, {whole.area():.1f} µm² (the mask: 154 vertices, 30674.0 µm² with "
        f"15 µm of each of its 32 tips on a pad: {30674.0 - 32 * 15 * WIDTH:.1f})"
    )
    started = time.perf_counter()
    results = {}
    for name, stress in (("1.03 GPa (Methods)", STRESS_METHODS), ("1.0 GPa (main text)", STRESS_TEXT)):
        sheet, released, modes = solve(film_stress=stress)
        results[name] = modes
        if stress == STRESS_METHODS:
            print(
                f"   {sheet.mesh.ne:,} elements, {modes.runs[0]['unknowns']:,} unknowns per class; mass {sheet.mass * 1e15:.1f} pg"
            )
            print("   " + released.table().replace("\n", "\n   "))
            along = []
            for start, end, generation in lines:
                middle = (start + end) / 2
                if generation and (middle[0] < 0.5 or middle[1] < 0.5):
                    continue
                s = released.stress_at((middle[0], middle[1] + (0.5 if generation == 0 else 0.0)))
                d = (end - start) / np.linalg.norm(end - start)
                tension = s[0] * d[0] ** 2 + s[1] * d[1] ** 2 + 2 * s[2] * d[0] * d[1]
                along.append((generation, tension))
            text = "; ".join(
                f"generation {g}: {min(t for k, t in along if k == g) / 1e6:.2f} to {max(t for k, t in along if k == g) / 1e6:.2f}"
                for g in range(GENERATIONS + 1)
            )
            print(
                f"   stress along the segments, at mid-length (MPa), for σ_dep (1 − ν) = {stress * (1 - NU) / 1e6:.2f}: {text}"
            )
    ours, text = results["1.03 GPa (Methods)"], results["1.0 GPa (main text)"]
    print("   out-of-plane modes up to 300 kHz (class in x, y: e even, o odd):")
    print(
        f"   {'class':>5} {'f at 1.03 GPa':>14} {'f at 1.0 GPa':>13} {'authors, sim.':>14} {'difference':>10} {'m_eff (pg)':>11} "
        f"{'authors':>8} {'measured peak':>14} {'difference':>10} {'D_Q':>10} {'Q = D_Q Q_int':>14}"
    )
    table, peaks = list(TABLE), list(PEAKS)
    for mode, low in zip(ours, text):
        f, f_low = mode.frequency.real / 1e3, low.frequency.real / 1e3
        nearest = min(table, key=lambda row: abs(row[0] - f_low)) if table else None
        row = f"   {label(mode):>5} {f:>14.2f} {f_low:>13.2f} "
        if nearest and abs(nearest[0] / f_low - 1) < 0.02:
            table.remove(nearest)
            row += f"{nearest[0]:>14.2f} {f_low / nearest[0] - 1:>+10.2%} {mode.effective_mass * 1e15:>11.1f} {nearest[1]:>8.1f} "
        else:
            row += f"{'-':>14} {'':>10} {mode.effective_mass * 1e15:>11.1f} {'':>8} "
        peak = min(peaks, key=lambda p: abs(p - f)) if peaks else None
        if peak and abs(peak / f - 1) < 0.01 and mode.effective_mass * 1e15 > 100:
            peaks.remove(peak)
            row += f"{peak:>14.1f} {f / peak - 1:>+10.2%} "
        else:
            row += f"{'':>14} {'':>10} "
        print(row + f"{mode.dilution:>10.4g} {mode.dilution * Q_INTRINSIC:>14.3g}")
    print(f"   left unmatched: of the authors' table {table}, of the peaks {peaks}")
    first = ours[0]
    for name, (f, q) in PRINTED.items():
        print(
            f"   fundamental, printed, {name}: {f} kHz, Q = {q:.2g} (D_Q = {q / Q_INTRINSIC:.3g}); ours {first.frequency.real / 1e3:.2f} kHz "
            f"({first.frequency.real / 1e3 / f - 1:+.2%}), Q = {first.dilution * Q_INTRINSIC:.3g} ({first.dilution * Q_INTRINSIC / q:.2f} of it)"
        )
    print(f"   ({time.perf_counter() - started:.0f} s)")


def convergence_and_corners():
    """Part 2: the fundamental over mesh, element orders and fillets at the corners of the junctions."""
    print("\n2. Mesh, element order and the corners of the junctions: the fundamental (release and modes at order 3)")
    print(f"   {'':44} {'elements':>9} {'f (kHz)':>9} {'D_Q':>10} {'against 1.15e5':>15}")
    even = {"x": "symmetric", "y": "symmetric"}
    cases = {
        "as above: sharp, corner elements 0.03 µm": {},
        "modes at order 4": dict(order=4),
        "release at order 4": dict(release_order=4),
        "release and modes at order 4": dict(order=4, release_order=4),
        "release at order 2": dict(release_order=2),
        "corner elements 0.01 µm": dict(corner=0.01),
        "corner elements 0.3 µm": dict(corner=0.3),
        "corner elements 0.3 µm, modes at order 4": dict(corner=0.3, order=4),
        "largest element 1 µm": dict(size=1.0),
        "tip elements of 1/4 boundary layer": dict(clamp=0.25),
        "fillets of 0.25 µm": dict(fillet=0.25, corner=0.08),
        "fillets of 0.5 µm": dict(fillet=0.5, corner=0.05),
        "fillets of 1 µm": dict(fillet=1.0, corner=0.3),
        "fillets of 1 µm, release and modes at order 4": dict(fillet=1.0, corner=0.3, order=4, release_order=4),
    }
    layer = THICKNESS * np.sqrt(E / (12 * (1 - NU**2) * STRESS_METHODS))
    for name, changes in cases.items():
        changes = dict(changes)
        order, release_order = changes.pop("order", 3), changes.pop("release_order", 3)
        if "clamp" in changes:
            changes["clamp"] *= layer
        sheet = tree(**changes)
        released = film.release(sheet, order=release_order, quiet=True)
        mode = film.solve(sheet, near=82e3, n_modes=1, symmetry=even, order=order, prestress=released, quiet=True)[0]
        print(
            f"   {name:44} {sheet.mesh.ne:>9,} {mode.frequency.real / 1e3:>9.3f} {mode.dilution:>10.4g} "
            f"{mode.dilution / 1.15e5:>15.2f}",
            flush=True,
        )


if __name__ == "__main__":
    start_output("bereyhi2022", __file__)
    base_case()
    convergence_and_corners()
