"""The trampoline of Reinhardt, Müller, Bourassa and Sankey, Phys. Rev. X 6, 021001 (2016), on the thin-film
model, against the paper's own simulation and its measurement (VALIDATION.md, "Reinhardt 2016
trampoline").

A square window of side w = 3 mm through the wafer; in it a central pad of "diameter" d = 100 µm held by four
tethers a = 2.1 µm wide along the diagonals; silicon nitride 80 nm thick. The paper's finite-element model (the released
nitride "in the thin membrane limit", clamped along the outer edge of the overhanging nitride; ρ = 2700 kg/m³,
E = 250 GPa, ν = 0.23, "internal stress 0.95 GPa") gives the first seven modes within 1% of the measured ones;
both are printed in its Fig. 2(c), with the measured effective masses.

What the paper does not give, and this script has to choose (BENCHMARK_DATA.md):

- the fillets: "nominally circular; on the central pad their radius defines the pad diameter d and the corner
  fillets are defined to have a quarter of this radius". Here the pad's edge between two tethers is an arc
  tangent to both, d apart from the opposite arc: R = (d/2 − a/√2) / (√2 − 1) = 117 µm, and 29 µm at the corners
- whether w is the opening in the silicon or in the nitride, which overhangs the silicon by 4.6 µm: here the
  silicon's, so the film is clamped on a square of side w and its etched openings end 4.6 µm inside
- what the 0.95 GPa is: here the stress of the film, released on the trampoline (film.release)

What came out (17 November 2026): all seven modes 0.5 to 0.7% above the paper's simulation, the effective masses
as measured; and the dilution needs the released stress resolved where a tether widens (part 2).

The model is a quarter, turned by 45 degrees: the tethers lie along the x and y axes, which are mirror lines. A
mode that is even in both is one of the paper's symmetric (s) or antisymmetric (a) modes; its torsional (t) modes
are the degenerate pair that is even in one line and odd in the other.

About five minutes on an office computer (4 threads). It writes what it prints to
validation/film/results/reinhardt2016_<arguments>_<computer>_<date>.txt.

Run from the repository root, in the phofo_sim conda environment::

    python validation/film/run_reinhardt2016_trampoline.py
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

WINDOW, PAD, TETHER, THICKNESS, OVERHANG = 3000.0, 100.0, 2.1, 0.08, 4.6  # µm (Table I, Fig. 1, text)
E, NU, RHO, STRESS = 250e9, 0.23, 2700.0, 0.95e9  # the paper's finite-element model
FINE_NEAR_CORNER = 60.0  # µm of the clamped edge on each side of a tether's end that gets the fine elements
FILLET_SIZE = 1.0  # µm: the element size along the fillets
RELEASE_ORDER, ORDER = 3, 3  # element orders of the release and of the modes

# Fig. 2(c): mode, simulated and measured frequency (kHz), measured effective mass (ng)
PAPER = [
    ("s1", 40.8, 40.9, 4.0),
    ("t1", 128.7, 127.75, 1.0),  # measured as a pair, 127.4 and 128.1
    ("a1", 130.5, 130.8, 1.9),
    ("s2", 148.5, 148.4, 2.0),
    ("t2", 252.0, 250.7, 1.2),  # 250.5 and 250.9
    ("a2", 259.8, 259.7, 1.9),
    ("s3", 273.7, 273.2, 1.9),
]


def trampoline(
    window=WINDOW,
    pad=PAD,
    tether=TETHER,
    overhang=OVERHANG,
    film_stress=STRESS,
    size=40.0,
    clamp=None,
    fillet_size=FILLET_SIZE,
):
    """A quarter of the trampoline as a Film, the tethers along the x and y axes.

    Parameters
    ----------
    window : float, default WINDOW
        The side of the square the film is clamped on, in µm.
    pad : float, default PAD
        The "diameter" d of the central pad, in µm.
    tether : float, default TETHER
        The width a of the tethers, in µm.
    overhang : float, default OVERHANG
        How far inside the window the etched openings end, in µm.
    film_stress : float, default STRESS
        The film stress of the nitride before release, in Pa.
    size : float, default 40.0
        The largest element, in µm.
    clamp : float, optional
        The element size on the clamped edge near the tethers' ends, in µm. Default: half the boundary layer.
    fillet_size : float or None, default FILLET_SIZE
        The element size along the fillets, where a tether widens into the pad or the frame, in µm; None or 0 for
        no size of their own.

    Returns
    -------
    Film
        The quarter, clamped ("outer") on the square of side `window`, with the x and y axes as mirror lines.
    """
    reach = window / np.sqrt(2)  # from the centre to a corner of the window
    inner = reach - overhang * np.sqrt(2)  # where the opening's edge crosses an axis
    radius = (pad / 2 - tether / np.sqrt(2)) / (np.sqrt(2) - 1)
    half = tether / 2
    near = FINE_NEAR_CORNER / np.sqrt(2)
    outline = P.polygon([(0, 0), (reach, 0), (reach - near, near), (near, reach - near), (0, reach)]).face()
    opening = P.polygon(
        [(half, half), (inner - half, half), (half, inner - half)], [radius, radius / 4, radius / 4]
    ).face()
    shape = outline - opening
    nitride = Isotropic("SiN", n=2.0, E=E, nu=NU, rho=RHO, film_stress=film_stress)
    layer = THICKNESS * np.sqrt(E / (12 * (1 - NU**2) * film_stress))
    film.name_mirror_edges(shape, ("x", "y"))
    for edge in shape.edges:
        if edge.name:  # on a mirror line
            continue
        points = np.array([[vertex.p[0], vertex.p[1]] for vertex in edge.vertices])
        if np.all(np.abs(points.sum(axis=1) - reach) < 1e-6):
            edge.name = "outer"
            if np.linalg.norm(points[0] - points[1]) < 1.5 * FINE_NEAR_CORNER:  # the pieces at the tethers' ends
                edge.maxh = clamp or layer / 2
        else:
            edge.name = "free"
            straight = np.any(np.abs(points[0] - points[1]) < 1e-6) or abs(points.sum(axis=1).mean() - inner) < 1.0
            if fillet_size and not straight:
                edge.maxh = fillet_size
    return film.from_face(shape, nitride, THICKNESS, mirrors=("x", "y"), size=size, clamp_size=size, name="trampoline")


def modes_of(sheet, prestress, order=ORDER):
    """The modes up to 300 kHz by the paper's labels.

    s and a modes are even in both mirror lines (a: the two pairs of tethers move against each other, the pad
    stays), t modes even in one: the pad tilts and the tethers beside its axis swing. A mode in which only a tether
    twists about its own axis is not one of the paper's: it is labelled w.

    Parameters
    ----------
    sheet : Film
        The trampoline.
    prestress : FilmRelease or (float, float, float)
        The stress the film carries: its release, or a uniform stress (xx, yy, xy) in Pa.
    order : int, default ORDER
        The element order of the modes.

    Returns
    -------
    labels : dict of str to FilmMode
        The modes by label: s1, a1, t1, w1, ... in order of frequency within each kind.
    found : FilmModes
        Every mode found from 10 to 300 kHz in the even and the mixed class.
    """
    even = {"x": "symmetric", "y": "symmetric"}
    mixed = {"x": "symmetric", "y": "antisymmetric"}
    found = film.solve(
        sheet, window=(10e3, 300e3), n_modes=8, symmetry=[even, mixed], order=order, prestress=prestress, quiet=True
    )
    mesh, reach = sheet.mesh, WINDOW / np.sqrt(2)
    centre = mesh(1e-3, 1e-3)
    labels, counts = {}, {}
    for mode in found:
        if mode.symmetry == mixed:  # does the tether along y swing?
            swing = max(abs(mode.field(mesh(1e-3, fraction * reach))) for fraction in (0.2, 0.35, 0.5, 0.65, 0.8))
            kind = "t" if swing > 0.2 else "w"
        else:  # the pad moves in an s mode and stands still in an a mode
            kind = "s" if abs(mode.field(centre)) > 0.02 else "a"
        counts[kind] = counts.get(kind, 0) + 1
        labels[f"{kind}{counts[kind]}"] = mode
    return labels, found


def solve(release_order=RELEASE_ORDER, order=ORDER, **geometry):
    """A trampoline, its release and its labelled modes.

    Parameters
    ----------
    release_order : int, default RELEASE_ORDER
        The element order of the release.
    order : int, default ORDER
        The element order of the modes.
    **geometry
        For `trampoline`.

    Returns
    -------
    sheet : Film
        The trampoline.
    released : FilmRelease
        Its release (film.release).
    labels : dict of str to FilmMode
        The modes by the paper's labels (`modes_of`).
    found : FilmModes
        Every mode found up to 300 kHz.
    """
    sheet = trampoline(**geometry)
    released = film.release(sheet, order=release_order, quiet=True)
    return (sheet, released, *modes_of(sheet, released, order))


def base_case():
    """Part 1: the trampoline, its release and its seven modes against the paper's simulation and measurement.

    Returns
    -------
    dict of str to FilmMode
        The modes by the paper's labels, for `variants`.
    """
    print(
        f"1. Trampoline: window {WINDOW:g} µm, pad {PAD:g} µm, tethers {TETHER:g} µm, {THICKNESS * 1e3:g} nm thick, "
        f"overhang {OVERHANG:g} µm; film stress {STRESS / 1e9:g} GPa, released"
    )
    started = time.perf_counter()
    sheet, released, labels, found = solve()
    reach = WINDOW / np.sqrt(2)
    print(
        f"   {sheet.mesh.ne:,} elements, {found.runs[0]['unknowns']:,} unknowns per class; mass {sheet.mass * 1e12:.2f} ng"
    )
    print("   " + released.table().replace("\n", "\n   "))
    along = released.stress_at((reach / 2, 0.3))
    print(
        f"   in a tether at mid-length: {along[0] / 1e6:.1f} MPa along it, {along[1] / 1e6:.2f} across; in the "
        f"pad's centre {released.stress_at((1.0, 1.0))[0] / 1e6:.1f} MPa"
    )
    print(
        f"   {'mode':>5} {'paper, simulated':>17} {'ours (kHz)':>11} {'difference':>10} {'measured':>9} {'difference':>10} "
        f"{'m_eff (ng)':>10} {'measured':>9} {'D_Q':>9}"
    )
    for label, simulated, measured, mass in PAPER:
        mode = labels.get(label)
        if mode is None:
            print(f"   {label:>5} {simulated:>17.1f} {'not found':>11}")
            continue
        f = mode.frequency.real / 1e3
        print(
            f"   {label:>5} {simulated:>17.1f} {f:>11.2f} {f / simulated - 1:>+10.2%} {measured:>9.1f} "
            f"{f / measured - 1:>+10.2%} {mode.effective_mass * 1e12:>10.2f} {mass:>9.1f} {mode.dilution:>9.0f}"
        )
    others = [
        f"{label} {mode.frequency.real / 1e3:.1f} kHz (D_Q {mode.dilution:.2f})"
        for label, mode in labels.items()
        if label[0] == "w"
    ]
    print(f"   a tether twisting about its own axis, not in the paper: {', '.join(others) or 'none found'}")
    print(f"   ({time.perf_counter() - started:.0f} s)")
    return labels


def convergence():
    """Part 2: f and D_Q of s1, t1 and a1 over the mesh and the element orders of the release and the modes."""
    print("\n2. Mesh and element orders: f (kHz) and D_Q of s1, t1 and a1")
    print(
        f"   {'release':>7} {'modes':>5} {'fillet':>6} {'clamp':>6} {'largest':>7} {'elements':>8}   "
        + "   ".join(f"{name + ': f':>10} {'D_Q':>7}" for name in ("s1", "t1", "a1"))
    )
    layer = THICKNESS * np.sqrt(E / (12 * (1 - NU**2) * STRESS))
    for release_order, order, fillet_size, clamp, size in (
        (2, 3, None, 0.5, 40.0),
        (2, 3, 1.0, 0.5, 40.0),
        (3, 3, None, 0.5, 40.0),
        (3, 3, 1.0, 0.5, 40.0),
        (4, 3, 1.0, 0.5, 40.0),
        (3, 4, 1.0, 0.5, 40.0),
        (3, 3, 0.5, 0.5, 40.0),
        (3, 3, 1.0, 0.25, 40.0),
        (3, 3, 1.0, 2.0, 40.0),
        (3, 3, 1.0, 0.5, 20.0),
        (4, 4, 0.5, 0.25, 20.0),
    ):
        sheet, _, labels, _ = solve(release_order, order, fillet_size=fillet_size, clamp=clamp * layer, size=size)
        columns = [
            f"{labels[name].frequency.real / 1e3:>10.3f} {labels[name].dilution:>7.0f}" for name in ("s1", "t1", "a1")
        ]
        shown = "-" if fillet_size is None else f"{fillet_size:g}"
        print(
            f"   {release_order:>7} {order:>5} {shown:>6} {clamp:>6g} {size:>7g} {sheet.mesh.ne:>8,}   "
            + "   ".join(columns),
            flush=True,
        )
    print(
        "   fillet: element size along the fillets (µm); clamp: at the tethers' ends, in boundary layers; largest: µm"
    )


def variants(base):
    """Part 3: what the choices do to the seven frequencies, against the paper's simulation.

    Parameters
    ----------
    base : dict of str to FilmMode
        The modes of the base case by label, from `base_case`.
    """
    print("\n3. What the choices do: frequencies in kHz, mean and largest difference from the paper's simulation")
    names = [row[0] for row in PAPER]
    simulated = np.array([row[1] for row in PAPER])
    print(f"   {'':44} " + " ".join(f"{name:>7}" for name in names) + f" {'mean':>7} {'largest':>8}   D_Q of s1")
    print(f"   {'paper, simulated':44} " + " ".join(f"{f:>7.1f}" for f in simulated))
    print(f"   {'paper, measured':44} " + " ".join(f"{row[2]:>7.1f}" for row in PAPER))

    def line(name, labels):
        ours = np.array([labels[n].frequency.real / 1e3 if n in labels else np.nan for n in names])
        d = ours / simulated - 1
        print(
            f"   {name:44} " + " ".join(f"{f:>7.2f}" for f in ours) + f" {np.nanmean(d):>+7.2%} "
            f"{np.nanmax(np.abs(d)):>8.2%}   {labels['s1'].dilution:.0f}",
            flush=True,
        )

    line("as above", base)
    layer = THICKNESS * np.sqrt(E / (12 * (1 - NU**2) * STRESS))
    cases = {
        "largest element 20 µm": dict(size=20.0),
        "clamp elements of 2 boundary layers": dict(clamp=2 * layer),
        "clamp elements of 1/4 boundary layer": dict(clamp=layer / 4),
        "w is the nitride's opening (clamped 4.6 µm out)": dict(window=WINDOW + 2 * OVERHANG),
        "no overhang": dict(overhang=0.0),
        "pad 90 µm": dict(pad=90.0),
        "tethers 2.5 µm": dict(tether=2.5),
        "film stress 1.0 GPa": dict(film_stress=1.0e9),
    }
    for name, changes in cases.items():
        line(name, solve(**changes)[2])
    sheet = trampoline()
    line("0.95 GPa in x and y everywhere, not released", modes_of(sheet, (STRESS, STRESS, 0))[0])


if __name__ == "__main__":
    start_output("reinhardt2016", __file__)
    base = base_case()
    convergence()
    variants(base)
