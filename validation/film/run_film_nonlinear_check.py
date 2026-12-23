"""Do the plate theory or the geometrically nonlinear release move the stressed films? (VALIDATION.md,
"Stressed films: Mindlin plates and a nonlinear release").

The film model releases the film stress in plane stress (film.release) and solves the out-of-plane modes of a
Kirchhoff plate (film.solve). Against the papers' finite-element models the films sit a few tenths of a percent high in
frequency (Reinhardt 2016 +0.5 to +0.7%, Bereyhi 2022 +0.3%, Shin 2022 +0.4 to +0.8%), and the spiderweb's optimised
mode had 0.75 of the paper's dilution. Those models use Mindlin plate elements and, usually, a geometrically
nonlinear stationary step. This script tries both on the same meshes, each release with both plates:

- film.release(sheet), nonlinear by default since 30 November 2026: Green-Lagrange strain in the plane, Newton's
  method from the linear release, the second Piola-Kirchhoff stress as the modes' prestress (film/release.py);
- film.solve(..., plate="mindlin"): w of order 3, θ of order 2 (film/modes.py).

1. The ribbon (10 µm × 200 nm × 100 nm, from 1.1 GPa) against the beam under tension: modes 1 and 3.
2. The trampoline of Reinhardt 2016: the seven modes (Kirchhoff), s1 (Mindlin).
3. The tree of Bereyhi 2022, at 1.0 GPa against the authors' table: the nine modes (Kirchhoff), the fundamental
   (Mindlin).
4. The spiderweb of Shin 2022: the stress along the beams, the fundamental and the optimised mode, and every mode
   in the window (Kirchhoff).
5. The spiderweb's gain, linear against nonlinear release (Kirchhoff), on finer meshes and higher orders, and with
   the film stress scaled down: is it the mesh, and does it grow with the stress as a geometric nonlinearity does?

Parts 1 to 4 take about five minutes on an office computer (4 threads), part 5 about fifteen. It writes what it
prints to validation/film/results/film_nonlinear_<arguments>_<computer>_<date>.txt.

Run from the repository root, in the phofo_sim conda environment::

    python validation/film/run_film_nonlinear_check.py            all five
    python validation/film/run_film_nonlinear_check.py 1 2        the ribbon and the trampoline
"""

import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tests"))
sys.path.insert(0, str(Path(__file__).resolve().parent))  # the devices' scripts
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # validation/: run_output

import conftest  # noqa: E402, F401  (it puts the package on the path)
import run_bereyhi2022_tree as tree_script  # noqa: E402
import run_reinhardt2016_trampoline as trampoline_script  # noqa: E402
import run_shin2022_spiderweb as spiderweb_script  # noqa: E402
from ngsolve import InnerProduct, Integrate, TaskManager, grad  # noqa: E402
from run_output import start_output  # noqa: E402
from small_models import STRING  # noqa: E402
from test_film import EVEN, nitride, quarter  # noqa: E402
from test_prestress import LENGTH, THICKNESS, WIDTH  # noqa: E402

from phofo_sim.benchmarks import stressed_beam  # noqa: E402
from phofo_sim.physics.mechanics import film  # noqa: E402

ODD = {"x": "antisymmetric", "y": "antisymmetric"}


def both_releases(sheet):
    """The linear and the nonlinear release of a Film.

    Prints the Newton steps, how far the stress moved (the L2 norm of S_nonlinear − σ_linear against that of
    σ_linear) and the largest in-plane rotation (rad).

    Parameters
    ----------
    sheet : Film
        The film to release.

    Returns
    -------
    linear_release : FilmRelease
        The linear release (film.release with nonlinear=False).
    nonlinear_release : FilmRelease
        The geometrically nonlinear release.
    """
    linear_release = film.release(sheet, nonlinear=False, quiet=True)
    started = time.perf_counter()
    nonlinear_release = film.release(sheet, quiet=True)
    seconds = time.perf_counter() - started
    mesh = sheet.mesh
    difference = nonlinear_release.stress() - linear_release.stress()
    with TaskManager():
        moved = np.sqrt(abs(Integrate(InnerProduct(difference, difference), mesh)))
        size = np.sqrt(abs(Integrate(InnerProduct(linear_release.stress(), linear_release.stress()), mesh)))
    gradient = [grad(c) for c in nonlinear_release.displacement.components]
    rotation = (0.5 * (gradient[1][0] - gradient[0][1])).real
    largest = max(abs(rotation(mesh(*vertex.point))) for vertex in mesh.vertices)
    steps = nonlinear_release.info["newton"]
    print(
        f"   nonlinear release: Newton {len(steps)} steps (last {steps[-1]:.1e}), stress moved {moved / size:.2e} "
        f"(L2, relative), largest in-plane rotation {largest:.2e} rad, {seconds:.0f} s (with the linear release)",
        flush=True,
    )
    return linear_release, nonlinear_release


def mindlin(sheet, symmetry, released, **where):
    """The modes of a Mindlin plate.

    Parameters
    ----------
    sheet : Film
        The film.
    symmetry : dict of str to str
        The class in each mirror line, e.g. {"x": "symmetric", "y": "antisymmetric"}.
    released : FilmRelease
        The stress the film carries: a release of `sheet`.
    **where
        For film.solve: near or window, n_modes.

    Returns
    -------
    FilmModes
        The modes.
    """
    return film.solve(sheet, symmetry=symmetry, prestress=released, plate="mindlin", quiet=True, **where)


def ribbon():
    """Part 1: the ribbon's modes 1 and 3 against the beam under tension, both releases and both plates."""
    from netgen.occ import Rectangle

    print(
        "1. Ribbon 10 µm x 200 nm x 100 nm from 1.1 GPa, modes 1 and 3 against the beam under the stress found: f, D_Q"
    )
    print("   the same string as a 3D solid (order 3): f +0.016%, -0.043%; D_Q -0.29%, +0.12%")
    ends = lambda points: "outer" if all(abs(p[0] - LENGTH / 2) < 1e-9 for p in points) else "free"  # noqa: E731
    sheet = quarter(Rectangle(LENGTH / 2, WIDTH / 2).Face(), nitride(), THICKNESS, held=ends, size=0.2)
    for name, released in zip(("linear", "nonlinear"), both_releases(sheet)):
        stress = released.stress_at((0.5, 0.02))[0]
        kirchhoff = film.solve(sheet, near=20e6, n_modes=3, symmetry=EVEN, prestress=released, quiet=True)
        text = "   ".join(
            f"{m.frequency.real / stressed_beam.frequency(n, stress, **STRING) - 1:+.3%}, "
            f"{m.dilution / stressed_beam.dilution(n, stress, **STRING) - 1:+.2%}"
            for m, n in zip(kirchhoff, (1, 3))
        )
        print(f"   {name} release, σ_xx {stress / 1e6:.2f} MPa: Kirchhoff {text}")
        modes = mindlin(sheet, EVEN, released, near=20e6, n_modes=3)
        text = "   ".join(
            f"{m.frequency.real / stressed_beam.frequency(n, stress, **STRING) - 1:+.3%}, "
            f"{m.dilution / stressed_beam.dilution(n, stress, **STRING) - 1:+.2%}"
            for m, n in zip(modes, (1, 3))
        )
        print(f"   {'':{len(name) + 8}}  {f'σ_xx {stress / 1e6:.2f} MPa:':18} Mindlin   {text}", flush=True)


def trampoline():
    """Part 2: the seven modes of Reinhardt 2016's trampoline on both releases (Kirchhoff), and s1 (Mindlin)."""
    print("\n2. Trampoline of Reinhardt 2016 (kHz; the paper's simulation in brackets)")
    sheet = trampoline_script.trampoline()
    releases = both_releases(sheet)
    rows = {}
    for name, released in zip(("linear", "nonlinear"), releases):
        labels, _ = trampoline_script.modes_of(sheet, released)
        rows[name] = labels
    print(
        f"   {'mode':6} {'paper':>8} {'linear':>10} {'D_Q':>7} {'nonlinear':>10} {'D_Q':>7} {'f moved':>9} {'D_Q moved':>10}"
    )
    for label, simulated, _, _ in trampoline_script.PAPER:
        a, b = rows["linear"].get(label), rows["nonlinear"].get(label)
        if a is None or b is None:
            print(f"   {label:6} not found")
            continue
        fa, fb = a.frequency.real / 1e3, b.frequency.real / 1e3
        print(
            f"   {label:6} {simulated:>8.1f} {fa:>10.3f} {a.dilution:>7.0f} {fb:>10.3f} {b.dilution:>7.0f} "
            f"{fb / fa - 1:>+9.3%} {b.dilution / a.dilution - 1:>+10.2%}"
        )
    for name, released in zip(("linear", "nonlinear"), releases):
        m = mindlin(sheet, EVEN, released, near=41e3, n_modes=1)[0]
        print(
            f"   s1, Mindlin on the {name} release: {m.frequency.real / 1e3:.3f} kHz, D_Q {m.dilution:.0f}", flush=True
        )


def tree():
    """Part 3: Bereyhi 2022's tree at 1.0 GPa on both releases, the nine modes (Kirchhoff) and the fundamental."""
    print("\n3. Tree of Bereyhi 2022 at 1.0 GPa (kHz; the authors' table in brackets)")
    sheet = tree_script.tree(film_stress=tree_script.STRESS_TEXT)
    releases = both_releases(sheet)
    found = {}
    for name, released in zip(("linear", "nonlinear"), releases):
        modes = film.solve(sheet, window=(60e3, 300e3), n_modes=10, prestress=released, quiet=True)
        found[name] = sorted(modes, key=lambda m: m.frequency.real)
    print(
        f"   {'table':>8} {'linear':>10} {'against':>8} {'nonlinear':>10} {'f moved':>9} {'D_Q moved':>10} {'m_eff (pg)':>11}"
    )
    for (reference, mass), a, b in zip(tree_script.TABLE, found["linear"], found["nonlinear"]):
        fa, fb = a.frequency.real / 1e3, b.frequency.real / 1e3
        print(
            f"   {reference:>8.2f} {fa:>10.3f} {fa / reference - 1:>+8.2%} {fb:>10.3f} {fb / fa - 1:>+9.3%} "
            f"{b.dilution / a.dilution - 1:>+10.2%} {b.effective_mass * 1e15:>6.1f} ({mass})"
        )
    print(
        f"   fundamental, Kirchhoff: D_Q {found['linear'][0].dilution:.4g} on the linear release, "
        f"{found['nonlinear'][0].dilution:.4g} on the nonlinear one"
    )
    for name, released in zip(("linear", "nonlinear"), releases):
        m = mindlin(sheet, EVEN, released, near=81e3, n_modes=1)[0]
        print(
            f"   fundamental, Mindlin on the {name} release: {m.frequency.real / 1e3:.3f} kHz, D_Q {m.dilution:.4g}",
            flush=True,
        )


def spiderweb():
    """Part 4: Shin 2022's spiderweb on both releases: stress along the beams, the two modes, every mode."""
    print("\n4. Spiderweb of Shin 2022 (the paper's simulation: fundamental 82.6 kHz, 1.9e7 / 3450 = 5,500 [fig];")
    print("   optimised 134.9 kHz, D_Q 1.75e9 / 3450 = 5.07e5)")
    sheet = spiderweb_script.spiderweb()
    releases = both_releases(sheet)
    (_, l1), (_, l2) = spiderweb_script.INNER_RING, spiderweb_script.OUTER_RING
    for name, released in zip(("linear", "nonlinear"), releases):
        along = released.stress_at
        ring1, ring2 = along((l1 / 2, l1 / 2)), along((l2 / 2, l2 / 2))
        tension = lambda s: (s[0] + s[1]) / 2 - s[2]  # noqa: E731  the stress along a ring's beam, at 135°
        print(
            f"   {name} release, stress along the beams (MPa): radial {along((l1 / 2, 0.2))[0] / 1e6:.1f} inside the "
            f"inner ring, {along(((l1 + l2) / 2, 0.2))[0] / 1e6:.1f} between the rings, "
            f"{along((l2 + 8, 0.5))[0] / 1e6:.1f} outside; inner ring {tension(ring1) / 1e6:.1f}, outer ring "
            f"{tension(ring2) / 1e6:.1f}"
        )
    header = ("", "fundamental (kHz)", "D_Q", "optimised (kHz)", "D_Q")
    print("   {:30} {:>18} {:>8} {:>16} {:>10}".format(*header))
    every = {}
    for name, released in zip(("linear", "nonlinear"), releases):
        modes = film.solve(sheet, window=spiderweb_script.FREQUENCY_WINDOW, n_modes=12, prestress=released, quiet=True)
        every[name] = sorted(modes, key=lambda m: m.frequency.real)
        low, best = spiderweb_script.the_two(modes)
        print(
            f"   {'Kirchhoff, ' + name:30} {low.frequency.real / 1e3:>18.3f} {low.dilution:>8.0f} "
            f"{best.frequency.real / 1e3:>16.3f} {best.dilution:>10.4g}",
            flush=True,
        )
        low = mindlin(sheet, EVEN, released, near=83e3, n_modes=1)[0]
        high = mindlin(sheet, ODD, released, window=(125e3, 145e3), n_modes=6)
        best = max(high, key=lambda m: m.dilution)
        print(
            f"   {'Mindlin, ' + name:30} {low.frequency.real / 1e3:>18.3f} {low.dilution:>8.0f} {best.frequency.real / 1e3:>16.3f} "
            f"{best.dilution:>10.4g}",
            flush=True,
        )
    q0 = spiderweb_script.Q_INTRINSIC
    print(f"   every mode in the window, Kirchhoff (class in x, y: s even, a odd; Q = D_Q × {q0:.0f}):")
    print(f"     {'class':5} {'linear (kHz)':>12} {'Q':>9} {'nonlinear (kHz)':>15} {'Q':>9} {'Q moved':>8}")
    for a in every["linear"]:  # its partner: the nearest mode of the same class
        same = [m for m in every["nonlinear"] if m.symmetry == a.symmetry]
        b = min(same, key=lambda m: abs(m.frequency.real - a.frequency.real))
        label = "".join(kind[0] for kind in a.symmetry.values())
        print(
            f"     {label:5} {a.frequency.real / 1e3:>12.2f} {a.dilution * q0:>9.3g} {b.frequency.real / 1e3:>15.2f} "
            f"{b.dilution * q0:>9.3g} {b.dilution / a.dilution - 1:>+8.1%}"
        )


def spiderweb_convergence():
    """Part 5: the spiderweb's gain from the nonlinear release on finer meshes, higher orders and less stress."""
    print("\n5. Spiderweb of Shin 2022: the nonlinear release's gain on finer meshes and with less stress (Kirchhoff)")
    header = ("", "linear: fund. (kHz)", "D_Q", "opt. (kHz)", "D_Q", "nonlinear: fund.", "D_Q", "opt.", "D_Q", "ratios")
    print("   {:38} {:>19} {:>6} {:>10} {:>9} {:>17} {:>6} {:>9} {:>9}  {}".format(*header))
    cases = (
        ("as in part 4", 1.0, 3, 3, {}),
        ("elements of 0.15 µm along the fillets", 1.0, 3, 3, dict(joint=0.15)),
        ("release at order 4", 1.0, 4, 3, {}),
        ("modes at order 4", 1.0, 3, 4, {}),
        ("film stress × 0.5", 0.5, 3, 3, {}),
        ("film stress × 0.25", 0.25, 3, 3, {}),
    )
    nominal = spiderweb_script.STRESS
    for name, scale, release_order, order, geometry in cases:
        started = time.perf_counter()
        spiderweb_script.STRESS = nominal * scale  # spiderweb() reads it for the material and the boundary layer
        try:
            sheet = spiderweb_script.spiderweb(**geometry)
        finally:
            spiderweb_script.STRESS = nominal
        window = tuple(f * np.sqrt(scale) for f in spiderweb_script.FREQUENCY_WINDOW)  # f goes as √σ
        row = []
        for nonlinear in (False, True):
            released = film.release(sheet, order=release_order, nonlinear=nonlinear, quiet=True)
            modes = film.solve(sheet, window=window, n_modes=12, order=order, prestress=released, quiet=True)
            low, best = spiderweb_script.the_two(modes)
            row.append((low.frequency.real / 1e3, low.dilution, best.frequency.real / 1e3, best.dilution))
        a, b = row
        print(
            f"   {name:38} {a[0]:>19.3f} {a[1]:>6.0f} {a[2]:>10.3f} {a[3]:>9.4g} {b[0]:>17.3f} {b[1]:>6.0f} "
            f"{b[2]:>9.3f} {b[3]:>9.4g}  {b[1] / a[1]:.4f} {b[3] / a[3]:.4f}  ({time.perf_counter() - started:.0f} s)",
            flush=True,
        )
    print("   ratios: nonlinear over linear D_Q, of the fundamental and of the optimised mode")


if __name__ == "__main__":
    parts = {"1": ribbon, "2": trampoline, "3": tree, "4": spiderweb, "5": spiderweb_convergence}
    chosen = sys.argv[1:] or list(parts)
    start_output("film_nonlinear", __file__)
    for key in chosen:
        parts[key]()
