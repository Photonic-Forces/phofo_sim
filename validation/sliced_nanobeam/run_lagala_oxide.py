"""La Gala's sliced nanobeams tensioned by the buried oxide they stand on (lagala_oxide.py), against the measured modes.

The stress of the thermal oxide released by an isotropic HF undercut, the stress it leaves in the beam, and the first
in-plane differential and common modes before and after, against the measured ones
(phofo_sim.benchmarks.lagala2022; VALIDATION.md, "La Gala 2022 sliced nanobeams on notches"): the paper's
frequencies of the 10 µm notch and the a/b of each notch in its Fig. 5(c).

The device layer carries no stress of its own; the oxide carries a biaxial compressive stress before release. The
model is not mirrored in z (the oxide is below), so each symmetry class holds the out-of-plane modes too: the
in-plane modes are told apart by the share of ``|u_y|²`` in the beam.

Run from the repository root::

    python validation/sliced_nanobeam/run_lagala_oxide.py --check-only --notches 10   # sizes and memory, nothing solved
    python validation/sliced_nanobeam/run_lagala_oxide.py --notches 10                # smoke, one notch
    python validation/sliced_nanobeam/run_lagala_oxide.py --threads 16 --memory-gb 100   # all four notches
    python validation/sliced_nanobeam/run_lagala_oxide.py --notch-width 0.24 --notches 10  # the notch of Fig. 4's SEM

Writes validation/sliced_nanobeam/results/lagala_oxide_<arguments>_<computer>_<date>.txt (run_output.py).
"""

import argparse
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # validation/: run_output
sys.path.insert(0, str(Path(__file__).resolve().parent))  # lagala_oxide
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))  # the repository root: its phofo_sim first

import lagala_oxide  # noqa: E402
import numpy as np  # noqa: E402
from run_output import print_memory, start_output  # noqa: E402

from phofo_sim import mechanics  # noqa: E402
from phofo_sim.benchmarks import lagala2022 as lg  # noqa: E402
from phofo_sim.benchmarks import references  # noqa: E402
from phofo_sim.environment import total_memory_gb  # noqa: E402

DIFFERENTIAL = {"x": "symmetric", "y": "symmetric"}  # the strands move apart (and the beam's out-of-plane modes)
COMMON = {"x": "symmetric", "y": "antisymmetric"}  # the strands move together (and the beam's torsion)
CLASSES = {"differential": DIFFERENTIAL, "common": COMMON}
IN_PLANE = 0.8  # share of |u_y|² in the beam above which a mode counts as in-plane


def measured():
    """The measured frequencies of each notch: the paper gives them for the 10 µm notch only (Fig. 5 caption).

    Returns
    -------
    dict of float to dict of str to float
        {notch: {mode: MHz}}, the notch in µm and the mode "differential" or "common"; NaN where the paper gives
        none.
    """
    ref = references("lagala2022")
    unknown = {"differential": np.nan, "common": np.nan}
    return {n: dict(ref["paper_10um_MHz"]) if n == 10 else unknown for n in lg.NOTCHES}


def measured_ratio():
    """The measured a/b of each notch, the paper's Fig. 5(c) (three devices averaged).

    Returns
    -------
    dict of float to float
        {notch: a/b}, the notch in µm.
    """
    ratio = references("lagala2022")["fig5c_ratio"]
    return {n: ratio[f"{n:g}"] for n in lg.NOTCHES}


def in_plane_share(model, mode):
    """The in-plane share of a mode in the beam: ``∫|u_y|² / ∫(|u_y|² + |u_z|²)`` over the silicon of the beam.

    The beam is the silicon with |x| < 15 µm, |y| < 0.4 µm.

    Parameters
    ----------
    model : Model
        The meshed structure.
    mode : Mode
        A mechanical mode of it.

    Returns
    -------
    float
        The share, from 0 to 1; 0 if the mode does not move in the beam.
    """
    from ngsolve import Conj, IfPos, Integrate, x, y

    u = mode.vector()
    window = IfPos(lg.HALF_LENGTH - x, 1.0, 0.0) * IfPos(0.4 - y, 1.0, 0.0)
    where = model.mesh.Materials("si")
    uy = Integrate(window * (u[1] * Conj(u[1])).real, model.mesh, definedon=where)
    uz = Integrate(window * (u[2] * Conj(u[2])).real, model.mesh, definedon=where)
    return float(uy / (uy + uz)) if uy + uz > 0 else 0.0


def solve_classes(model, near, n_modes, prestress, threads_note):
    """The modes of each symmetry class, with their in-plane share, sorted by frequency.

    Parameters
    ----------
    model : Model
        The meshed structure.
    near : float
        The frequency to look for modes near, in Hz.
    n_modes : int
        The number of modes per class.
    prestress : Release or None
        The released stress to solve with; None for the unstressed structure.
    threads_note : str
        Added after the time in the printed line, e.g. ", 4 threads".

    Returns
    -------
    dict of str to list of (float, float)
        {class: [(f, in-plane share)]}, f in Hz, the class "differential" or "common".
    """
    found = {}
    for name, symmetry in CLASSES.items():
        started = time.time()
        modes = mechanics.solve(model, near=near, n_modes=n_modes, symmetry=symmetry, prestress=prestress, quiet=True)
        found[name] = sorted((m.frequency.real, in_plane_share(model, m)) for m in modes)
        print(
            f"  {name:>12}: "
            + ", ".join(f"{f / 1e6:.4f}{'' if s >= IN_PLANE else ' (out of plane)'}" for f, s in found[name])
            + f" MHz  [{time.time() - started:.0f} s{threads_note}]",
            flush=True,
        )
    return found


def first_in_plane(found):
    """The frequency of the first in-plane mode of each class.

    Parameters
    ----------
    found : dict of str to list of (float, float)
        The modes of each class, as `solve_classes` returns them.

    Returns
    -------
    dict of str to float
        The frequency of the lowest mode with an in-plane share of at least IN_PLANE, in Hz; NaN if there is none.
    """
    return {name: next((f for f, s in modes if s >= IN_PLANE), np.nan) for name, modes in found.items()}


def mean_sxx(model, released, x_low, x_high, y_high):
    """The stress σ_xx averaged over the silicon in x_low < x < x_high, y < y_high.

    Parameters
    ----------
    model : Model
        The meshed structure.
    released : Release
        Its released stress.
    x_low : float
        The lower bound on x, in µm.
    x_high : float
        The upper bound on x, in µm.
    y_high : float
        The upper bound on y, in µm.

    Returns
    -------
    float
        The mean σ_xx over the region si in the window, in Pa.
    """
    from ngsolve import CF, IfPos, Integrate, x, y

    window = IfPos(x - x_low, 1.0, 0.0) * IfPos(x_high - x, 1.0, 0.0) * IfPos(y_high - y, 1.0, 0.0)
    where = model.mesh.Materials("si")
    total = Integrate(window * released.stress()[0], model.mesh, definedon=where)
    volume = Integrate(window * CF(1.0), model.mesh, definedon=where)
    return float(total / volume)


def report_release(model, released, notch):
    """Print the stress and displacement the release leaves in the beam, the notch and the arm.

    Parameters
    ----------
    model : Model
        The meshed structure.
    released : Release
        Its released stress.
    notch : float
        The notch, in µm; 0 for none (no notch line printed).

    Returns
    -------
    rail : float
        The stress σ_xx in a rail at the centre of the beam, (0.02, 0.27, t/2) µm, in Pa.
    beam : float
        The stress σ_xx averaged over the beam's cross-section (0 < x < 15 µm, y < 0.4 µm), in Pa.
    """
    t = lg.THICKNESS
    start = lg.HALF_LENGTH + notch
    rail = released.stress_at((0.02, 0.27, t / 2))[0]
    beam = mean_sxx(model, released, 0.0, lg.HALF_LENGTH, 0.4)
    lines = [
        f"  release: largest displacement {released.largest_displacement * 1e3:.1f} nm, {released.info['seconds']:.0f} s",
        f"  σ_xx in a rail at the centre {rail / 1e6:.1f} MPa; mean over the beam's cross-section {beam / 1e6:.1f} MPa",
    ]
    if notch:
        lines.append(f"  σ_xx in the notch {released.stress_at((start - notch / 2, 0.02, t / 2))[0] / 1e6:.1f} MPa")
    arm = released.displacement_at((start + lg.ARM_WIDTH / 2, 0.02, t / 2))
    edge = released.displacement_at((start - 1.0, lg.ARM_REACH + 0.05, t / 2))
    lines.append(
        f"  u_x where the notch meets the arm {arm[0] * 1e3:.2f} nm; the strip's edge beside the arm: u_x "
        f"{edge[0] * 1e3:.2f}, u_y {edge[1] * 1e3:.2f}, u_z {edge[2] * 1e3:.2f} nm"
    )
    print("\n".join(lines), flush=True)
    return rail, beam


def main():
    """Solve each notch before and after the release, or with --check-only print the sizes and the memory."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--level", default="smoke", choices=sorted(lg.LEVELS))
    parser.add_argument("--notches", type=float, nargs="*", default=list(lg.NOTCHES))
    parser.add_argument("--undercut", type=float, default=lagala_oxide.UNDERCUT, help="µm at the device layer")
    parser.add_argument("--oxide-stress", type=float, default=lagala_oxide.OXIDE_STRESS / 1e6, help="MPa, biaxial")
    parser.add_argument(
        "--orientation",
        type=float,
        default=0.0,
        help="degrees of [100] from the beam for cubic Si (0: [100], the default; 45: [110])",
    )
    parser.add_argument("--notch-width", type=float, default=lg.NOTCH_WIDTH,
                        help="µm (default the layout's 1/3 of the width, 0.217; Fig. 4's SEM: 0.24)")  # fmt: skip
    parser.add_argument("--isotropic", action="store_true",
                        help="the isotropic Si of Leijssen 2017's simulation (E 170 GPa) instead of cubic")  # fmt: skip
    parser.add_argument("--n-modes", type=int, default=6, help="per class")
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--memory-gb", type=float, default=None)
    parser.add_argument("--check-only", action="store_true", help="print the sizes and the memory, solve nothing")
    args = parser.parse_args()
    if args.isotropic:
        args.orientation = None
    start_output("lagala_oxide", __file__, args.threads, args.memory_gb, check_only=args.check_only)
    print(
        f"level {args.level}, undercut {args.undercut:g} µm, BOX {lagala_oxide.BOX:g} µm, oxide stress "
        f"{args.oxide_stress:g} MPa before release, device layer unstressed; notch {args.notch_width * 1e3:.0f} nm "
        "wide; silicon "
        + (
            "isotropic (E 170 GPa)"
            if args.orientation is None
            else f"cubic, [100] at {args.orientation:g}° from the beam"
        )
    )
    target, ratio = measured(), measured_ratio()
    rows = []
    for notch in args.notches:
        started = time.time()
        structure = lagala_oxide.structure(
            notch,
            args.undercut,
            oxide_stress=args.oxide_stress * 1e6,
            orientation=args.orientation,
            notch_width=args.notch_width,
        )
        model = structure.mesh(lg.LEVELS[args.level], quiet=True)
        print(f"\n== notch {notch:g} µm: {model.report.status_line()} ({time.time() - started:.0f} s)", flush=True)
        if args.check_only:
            unknowns = model.degrees_of_freedom()["mechanics"]
            print(f"  {unknowns:,} mechanical unknowns (both classes alike)", flush=True)
            if unknowns > 1.5e6 and (total_memory_gb() or 0) < 32:
                print("  memory not predicted: PARDISO's analysis of this many unknowns needs more than this computer")
                continue
            for name, symmetry in CLASSES.items():
                print_memory(model, "mechanics", symmetry, 2e6, label=name)
            continue
        note = f", {args.threads} threads"
        print(" unstressed:")
        before = first_in_plane(solve_classes(model, 1.2e6, args.n_modes, None, note))
        released = mechanics.release(model, quiet=True)
        rail, beam = report_release(model, released, notch)
        print(" released:")
        after = first_in_plane(solve_classes(model, 2.4e6, args.n_modes, released, note))
        rows.append((notch, before, after, rail, beam))
        del released, model

    if rows:
        print(
            "\nfirst in-plane modes (MHz): unstressed -> released by the oxide, against the measured (the paper's"
            " 10 µm notch; a/b against Fig. 5(c), three devices averaged)"
        )
        print(f"{'notch':>6} {'mode':>13} {'unstressed':>11} {'released':>9} {'measured':>9} {'released/meas.':>15}"
              f" {'σ rail (MPa)':>13}")  # fmt: skip
        for notch, before, after, rail, beam in rows:
            for name in CLASSES:
                m = target[notch][name]
                print(f"{notch:>6g} {name:>13} {before[name] / 1e6:>11.4f} {after[name] / 1e6:>9.4f} {m:>9.4f} "
                      f"{after[name] / 1e6 / m - 1:>+14.1%} {rail / 1e6:>13.1f}")  # fmt: skip
            print(f"{'':>6} {'a/b':>13} {before['differential'] / before['common']:>11.3f} "
                  f"{after['differential'] / after['common']:>9.3f} {ratio[notch]:>9.4f} "
                  f"{after['differential'] / after['common'] / ratio[notch] - 1:>+14.1%}  (Fig. 5(c))")  # fmt: skip


if __name__ == "__main__":
    main()
