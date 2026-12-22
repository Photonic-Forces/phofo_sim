"""The optomechanical coupling of the zipper of Chan et al., Opt. Express 17, 3802 (2009), against its Table 1.

See VALIDATION.md, "Chan 2009 zipper: g_OM".

Table 1 gives g_OM in units of ω_c/λ_c for the in-plane differential modes: h1d 1.24, h3d 1.16, h9d 0.63, and ≈ 0
for the common ones. The paper defines (Sec. 1 and 4, Eq. 3):

- g_OM = dω_c/du, u the amplitude of a mode normalized to a root mean square of 1 over the beam's length l, so
  that the mode's mass is the mass of the two beams (43 pg);
- for the differential modes, per half the change in the slot gap: u = 1 opens the gap by 2 at a peak.

Its coupling is the moving boundary only, "averaging the displacement amplitude field pattern of the mechanical
mode against the (normalized) optical intensity" (Johnson et al.). Its Fig. 10b plots L_OM = ω_c / g_OM of the
static tuning (both beams moved rigidly) against the gap: L_OM / a_m ≈ 2 at s / a_m = 0.1, "L_OM ≈ 0.8 λ_c".

The model: the 55-hole zipper of run_chan2009_zipper.py (zippers.CHAN2009, its choices), with air and an optical
PML around the centre; beyond them the nitride carries the mechanics only. The film stress of 1 GPa is released on
it. The optical mode is the bonded fundamental (a_m/λ_c = 0.3927 in the paper).

The light's domain ends 10 holes from the centre (OPTICAL_HOLES; the defect is the central 15): all 27 need 15 GB
to factorize at smoke, more than an office computer has. --holes-check gives f_o and the static L_OM for others.

Run from the repository root, in the phofo_sim conda environment::

    python validation/prestress/run_chan2009_coupling.py                    # smoke, 4 minutes on an office computer
    python validation/prestress/run_chan2009_coupling.py --gap-elements 3   # the gap resolved better
    python validation/prestress/run_chan2009_coupling.py --skip-coupling --gap 0.06 --holes-check 8 12  # 8 minutes
    python validation/prestress/run_chan2009_coupling.py --preset medium --optical-holes 27 --check-only --threads 16

The static checks run on their own (--skip-coupling): after the coupling run the process holds too much memory for
the 12-hole model on an office computer.

It writes what it prints to validation/prestress/results/chan2009_coupling_<arguments>_<computer>_<date>.txt
(_check with --check-only; run_output.py). The runs of 17 November on the office desktop were kept with > before it
did.
"""

import argparse
import gc
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tests"))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # validation/: run_output

import conftest  # noqa: E402, F401  (it puts the package on the path)
import zippers  # noqa: E402
from run_output import start_output  # noqa: E402
from zippers import CHAN2009  # noqa: E402

from phofo_sim.results.coupling import khz  # noqa: E402

PAPER = {"h1d": 1.24, "h3d": 1.16, "h9d": 0.63}  # Table 1, g_OM in ω_c/λ_c
OPTICAL_HOLES = 10
FREQUENCIES = {"h1d": 7.91, "h1c": 7.94, "h2d": 18.2, "h2c": 18.3, "h3d": 31.8, "h3c": 32.0, "h9d": 167.7, "h9c": 168.0}


def main():
    """Run the coupling and the static tuning, or with --check-only print the sizes only."""
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--preset", default="smoke")
    parser.add_argument("--optical-holes", type=int, default=OPTICAL_HOLES)
    parser.add_argument("--holes-check", type=int, nargs="*", default=[], help="f_o and static L_OM for these too")
    parser.add_argument("--gap", type=float, nargs="*", default=[], help="µm: the static L_OM at these gaps too")
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--gap-elements", type=float, help="elements across the gap (the mesh target's override)")
    parser.add_argument("--skip-coupling", action="store_true", help="only the static tuning of --gap, --holes-check")
    parser.add_argument("--memory-gb", type=float, help="factorization limit (default: half the memory)")
    parser.add_argument("--check-only", action="store_true", help="mesh, and print sizes and predicted memory only")
    args = parser.parse_args()
    start_output("chan2009_coupling", __file__, args.threads, args.memory_gb, args.check_only)

    mesh_options = {"across": {"gap": args.gap_elements}} if args.gap_elements else {}
    if args.check_only:
        print(f"{CHAN2009.name}, light over {args.optical_holes} holes: sizes only")
        zippers.check_sizes(CHAN2009, args.preset, args.optical_holes, **mesh_options)
        return
    if not args.skip_coupling:
        coupling(args, mesh_options)
    static_tuning(args, mesh_options)


def coupling(args, mesh_options):
    """Part 1: print the coupling of the bonded optical mode to each in-plane mode, against Table 1.

    Parameters
    ----------
    args : argparse.Namespace
        The command line: its preset and optical_holes.
    mesh_options : dict
        Options for the mesh, e.g. ``{"across": {"gap": 3}}`` for --gap-elements.
    """
    print(f"1. {CHAN2009.name}: the bonded mode, its static tuning and its coupling to the in-plane modes")
    result = zippers.light_study(CHAN2009, args.preset, args.optical_holes, **mesh_options)
    print(
        "   {:>5} {:>11} {:>9} {:>10} {:>10} {:>9} {:>11} {:>8}".format(
            "mode", "paper (MHz)", "f (MHz)", "g_MB (kHz)", "surface", "m (pg)", "g_OM ω_c/λ_c", "paper"
        )
    )
    for label, (value, mass, row) in result["coupling"].items():
        g_mb, g_surface = khz(row["g_mb"]), khz(row["g_mb_surface"])
        paper = PAPER.get(label, "≈ 0" if label.endswith("c") else "")
        print(
            f"   {label:>5} {FREQUENCIES.get(label, float('nan')):>11.2f} {row['mechanical_frequency'].real / 1e6:>9.3f} "
            f"{g_mb:>10.1f} {g_surface:>10.1f} {mass * 1e15 if mass else float('nan'):>9.1f} {value:>11.3f} "
            f"{paper:>8}"
        )
    print(f"   the two beams between the pads: {zippers.beams_mass(CHAN2009) * 1e15:.1f} pg (paper: m_u = 43 pg)")


def static_tuning(args, mesh_options):
    """Part 2: print f_o and the static L_OM at each gap of --gap and hole count of --holes-check.

    The static tuning moves both beams rigidly.

    Parameters
    ----------
    args : argparse.Namespace
        The command line: its preset, optical_holes, gap (in µm) and holes_check.
    mesh_options : dict
        Options for the mesh, e.g. ``{"across": {"gap": 3}}`` for --gap-elements.
    """
    for gap, holes in [(g, args.optical_holes) for g in args.gap] + [(CHAN2009.gap, h) for h in args.holes_check]:
        gc.collect()  # the model before
        started = time.perf_counter()
        design = CHAN2009._replace(gap=gap)
        model = zippers.with_light(design, holes).mesh(args.preset, quiet=True, **mesh_options)
        optical, _ = zippers.optical_mode(model, design, q_min=100)
        f_o = optical[0].frequency.real
        volume, surface = zippers.rigid_shift(model, optical)
        length = 1 / abs(volume)
        print(
            f"\n2. Static tuning at s = {gap * 1e3:.0f} nm (s / a_m = {gap / design.period:.3f}), light over {holes} "
            f"holes, {model.mesh.ne:,} elements: a_m/λ_c = "
            f"{design.period * 1e-6 * f_o / zippers.C:.4f}; L_OM = {length:.3f} µm = {length / design.period:.2f} a_m "
            f"= {length / (zippers.C / f_o * 1e6):.3f} λ_c (surface form {1 / abs(surface):.3f} µm); paper at "
            f"s / a_m = 0.1: L_OM / a_m ≈ 2, ≈ 0.8 λ_c ({time.perf_counter() - started:.0f} s)"
        )


if __name__ == "__main__":
    main()
