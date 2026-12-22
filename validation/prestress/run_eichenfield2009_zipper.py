"""The zipper of Eichenfield et al., Nature 459, 550 (2009): a second published zipper beside Chan 2009.

See VALIDATION.md, "Eichenfield 2009 zipper".

The device of its SEM (SI): two silicon nitride beams 36 µm long, 650 nm wide, 400 nm thick, 120 nm apart, 55
holes of 330 × 330 nm each, a = 640 nm, the lattice "varied harmonically from the center to the ends". What the
paper gives to compare with:

- FEM: "the lowest order in-plane common (h1c) and differential (h1d) mechanical modes ... have frequencies of
  8.19 and 8.16 MHz", "when accounting for ∼0.75 GPa of internal tensile stress in the nitride film"
- FEM: L_OM = 2.1 µm for s = 120 nm, from its Fig. 2b (the static tuning of the bonded mode with the gap; SI: 2.09
  µm from the SEM geometry); m_x = 43 pg, the mass of the two beams
- measured: λ ≈ 1543 nm; on h1d, L_OM = 1.58 µm (g_OM/2π = 123 GHz/nm)

Its FEM is Chan 2009's ("comparison to FEM mechanical simulations [Chan et al. 2008]"), so where it gives nothing
the choices are Chan 2009's (zippers.EICHENFIELD2009): Y = 290 GPa, ρ = 3100 kg/m³, ν = 0.23, the pads of Chan's
Fig. 9, the quadratic grade over the central 15 holes, rectangular holes. Its g_OM is per half the change in gap,
with the mode normalized as in Chan 2009 (run_chan2009_coupling.py).

Run from the repository root, in the phofo_sim conda environment::

    python validation/prestress/run_eichenfield2009_zipper.py         # five minutes on an office computer
    python validation/prestress/run_eichenfield2009_zipper.py --skip-mechanics --preset medium --optical-holes 27 --check-only

It writes what it prints to validation/prestress/results/eichenfield2009_<arguments>_<computer>_<date>.txt (_check
with --check-only; run_output.py). The run of 17 November on the office desktop was kept with > before it did.
"""

import argparse
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tests"))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # validation/: run_output

import conftest  # noqa: E402, F401  (it puts the package on the path)
import zippers  # noqa: E402
from run_output import start_output  # noqa: E402
from zippers import EICHENFIELD2009 as D  # noqa: E402

PAPER = {"h1c": 8.19, "h1d": 8.16}  # MHz, FEM
STATIC_LENGTH, MEASURED_LENGTH, MEASURED_WAVELENGTH = 2.1, 1.58, 1543.0  # µm, µm, nm
OPTICAL_HOLES = 10  # as for Chan 2009


def mechanics(order=2):
    """Part 1: print the MHz modes, released from 0.75 GPa, from 1 GPa, under a uniform stress and without.

    Parameters
    ----------
    order : int, default 2
        The element order.
    """
    print(f"1. The MHz modes of {D.name}: the nitride only, elements of 0.12 µm, order {order}")
    print(f"   the two beams between the pads: {zippers.beams_mass(D) * 1e15:.1f} pg (paper: m_x = 43 pg)")
    cases = {
        f"released from {D.film / 1e9:g} GPa": dict(),
        "released from 1 GPa (Chan 2009's)": dict(film=1e9),
        f"{D.film / 1e9:g} GPa along x everywhere, not released": dict(prestress=(D.film, 0, 0, 0, 0, 0)),
        "without stress": dict(prestressed=False),
    }
    labels = ("h1c", "h1d", "h2d", "h3d", "v1c", "v1d", "t1d", "c1c", "h9d")
    print(f"   {'':45} " + " ".join(f"{label:>7}" for label in labels))
    print(f"   {'paper (FEM)':45} " + " ".join(f"{PAPER.get(label, float('nan')):>7.2f}" for label in labels))
    for name, case in cases.items():
        started = time.perf_counter()
        if "prestress" in case:
            model = zippers.zipper(D)
            modes = zippers.table_1(model, case["prestress"], order, D)
        else:
            design = D._replace(**{k: v for k, v in case.items() if k == "film"})
            modes = zippers.solve(design, prestressed=case.get("prestressed", True), order=order)[2]
        values = " ".join(f"{modes[label][0] / 1e6:>7.3f}" if label in modes else f"{'-':>7}" for label in labels)
        differences = ", ".join(f"{label} {modes[label][0] / (PAPER[label] * 1e6) - 1:+.1%}" for label in PAPER)
        print(f"   {name:45} {values}   {differences} ({time.perf_counter() - started:.0f} s)", flush=True)


def coupling(preset, optical_holes):
    """Part 2: print the bonded mode, its static tuning and the coupling of h1d, against the paper.

    Parameters
    ----------
    preset : str
        The mesh preset, e.g. "smoke" or "medium".
    optical_holes : int
        The light's domain ends this many holes from the centre.
    """
    print(f"\n2. The bonded mode, its static tuning and the coupling of h1d; light over {optical_holes} holes")
    result = zippers.light_study(D, preset, optical_holes)
    f_o = result["optical"][0].frequency.real
    wavelength = zippers.C / f_o * 1e6  # µm
    volume, _ = result["rigid"]
    print(
        f"   λ_c {wavelength * 1e3:.1f} nm against the measured {MEASURED_WAVELENGTH:g} "
        f"({wavelength * 1e3 / MEASURED_WAVELENGTH - 1:+.1%}; the grade of the lattice is not published)"
    )
    print(
        f"   static L_OM {1 / abs(volume):.3f} µm against the paper's FEM {STATIC_LENGTH} µm "
        f"({1 / abs(volume) / STATIC_LENGTH - 1:+.1%})"
    )
    for label in ("h1d", "h1c", "h3d"):
        if label not in result["coupling"]:
            continue
        value, mass, row = result["coupling"][label]
        f_m = row["mechanical_frequency"].real / 1e6
        if not value:
            print(f"   {label} {f_m:.3f} MHz: g_OM = 0 (the beams move together)")
            continue
        length = wavelength / value
        line = (
            f"   {label} {f_m:.3f} MHz: g_OM = {value:.3f} ω_c/λ_c, L_OM = {length:.3f} µm, g_OM/2π = "
            f"{f_o / length * 1e-12:.0f} GHz/nm; normalized mass {mass * 1e15:.1f} pg"
        )
        if label == "h1d":
            line += f"; measured L_OM {MEASURED_LENGTH} µm ({length / MEASURED_LENGTH - 1:+.1%})"
        print(line)


def main():
    """Run the mechanics and the coupling, or with --check-only print the sizes only."""
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--preset", default="smoke")
    parser.add_argument("--optical-holes", type=int, default=OPTICAL_HOLES)
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--skip-mechanics", action="store_true")
    parser.add_argument("--memory-gb", type=float, help="factorization limit (default: half the memory)")
    parser.add_argument("--check-only", action="store_true", help="mesh, and print sizes and predicted memory only")
    args = parser.parse_args()
    start_output("eichenfield2009", __file__, args.threads, args.memory_gb, args.check_only)
    if args.check_only:
        print(f"{D.name}, light over {args.optical_holes} holes: sizes only")
        zippers.check_sizes(D, args.preset, args.optical_holes)
        return
    if not args.skip_mechanics:
        mechanics()
    coupling(args.preset, args.optical_holes)


if __name__ == "__main__":
    main()
