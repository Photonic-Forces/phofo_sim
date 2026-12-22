"""Benchmark: the photothermal force on the breathing mode of the GaAs microdisk of Primo et al. (2021).

phofo_sim.benchmarks.primo2021: the disk of Primo et al., APL Photonics 6,
086101 (2021), against their Fig. 2a, recomputed from their data.

1. run_thermal: τ_1 of the slowest thermal mode.
2. run: the force per photon on the breathing mode, total, volume and surface (the benchmark's docstring).
3. The convergence of the force with the number of thermal modes (Primo Fig. 2b): mode 1 alone, 6 and 40 modes,
   against the direct solve.

Smoke on an office computer in about two minutes (4 threads); full on a workstation.

Run from the repository root::

    python validation/photothermal/run_primo2021_disk.py
    python validation/photothermal/run_primo2021_disk.py --level full --threads 16
    python validation/photothermal/run_primo2021_disk.py --level full --check-only   # sizes and predicted memory only

Writes validation/photothermal/results/primo2021_disk_<arguments>_<computer>_<date>.txt (run_output.py). The
numbers are in VALIDATION.md, "Primo 2021 disk".
"""

import argparse
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # validation/: run_output

from run_output import print_memory, start_output  # noqa: E402

from phofo_sim import thermal  # noqa: E402
from phofo_sim.benchmarks import primo2021  # noqa: E402
from phofo_sim.physics.optomechanics import thermal_mode_forces  # noqa: E402
from phofo_sim.physics.thermal import thermo_optic  # noqa: E402

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--level", default="smoke", choices=sorted(primo2021.LEVELS))
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--memory-gb", type=float, default=None)
    parser.add_argument("--modes", type=int, default=60, help="thermal modes for the convergence (Fig. 2b)")
    parser.add_argument("--check-only", action="store_true", help="print the sizes and the memory, solve nothing")
    args = parser.parse_args()
    start_output("primo2021_disk", __file__, args.threads, args.memory_gb, check_only=args.check_only)
    if args.check_only:
        m = primo2021.M_CANDIDATES[0]
        model = primo2021.structure(m).mesh(primo2021.LEVELS[args.level]["preset"], quiet=True)
        print(f"m = {m}, {args.level}: {model.degrees_of_freedom()}")
        print_memory(model, "optics", primo2021.WHISPERING, 200e12)
        print_memory(model, "mechanics", primo2021.AXISYMMETRIC, primo2021.BREATHING_NEAR)
        sys.exit(0)
    print(primo2021.run_thermal(args.level).table())
    report = primo2021.run(args.level, quiet=False)
    print(report.table())

    model, light, motion = report.results["model"], report.results["optical"], report.results["mechanical"]
    direct = report.results["table"][0]
    source = thermal.absorption(model, light[0])
    tm = thermal.modes(model, n_modes=args.modes, source=source, quiet=True)
    totals, volumes = thermal_mode_forces(model, tm, motion[0])
    print(f"\nconvergence with the number of thermal modes ({len(tm)} found; Primo: 2.04, 0.975, 1.000 for the total)")
    print(f"  {'modes':>5} {'Im total / direct':>18} {'Im volume / direct':>19}")
    for n in (1, 3, 6, 20, 40, len(tm)):
        print(
            f"  {n:>5} {totals[:n].sum().imag / direct.force_per_watt.imag:>18.3f} "
            f"{volumes[:n].sum().imag / direct.volume_per_watt.imag:>19.3f}"
        )
    for k in (0, 2):
        print(
            f"  thermal mode {k + 1}: τ = {tm.taus[k] * 1e6:.4g} µs, Im/Re of its force {totals[k].imag / totals[k].real:.3g}"
        )

    # the thermo-optic coupling of the slowest thermal mode (Primo: G_θ = 8.614e10 1/(s K), R_th = 5.759e4 K/W)
    G, per_watt = thermo_optic.mode_couplings(tm, light[0])
    r_th = tm.thermal_resistances()
    print("\nthermo-optic coupling of thermal mode 1 (Primo's simulation: G_θ 8.614e10 1/(s K), R_th 5.759e4 K/W)")
    print(
        f"  G_θ,1 = {G[0]:.4g} 1/(s K) ({G[0] / 8.614e10:.3f} of Primo's), R_th,1 = {r_th[0]:.4g} K/W "
        f"({r_th[0] / 5.759e4:.3f}); the product, the static shift per W of mode 1: {abs(per_watt[0]):.4g} rad/(s W) "
        f"({abs(per_watt[0]) / (8.614e10 * 5.759e4):.3f})"
    )
    print(
        f"  all {len(tm)} modes: {per_watt.sum() / 2 / np.pi / 1e12:.4g} THz/W = {per_watt.sum() / 2 / np.pi / 1e9 / 1e3:.4g} "
        f"GHz/mW (the standing wave's; Primo measured 1695 GHz/mW on the fabricated R = 5.1 µm disk)"
    )
