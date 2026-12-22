"""Periodic cells lit by a plane wave (geom.metasurface, driven.incidence): against exact and published values.

Convergence on the presets and element orders. The numbers are in VALIDATION.md, "Plane waves on periodic cells:
gratings and metasurfaces".

The cases::

    film      a uniform film (n = 2, 0.3 µm) on glass drawn as a pattern, lit at four angles and polarizations (from
              above and below, s, p and circular): R, T and r00 against the transfer matrix (exact)
    granet    the metallic lamellar grating of Li & Haggans 1993 (ε = (0.22 + 6.71i)², d = λ = h = 1 µm, fill 0.5,
              θ = 30°, metal substrate), as a 1D grating: R0 and R-1 in TE (s) and TM (p) against Li & Haggans'
              modal method (TM: Table 1, N = 121; TE: R-1 ≈ 74 % and R0 ≈ 13 % from their Fig. 2) and Granet
              1999 Table 1 (whose TE columns carry the labels the other way round)
    checker   Li 1997's checkerboard (example 1): squares of ε 2.25 and 1, 1.25λ wide and λ thick, lit from the
              ε = 2.25 side at normal incidence, E along a side of the squares; the nine transmitted orders
              against Li's Table 1 (FMM, truncation 441)

Each case runs on every preset of --presets and every element order of --orders, one model at a time, and prints
the unknowns, the time and the differences. From the repository root, in the phofo_sim conda environment::

    python validation/metasurface/run_metasurface_check.py --threads 16 --memory-gb 100
    python validation/metasurface/run_metasurface_check.py --only checker --presets fine --orders 3 --threads 16

It writes what it prints to validation/metasurface/results/metasurface_<arguments>_<computer>_<date>.txt
(run_output.py).
"""

import argparse
import sys
import time
import traceback
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tests"))  # the repository's tests: conftest
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # validation/: run_output

import conftest  # noqa: E402, F401  (it puts the package on the path)
import numpy as np  # noqa: E402
from run_output import start_output  # noqa: E402

CASES = ("film", "granet", "checker")
WAVELENGTH = 1.0  # µm, every case

# Li & Haggans 1993: TM from Table 1 (modal method, N = 121); TE read off Fig. 2 (about 74 % and 13 %). Granet 1999
# Table 1 (converged): TE "R0" 0.7342789, "R-1" 0.1317092; TM R0 0.8484781, R-1 0.1015545.
GRANET = {"s": {(0, 0): 0.1317092, (-1, 0): 0.7342789}, "p": {(0, 0): 0.8484781, (-1, 0): 0.1015545}}
LI_HAGGANS_TM = {(0, 0): 0.84843, (-1, 0): 0.10162}

# Li 1997 Table 1, transmitted orders (%), E along a side of the squares; which diagonal is which is fixed by the
# polarization chosen below (E along (1, -1)).
LI1997 = {
    (-1, -1): 4.308,
    (-1, 0): 12.860,
    (-1, 1): 6.196,
    (0, -1): 12.860,
    (0, 0): 17.486,
    (0, 1): 12.860,
    (1, -1): 6.196,
    (1, 0): 12.860,
    (1, 1): 4.308,
}


def frequency():
    from phofo_sim.units import SPEED_OF_LIGHT

    return SPEED_OF_LIGHT / (WAVELENGTH * 1e-6)


def mesh(structure, preset, order):
    return structure.mesh(preset, order=order, quiet=True)


def film(preset, order):
    """A uniform film drawn as a pattern against the transfer matrix."""
    from phofo_sim import driven
    from phofo_sim.geom import metasurface
    from phofo_sim.geom import primitives as P
    from phofo_sim.materials import Isotropic, Vacuum
    from phofo_sim.solve.driven.layers import Stack

    layer = metasurface.Layer(
        0.3, Vacuum(), "layer", [metasurface.Inclusion([P.rectangle(5, 5)], Isotropic(n=2.0), "film")]
    )
    model = mesh(metasurface.cell({"x": 0.6, "y": 0.5}, [layer], WAVELENGTH, substrate=Isotropic(n=1.5)), preset, order)
    exact = Stack((0.0, 0.3), (2.25, 4.0, 1.0))
    print(f"  {'wave':>40} {'unknowns':>9} {'s':>5} {'dR':>9} {'dT':>9} {'R+T-1':>9} {'|dr00|':>9}")
    for theta, phi, pol, side in (
        (0, 0, "s", "above"),
        (30, 20, "p", "above"),
        (40, 0, "s", "below"),
        (25, 60, (1, 1j), "above"),
    ):
        wave = driven.incidence(theta, phi, pol, side)
        response = driven.solve(model, wave, [frequency()], quiet=True)
        k0 = 2 * np.pi / WAVELENGTH
        field = exact.field(k0, response.k_parallel[0], wave.polarization, side, np.radians(phi))
        e, r = field.efficiencies(), field.specular()["r"]
        r_exact = np.array([r[i] * wave.polarization[i] if wave.polarization[i] != 0 else 0 for i in (0, 1)])
        r_fem = np.array([response.amplitude(side, 0, 0, p)[0] for p in ("s", "p")])
        print(
            f"  {wave.description:>40} {len(response.free_dofs):>9,} {response.info['seconds']:>5.0f} "
            f"{response.reflectance[0] - e['R']:>+9.1e} {response.transmittance[0] - e['T']:>+9.1e} "
            f"{response.balance[0] - 1:>+9.1e} {np.abs(r_fem - r_exact).max():>9.1e}"
        )


def granet(preset, order):
    """Li & Haggans' metallic lamellar grating: R0 and R-1 in TE and TM."""
    from phofo_sim import driven
    from phofo_sim.geom import metasurface
    from phofo_sim.materials import Isotropic, Vacuum

    metal = Isotropic(permittivity=(0.22 + 6.71j) ** 2)
    ridge = metasurface.Inclusion([metasurface.bar(0.25, 0.5)], metal, "ridge")
    grating = metasurface.grating(
        1.0, [metasurface.Layer(1.0, Vacuum(), "groove", [ridge])], WAVELENGTH, substrate=metal
    )
    model = mesh(grating, preset, order)
    for pol in ("s", "p"):
        response = driven.solve(model, driven.incidence(30, 0, pol), [frequency()], quiet=True)
        values = {key: response.efficiency("above", *key)[0] for key in ((0, 0), (-1, 0))}
        diff = {key: values[key] - GRANET[pol][key] for key in values}
        print(
            f"  {'TE (s)' if pol == 's' else 'TM (p)'}: {len(response.free_dofs):,} unknowns, "
            f"{response.info['seconds']:.0f} s; R0 {values[(0, 0)]:.6f} ({diff[(0, 0)]:+.1e}), R-1 "
            f"{values[(-1, 0)]:.6f} ({diff[(-1, 0)]:+.1e}), absorbed in the cell {response.absorption[0]:.4f}, "
            f"R0 + R-1 + A {values[(0, 0)] + values[(-1, 0)] + response.absorption[0]:.5f}"
        )


def checker(preset, order):
    """Li 1997's checkerboard: the nine transmitted orders."""
    from phofo_sim import driven
    from phofo_sim.geom import metasurface
    from phofo_sim.geom import primitives as P
    from phofo_sim.materials import Isotropic, Vacuum

    d = 1.25 * np.sqrt(2)
    glass = Isotropic(permittivity=2.25)
    diamond = P.polygon([(d / 2, 0), (0, d / 2), (-d / 2, 0), (0, -d / 2)])
    layer = metasurface.Layer(1.0, Vacuum(), "layer", [metasurface.Inclusion([diamond], glass, "squares")])
    model = mesh(metasurface.cell({"x": d, "y": d}, [layer], WAVELENGTH, superstrate=glass), preset, order)
    response = driven.solve(model, driven.incidence(0, 0, (-1, 1)), [frequency()], quiet=True)
    diffs = []
    rows = []
    for (m, n), value in LI1997.items():
        e = 100 * response.efficiency("below", m, n)[0]
        diffs.append(e - value)
        rows.append(f"T({m:+d},{n:+d}) {e:7.3f} ({e - value:+.3f})")
    print(
        f"  {len(response.free_dofs):,} unknowns, {response.info['seconds']:.0f} s; R {response.reflectance[0]:.5f}, "
        f"T {response.transmittance[0]:.5f}, R + T - 1 {response.balance[0] - 1:+.1e}; largest |T - Li| "
        f"{max(abs(np.array(diffs))):.3f} points"
    )
    for i in range(0, 9, 3):
        print("    " + "   ".join(rows[i : i + 3]))


def main():
    """Run the chosen cases on every preset and order."""
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--only", nargs="+", choices=CASES, help="run only these cases")
    parser.add_argument("--presets", nargs="+", default=["smoke", "medium", "fine"])
    parser.add_argument("--orders", nargs="+", type=int, default=[2, 3])
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--memory-gb", type=float, help="factorization limit (default: half the memory)")
    args = parser.parse_args()
    path = start_output("metasurface", __file__, args.threads, args.memory_gb)
    for case in args.only or CASES:
        for preset in args.presets:
            for order in args.orders:
                print(f"\n== {case}, {preset} mesh, element order {order}", flush=True)
                started = time.perf_counter()
                try:
                    {"film": film, "granet": granet, "checker": checker}[case](preset, order)
                except Exception:  # report it and go on with the next
                    traceback.print_exc(file=sys.stdout)
                print(f"({time.perf_counter() - started:.0f} s)", flush=True)
    print(f"\nwritten to {path}")


if __name__ == "__main__":
    main()
