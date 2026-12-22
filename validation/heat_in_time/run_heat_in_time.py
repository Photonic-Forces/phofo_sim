"""Heat in time at smoke and full level, on a workstation.

The benchmarks of phofo_sim.benchmarks.heat_in_time, each solved by the reduced model (thermal.reduce) and the
inverse Laplace transform (thermal.invert) and compared with the exact solution::

    run_bar   the heated bar switched on, and under a rectangular pulse, against the exact series
    run_slab  a constant flux through the face of a half-space (ierfc), and
              a Gaussian pulse through it, with Shayduk & Gaal 2020's peak (2.15 at 0.54 tau)
    run_spot  a Gaussian pulse on a Gaussian spot, the centre of the spot against the exact integral

and of the stepper (thermal.transient, and the Newton of thermal.heat), to be timed here::

    stepped  heat_in_time.run_stepped: the bar and the Gaussian pulse again, stepped in time, and the
             insulated bar's heat
    claw     hauer2019.run_transient: the claw from 4.2 K stepped along its T³ curves, against Kirchhoff
    heat     hauer2019.run: the claw's steady state by thermal.heat's Newton

of radiating faces, films in prisms and interface conductances::

    radiating   radiating_plate.run_radiating: the radiating plate, held, heated and switched on
    strings     kanellopulos2025.run: SiN strings 10-100 um, their slowest mode and Eq. 3
    spheres     heat_interfaces.run_spheres: a sphere heated in a medium, perfect contact and through
                G; a gold-like nanosphere cooling through G (reduced, Laplace, stepped)
    stack       heat_interfaces.run_stack: metal on glass under a modulated spot, through G and through
                Cahill's 2 nm layer, against Feldman's recursion

of a particle in a plane wave (driven.plane_wave)::

    mie         mie_absorption.run: a silicon and a gold sphere, sigma_abs and sigma_ext against Mie
    substrate   mie_absorption.run_substrate: the same on a substrate of the medium; Barella's sphere on glass
                and sapphire (notes)

and from the plane wave to the temperature::

    baffou      baffou2011.run: a 100 nm gold sphere in water, sigma_abs, its heat steady and after a pulse,
                and Gamma at R = 5 nm against exact answers; Baffou 2011 and Hu & Hartland 2002 as context
    rod         ekici2008.run: a gold rod against the sphere of its volume after a pulse, through G

and of silicon on glass, on and off resonance, and on a membrane::

    zograf      zograf2017.run: a silicon sphere on glass at 632.8 nm, the chain against Mie and the
                monopole over air; Zograf 2017's Fig. 6b (the MD and MQ peaks, gold) as context
    membrane    fiedler2025.run: a silicon sphere on a 15 nm Si3N4 membrane in vacuum against its contact
                area; the membrane against the radial law, Fiedler 2025's numbers as context

and of gold on a substrate, in time and steady::

    disks       rouxel2020.run: gold disks on sapphire after one pulse, through G; the disk on a sink
                against the exact series, two routes; Rouxel 2020's Fig. 4c, d
    membranes   panais2023.run: a gold disk on a 40 nm silica membrane under an 80 MHz train; the disk on
                a sink against the exact transfer, two routes; Panais 2023's Fig. 3
    nitride     panais2024.run: the same disk on 15 and 50 nm Si3N4; the bare membrane against Eq. 1
                over the footprint, two routes; Panais 2024's Fig. 3
    setoura     setoura2013.run: a gold sphere on glass, CaF2, sapphire, steady; the half-embedded
                isothermal sphere against Eq. 1 with the mean k; k_eff sunk 0.3 nm against Table 1
    rods        park2012.run: a gold rod on quartz in air; the isothermal rod on a sink, two
                routes; Park 2012's tau in air and the G_s that gives it

and of absorption that follows the temperature::

    nanoblock   duh2020.run: a silicon block on quartz in oil cooling from 1500 K, the quartz along
                Table 1's curve; the stepper from a warm start against the reduced model's impulse response;
                Duh 2020's Fig. 4b as context, on Table 1's quartz and on crystalline quartz
    blocks      duh2020_steady.run: silicon blocks 100-190 nm on quartz in air under 561 nm CW light,
                air and quartz along Table 1's curves; C_abs(T) crossed with the heating; the crossing
                against direct solves; Duh's Fig. 3e-g

At smoke on an office computer: bar, slab, spot 1.2 s, 3.2 s, 26 s; stepped 5 s; claw about 20 s;
heat about 20 s; radiating 2 s, strings 15 s; spheres 37 s, stack 5 s;
mie 28 s, substrate 53 s; baffou 4 minutes, rod 20 s, zograf 3 minutes, membrane 35 s; disks 2 minutes,
membranes 45 s, nitride 50 s, setoura 10 s, rods 2 minutes; nanoblock 2 minutes, blocks 6 minutes. The first full
runs (a workstation, 11 and 12 December 2026) set the full tolerances (VALIDATION.md, "Heat in time against
exact answers"; the nanoparticle cases are under "Nanoparticles heated by light", the claw under "Hauer 2019 claw").

Run from the repository root::

    python validation/heat_in_time/run_heat_in_time.py --threads 16
    python validation/heat_in_time/run_heat_in_time.py --levels full --cases spot --threads 16
    python validation/heat_in_time/run_heat_in_time.py --cases stepped claw heat --threads 16
    python validation/heat_in_time/run_heat_in_time.py --cases radiating strings spheres stack --threads 16
    python validation/heat_in_time/run_heat_in_time.py --cases mie substrate --threads 16
    python validation/heat_in_time/run_heat_in_time.py --cases baffou rod --threads 16
    python validation/heat_in_time/run_heat_in_time.py --cases zograf membrane --threads 16
    python validation/heat_in_time/run_heat_in_time.py --cases disks membranes nitride setoura rods --threads 16
    python validation/heat_in_time/run_heat_in_time.py --cases nanoblock blocks --threads 16

Writes validation/heat_in_time/results/heat_in_time_<arguments>_<computer>_<date>.txt (run_output.py). A case that
stops with an error prints its traceback and the rest still run; the script exits with 1 if any case failed or stopped.
"""

import argparse
import sys
import time
import traceback
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # validation/: run_output

from run_output import start_output  # noqa: E402

from phofo_sim.benchmarks import (  # noqa: E402
    baffou2011,
    duh2020,
    duh2020_steady,
    ekici2008,
    fiedler2025,
    hauer2019,
    heat_in_time,
    heat_interfaces,
    kanellopulos2025,
    mie_absorption,
    panais2023,
    panais2024,
    park2012,
    radiating_plate,
    rouxel2020,
    setoura2013,
    zograf2017,
)

CASES = {
    "bar": heat_in_time.run_bar,
    "slab": heat_in_time.run_slab,
    "spot": heat_in_time.run_spot,
    "stepped": heat_in_time.run_stepped,
    "radiating": radiating_plate.run_radiating,
    "strings": kanellopulos2025.run,
    "spheres": heat_interfaces.run_spheres,
    "stack": heat_interfaces.run_stack,
    "mie": mie_absorption.run,
    "substrate": mie_absorption.run_substrate,
    "baffou": baffou2011.run,
    "rod": ekici2008.run,
    "zograf": zograf2017.run,
    "membrane": fiedler2025.run,
    "disks": rouxel2020.run,
    "membranes": panais2023.run,
    "nitride": panais2024.run,
    "setoura": setoura2013.run,
    "rods": park2012.run,
    "nanoblock": duh2020.run,
    "blocks": duh2020_steady.run,
    "claw": hauer2019.run_transient,
    "heat": hauer2019.run,
}

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--levels", nargs="+", default=["smoke", "full"], choices=sorted(heat_in_time.LEVELS))
    parser.add_argument("--cases", nargs="+", default=["bar", "slab", "spot"], choices=list(CASES))
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--memory-gb", type=float, default=None)
    args = parser.parse_args()
    start_output("heat_in_time", __file__, args.threads, args.memory_gb)
    failed = []
    for level in args.levels:
        for case in args.cases:
            start = time.perf_counter()
            try:
                report = CASES[case](level)
            except Exception as error:  # noqa: BLE001 - one case's error is printed, the rest still run
                print(f"\n{case} at {level}: stopped with {type(error).__name__}: {error}")
                traceback.print_exc(file=sys.stdout)
                failed.append(f"{case} ({level}, error)")
                continue
            print()
            print(report.table())
            for name, result in report.results.items():
                info = getattr(result, "info", {})
                print(f"  {name}: " + ", ".join(f"{key} {value}" for key, value in info.items()))
            print(f"({time.perf_counter() - start:.1f} s)")
            if not report.passed:
                failed.append(f"{case} ({level})")
            sys.stdout.flush()
    print("\nall passed" if not failed else f"\nfailed: {', '.join(failed)}")
    sys.exit(1 if failed else 0)
