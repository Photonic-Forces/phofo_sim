"""The cooldown-stress benchmarks at full size: the runs too large for an office desktop, and the rest for the record.

Each run is a benchmark of ``phofo_sim.benchmarks`` at its "full" level (VALIDATION.md, "Cooldown stress:
aluminium and oxide on silicon"); the smoke level of each runs on a desktop in under two minutes. Runs, smallest
first::

    youssefi              Youssefi 2025 Al drums over Si trenches, R = 60-100 µm: tension and fundamental (35k
                          unknowns; ran on the desktop, 16 December 2026)
    nist-drums            the NIST group's Al drums on sapphire: the tension each keeps, Peterson 2019's higher
                          modes (ran on the desktop, 87 s)
    conti                 Conti 2024 Al contacts on oxidized Si at 3 K, a quarter in prisms: two releases (Al from
                          573 K and from 293 K), about 600k unknowns each (4 min each on the desktop, once)
    pla                   Pla 2018 Al wire on Si at 20 mK, plane strain, order 3, near the wire 12.5 nm tetrahedra:
                          the strain under the wire against their Fig. 10; size it with --check-only
    stepped-drums         the stepped NIST drums of Lecocq 2015 and Teufel 2011a at their fitted clamp and film
                          stress (VALIDATION.md, "Cooldown stress", the stepped drum), at 0.2, 0.14 and 0.1 µm,
                          order 3: the gap, the tension and the fundamental on the released shape, converged
                          (0.2 µm: 4 min each on the desktop)

Run from the repository root::

    python validation/cooldown/run_cooldown.py --check-only      # elements of each model, a minute
    python validation/cooldown/run_cooldown.py                   # all runs, one after another
    python validation/cooldown/run_cooldown.py --only pla conti --threads 16 --memory-gb 100

On a workstation, each run can go in a process of its own (one --only each).

Needs phofo_sim 0.3.0 or later (mechanics.Cooldown). Writes
validation/cooldown/results/cooldown_<arguments>_<computer>_<date>.txt (run_output.py): each run's comparison table,
its notes and its time. Exits with 1 if a run stopped with an error (its traceback in that file), after the others
ran.
"""

import argparse
import importlib
import os
import sys
import time
import traceback
from collections.abc import Callable
from pathlib import Path
from typing import NamedTuple

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # validation/: run_output

from run_output import start_output  # noqa: E402


def _benchmark(module):
    return importlib.import_module(f"phofo_sim.benchmarks.{module}")


def _pla():
    m = _benchmark("pla2018")
    settings = m.LEVELS["full"]
    return m.build_model(settings["near"], settings["wire"], settings["far"])


def _conti():
    m = _benchmark("conti2024")
    s = m.LEVELS["full"]
    return m.build_model(s["far"], s["near"], s["top_prism"], s["ratio"], s["order"])


STEPPED = {  # drum: (radius µm, cold K, coverage, film stress Pa), fitted on the desktop at 0.2 µm, 16 December 2026
    "lecocq2015": (8.25, 0.025, 0.92, 245e6),
    "teufel2011a": (7.5, 0.040, 0.71, -58e6),
}
STEPPED_MESHES = (0.2, 0.14, 0.1)  # µm, order 3


def _stepped_model():
    m = _benchmark("nist_drums")
    radius, _, coverage, stress = STEPPED["lecocq2015"]
    return m.stepped_model(radius, m.Clamp(coverage=coverage, film_stress=stress), STEPPED_MESHES[-1], 3)


def _stepped_drums():
    """Each fitted drum at each mesh: the gap and frequency it was fitted to, as the mesh is refined."""
    m = _benchmark("nist_drums")
    measured = {"lecocq2015": (40.0, 15.9), "teufel2011a": (50.0, 10.69)}
    for name, (radius, cold, coverage, stress) in STEPPED.items():
        for maxh in STEPPED_MESHES:
            started = time.perf_counter()
            r = m.stepped_drum(radius, m.Clamp(coverage=coverage, film_stress=stress), cold, maxh=maxh, order=3)
            gap, f = measured[name]
            print(f"{name} at {maxh:g} µm ({r['elements']} elements): gap {1e3 * r['gap']:.2f} nm (measured {gap:g}), "
                  f"drop {1e3 * r['drop']:.1f} nm, tension {r['tension'] / 1e6:.1f} MPa, fundamental drawn "
                  f"{r['drawn'][0] / 1e6:.3f} MHz, released shape {r['released'][0] / 1e6:.3f} MHz (measured {f:g}), "
                  f"stable {r['stable']}, {time.perf_counter() - started:.0f} s", flush=True)  # fmt: skip


class Run(NamedTuple):
    """One run: what it does, and the meshed model --check-only sizes (None: a small one, not checked)."""

    label: str
    call: Callable[[], None]
    model: Callable | None = None


def _full(module):
    """A benchmark's run at its full level, its comparison table printed."""

    def call():
        print(_benchmark(module).run(level="full").table(), flush=True)

    return Run(f'{module}.run(level="full")', call)


RUNS = {
    "youssefi": _full("youssefi2025"),
    "nist-drums": _full("nist_drums"),
    "conti": _full("conti2024")._replace(model=_conti),
    "pla": _full("pla2018")._replace(model=_pla),
    "stepped-drums": Run("the stepped drums", _stepped_drums, _stepped_model),
}


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--threads", type=int, default=os.cpu_count())
    parser.add_argument("--only", nargs="+", choices=list(RUNS), metavar="RUN", help=f"run only these: {list(RUNS)}")
    parser.add_argument("--check-only", action="store_true", help="mesh each model and print its size only")
    parser.add_argument("--memory-gb", type=float, help="the factorization limit (ps.limit_memory)")
    args = parser.parse_args()
    start_output("cooldown", __file__, args.threads, memory_gb=args.memory_gb, check_only=args.check_only)
    failed = []
    for name in args.only or list(RUNS):
        run = RUNS[name]
        print(f"\n=== {name}: {run.label}", flush=True)
        started = time.perf_counter()
        try:
            if args.check_only and run.model is None:
                print("small: not checked", flush=True)
            elif args.check_only:
                model = run.model()
                print(f"{model.mesh.ne} elements, {model.mesh.nv} vertices", flush=True)
            else:
                run.call()
        except Exception:
            traceback.print_exc()
            failed.append(name)
        print(f"--- {name}: {time.perf_counter() - started:.0f} s", flush=True)
    if failed:
        print(f"\nstopped with an error: {failed}", flush=True)
        sys.exit(1)


if __name__ == "__main__":
    main()
