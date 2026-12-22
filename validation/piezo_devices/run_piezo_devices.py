"""The piezo-optomechanical device benchmarks at full size: the runs too large for an office desktop.

Each run is a benchmark of ``phofo_sim.benchmarks`` at its "full" level (VALIDATION.md, "Piezoelectric devices",
one section per device); the smoke level of each runs on a desktop. `RUNS` below is the one list of runs, smallest first; --help
prints it with what each run does, --list prints the names a bare call runs, one per line. A bare call runs every
run but the opt-in ones, which run only when named with --only: weaver-beam (the Weaver beam on the medium mesh,
435 GB; it did not fit a workstation of 256 GB) and arrangoiz-cavity-w068 to -w072 (the cavity with other block widths, a study).

Run from the repository root::

    python validation/piezo_devices/run_piezo_devices.py --list            # the default runs, smallest first
    python validation/piezo_devices/run_piezo_devices.py --check-only      # elements of each model, minutes
    python validation/piezo_devices/run_piezo_devices.py                   # the default runs, one after another
    python validation/piezo_devices/run_piezo_devices.py --only arrangoiz-cavity
    python validation/piezo_devices/run_piezo_devices.py --threads 16 --memory-gb 100

To run each in a process of its own, call it once per name of --list with --only.

Writes validation/piezo_devices/results/piezo_devices_<arguments>_<computer>_<date>.txt (run_output.py): each run's
comparison table, its notes and its time. A run that stops with an error has its traceback there; the others still
run, and the script then exits with code 1.
"""

import argparse
import importlib
import sys
import textwrap
import time
import traceback
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # validation/: run_output

from run_output import start_output  # noqa: E402


@dataclass(frozen=True)
class Run:
    """One run: a benchmark function at its arguments.

    Parameters
    ----------
    module : str
        The module in ``phofo_sim.benchmarks``.
    function : str
        The function of `module` that runs the benchmark and returns its report.
    kwargs : dict
        Its keyword arguments.
    about : str
        What the run does and how large it is, for --help.
    model : callable, optional
        Builds and meshes the model, for --check-only; None for a unit cell, which is small and not checked.
    opt_in : bool, default False
        Run only when named with --only (too large for a workstation, or a study beside the benchmark).
    """

    module: str
    function: str
    kwargs: dict
    about: str
    model: Callable | None = None
    opt_in: bool = False


def _benchmark(module):
    return importlib.import_module(f"phofo_sim.benchmarks.{module}")


def _arrangoiz_cell():
    m = _benchmark("arrangoiz_arriola2018")
    settings = m.LEVELS["full"]
    return m.unit_cell(vacuum=settings["vacuum"]).mesh(settings["preset"], quiet=True)


def _arrangoiz_cavity(block_width=None):
    m = _benchmark("arrangoiz_arriola2018")
    settings = m.CAVITY_LEVELS["full"]
    width = m.BLOCK_WIDTH if block_width is None else block_width
    structure = m.cavity(settings["cells"], vacuum=settings["vacuum"], block_width=width)
    return structure.mesh(settings["preset"], quiet=True)


def _ortiz_cavity():
    m = _benchmark("ortiz2024")
    settings = m.LEVELS["smoke"]
    return m.structure(True, settings["air"]).mesh(settings["preset"], quiet=True)


def _jiang_cavity():
    m = _benchmark("jiang2019")
    settings = m.CAVITY_LEVELS["full"]
    structure = m.cavity(settings["mirror_cells"], settings["air"], settings["pml"])
    return structure.mesh(settings["preset"], quiet=True, **settings["mesh"])


def _mirhosseini_omc(taper="chiappina"):
    from phofo_sim.geom import nanobeam

    m = _benchmark("mirhosseini2020")
    return nanobeam.cavity(m.omc_design(taper), material=m.silicon()).mesh(m.OMC_LEVELS["full"], quiet=True)


def _chiappina_box(half):
    m = _benchmark("chiappina2023")
    settings = m.BOX_LEVELS["full"]
    return m.piezo_box(vacuum=settings["vacuum"], half=half).mesh(settings["preset"], quiet=True)


def _chiappina_transducer():
    m = _benchmark("chiappina2023")
    settings = m.TRANSDUCER_LEVELS["full"]
    return m.transducer(vacuum=settings["vacuum"], light=settings["light"]).mesh(settings["preset"], quiet=True)


FULL = {"level": "full"}

RUNS = {
    "han": Run("hbar", "run_han", FULL, "Han 2016 bulk acoustic resonator (columns of prisms), order 4: small"),
    "chu": Run("hbar", "run_chu", FULL, "Chu 2017 bulk acoustic resonator (columns of prisms), order 4: small"),
    "jiang2020-idt": Run("jiang2020", "run_idt_cell", FULL,
                         "Dahmani 2020's IDT cell (the one Jiang 2020 cites), shorted and open: small"),
    "arrangoiz-cell": Run("arrangoiz_arriola2018", "run_unit_cell", FULL,
                          "Arrangoiz-Arriola 2018 mirror cell: bands Γ-X, order 3, 24 steps; the complete gap",
                          _arrangoiz_cell),
    "jiang-optical": Run("jiang2019", "run_optical_bands", FULL,
                         "Jiang 2019 mirror cell, optical bands at X, medium, order 3: minutes"),
    "bochmann-extensional": Run("bochmann2013", "run_extensional", FULL,
                                "Bochmann 2013 AlN beam: the extensional modes over 11 electrode lengths, order 3",
                                lambda: _benchmark("bochmann2013").mesh("full", 50.0)),
    "bochmann-tuning": Run("bochmann2013", "run_tuning", {"level": "full", "electrode_length": 50.0},
                           "Bochmann 2013: the static tuning per volt at 50 µm electrodes (a factor 2 is the test)",
                           lambda: _benchmark("bochmann2013").mesh("full", 50.0)),
    "stockill-capacitance": Run("stockill2022", "run_capacitance", FULL,
                                "Stockill 2022 GaP block and pads: C_res, medium mesh, order 3",
                                lambda: _benchmark("stockill2022").mesh("full")),
    "stockill-capacitance-films": Run("stockill2022", "run_capacitance", {"level": "full", "films": True},
                                      "the same with the MoRe as prism layers (model.Film) instead of tetrahedra: at "
                                      "smoke the two differ by 15 % in C_res; this says which converges where",
                                      lambda: _benchmark("stockill2022").mesh("full", films=True)),
    "chiappina-cells": Run("chiappina2023", "run_unit_cells", FULL,
                           "Chiappina 2023 OMC mirror and waveguide cells: optical and breathing gaps, fine, order 3"),
    "mirhosseini-cells": Run("mirhosseini2020", "run_unit_cells", FULL,
                             "Mirhosseini 2020 original and modified cells, both hole sets (ED Fig. 2d, ED Fig. 3)"),
    "jiang-shield": Run("jiang2019", "run_shield", FULL,
                        "Jiang 2019 phononic shield cell (LN + Al), fine, order 3: under an hour"),
    "jiang-shield-no-al": Run("jiang2019", "run_shield", {"level": "full", "aluminium": False},
                              "the same shield cell without its Al: 20 minutes"),
    "chiappina-shield": Run("chiappina2023", "run_shield_cell", FULL,
                            "Chiappina 2023 phononic shield cell (Si + Nb): the complete gap; 30-60 min"),
    "stockill-coupling": Run("stockill2022", "run_coupling", FULL,
                             "Stockill 2022: the breathing mode, k² open/shorted and C_m/(C0+C_m), the driven "
                             "admittance against the circuit (0.6-1 M unknowns)",
                             lambda: _benchmark("stockill2022").mesh("full")),
    "stockill-coupling-films": Run("stockill2022", "run_coupling", {"level": "full", "films": True},
                                   "the same with the MoRe as prism layers: at smoke k² differs by 21 %",
                                   lambda: _benchmark("stockill2022").mesh("full", films=True)),
    "jiang-cell": Run("jiang2019", "run_unit_cell", FULL,
                      "Jiang 2019 mirror cell, Y-cut 0°, bands with piezo: 1-2 h"),
    "jiang-cell-uncoupled": Run("jiang2019", "run_unit_cell", {"level": "full", "coupled": False},
                                "the same without piezo: 1-2 h"),
    "jiang2020-cell": Run("jiang2020", "run_unit_cell", FULL,
                          "Jiang 2020's mirror cell at X-cut 135°, with piezo: 1-2 h"),
    "jiang2020-cell-uncoupled": Run("jiang2020", "run_unit_cell", {"level": "full", "coupled": False},
                                    "the same without piezo: 1-2 h"),
    "sarabalis": Run("sarabalis2020", "run", FULL,
                     "Sarabalis 2020 IDT cell, k² at 37 angles (-90..90 in 5°), 0.6 M unknowns each: 2 h"),
    "shao": Run("shao2019", "run", FULL,
                "Shao 2019 cross-section, TE 3.24 GHz row: 1.35 M optical, 0.7 M coupled unknowns"),
    "arrangoiz-cavity": Run("arrangoiz_arriola2018", "run_cavity", FULL,
                            "Arrangoiz-Arriola 2018 defect cavity, 10 cells per side, medium mesh: the localized "
                            "modes and their g to the 33 fF resonator; 440 s on a workstation",
                            _arrangoiz_cavity),
    **{
        f"arrangoiz-cavity-w0{round(width * 100)}": Run(
            "arrangoiz_arriola2018", "run_cavity", {"level": "full", "block_width": width},
            f"the same with the mirror block {width:.2f} µm wide (as built 0.71): does g² / (share in the defect) "
            "stay constant at full, as at smoke (VALIDATION.md)",
            lambda width=width: _arrangoiz_cavity(width),
            opt_in=True,
        )
        for width in (0.68, 0.69, 0.70, 0.72)
    },
    "mirhosseini-omc": Run("mirhosseini2020", "run_omc", FULL,
                           "Mirhosseini 2020 OMC alone (guessed taper), medium: 0.7-1 M optical unknowns per class",
                           _mirhosseini_omc),
    "mirhosseini-omc-smoothstep": Run("mirhosseini2020", "run_omc", {"level": "full", "taper": "smoothstep 350"},
                                      "the same with the smoothstep lattice taper (mirhosseini2020.TAPERS): how "
                                      "g_om is shared between the breathing modes",
                                      lambda: _mirhosseini_omc("smoothstep 350")),
    "mirhosseini-omc-quadratic": Run("mirhosseini2020", "run_omc", {"level": "full", "taper": "quadratic 327"},
                                     "the same with the quadratic lattice taper",
                                     lambda: _mirhosseini_omc("quadratic 327")),
    "ortiz-heating": Run("ortiz2024", "run", {"level": "smoke"},
                         "Ortiz 2024 cavity (photothermal, not piezo) at smoke: its optical mode by the new selection "
                         "(6 modes per class, confined in the defect), the static heating and g0; 13 GB. The check "
                         "is tests/manual/test_photothermal_devices.py::test_ortiz2024_static_heating",
                         _ortiz_cavity),
    "chiappina-box-x": Run("chiappina2023", "run_piezo_box", FULL,
                           "Chiappina 2023 piezo box on its shield chains, cut at x = 0, medium: about 1.5 M "
                           "unknowns, 30-50 GB factorization; the mode near 5.114 GHz and g_pe against 9.0 MHz",
                           lambda: _chiappina_box("x")),
    "chiappina-box-y": Run("chiappina2023", "run_piezo_box", {"level": "full", "half": "y"},
                           "the same cut at y = 0 (the LN turned 90°)",
                           lambda: _chiappina_box("y")),
    "chiappina-transducer": Run("chiappina2023", "run_transducer", FULL,
                                "Chiappina 2023 whole transducer at p = 820 nm (smoke mesh on purpose), the light "
                                "(air and PML) about the OMC only (chiappina2023.LIGHT): 347k elements; Fig. 6(c)",
                                _chiappina_transducer),
    "jiang-g0": Run("jiang2019", "run_g0", FULL,
                    "Jiang 2019 cavity, 6 mirror cells a side: g0 against the angle; 299k elements, 2.95 M optical "
                    "unknowns, 60-100 GB, hours: run it alone",
                    _jiang_cavity),
    "weaver-beam-smoke": Run("weaver2024", "run_beam", {"level": "smoke"},
                             "Weaver 2024 whole beam (block, phononic waveguide, OMC) at smoke, crystal Z at "
                             "weaver2024.ANGLE (-30°) from the beam, the light (air and PML) about the cavity only: "
                             "416k elements, 316k of them the optics'; size it with --check-only",
                             lambda: _benchmark("weaver2024").mesh_beam("smoke")),
    "weaver-beam-smoke-p30": Run("weaver2024", "run_beam", {"level": "smoke", "angle": 30.0},
                                 "the smoke beam with crystal Z at +30° from the beam: the sense that couples the "
                                 "field across the block about 7 times more weakly (VALIDATION.md, \"Weaver 2024\")",
                                 lambda: _benchmark("weaver2024").mesh_beam("smoke", angle=30.0)),
    "weaver-beam": Run("weaver2024", "run_beam", FULL,
                       "weaver-beam-smoke on the medium mesh (with the PML along the whole beam it was 1.36 M "
                       "elements, 12.6 M optical unknowns, 435 GB: did not fit a workstation, 16 December 2026)",
                       lambda: _benchmark("weaver2024").mesh_beam("full"),
                       opt_in=True),
}  # fmt: skip


def run_table():
    """The runs with what each does, for --help: the opt-in ones marked."""
    lines = ["runs, smallest first (opt-in: only with --only):"]
    for name, run in RUNS.items():
        about = ("[opt-in] " if run.opt_in else "") + run.about
        lines.append(textwrap.fill(about, 118, initial_indent=f"  {name:28}", subsequent_indent=" " * 30))
    return "\n".join(lines)


def check(run):
    """Print the size of a run's model (--check-only): its elements and vertices, nothing solved."""
    if run.model is None:
        print("a unit cell: small, not checked", flush=True)
        return
    model = run.model()
    print(f"{model.mesh.ne} elements, {model.mesh.nv} vertices", flush=True)


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, epilog=run_table(), formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--threads", type=int, default=4, help="threads per run (default 4)")
    parser.add_argument("--only", nargs="+", choices=list(RUNS), metavar="RUN", help="run only these (any of the list)")
    parser.add_argument("--list", action="store_true", help="print the default runs' names, one per line, and stop")
    parser.add_argument("--check-only", action="store_true", help="mesh each model and print its size only")
    parser.add_argument("--memory-gb", type=float, help="the factorization limit (ps.limit_memory)")
    args = parser.parse_args()
    default = [name for name, run in RUNS.items() if not run.opt_in]
    if args.list:
        print("\n".join(default))
        return
    start_output("piezo_devices", __file__, args.threads, memory_gb=args.memory_gb, check_only=args.check_only)
    failed = []
    for name in args.only or default:
        run = RUNS[name]
        print(f"\n=== {name}: {run.module}.{run.function}({run.kwargs})", flush=True)
        started = time.perf_counter()
        try:
            if args.check_only:
                check(run)
            else:
                report = getattr(_benchmark(run.module), run.function)(**run.kwargs)
                print(report.table(), flush=True)
        except Exception as error:
            traceback.print_exc()
            print(f"FAILED after {time.perf_counter() - started:.0f} s: {type(error).__name__}: {error}", flush=True)
            failed.append(name)
        print(f"--- {name}: {time.perf_counter() - started:.0f} s", flush=True)
    if failed:
        print(f"\n{len(failed)} of the runs stopped with an error: {', '.join(failed)}", flush=True)
        sys.exit(1)


if __name__ == "__main__":
    main()
