"""How the faster meshing and g0 of 12 November 2026 scale with threads, and whether the benchmarks still hold.

Meshing and g0 were made faster on 12 November 2026 on the office desktop, where only 4 threads and small
meshes could be timed: a shortened Chen 2026 cavity of 416k elements meshed in 49 s instead of 92 s, and g0 on a
126k-element one took 16 s once and 6 s for each pair instead of 54 s and 37 s. This script measures the same on a
workstation, for several thread counts, and runs the benchmarks with a known answer. The parts::

  mesh        snowflake.cavity(Chen2026) at smoke, graded, with the mesh settings of before 13 November, meshed once
              for each thread count: the time of each stage, and whether the mesh is the same every time. Before
              the change, on a workstation with 32 threads: 962,327 elements in 373 s
              (mesh_cost/run_cavity_mesh_regions.py, 12 November).
  g0          the pieces of g0 on a shortened Chen 2026 cavity (8 defect cells, 3 rows: 416k elements), for each
              thread count, with stand-in fields in place of the modes: no eigenvalue solve, so these are times,
              not couplings. The extension of the displacement into the air is factorized each time (about 20 GB
              here, estimated; ps.limit_memory refuses it if PARDISO predicts more than --memory-gb).
              --g0-published takes the published cavity instead (about 60 GB).
  benchmarks  chan2012.run_cavity (g0 against the paper) and mie_sphere.run_g0 (TE and TM, exact answers), at
              smoke and at full level, against the numbers of before the change (CHAN_BEFORE).

Run from the repository root::

    python validation/speed_check/run_speed_check.py --threads 16 --memory-gb 100        # all three parts
    python validation/speed_check/run_speed_check.py --only mesh --threads 16
    python validation/speed_check/run_speed_check.py --only benchmarks --levels smoke --threads 16 --memory-gb 100
    python validation/speed_check/run_speed_check.py --test --threads 4                   # small versions of every part

--thread-counts 16 8 4 sets the counts (default: --threads, then halved down to 4). --backend umfpack runs the g0
part and the benchmarks through another direct solver of linalg/direct.py (default: auto, the direct MKL call).
--surface-passes 1 meshes with one pass of netgen's surface optimization for three (the mesh part only; it sets
meshing.SURFACE_PASSES): the mesh is a different one.

Writes validation/speed_check/results/speed_check_<arguments>_<computer>_<stamp>.txt (run_output.py). Timings on a
desktop are not results: time on the computer the long runs use. The numbers are not cited in VALIDATION.md; the
benchmarks' own results are in "Chan 2012 cavity: modes and g0" and "g0 against exact answers: Mie sphere under a
dilation".
"""

import argparse
import gc
import importlib
import os
import sys
import time
import traceback
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # validation/: run_output

from run_output import start_output  # noqa: E402

# chan2012.run_cavity before the g0 change (a workstation, 11 November 2026, the full HCurl space):
# mesh_cost/run_mesh_cost_check.py
CHAN_BEFORE = {
    "smoke": "f_o 1.93514689e+14 Hz, f_m 5.14712611e+09 Hz, m_eff 138.014286 fg, |g_PE| 968.054961 kHz, "
    "|g_MB| 70.2480996 kHz, surface form 68.1 kHz",
    "full": "f_o 1.93504308e+14 Hz, f_m 5.14488844e+09 Hz, m_eff 136.350764 fg, |g_PE| 968.29056 kHz, "
    "|g_MB| 70.24487 kHz, surface form 70.1 kHz",
}


def windows_commit():
    """What Windows can still commit, and its commit limit (physical memory and page file together), in bytes.

    GlobalMemoryStatusEx of the Windows API (ullAvailPageFile, ullTotalPageFile). An allocation fails ("bad
    allocation") when the commit limit is reached, however much physical memory is free.

    Returns
    -------
    tuple of int
        (available, limit) in bytes.

    Raises
    ------
    OSError
        If GlobalMemoryStatusEx fails.
    """
    import ctypes

    class MemoryStatus(ctypes.Structure):
        _fields_ = [("length", ctypes.c_ulong), ("load", ctypes.c_ulong)] + [
            (name, ctypes.c_ulonglong)
            for name in ("total", "available", "page_total", "page_free", "virtual_total", "virtual_free", "extended")
        ]

    status = MemoryStatus()
    status.length = ctypes.sizeof(MemoryStatus)
    if not ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(status)):
        raise OSError("GlobalMemoryStatusEx failed")
    return status.page_free, status.page_total


def memory_line():
    """What this process holds and what the computer has free, in GB.

    Physical memory, and what Windows can still commit (physical memory and page file together; an allocation fails
    when that runs out, whatever is free).

    Returns
    -------
    str
        The line, e.g. "this process holds 1.2 GB; free 50.3 of 64.0 GB; Windows can still commit ...". A value
        that cannot be read is "?"; the commit part is left out when not on Windows.
    """
    from phofo_sim import environment

    def gb(value):
        return "?" if value is None else f"{value:.1f}"

    text = (
        f"this process holds {gb(environment.process_memory_gb())} GB; free {gb(environment.available_memory_gb())} "
        f"of {gb(environment.total_memory_gb())} GB"
    )
    if sys.platform == "win32":
        try:
            free, limit = windows_commit()
            text += f"; Windows can still commit {free / 1e9:.1f} of {limit / 1e9:.1f} GB"
        except OSError as error:
            text += f"; Windows commit unknown ({error})"
    return text


def as_before_13_november(structure):
    """The mesh of snowflake.cavity as before 13 November, when this script's runs were made.

    Before 13 November: radius / 2 on the fillets, netgen's grading 0.3, no floor on them beyond the core. The
    default since is radius / 3 in the core, a floor beyond and grading 0.6. A run's own overrides still apply
    on top.

    Parameters
    ----------
    structure : Structure
        A structure from snowflake.cavity.

    Returns
    -------
    Structure
        The same structure, changed in place: no coarsening and no mesh defaults.
    """
    from phofo_sim.mesh import Coarsening

    structure.coarsening, structure.mesh_defaults = Coarsening(), {}
    return structure


def clock(function):
    """Call a function and time it.

    Parameters
    ----------
    function : callable
        Called without arguments.

    Returns
    -------
    value : object
        What it returned.
    seconds : float
        The wall-clock time it took, in s.
    """
    started = time.perf_counter()
    value = function()
    return value, time.perf_counter() - started


def chen_cavity(short):
    """The published Chen 2026 cavity, or a shortened one with one mirror cell.

    Both with the 40 nm convex C-hole fillet and the mesh settings of before 13 November (`as_before_13_november`):
    the mesh the timings of 12 November were made on.

    Parameters
    ----------
    short : (int, int) or None
        (defect cells, rows) of the shortened cavity; None: the published one.

    Returns
    -------
    Structure
        The cavity, not meshed.
    """
    from phofo_sim.geom import snowflake

    design = snowflake.published("Chen2026").replace(convex_fillet=0.040)  # as before the evening of 13 November
    if short:
        design = design.replace(defect_cells=short[0], right_cells=1, rows=short[1])
    return as_before_13_november(snowflake.cavity(design))  # the mesh the timings of 12 November were made on


# ------------------------------------------------------------------------------------------------------- meshing


def mesh_with_stages(structure, **overrides):
    """Mesh a structure at smoke and time each stage of the meshing.

    Parameters
    ----------
    structure : Structure
        The structure to mesh, with ``structure.mesh("smoke", **overrides)``.
    **overrides
        Mesh settings that override the preset's.

    Returns
    -------
    model : Model
        The meshed structure.
    total : float
        The time of the whole meshing, in s.
    stages : dict of str to float
        The time of each stage, in s: surface, surface optimization, volume, optimize (netgen's timers), curve and
        report; nan for a stage that was not timed.
    """
    from pyngcore import ResetTimers, Timers

    import phofo_sim.mesh as package
    from phofo_sim.mesh import meshing

    spent = {}

    def timed(owner, name):
        original = getattr(owner, name)

        def wrapper(*args, **kwargs):
            started = time.perf_counter()
            try:
                return original(*args, **kwargs)
            finally:
                spent[name] = spent.get(name, 0.0) + time.perf_counter() - started

        setattr(owner, name, wrapper)
        return original

    originals = [(meshing, "curve", timed(meshing, "curve")), (package, "build_report", timed(package, "build_report"))]
    try:
        ResetTimers()
        model, total = clock(lambda: structure.mesh("smoke", quiet=True, **overrides))
    finally:
        for owner, name, original in originals:
            setattr(owner, name, original)
    netgen = {}
    for timer in Timers():
        netgen[timer["name"]] = max(netgen.get(timer["name"], 0.0), timer["time"])
    stages = {
        "surface": netgen.get("Surface Meshing", float("nan")),
        "surface optimization": netgen.get("Optimization 2D", float("nan")),
        "volume": netgen.get("MeshVolume", float("nan")),
        "optimize": netgen.get("OptimizeVolume", float("nan")),
        "curve": spent.get("curve", float("nan")),
        "report": spent.get("build_report", float("nan")),
    }
    return model, total, stages


def run_mesh(ps, args):
    """Part "mesh": mesh the Chen 2026 cavity once for each thread count, and time each stage.

    Also checks that the mesh is the same every time.

    Parameters
    ----------
    ps : module
        The phofo_sim package.
    args : argparse.Namespace
        The command-line arguments: thread_counts, threads, surface_passes and test (a shortened cavity).
    """
    import numpy as np

    short = (2, 2) if args.test else None
    name = "a shortened Chen 2026 cavity (2 defect cells, 2 rows)" if short else "snowflake.cavity(Chen2026)"
    print(f"\n== mesh: {name}, smoke, graded; one mesh for each thread count")
    if not short:
        print("   before (a workstation, 32 threads): 962,327 elements in 373 s")
        print("   12 November, a workstation: 394 s with 60 threads, 394 s with 30, 340 s with 15, 296 s with 7;")
        print("   of that the surface 281, 294, 236 and 194 s")
        print(
            "   one surface pass for three (netgen patched, 15 threads): 967,296 elements in 188 s, the surface 115 s"
        )
    overrides = {}
    if args.surface_passes is not None:
        from phofo_sim.mesh import meshing

        meshing.SURFACE_PASSES = args.surface_passes
        print(f"   surface passes = {args.surface_passes} (3 by default): a different mesh")
    structure, seconds = clock(lambda: chen_cavity(short))
    print(f"   geometry built in {seconds:.0f} s")
    print(
        "   threads  elements   vertices   coordinate sum   straightened    total  surface  (its optimization)   volume optimize    curve   report  (s)"
    )
    first = None
    for threads in args.thread_counts:
        ps.limit_threads(threads)
        model, total, stages = mesh_with_stages(structure, **overrides)
        mesh = model.mesh
        report = model.report
        quality = (
            f"quality: lowest {report.quality_min:.3f}, 5th percentile {report.quality_5th_percentile:.3f}; "
            f"{len(report.below_target)} features below target, {report.folded} folded elements"
        )
        held = memory_line()
        coordinates = float(np.array(mesh.ngmesh.Coordinates()).sum())
        this = (mesh.ne, mesh.nv, round(coordinates, 6), mesh.straightened)
        first = first or this
        print(
            f"   {threads:>7}  {mesh.ne:>8,}  {mesh.nv:>9,}  {coordinates:>15.6f}  {mesh.straightened:>12}  "
            f"{total:>7.1f}  {stages['surface']:>7.1f}  {stages['surface optimization']:>18.1f}  {stages['volume']:>7.1f}  "
            f"{stages['optimize']:>7.1f}  "
            f"{stages['curve']:>7.1f}  {stages['report']:>7.1f}" + ("" if this == first else "   A DIFFERENT MESH")
        )
        print(f"            {quality}")
        print(f"            with this mesh, {held}")
        del model, mesh, report
        gc.collect()
    print("   surface, volume, optimize: netgen's surface meshing, volume meshing and volume optimization; the rest of")
    print("   the total is the geometry's triangulation, the size points and the boundary checks.")
    ps.limit_threads(args.threads)


# ------------------------------------------------------------------------------------------------------------ g0


def run_g0(ps, args):
    """Part "g0": time the pieces of g0 for each thread count, with stand-in fields in place of the modes.

    No eigenvalue solve: the times are meant, not the couplings. The three integrals must be the same for every
    thread count.

    Parameters
    ----------
    ps : module
        The phofo_sim package.
    args : argparse.Namespace
        The command-line arguments: thread_counts, threads, backend, g0_published (the published cavity) and test.
    """
    from ngsolve import CF, Conj, Grad, GridFunction, HCurl, TaskManager, VectorH1, x, y, z

    from phofo_sim.environment import process_memory_gb
    from phofo_sim.physics.problem import apply_pml

    module = importlib.import_module("phofo_sim.physics.optomechanics.g0")
    short = None if args.g0_published else ((2, 2) if args.test else (8, 3))
    name = (
        f"a shortened Chen 2026 cavity ({short[0]} defect cells, {short[1]} rows)"
        if short
        else "snowflake.cavity(Chen2026)"
    )
    print(f"\n== g0: the pieces of om.g0 on {name}, smoke, with stand-in fields (times, not couplings)")
    ps.limit_threads(args.threads)
    model, seconds = clock(lambda: chen_cavity(short).mesh("smoke", quiet=True))
    mesh = model.mesh
    print(f"   {mesh.ne:,} elements, meshed in {seconds:.0f} s")
    apply_pml(mesh, model.pml("optics"))
    solids = mesh.Materials("|".join(model.moving_regions()))
    with TaskManager():
        optical_space = HCurl(mesh, order=2, complex=True)
        E = GridFunction(optical_space)
        E.Set(CF((1 + 1j * y, x * z, 2 * x - 1j * z)))
        mechanical_space = VectorH1(mesh, order=2, complex=True, definedon=solids)
        u = GridFunction(mechanical_space)
        u.Set(CF((y * z, 1j * x + z, x * y)), definedon=solids)
    components = u.components
    displacement = CF(tuple(components))
    print(f"   optical unknowns {optical_space.ndof:,} (the full HCurl space), mechanical {mechanical_space.ndof:,}")
    print("   once: the extension of the displacement into the air (assembled and factorized). For each pair: extend,")
    print("   the photoelastic integral, the volume form of the moving boundary and its surface form.")
    print(
        "   threads  extension unknowns  factor GB   once (s)   extend  photoel.   volume  surface   a pair (s)   values"
    )
    for threads in args.thread_counts:
        ps.limit_threads(threads)
        held = process_memory_gb() or 0.0
        try:
            coupling, once = clock(lambda: module.Coupling(model, 2, 6, 6, backend=args.backend))
        except MemoryError as error:  # ps.limit_memory, or PARDISO out of memory: the same for fewer threads
            print(f"   {threads:>7}  not factorized ({held:.1f} GB held before it): {error}")
            break
        except Exception as error:  # NGSolve's assembly takes 50 MB for each thread at once: fewer threads may fit
            print(f"   {threads:>7}  FAILED: {type(error).__name__}: {error}")
            print(f"            memory then: {memory_line()}")
            continue
        factors = [f.info for f in coupling.extension.factorizations]  # one for each component
        V, extend = clock(lambda: coupling.extension.extend(displacement))
        integrate = module.integrate
        k2 = 16.0 + 0.001j
        photoelastic, t_photoelastic = clock(
            lambda: sum(
                complex(
                    integrate(
                        Conj(E) * (Conj(coupling._permittivity_change(r, components)) * E),
                        mesh,
                        order=6,
                        definedon=mesh.Materials(r),
                    )
                )
                for r in coupling.solids
                if r in coupling.outside_pml
            )
        )
        volume, t_volume = clock(
            lambda: complex(integrate(coupling._shape_integrand(E, k2, Conj(Grad(V))), mesh, order=6))
        )
        apply_pml(mesh, None)
        try:
            surface, t_surface = clock(lambda: complex(integrate(coupling._surface_integrand(E, V), mesh)))
        finally:
            apply_pml(mesh, model.pml("optics"))
        pair = extend + t_photoelastic + t_volume + t_surface
        unknowns = sum(f["size"] for f in factors)
        factor_gb = sum(f.get("factor_gb", float("nan")) for f in factors)
        print(
            f"   {threads:>7}  {unknowns:>18,}  {factor_gb:>9.1f}  "
            f"{once:>9.1f}  {extend:>7.1f}  {t_photoelastic:>8.1f}  {t_volume:>7.1f}  {t_surface:>7.1f}  {pair:>11.1f}   "
            f"{photoelastic:.9g}, {volume:.9g}, {surface:.9g}"
        )
        coupling.extension.close()
    print("   values: the three integrals, which must be the same for every thread count (to about 10 digits).")
    ps.limit_threads(args.threads)


# ---------------------------------------------------------------------------------------------------- benchmarks


def run_benchmarks(ps, args):
    """Part "benchmarks": chan2012.run_cavity and mie_sphere.run_g0 (TE and TM) at each level.

    A benchmark that fails is reported, and the next runs.

    Parameters
    ----------
    ps : module
        The phofo_sim package.
    args : argparse.Namespace
        The command-line arguments: levels, threads and backend.
    """
    from phofo_sim.benchmarks import chan2012, mie_sphere

    ps.limit_threads(args.threads)
    for level in args.levels:
        print(f"\n== benchmarks at level {level!r}, {args.threads} threads")
        print(f"\n-- chan2012.run_cavity({level!r})")
        print(f"   before the g0 change: {CHAN_BEFORE[level]}")
        started = time.perf_counter()
        try:
            report, seconds = clock(lambda: chan2012.run_cavity(level, backend=args.backend))
            print(report.table())
            print(report.results["coupling"].table())
            print(f"   {seconds:.0f} s")
        except Exception as error:  # the next benchmark still runs
            traceback.print_exc()
            print(f"   FAILED after {time.perf_counter() - started:.0f} s: {type(error).__name__}: {error}")
        for polarization in ("TE", "TM"):
            print(f"\n-- mie_sphere.run_g0({level!r}, polarization={polarization!r})")
            started = time.perf_counter()
            try:
                report, seconds = clock(
                    lambda: mie_sphere.run_g0(level, polarization=polarization, backend=args.backend)
                )
                print(report.table())
                print(f"   {seconds:.0f} s")
            except Exception as error:
                traceback.print_exc()
                print(f"   FAILED after {time.perf_counter() - started:.0f} s: {type(error).__name__}: {error}")


def main():
    """Run the chosen parts and write what they print."""
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--threads", type=int, default=os.cpu_count(), help="the most threads to use")
    parser.add_argument("--thread-counts", type=int, nargs="+", help="default: --threads, halved down to 4")
    parser.add_argument("--memory-gb", type=float, default=36.0, help="no factorization predicted above this")
    parser.add_argument("--levels", nargs="+", choices=["smoke", "full"], default=["smoke", "full"])
    parser.add_argument(
        "--backend", default="auto", help="the direct solver: auto (MKL PARDISO called directly), umfpack, ..."
    )
    parser.add_argument(
        "--surface-passes", type=int, help="netgen's passes of surface optimization in the mesh part (3 by default)"
    )
    parser.add_argument("--g0-published", action="store_true", help="g0 part on the published cavity (about 60 GB)")
    parser.add_argument("--test", action="store_true", help="small versions of every part: a test of this script")
    parser.add_argument("--only", nargs="+", choices=["mesh", "g0", "benchmarks"], default=["mesh", "g0", "benchmarks"])
    args = parser.parse_args()
    if not args.thread_counts:
        args.thread_counts = [args.threads]
        while args.thread_counts[-1] // 2 >= 4:
            args.thread_counts.append(args.thread_counts[-1] // 2)
    if args.test:
        args.levels = ["smoke"]
    import phofo_sim as ps

    start_output("speed_check", __file__, args.threads, args.memory_gb)
    print(
        f"Speed check, {os.cpu_count()} logical cores, thread counts {args.thread_counts}, "
        f"limit {args.memory_gb:g} GB, backend {args.backend}"
    )
    started = time.perf_counter()
    try:
        for part, run in (("mesh", run_mesh), ("g0", run_g0), ("benchmarks", run_benchmarks)):
            if part in args.only:
                part_started = time.perf_counter()
                gc.collect()
                print()
                print(f"   before part {part}: {memory_line()}")
                try:
                    run(ps, args)
                except Exception as error:  # the next part still runs
                    traceback.print_exc()
                    print(
                        f"   FAILED after {time.perf_counter() - part_started:.0f} s: {type(error).__name__}: {error}"
                        f" (part {part})"
                    )
                    print(f"   memory then: {memory_line()}")
                print(f"   part {part}: {time.perf_counter() - part_started:.0f} s")
    finally:
        print(f"\n{time.perf_counter() - started:.0f} s")


if __name__ == "__main__":
    main()
