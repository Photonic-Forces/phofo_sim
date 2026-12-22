"""Leijssen 2017's sliced nanobeam on the oxide pillars under its pads: its release and its in-plane modes.

The structure is that of leijssen_oxide.py. The script computes the stress of the thermal oxide released by an
isotropic HF undercut, the stress it leaves in the beam, and the first in-plane modes of the strands moving apart and
together, before and after, against the two measured ones (phofo_sim.benchmarks.leijssen2017; references.toml). La
Gala's devices (run_lagala_oxide.py) stand on a pedestal alongside the beam and are pulled taut; these stand on
pillars beyond its ends.

The device layer carries no stress of its own; the oxide carries a biaxial compressive stress before release. The
model is not mirrored in z, so each symmetry class holds the out-of-plane modes too: the in-plane modes are told
apart by the share of ``|u_y|²`` in the beam. The release is linear, so f² - f0² scales with the oxide stress: the
table gives the oxide stress each measured mode asks for. The stress and the frequencies are drawn from the release
(σ before and after, from above and in a section; σ_xx along the beam) with --draw.

Run from the repository root::

    python validation/sliced_nanobeam/run_leijssen_oxide.py --check-only        # sizes and memory, nothing solved
    python validation/sliced_nanobeam/run_leijssen_oxide.py --threads 16 --memory-gb 100 --undercuts 4.0 4.2 4.5 --draw

Writes validation/sliced_nanobeam/results/leijssen_oxide_<arguments>_<computer>_<date>.txt (run_output.py), and with
--draw a VTU and PNGs per undercut in the same folder. The numbers belong to VALIDATION.md, "Leijssen 2017 sliced
nanobeam".
"""

import argparse
import platform
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # validation/: run_output
sys.path.insert(0, str(Path(__file__).resolve().parent))  # leijssen_oxide, plot_lagala_release
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))  # the repository root: its phofo_sim first

import leijssen_oxide as lo  # noqa: E402
import numpy as np  # noqa: E402
from run_output import print_memory, start_output  # noqa: E402

from phofo_sim import mechanics  # noqa: E402
from phofo_sim.benchmarks import leijssen2017 as L  # noqa: E402
from phofo_sim.benchmarks import references  # noqa: E402
from phofo_sim.environment import total_memory_gb  # noqa: E402

MOVING_APART = {"x": "symmetric", "y": "symmetric"}  # the slit opens (and the beam's out-of-plane modes)
TOGETHER = {"x": "symmetric", "y": "antisymmetric"}  # the strands move together (and the beam's torsion)
CLASSES = {"apart": MOVING_APART, "together": TOGETHER}
IN_PLANE = 0.8  # share of |u_y|² in the beam above which a mode counts as in-plane
LEVELS = {"smoke": "smoke", "full": "medium"}


def _window(x_high, y_high):
    from ngsolve import IfPos, x, y

    return IfPos(x_high - x, 1.0, 0.0) * IfPos(y_high - y, 1.0, 0.0)


def in_plane_share(model, mode):
    """The share of a mode's displacement that is in-plane, in the beam.

    Parameters
    ----------
    model : Model
        The meshed structure of leijssen_oxide.structure.
    mode : Mode
        A mechanical mode of `model`.

    Returns
    -------
    float
        ``∫|u_y|² / ∫(|u_y|² + |u_z|²)`` over the beam (region si, x < 8 µm, y < w/2); 0 if both integrals vanish.
    """
    from ngsolve import Conj, Integrate

    u = mode.vector()
    window = _window(lo.HALF, L.WIDTH / 2)
    where = model.mesh.Materials("si")
    uy = Integrate(window * (u[1] * Conj(u[1])).real, model.mesh, definedon=where)
    uz = Integrate(window * (u[2] * Conj(u[2])).real, model.mesh, definedon=where)
    return float(uy / (uy + uz)) if uy + uz > 0 else 0.0


def solve_classes(model, near, n_modes, prestress, threads_note):
    """The mechanical modes of each symmetry class (CLASSES), with their in-plane share, printed as they come.

    Parameters
    ----------
    model : Model
        The meshed structure of leijssen_oxide.structure.
    near : float
        The frequency to look near, in Hz.
    n_modes : int
        The number of modes per class.
    prestress : Release or None
        The released structure whose stress the modes are solved with, or None for none.
    threads_note : str
        Appended to the time each class took, as printed.

    Returns
    -------
    dict of str to list of (float, float)
        {class: [(f, in-plane share)]}, f in Hz, sorted by frequency.
    """
    found = {}
    for name, symmetry in CLASSES.items():
        started = time.time()
        modes = mechanics.solve(model, near=near, n_modes=n_modes, symmetry=symmetry, prestress=prestress, quiet=True)
        found[name] = sorted((m.frequency.real, in_plane_share(model, m)) for m in modes)
        print(
            f"  {name:>10}: "
            + ", ".join(f"{f / 1e6:.4f}{'' if s >= IN_PLANE else ' (out of plane)'}" for f, s in found[name])
            + f" MHz  [{time.time() - started:.0f} s{threads_note}]",
            flush=True,
        )
    return found


def first_in_plane(found):
    """The lowest in-plane mode of each class.

    Parameters
    ----------
    found : dict of str to list of (float, float)
        The modes of each class, as solve_classes gives them.

    Returns
    -------
    dict of str to float
        The frequency in Hz of the first mode whose in-plane share is at least IN_PLANE, NaN if there is none.
    """
    return {name: next((f for f, s in modes if s >= IN_PLANE), np.nan) for name, modes in found.items()}


def mean_sxx(model, released, x_high, y_low, y_high):
    """The mean σ_xx after release over a box of the silicon.

    Parameters
    ----------
    model : Model
        The meshed structure of leijssen_oxide.structure.
    released : Release
        The released structure.
    x_high : float
        The box's end along x, in µm; it starts at x = 0.
    y_low, y_high : float
        The box's bounds along y, in µm.

    Returns
    -------
    float
        The mean σ_xx over the silicon of region si in 0 < x < x_high, y_low < y < y_high, in Pa.
    """
    from ngsolve import CF, IfPos, Integrate, y

    window = _window(x_high, y_high) * IfPos(y - y_low, 1.0, 0.0)
    where = model.mesh.Materials("si")
    total = Integrate(window * released.stress()[0], model.mesh, definedon=where)
    volume = Integrate(window * CF(1.0), model.mesh, definedon=where)
    return float(total / volume)


def report_release(model, released, undercut):
    """Print what the release did: the largest displacement, σ_xx in the beam and the bars, and u_x at their ends.

    Parameters
    ----------
    model : Model
        The meshed structure of leijssen_oxide.structure.
    released : Release
        The released structure.
    undercut : float
        The isotropic undercut at the device layer, in µm: where the pillar's top edge facing the beam is.

    Returns
    -------
    rail : float
        The σ_xx in a rail at the centre of the beam, in Pa.
    beam : float
        The mean σ_xx over the beam's cross-section, in Pa.
    bars : float
        The mean σ_xx in the bars along the beam, in Pa.
    """
    design = L.design()
    t, w = design.thickness, design.width
    y_rail = (design.hole_width / 2 + w / 2) / 2
    _, bar_y0, _, bar_y1 = L.supports()[0][2]
    rail = released.stress_at((0.02, y_rail, t / 2))[0]
    beam = mean_sxx(model, released, lo.HALF, 0.0, w / 2)
    bars = mean_sxx(model, released, lo.HALF, bar_y0, bar_y1)
    end = released.displacement_at((lo.HALF - 0.05, y_rail, t / 2))
    bar = released.displacement_at((lo.HALF + L.BAR / 2, 0.02, t / 2))
    pillar_x = lo.HALF + L.BAR + lo.SLOT + undercut
    edge = released.displacement_at((pillar_x, 0.02, -0.01))
    print(
        f"  release: largest displacement {released.largest_displacement * 1e3:.1f} nm, {released.info['seconds']:.0f} s\n"
        f"  σ_xx in a rail at the centre {rail / 1e6:.1f} MPa; mean over the beam's cross-section {beam / 1e6:.1f} MPa;"
        f" mean in the bars along the beam {bars / 1e6:.1f} MPa\n"
        f"  u_x at the beam's end {end[0] * 1e3:.2f} nm; at the bar it ends on {bar[0] * 1e3:.2f} nm (u_z "
        f"{bar[2] * 1e3:.2f}); at the pillar's top edge facing the beam {edge[0] * 1e3:.2f} nm",
        flush=True,
    )
    return rail, beam, bars


def write_vtu(model, released, stem):
    """Write the released stress (MPa), displacement (nm) and region (0 silicon, 1 oxide, 2 handle) to a VTU.

    Parameters
    ----------
    model : Model
        The meshed structure of leijssen_oxide.structure.
    released : Release
        The released structure.
    stem : str or pathlib.Path
        The file to write, without its .vtu.

    Returns
    -------
    str
        The name of the file written, ``stem`` with .vtu.
    """
    import plot_lagala_release as pr
    from ngsolve import VTKOutput

    sigma, u = released.stress(), released.vector()
    regions = {"si": 0.0, "pad": 0.0, "sio2": 1.0, "handle": 2.0}
    coefs = [sigma[i] / 1e6 for i in range(6)] + [u[i] * 1e3 for i in range(3)] + [model.mesh.MaterialCF(regions)]
    VTKOutput(ma=model.mesh, coefs=coefs, names=list(pr.STRESS) + ["ux", "uy", "uz", "region"], filename=str(stem),
              subdivision=0).Do()  # fmt: skip
    return f"{stem}.vtu"


def draw(path, undercut, oxide_stress, device_stress=0.0):
    """Draw the release from its VTU: from above, in a section and along the beam.

    Writes three PNGs next to the VTU: <stem>_top.png, σ after release from above (device layer: σ_xx, σ_yy; the
    pillar's top: σ_xx, σ_yy); <stem>_section.png, a section along the beam through the bar, the slot and the pillar
    before and after; <stem>_line.png, σ_xx and u_x along the beam and the bar beside it.

    Parameters
    ----------
    path : str or pathlib.Path
        The VTU of write_vtu.
    undercut : float
        The isotropic undercut at the device layer, in µm.
    oxide_stress : float
        The oxide's stress before release, in MPa, biaxial.
    device_stress : float, default 0.0
        The device layer's own stress before release, in MPa, biaxial.
    """
    import matplotlib.pyplot as plt
    import plot_lagala_release as pr
    import pyvista as pv

    grid = pv.read(path)
    stem = Path(path).with_suffix("")
    t = L.THICKNESS
    end = lo.PAD_END
    windows = [
        ("the whole device", (-end - 1, end + 1), (-lo.Y_SLAB - 0.5, lo.Y_SLAB + 0.5), (True, True)),
        (
            "the end of the beam, the bar and the slot",
            (lo.HALF - 2.5, lo.HALF + L.BAR + lo.SLOT + 1),
            (-0.5, 7.8),
            (False, True),
        ),  # fmt: skip
    ]
    fig, axes = plt.subplots(3, 2, figsize=(22, 14), layout="constrained", gridspec_kw={"width_ratios": [2.4, 1]})
    device = pr._slice(grid, "z", t / 2)
    for row, component in enumerate(("sxx", "syy")):
        values = device.point_data[component]
        for col, (label, xlim, ylim, mirror) in enumerate(windows):
            ax = axes[row, col]
            limit = pr._limit(device, values, "xy", "silicon", xlim, ylim)
            pr._bars(fig, ax, pr._draw(ax, device, values, "xy", {"silicon": limit}, mirror))
            pr._style(ax, xlim, ylim, f"σ_{component[1:]}, device layer: {label}", "x (µm)", "y (µm)")
    top = pr._slice(grid, "z", -0.005)
    for col, component in enumerate(("sxx", "syy")):
        ax = axes[2, col]
        pr._bars(
            fig,
            ax,
            pr._draw(ax, top, top.point_data[component], "xy", {"oxide": abs(oxide_stress) or 1.0}, (True, True)),
        )
        pr._style(ax, (lo.HALF, end), (-lo.Y_SLAB, lo.Y_SLAB), f"σ_{component[1:]}, the pillar 5 nm under the pad",
                  "x (µm)", "y (µm)")  # fmt: skip
    fig.suptitle(f"Leijssen 2017 after release from {oxide_stress:g} MPa in the oxide (undercut {undercut:g} µm). Before "
                 f"release the device layer carries {device_stress:g} MPa and the oxide σ_xx = σ_yy = {oxide_stress:g} MPa. "
                 f"Grey: "
                 f"etched away.", fontsize=11)  # fmt: skip
    fig.savefig(f"{stem}_top.png", dpi=120)
    plt.close(fig)

    cut = pr._slice(grid, "y", 2.0)
    fig, axes = plt.subplots(2, 1, figsize=(15, 6.2), layout="constrained")
    xlim, ylim = (0, end + lo.HANDLE_BEYOND), (-lo.BOX - 2.0, 0.5)
    after = cut.point_data["sxx"]
    limits = {"oxide": abs(oxide_stress) or 1.0, "silicon": pr._limit(cut, after, ("x", "z"), "silicon", xlim, ylim)}
    initial = pr.before(cut, oxide_stress)["sxx"] + device_stress * np.isclose(cut.point_data["region"], 0)
    for ax, (when, values) in zip(axes, (("before", initial), ("after", after))):
        pr._bars(fig, ax, pr._draw(ax, cut, values, ("x", "z"), limits))
        pr._style(ax, xlim, ylim, f"σ_xx {when} release, y = 2 µm: the bar along the beam's end, the slot, the pad "
                  f"on its pillar (z drawn twice as tall)", "x (µm)", "z (µm)", aspect=2.0)  # fmt: skip
    fig.savefig(f"{stem}_section.png", dpi=120, bbox_inches="tight")
    plt.close(fig)

    design = L.design()
    y_rail = (design.hole_width / 2 + design.width / 2) / 2
    _, bar_y0, _, bar_y1 = L.supports()[0][2]
    fig, (top_ax, bottom_ax) = plt.subplots(2, 1, figsize=(11, 8), sharex=True)
    for y, label in (
        (y_rail, f"a rail of the beam (y = {y_rail:.2f} µm)"),
        ((bar_y0 + bar_y1) / 2, "the bar along the beam"),
    ):
        line = grid.sample_over_line((0, y, t / 2), (lo.HALF + L.BAR + lo.SLOT + 1, y, t / 2), resolution=799)
        keep = line.point_data["vtkValidPointMask"].astype(bool) & np.isclose(line.point_data["region"], 0)
        x = line.points[:, 0]
        top_ax.plot(x, np.where(keep, line.point_data["sxx"], np.nan), lw=1.2, label=label)
        bottom_ax.plot(x, np.where(keep, line.point_data["ux"], np.nan), lw=1.2, label=label)
    for ax in (top_ax, bottom_ax):
        ax.axvline(lo.HALF, color="k", lw=0.6, ls=":")
        ax.grid(alpha=0.3)
    top_ax.set_ylabel("σ_xx (MPa)")
    bottom_ax.set_ylabel("u_x (nm)")
    bottom_ax.set_xlabel("x (µm)")
    top_ax.legend(fontsize=9)
    top_ax.set_title(f"after release from {oxide_stress:g} MPa (undercut {undercut:g} µm), mid-thickness; dotted: the "
                     f"end of the beam", fontsize=10)  # fmt: skip
    fig.tight_layout()
    fig.savefig(f"{stem}_line.png", dpi=130)
    plt.close(fig)
    print(f"  drawn {stem.name}_top.png, _section.png, _line.png", flush=True)


def main():
    """Mesh, release and solve each undercut, and print the table of the first in-plane modes."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--level", default="smoke", choices=sorted(LEVELS))
    parser.add_argument("--undercuts", type=float, nargs="*", default=[lo.UNDERCUT], help="µm at the device layer")
    parser.add_argument("--oxide-stress", type=float, default=lo.OXIDE_STRESS / 1e6, help="MPa, biaxial")
    parser.add_argument("--device-stress", type=float, default=0.0, help="MPa, biaxial, the device layer's own")
    parser.add_argument("--orientation", type=float, default=None,
                        help="degrees of [100] from the beam for cubic Si (0: [100], 45: [110]); default isotropic")  # fmt: skip
    parser.add_argument("--n-modes", type=int, default=6, help="per class")
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--memory-gb", type=float, default=None)
    parser.add_argument("--check-only", action="store_true", help="print the sizes and the memory, solve nothing")
    parser.add_argument("--draw", action="store_true", help="write the released fields as a VTU and draw them")
    args = parser.parse_args()
    start_output("leijssen_oxide", __file__, args.threads, args.memory_gb, check_only=args.check_only)
    print(f"level {args.level}, BOX {lo.BOX:g} µm, slot {lo.SLOT:g} µm, oxide stress {args.oxide_stress:g} MPa "
          f"before release, device layer {args.device_stress:g} MPa; silicon "
          + ("isotropic (E 170 GPa)" if args.orientation is None else f"cubic, [100] at {args.orientation:g}° from the beam"))  # fmt: skip
    # the release is linear: f² - f0² scales with the stresses before it, together
    if args.oxide_stress and args.device_stress:
        source, scale = "a factor on both stresses", 1.0
    else:
        source = "the oxide stress (MPa)" if args.oxide_stress else "the device layer's stress (MPa)"
        scale = args.oxide_stress or args.device_stress
    form = ".2f" if scale == 1.0 else ".0f"
    measured = references("leijssen2017")["measured_MHz"]
    rows = []
    for undercut in args.undercuts:
        started = time.time()
        device = args.device_stress * 1e6 or None
        structure = lo.structure(
            undercut, oxide_stress=args.oxide_stress * 1e6, device_stress=device, orientation=args.orientation
        )
        model = structure.mesh(LEVELS[args.level], quiet=True)
        print(
            f"\n== undercut {undercut:g} µm: {model.report.status_line()} ({time.time() - started:.0f} s)", flush=True
        )
        if args.check_only:
            unknowns = model.degrees_of_freedom()["mechanics"]
            print(f"  {unknowns:,} mechanical unknowns (both classes alike)", flush=True)
            if unknowns > 1.5e6 and (total_memory_gb() or 0) < 32:
                print("  memory not predicted: PARDISO's analysis of this many unknowns needs more than this computer")
                continue
            for name, symmetry in CLASSES.items():
                print_memory(model, "mechanics", symmetry, L.MECHANICAL_NEAR, label=name)
            continue
        note = f", {args.threads} threads"
        print(" unstressed:")
        before = first_in_plane(solve_classes(model, L.MECHANICAL_NEAR, args.n_modes, None, note))
        released = mechanics.release(model, quiet=True)
        rail, beam, bars = report_release(model, released, undercut)
        print(" released:")
        after = first_in_plane(solve_classes(model, 0.9 * L.MECHANICAL_NEAR, args.n_modes, released, note))
        rows.append((undercut, before, after, rail, beam, bars))
        if args.draw:
            stem = (
                Path(__file__).parent
                / "results"
                / (
                    f"leijssen_release_u{undercut:g}_s{args.oxide_stress:g}"
                    + (f"_d{args.device_stress:g}" if args.device_stress else "")
                    + (f"_o{args.orientation:g}" if args.orientation is not None else "")
                    + f"_{platform.node()}"
                )
            )
            draw(write_vtu(model, released, stem), undercut, args.oxide_stress, args.device_stress)
        del released, model

    if rows:
        print(f"\nfirst in-plane modes (MHz): unstressed -> released from {args.oxide_stress:g} MPa in the oxide, "
              f"{args.device_stress:g} MPa in the device layer; measured (3 K) "
              f"{measured[0]:g} and {measured[1]:g}; {source} that would put the mode on each")  # fmt: skip
        print(f"{'undercut':>8} {'mode':>9} {'unstressed':>11} {'released':>9} {'for ' + format(measured[0], 'g'):>11}"
              f" {'for ' + format(measured[1], 'g'):>11} {'σ rail':>8} {'σ beam':>8} {'σ bars':>8}")  # fmt: skip
        for undercut, before, after, rail, beam, bars in rows:
            for name in CLASSES:
                f0, f1 = before[name], after[name]
                needed = [scale * ((m * 1e6) ** 2 - f0**2) / (f1**2 - f0**2) for m in measured]
                print(f"{undercut:>8g} {name:>9} {f0 / 1e6:>11.4f} {f1 / 1e6:>9.4f} {needed[0]:>11{form}} {needed[1]:>11{form}}"
                      f" {rail / 1e6:>8.1f} {beam / 1e6:>8.1f} {bars / 1e6:>8.1f}")  # fmt: skip


if __name__ == "__main__":
    main()
