"""The stress in La Gala's sliced nanobeam on its buried oxide (lagala_oxide.py) before and after the HF release.

The oxide's compressive stress, and what the release leaves in the device layer, the oxide and the handle.

Before release the device layer carries nothing and the oxide its biaxial film stress; the release (as in
run_lagala_oxide.py) relaxes it. Each notch's released fields are written as a VTU (σ in MPa, u in nm, the region of
each cell) and drawn from it: the device layer and the top of the oxide from above, cross-sections before and
after, and σ_xx along the beam, the notch and the arm.

Run from the repository root::

    python validation/sliced_nanobeam/plot_lagala_release.py --threads 16      # release all four notches, draw them
    python validation/sliced_nanobeam/plot_lagala_release.py --draw validation/sliced_nanobeam/results/lagala_release_*.vtu

The second draws saved fields again, nothing solved. A release at smoke is 424k unknowns and about 7 GB: a
workstation. Writes, in validation/sliced_nanobeam/results/, lagala_release_<arguments>_<computer>_<date>.txt
(run_output.py) and, per notch, lagala_release_n<notch>_u<undercut>_s<stress>_<computer>.vtu with its _top,
_sections and _line PNGs. The pictures belong to VALIDATION.md, "La Gala 2022 sliced nanobeams on notches".
"""

import argparse
import platform
import re
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # validation/: run_output
sys.path.insert(0, str(Path(__file__).resolve().parent))  # lagala_oxide
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))  # the repository root: its phofo_sim first

import lagala_oxide as lo  # noqa: E402
import numpy as np  # noqa: E402

from phofo_sim.benchmarks import lagala2022 as lg  # noqa: E402

REGIONS = {"si": 0, "strip": 0, "sio2": 1, "handle": 2}  # the device layer, the oxide, the handle
STRESS = ("sxx", "syy", "szz", "syz", "sxz", "sxy")
KINDS = {"silicon": [0, 2], "oxide": [1]}  # the region indices on each colour scale
TITLE = re.compile(r"lagala_release_n(?P<notch>[\d.]+)_u(?P<undercut>[\d.]+)_s(?P<stress>-?[\d.]+)")


# ------------------------------------------------------------------------------------------------------- release


def release_to_vtu(notch, undercut, oxide_stress, level, stem):
    """Mesh and release one notch; write its stress (MPa), displacement (nm) and regions to stem.vtu.

    Parameters
    ----------
    notch : float
        The length of the notch between the beam and each arm, in µm.
    undercut : float
        The undercut at the device layer, in µm.
    oxide_stress : float
        The stress of the oxide before release, in Pa, biaxial.
    level : str
        A key of ``lagala2022.LEVELS``: "smoke" or "full".
    stem : pathlib.Path
        The VTU file to write, without its .vtu suffix.
    """
    from ngsolve import VTKOutput

    from phofo_sim import mechanics

    started = time.time()
    structure = lo.structure(notch, undercut, oxide_stress=oxide_stress)
    model = structure.mesh(lg.LEVELS[level], quiet=True)
    print(f"\n== notch {notch:g} µm: {model.report.status_line()} ({time.time() - started:.0f} s)", flush=True)
    released = mechanics.release(model, quiet=True)
    print(f"  release: {released.info['unknowns']:,} unknowns, largest displacement "
          f"{released.largest_displacement * 1e3:.1f} nm, {released.info['seconds']:.0f} s")  # fmt: skip
    print(released.table(), flush=True)
    sigma = released.stress()
    u = released.vector()
    region = model.mesh.MaterialCF({name: float(i) for name, i in REGIONS.items()}, default=-1.0)
    coefs = [sigma[i] / 1e6 for i in range(6)] + [u[i] * 1e3 for i in range(3)] + [region]
    names = list(STRESS) + ["ux", "uy", "uz", "region"]
    VTKOutput(ma=model.mesh, coefs=coefs, names=names, filename=str(stem), subdivision=0).Do()
    print(f"  written {stem.name}.vtu", flush=True)
    del released, model


# --------------------------------------------------------------------------------------------------------- drawing


def read(path):
    """The fields of a VTU, its notch, undercut and oxide stress (from its name).

    Parameters
    ----------
    path : str or pathlib.Path
        A VTU written by `release_to_vtu`, named lagala_release_n<notch>_u<undercut>_s<stress>...

    Returns
    -------
    grid : pyvista.UnstructuredGrid
        The fields: σ in MPa, u in nm, and the region of each point.
    notch : float
        The notch, in µm.
    undercut : float
        The undercut, in µm.
    oxide_stress : float
        The oxide's stress before release, in MPa.

    Raises
    ------
    ValueError
        If the file is not named lagala_release_n<notch>_u<undercut>_s<stress>...
    """
    import pyvista as pv

    grid = pv.read(path)
    found = TITLE.match(Path(path).name)
    if not found:
        raise ValueError(f"{Path(path).name} is not named lagala_release_n<notch>_u<undercut>_s<stress>...")
    return grid, float(found["notch"]), float(found["undercut"]), float(found["stress"])


def before(grid, oxide_stress):
    """The stress before release on the same grid: the oxide's film stress biaxial in the plane, nothing else.

    Parameters
    ----------
    grid : pyvista.DataSet
        A grid, or a cut of one, with point data "region".
    oxide_stress : float
        The oxide's film stress, in MPa.

    Returns
    -------
    dict of str to ndarray of float
        Each stress component of STRESS ("sxx", ..., "sxy") at each point, in MPa: the film stress in sxx and syy in
        the oxide, zero elsewhere.
    """
    oxide = np.isclose(grid.point_data["region"], REGIONS["sio2"])
    fields = {name: np.zeros(grid.n_points) for name in STRESS}
    fields["sxx"][oxide] = fields["syy"][oxide] = oxide_stress
    return fields


def _slice(grid, axis, value):
    normal = {"x": (1, 0, 0), "y": (0, 1, 0), "z": (0, 0, 1)}[axis]
    origin = [0.0, 0.0, 0.0]
    origin["xyz".index(axis)] = value
    return grid.slice(normal=normal, origin=origin).triangulate()


def _draw(ax, cut, values, plane, limits, mirror=(False, False)):
    """tripcolor of a planar cut, the silicon and the oxide each on its own symmetric colour scale (limits: {kind:
    MPa}, a kind left out is not drawn); mirrored copies for a view of the whole device from the quarter. Returns
    {kind: mappable}."""
    from matplotlib.colors import Normalize

    if cut.n_points == 0:
        return {}
    triangles = cut.faces.reshape(-1, 4)[:, 1:]
    region = np.rint(cut.point_data["region"][triangles[:, 0]]).astype(int)
    points = cut.points[:, ["xyz".index(c) for c in plane]]
    drawn = {}
    for kind, cmap in (("oxide", "PuOr_r"), ("silicon", "RdBu_r")):
        chosen = triangles[np.isin(region, KINDS[kind])]
        if not len(chosen) or kind not in limits:
            continue
        norm = Normalize(-limits[kind], limits[kind])
        for sx in (1, -1) if mirror[0] else (1,):
            for sy in (1, -1) if mirror[1] else (1,):
                drawn[kind] = ax.tripcolor(sx * points[:, 0], sy * points[:, 1], chosen, values, shading="gouraud",
                                           cmap=cmap, norm=norm, rasterized=True)  # fmt: skip
    return drawn


def _limit(cut, values, plane, kind, xlim, ylim):
    """A round colour limit (MPa) for one kind of solid in a window: the 99th percentile of |σ| there. The window
    is taken as mirrored when it reaches below zero."""
    if cut.n_points == 0:
        return 1.0
    points = cut.points[:, ["xyz".index(c) for c in plane]]
    inside = np.isin(np.rint(cut.point_data["region"]).astype(int), KINDS[kind])
    for axis, (low, high) in enumerate((xlim, ylim)):
        inside &= (points[:, axis] <= max(abs(low), abs(high))) & (points[:, axis] >= max(low, 0.0))
    top = float(np.percentile(np.abs(values[inside]), 99)) if inside.any() else 0.0
    if top <= 0:
        return 1.0
    scale = 10 ** np.floor(np.log10(top))
    return float(next(m * scale for m in (1, 2, 2.5, 5, 10) if m * scale >= top))


def _style(ax, xlim, ylim, title, xlabel, ylabel, aspect="equal"):
    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)
    ax.set_aspect(aspect)
    ax.set_facecolor("#eeeeee")
    ax.set_title(title, fontsize=10)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)


def _bars(fig, ax, drawn):
    for kind, mappable in drawn.items():
        fig.colorbar(mappable, ax=ax, pad=0.01, fraction=0.04, label=f"σ, {kind} (MPa)")


def top(grid, notch, undercut, oxide_stress, path):
    """The stress from above, after release, in the device layer and in the oxide under the strip.

    σ_xx and σ_yy in the device layer at mid-thickness (the whole device, the quarter mirrored; the beam's middle;
    the notch, the arm and the corner square), each on its own scale; and σ_xx, σ_yy in the oxide under the strip at
    three depths, on ±|the film stress|.

    Parameters
    ----------
    grid : pyvista.UnstructuredGrid
        The released fields, as `read` returns them.
    notch : float
        The notch, in µm.
    undercut : float
        The undercut, in µm.
    oxide_stress : float
        The oxide's stress before release, in MPa.
    path : str or pathlib.Path
        The PNG file to write.
    """
    import matplotlib.pyplot as plt

    t = lg.THICKNESS
    reach = lo.footprint(notch)[1]
    start = lg.HALF_LENGTH + notch
    windows = [
        ("the whole device", (-reach - 1, reach + 1), (-lo.MIDDLE, lo.MIDDLE), (True, True)),
        ("the beam's middle", (-2.5, 2.5), (-0.6, 0.6), (True, True)),
        ("the notch, the arm and the corner square", (start - notch - 1.5, reach + 1.0), (-0.5, 9.0), (False, True)),
    ]
    fig, axes = plt.subplots(
        4, 3, figsize=(22, 17), layout="constrained", gridspec_kw={"width_ratios": [2.2, 1.3, 1.3]}
    )
    device = _slice(grid, "z", t / 2)
    for row, component in enumerate(("sxx", "syy")):
        values = device.point_data[component]
        for col, (label, xlim, ylim, mirror) in enumerate(windows):
            ax = axes[row, col]
            limit = _limit(device, values, "xy", "silicon", xlim, ylim)
            _bars(fig, ax, _draw(ax, device, values, "xy", {"silicon": limit}, mirror))
            _style(ax, xlim, ylim, f"σ_{component[1:]}, device layer: {label}", "x (µm)", "y (µm)")
    window = ((0.0, reach + 1.0), (lg.ARM_REACH - 1.0, lo.MIDDLE))
    depths = [(-0.005, "5 nm under the device layer"), (-lo.BOX / 2, "at mid-depth"), (-lo.BOX + 0.005, "5 nm above the handle")]  # fmt: skip
    panels = [(z, component, label) for z, label in depths for component in ("sxx", "syy")]
    cuts = {}
    for number, (z, component, label) in enumerate(panels):
        ax = axes[2 + number // 3, number % 3]
        cut = cuts.setdefault(z, _slice(grid, "z", z))
        _bars(fig, ax, _draw(ax, cut, cut.point_data[component], "xy", {"oxide": abs(oxide_stress)}))
        _style(ax, *window, f"σ_{component[1:]}, oxide {label}", "x (µm)", "y (µm)")
    fig.suptitle(f"La Gala 2022, {notch:g} µm notch, after release from {oxide_stress:g} MPa in the oxide "
                 f"(undercut {undercut:g} µm). Before release the device layer carries nothing and the oxide "
                 f"σ_xx = σ_yy = {oxide_stress:g} MPa everywhere. Grey: etched away.", fontsize=11)  # fmt: skip
    fig.savefig(path, dpi=120)
    plt.close(fig)


def sections(grid, notch, undercut, oxide_stress, path):
    """Cross-sections of the quarter before and after release, z drawn twice as tall.

    Across the strip near the beam's middle and through the arm, along the strip through the corner square and
    3 µm from its middle. The silicon on one scale per row (from after), the oxide on ±|the film stress|.

    Parameters
    ----------
    grid : pyvista.UnstructuredGrid
        The released fields, as `read` returns them.
    notch : float
        The notch, in µm.
    undercut : float
        The undercut, in µm.
    oxide_stress : float
        The oxide's stress before release, in MPa.
    path : str or pathlib.Path
        The PNG file to write.
    """
    import matplotlib.pyplot as plt

    reach = lo.footprint(notch)[1]
    start = lg.HALF_LENGTH + notch
    cuts = [
        ("x", 0.5, "across the strip, near the beam's middle", "sxx"),
        ("x", 0.5, "across the strip, near the beam's middle", "syy"),
        ("x", start + lg.ARM_WIDTH / 2, "across the strip, through the arm", "sxx"),
        ("y", lg.ARM_REACH + 1.75, "along the strip, through the corner square", "sxx"),
        ("y", lo.MIDDLE - 3.0, "along the strip, 3 µm from its middle", "sxx"),
    ]
    fig, axes = plt.subplots(len(cuts), 2, figsize=(24, 3.6 * len(cuts)), layout="constrained")
    for row, (axis, value, label, component) in enumerate(cuts):
        cut = _slice(grid, axis, value)
        if cut.n_points == 0:
            continue
        plane = ("y", "z") if axis == "x" else ("x", "z")
        xlim = (-0.3, (lo.MIDDLE if axis == "x" else reach + lo.HANDLE_BEYOND) + 0.3)
        ylim = (-lo.BOX - 2.0, 0.5)
        after = cut.point_data[component]
        limits = {"oxide": abs(oxide_stress), "silicon": _limit(cut, after, plane, "silicon", xlim, ylim)}
        for col, (when, values) in enumerate((("before", before(cut, oxide_stress)[component]), ("after", after))):
            ax = axes[row, col]
            _bars(fig, ax, _draw(ax, cut, values, plane, limits))
            _style(ax, xlim, ylim, f"σ_{component[1:]} {when} release, {axis} = {value:.2f} µm: {label}",
                   f"{plane[0]} (µm)", "z (µm)", aspect=2.0)  # fmt: skip
    fig.suptitle(f"La Gala 2022, {notch:g} µm notch, {oxide_stress:g} MPa in the oxide, undercut {undercut:g} µm; "
                 f"z drawn twice as tall, the handle to 2 µm below the oxide; grey: etched away", fontsize=11)  # fmt: skip
    fig.savefig(path, dpi=120)
    plt.close(fig)


def along(grid, notch, z, y, x0, x1, n=600):
    """The stress σ_xx and displacement u_x along a line at (y, z) from x0 to x1, NaN where there is no silicon.

    Parameters
    ----------
    grid : pyvista.UnstructuredGrid
        The released fields, as `read` returns them.
    notch : float
        The notch, in µm (not used).
    z : float
        The height of the line, in µm.
    y : float
        The y of the line, in µm.
    x0 : float
        Where the line starts, in µm.
    x1 : float
        Where the line ends, in µm.
    n : int, default 600
        The number of points on the line.

    Returns
    -------
    x : ndarray of float, shape (n,)
        The x of each point, in µm.
    sxx : ndarray of float, shape (n,)
        The stress σ_xx, in MPa; NaN where there is no device-layer silicon.
    ux : ndarray of float, shape (n,)
        The displacement u_x, in nm; NaN where there is no device-layer silicon.
    """
    line = grid.sample_over_line((x0, y, z), (x1, y, z), resolution=n - 1)
    valid = line.point_data["vtkValidPointMask"].astype(bool)
    silicon = np.isclose(line.point_data["region"], REGIONS["si"])
    keep = valid & silicon
    x = line.points[:, 0]
    sxx = np.where(keep, line.point_data["sxx"], np.nan)
    ux = np.where(keep, line.point_data["ux"], np.nan)
    return x, sxx, ux


def line(grids, path):
    """The stress σ_xx and displacement u_x along the beam, every notch on one plot.

    In a rail (between the holes and the edge) from the middle to the end of the beam, then along the middle of the
    notch and through the arm.

    Parameters
    ----------
    grids : sequence of tuple
        (grid, notch, undercut, oxide_stress) of each notch, as `read` returns them.
    path : str or pathlib.Path
        The PNG file to write.
    """
    import matplotlib.pyplot as plt

    design = lg.design()
    t = design.thickness
    y_rail = (design.hole_width / 2 + design.width / 2) / 2
    fig, (top_ax, bottom_ax) = plt.subplots(2, 1, figsize=(11, 8), sharex=True)
    for grid, notch, undercut, oxide_stress in grids:
        start = lg.HALF_LENGTH + notch
        x, s, u = along(grid, notch, t / 2, y_rail, 0.0, lg.HALF_LENGTH)
        x2, s2, u2 = along(grid, notch, t / 2, 0.02, lg.HALF_LENGTH, start + lg.ARM_WIDTH + 0.5)
        (shown,) = top_ax.plot(x, s, lw=1.2, label=f"notch {notch:g} µm")
        top_ax.plot(x2, s2, lw=1.2, color=shown.get_color(), ls="--")
        bottom_ax.plot(x, u, lw=1.2, color=shown.get_color())
        bottom_ax.plot(x2, u2, lw=1.2, color=shown.get_color(), ls="--")
        for ax in (top_ax, bottom_ax):
            ax.axvline(start, color=shown.get_color(), lw=0.6, ls=":")
    top_ax.axvline(lg.HALF_LENGTH, color="k", lw=0.6, ls=":")
    top_ax.set_ylabel("σ_xx (MPa)")
    bottom_ax.set_ylabel("u_x (nm)")
    bottom_ax.set_xlabel("x (µm)")
    top_ax.set_title(f"after release from {oxide_stress:g} MPa (undercut {undercut:g} µm), mid-thickness: solid in a "
                     f"rail (y = {y_rail:.2f} µm) along the beam,\ndashed along the notch and through the arm "
                     f"(y = 0.02 µm); dotted: the end of the beam and where each arm starts", fontsize=10)  # fmt: skip
    top_ax.legend(fontsize=9)
    for ax in (top_ax, bottom_ax):
        ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)


def draw(paths):
    """Draw saved VTUs: the top and sections PNGs of each next to it, and one line PNG of them all.

    Parameters
    ----------
    paths : sequence of str
        VTUs written by `release_to_vtu`.
    """
    grids = []
    for path in paths:
        grid, notch, undercut, oxide_stress = read(path)
        stem = Path(path).with_suffix("")
        top(grid, notch, undercut, oxide_stress, f"{stem}_top.png")
        sections(grid, notch, undercut, oxide_stress, f"{stem}_sections.png")
        print(f"drawn {stem.name}_top.png, _sections.png", flush=True)
        grids.append((grid, notch, undercut, oxide_stress))
    if grids:
        path = Path(paths[0]).with_name(TITLE.sub("lagala_release", Path(paths[0]).stem) + "_line.png")
        line(sorted(grids, key=lambda g: g[1]), path)
        print(f"drawn {path.name}", flush=True)


def main():
    """Release each notch and draw it, or with --draw draw saved VTUs again.

    Returns
    -------
    None
        Nothing; with --draw it returns what `draw` returns, which is None.
    """
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--level", default="smoke", choices=sorted(lg.LEVELS))
    parser.add_argument("--notches", type=float, nargs="*", default=list(lg.NOTCHES))
    parser.add_argument("--undercut", type=float, default=lo.UNDERCUT, help="µm at the device layer")
    parser.add_argument("--oxide-stress", type=float, default=lo.OXIDE_STRESS / 1e6, help="MPa, biaxial")
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--memory-gb", type=float, default=None)
    parser.add_argument("--draw", nargs="*", help="saved VTUs to draw again; nothing is solved")
    args = parser.parse_args()
    if args.draw:
        return draw(args.draw)
    from run_output import start_output

    start_output("lagala_release", __file__, args.threads, args.memory_gb)
    print(f"level {args.level}, undercut {args.undercut:g} µm, BOX {lo.BOX:g} µm, oxide stress "
          f"{args.oxide_stress:g} MPa before release, device layer unstressed")  # fmt: skip
    here = Path(__file__).parent / "results"
    paths = []
    for notch in args.notches:
        stem = here / f"lagala_release_n{notch:g}_u{args.undercut:g}_s{args.oxide_stress:g}_{platform.node()}"
        release_to_vtu(notch, args.undercut, args.oxide_stress * 1e6, args.level, stem)
        paths.append(f"{stem}.vtu")
    draw(paths)


if __name__ == "__main__":
    main()
