"""Render the Weaver 2024 transducer as phofo_sim builds it (``benchmarks.weaver2024.beam``), beside the paper's panels.

Every outline is sampled from the OCC shape that ``beam()`` returns (its edges, projected or cut), not redrawn from
the module's constants. The values in the labels come from the shape, from ``weaver2024``'s constants or from
paper/measured.json; the numbers typed here only place the labels and set the axes. No mesh, no solve.

Run from the repository root, after paper_panels.py (which writes the crops in paper/ and paper/measured.json)::

    python -X utf8 validation/piezo_devices/weaver_geometry/geometry_figures.py

Writes figures/*.png and figures/model_numbers.json next to this script (the PNGs are not in the repository).
figures/linear_taper/model_numbers.json holds the numbers of the earlier 3-step linear taper, which nothing writes
any more. The review is in README.md next to this script; VALIDATION.md, "Weaver 2024: the LiNbO3 block on MoRe".
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))  # the repository root: phofo_sim

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Polygon, Rectangle  # noqa: E402
from PIL import Image  # noqa: E402
from readings import MIRROR_PERIOD_NM, fig1d_rescale, load_measured, sem_holes  # noqa: E402
from scipy.spatial import ConvexHull  # noqa: E402

from phofo_sim.benchmarks import weaver2024 as W  # noqa: E402
from phofo_sim.geom import primitives as P  # noqa: E402

HERE = Path(__file__).resolve().parent
FIG = HERE / "figures"
PAPER = HERE / "paper"
COLOR = {"si": "#7fb6c2", "ln": "#f0a52c", "more": "#cf5a92", "hole": "white", "air": "#e3f1fb", "pml": "#d9d9d9"}
EDGE = {"si": "#2c6e7c", "ln": "#9a5d00", "more": "#7d1f4c"}
FIG1_BLOCK_NM = 506  # Weaver SI: the block width of the device in the Fig. 1 SEMs (Table S1's design: 580)
plt.rcParams.update({"font.size": 9, "axes.titlesize": 10, "savefig.dpi": 200})

# --------------------------------------------------------------------------------------------------- the model
STRUCTURE = W.beam()
SHAPE = STRUCTURE.geometry
RECIPE = STRUCTURE.recipe
X0, X1 = RECIPE["ends"]
C = RECIPE["block_to_cavity"]  # the block's start (resonator side) is at x = -C
XB0, XB1 = -C, -C + W.BLOCK[0]
ZSI = W.SI_THICKNESS / 2  # the Si from -ZSI to ZSI
INSET = W.LN_THICKNESS / np.tan(np.radians(W.SIDEWALL))
SHIFT = W.WALL_METAL / np.sin(np.radians(W.SIDEWALL))  # the wall film's width across the beam (y), at its base
OVERHANG = W.BLOCK[1] / 2 - W.SI_WIDTH / 2  # the block's base past each Si edge
X_HOLES, SX, SY, PERIOD = W.hole_list()  # PERIOD: each hole's cell length
SPACING = np.full(len(X_HOLES), np.nan)  # each hole's spacing from its neighbour towards the centre
SPACING[len(X_HOLES) // 2 + 1 :] = np.diff(X_HOLES)[len(X_HOLES) // 2 :]
SPACING[: len(X_HOLES) // 2] = np.diff(X_HOLES)[: len(X_HOLES) // 2]


def group(name: str) -> str | None:
    for key in ("si", "ln", "more"):
        if name == key or name.startswith(key + "_"):
            return key
    return None


SOLIDS = {key: [s for s in SHAPE.solids if group(s.name) == key] for key in ("si", "ln", "more")}
EXTRA = {s.name: s for s in SHAPE.solids if s.name in ("air", "pml")}


def points(shape, n: int = 33) -> np.ndarray:
    """Points sampled along every edge of an OCC shape, (N, 3) in µm."""
    out = []
    for edge in shape.edges:
        t0, t1 = edge.parameter_interval
        for t in np.linspace(t0, t1, n):
            p = edge.Value(t)
            out.append((p.x, p.y, p.z))
    return np.array(out)


def hull(xy: np.ndarray) -> np.ndarray | None:
    xy = np.unique(np.round(xy, 7), axis=0)
    if len(xy) < 3 or np.ptp(xy[:, 0]) < 1e-6 or np.ptp(xy[:, 1]) < 1e-6:
        return None
    return xy[ConvexHull(xy).vertices]


def is_hole_wall(face) -> bool:
    p = points(face, 9)
    return np.ptp(p[:, 0]) < 0.4 and np.ptp(p[:, 1]) < 0.4 and np.ptp(p[:, 2]) > 0.9 * W.SI_THICKNESS


# the hole walls, once: (x, y) outlines in the top view
HOLE_OUTLINES = [hull(points(f)[:, :2]) for s in SOLIDS["si"] for f in s.faces if is_hole_wall(f)]
HOLE_OUTLINES = [h for h in HOLE_OUTLINES if h is not None]
HOLE_CENTRES = np.array(sorted({round(float(np.mean(h[:, 0])), 4) for h in HOLE_OUTLINES}))


def top_view(ax, transform=lambda xy: xy, light: bool = False, lw: float = 0.6) -> None:
    """The structure seen from above (+z): Si, its holes, the LiNbO3 (base filled, top face outlined), the MoRe."""
    if light:
        for name, color in (("pml", COLOR["pml"]), ("air", COLOR["air"])):
            p = points(EXTRA[name], 5)
            ax.add_patch(Polygon(transform(hull(p[:, :2])), fc=color, ec="none", zorder=0))
    for s in SOLIDS["si"]:
        ax.add_patch(Polygon(transform(hull(points(s, 5)[:, :2])), fc=COLOR["si"], ec=EDGE["si"], lw=lw, zorder=1))
    for h in HOLE_OUTLINES:
        ax.add_patch(Polygon(transform(h), fc=COLOR["hole"], ec=EDGE["si"], lw=lw * 0.8, zorder=2))
    for s in SOLIDS["ln"]:
        ax.add_patch(Polygon(transform(hull(points(s)[:, :2])), fc=COLOR["ln"], ec=EDGE["ln"], lw=lw, zorder=3))
        top = max(s.faces, key=lambda f: points(f, 5)[:, 2].min())
        ax.add_patch(Polygon(transform(hull(points(top)[:, :2])), fc="none", ec=EDGE["ln"], lw=lw, ls="--", zorder=5))
    for s in SOLIDS["more"]:
        for f in s.faces:
            h = hull(points(f)[:, :2])
            if h is not None:
                ax.add_patch(Polygon(transform(h), fc=COLOR["more"], ec="none", alpha=0.85, zorder=4))


def section(axis: int, value: float, keep=lambda p: True) -> list[tuple[str, np.ndarray]]:
    """The cut of every solid by the plane `axis` = `value`: (group, polygon in the other two coordinates)."""
    eps = 1e-4
    lo, hi = [-60.0] * 3, [60.0] * 3
    lo[axis], hi[axis] = value - eps, value + eps
    slab = P.box(tuple(lo), tuple(hi))
    others = [i for i in range(3) if i != axis]
    out = []
    for key, solids in SOLIDS.items():
        for s in solids:
            p = points(s, 5)
            if p[:, axis].min() > value or p[:, axis].max() < value or not keep(p):
                continue
            cut = s * slab
            for f in cut.faces:
                q = points(f)
                if np.ptp(q[:, axis]) < 1e-7 and abs(q[0, axis] - (value + eps)) < 1e-6:
                    h = hull(q[:, others])
                    if h is not None:
                        out.append((key, h))
    return out


def draw_section(ax, polys) -> None:
    """Fill the polygons of `section` in their group's colours."""
    for key, h in polys:
        ax.add_patch(Polygon(h, fc=COLOR[key], ec=EDGE[key], lw=0.7, alpha=0.95 if key != "more" else 0.9))


def dim(ax, p0, p1, text, off=(0.0, 0.0), color="k", fs=8, **kw) -> None:
    ax.annotate(
        "", xy=p1, xytext=p0, arrowprops=dict(arrowstyle="<->", color=color, lw=0.8, shrinkA=0, shrinkB=0), zorder=10
    )
    mid = ((p0[0] + p1[0]) / 2 + off[0], (p0[1] + p1[1]) / 2 + off[1])
    kw.setdefault("bbox", dict(fc="white", ec="none", alpha=0.75, pad=0.5))
    ax.text(*mid, text, ha="center", va="center", fontsize=fs, color=color, zorder=11, **kw)


def flag(ax, x, y, text, **kw) -> None:
    kw.setdefault("ha", "left")
    ax.text(x, y, text, fontsize=8, color="#b00020", va="center", zorder=11, **kw)


# --------------------------------------------------------------------------------------------------- figures
def figure_top_view() -> None:
    """The whole beam, y stretched 4 times, with the light region, PML and the main lengths."""
    fig, ax = plt.subplots(figsize=(17, 4.2))
    stretch = 4.0
    top_view(ax, transform=lambda xy: xy * [1, stretch], light=True, lw=0.4)
    for x in (X0, X1):
        ax.add_patch(
            Rectangle(
                (x - 0.25 if x == X0 else x, -0.6 * stretch),
                0.25,
                1.2 * stretch,
                fc="none",
                ec="k",
                hatch="////",
                lw=0.0,
            )
        )
    yb = 0.8 * stretch
    air, pml = points(EXTRA["air"], 5), points(EXTRA["pml"], 5)
    xa, xp = air[:, 0].max(), pml[:, 0].max()
    dim(ax, (X0, yb), (XB0, yb), f"tracks {-X0 + XB0:.2f} µm", off=(0, 0.35))
    dim(ax, (XB0, yb), (XB1, yb), f"block {W.BLOCK[0]:.2f}", off=(0, 0.35))
    dim(ax, (XB1, yb), (0, yb), f"block end → cavity centre {-XB1:.3f} µm", off=(0, 0.35))
    dim(ax, (0, yb), (X1, yb), f"cavity centre → far clamp {X1:.2f} µm", off=(0, 0.35))
    yl = -0.85 * stretch
    dim(
        ax,
        (-xa, yl),
        (xa, yl),
        f"air (light) ±{xa:.3f} µm: {RECIPE['light_holes']} waveguide holes past the taper",
        off=(0, -0.35),
    )
    dim(ax, (xa, yl), (xp, yl), f"PML {xp - xa:.2f}", off=(0, 0.35))
    ax.axvline(0, color="k", lw=0.5, ls=":")
    n = len(X_HOLES) // 2
    ax.text(
        0,
        1.45 * stretch,
        f"{len(X_HOLES)} holes: {n} a side ({W.TAPER['tapering_holes']} in Chan's taper, "
        f"{n - W.TAPER['tapering_holes']} at {W.WAVEGUIDE[0] * 1e3:.0f} nm) + the centre one; "
        f"{W.RESONATOR_HOLES} on the resonator side",
        ha="center",
        fontsize=9,
    )
    last = X_HOLES[-1] + SX[-1]
    cut = max(HOLE_OUTLINES, key=lambda h: h[:, 0].max())
    if last > X1:
        flag(
            ax,
            X1 + 0.3,
            -1.3 * stretch,
            f"the last hole ({X_HOLES[-1]:.3f} ± {SX[-1]:.2f}) is cut by the clamp at x = {X1}:\n"
            f"a {1e3 * (cut[:, 0].max() - cut[:, 0].min()):.0f} nm sliver of it is left in the Si",
            ha="right",
        )
    ax.set_xlim(X0 - 0.4, X1 + 0.4)
    ax.set_ylim(-1.6 * stretch, 1.7 * stretch)
    ticks = np.array([-0.5, -W.SI_WIDTH / 2, 0, W.SI_WIDTH / 2, 0.5])  # the Si's edges and the axes' ends
    ax.set_yticks(ticks * stretch, [f"{t:g}" for t in ticks])
    ax.set_xlabel("x (µm), cavity centre at 0")
    ax.set_ylabel("y (µm), drawn 4× stretched")
    ax.set_title(
        "weaver2024.beam(): top view (Si cyan, LiNbO3 orange with its top face dashed, MoRe magenta; "
        "air light blue, optical PML grey, clamped ends hatched)"
    )
    fig.tight_layout()
    fig.savefig(FIG / "top_view.png")
    plt.close(fig)


def figure_block() -> None:
    """The block region from above at true aspect, its cross-section, and two long sections."""
    fig = plt.figure(figsize=(13, 9.5))
    gs = fig.add_gridspec(3, 2, height_ratios=[1.3, 1, 1], width_ratios=[1, 1.6])
    # (a) top view, x from the clamp to past the first holes
    ax = fig.add_subplot(gs[0, :])
    top_view(ax)
    e = W.SI_WIDTH / 2
    dim(ax, (X0, 0.48), (XB0, 0.48), f"tracks {XB0 - X0:.2f} µm long (Fig. 1h: ≈2.3)", off=(0, 0.07))
    dim(ax, (-9.4, -e), (-9.4, -e + W.TRACK[0]), f"{W.TRACK[0] * 1e3:.0f}", off=(0.17, 0))
    dim(ax, (-9.4, e - W.TRACK[0]), (-9.4, e), f"{W.TRACK[0] * 1e3:.0f}", off=(0.17, 0))
    dim(ax, (-9.9, -e), (-9.9, e), f"Si {W.SI_WIDTH * 1e3:.0f}", off=(-0.22, 0))
    dim(
        ax,
        (XB0, -0.42),
        (XB1, -0.42),
        f"LiNbO3 base {W.BLOCK[0] * 1e3:.0f}, top {1e3 * (W.BLOCK[0] - 2 * INSET):.0f}",
        off=(0, -0.06),
    )
    dim(
        ax,
        (XB0 + 0.35, -W.BLOCK[1] / 2),
        (XB0 + 0.35, W.BLOCK[1] / 2),
        f"{W.BLOCK[1] * 1e3:.0f} (base)",
        off=(0.17, 0.1),
    )
    first = X_HOLES[X_HOLES < 0][0]
    dim(ax, (first + 0.25, -e), (first + 0.25, e), f"Si {W.SI_WIDTH * 1e3:.0f}", off=(0.15, 0.1))
    dim(ax, (XB1, 0.38), (first, 0.38), f"{(first - XB1) * 1e3:.0f}", off=(0, 0.05))
    after = first + W.WAVEGUIDE[0]
    dim(ax, (first, 0.3), (after, 0.3), f"{W.WAVEGUIDE[0] * 1e3:.0f}", off=(0, 0.05))
    dim(ax, (XB0 - W.FIRST_HOLE, 0.38), (XB0, 0.38), f"{W.FIRST_HOLE * 1e3:.0f}", off=(0, 0.05))
    ax.text(XB0 - 1.0, -0.5, f"{W.RESONATOR_HOLES} waveguide holes between the tracks", fontsize=8, ha="center")
    flag(
        ax,
        XB0 - 0.05,
        0.62,
        f"films and tracks do not touch: the films' base lies {OVERHANG * 1e3:.0f}-{(OVERHANG + SHIFT) * 1e3:.0f} nm "
        "outside the Si edge, the tracks inside it",
    )
    ax.set_xlim(X0 - 0.1, first + 1.6)
    ax.set_ylim(-0.6, 0.7)
    ax.set_aspect("equal")
    ax.set_xlabel("x (µm)")
    ax.set_ylabel("y (µm)")
    ax.set_title("(a) top view at true aspect: the resonator-side tracks, the block and the first waveguide holes")
    # (b) cross-section through the block's middle
    ax = fig.add_subplot(gs[1:, 0])
    draw_section(ax, section(0, (XB0 + XB1) / 2))
    zt = ZSI + W.LN_THICKNESS
    dim(ax, (-W.BLOCK[1] / 2, ZSI - 0.05), (W.BLOCK[1] / 2, ZSI - 0.05), f"base {W.BLOCK[1] * 1e3:.0f}", off=(0, -0.03))
    w_top = W.BLOCK[1] - 2 * INSET
    dim(ax, (-w_top / 2, zt + 0.04), (w_top / 2, zt + 0.04), f"top {w_top * 1e3:.0f}", off=(0, 0.03))
    dim(ax, (-e, -ZSI - 0.05), (e, -ZSI - 0.05), f"Si {W.SI_WIDTH * 1e3:.0f}", off=(0, -0.03))
    dim(ax, (-0.42, -ZSI), (-0.42, ZSI), f"{W.SI_THICKNESS * 1e3:.0f}", off=(-0.05, 0))
    dim(ax, (0.0, ZSI), (0.0, zt), f"LiNbO3\n{W.LN_THICKNESS * 1e3:.0f}", off=(0.07, 0))
    ax.text(W.BLOCK[1] / 2 + 0.03, ZSI + 0.03, f"{W.SIDEWALL:.0f}°", fontsize=8)
    ax.annotate(
        f"MoRe on the walls {W.WALL_METAL * 1e3:.0f} normal\n({SHIFT * 1e3:.1f} across); tracks {W.METAL * 1e3:.0f}",
        xy=(W.BLOCK[1] / 2 - INSET / 2 + SHIFT / 2, ZSI + W.LN_THICKNESS / 2),
        xytext=(0.36, 0.42),
        fontsize=8,
        arrowprops=dict(arrowstyle="->", lw=0.6),
    )
    ax.text(e + 0.005, ZSI - 0.03, f"overhang {OVERHANG * 1e3:.0f}", fontsize=7, color="#b00020")
    ax.set_xlim(-0.5, 0.55)
    ax.set_ylim(-0.2, 0.55)
    ax.set_aspect("equal")
    ax.set_xlabel("y (µm)")
    ax.set_ylabel("z (µm)")
    ax.set_title(f"(b) section at x = {(XB0 + XB1) / 2:.3f} (block's middle)")
    # (c) long section at y = 0 and (d) at y = 0.2 (through a track)
    for row, (yv, label) in enumerate(
        [(0.0, "(c) long section at y = 0"), (0.2, "(d) long section at y = 0.20 (a track)")]
    ):
        ax = fig.add_subplot(gs[1 + row, 1])
        draw_section(ax, section(1, yv, keep=lambda p: p[:, 0].min() < XB1 + 1.5))
        ax.set_xlim(XB0 - 0.9, XB1 + 1.1)
        ax.set_ylim(-0.32, 0.5)
        ax.set_aspect("equal")
        ax.set_title(label)
        ax.set_ylabel("z (µm)")
        if row == 0:
            dim(ax, (XB0, zt + 0.03), (XB0 + INSET, zt + 0.03), f"{INSET * 1e3:.0f}", off=(0, 0.03))
            dim(
                ax,
                (XB1, -ZSI - 0.04),
                (first, -ZSI - 0.04),
                f"first hole {(first - XB1) * 1e3:.0f} from the base",
                off=(0.1, -0.04),
            )
        else:
            ax.set_xlabel("x (µm)")
            ax.text(
                XB0 - 0.85, ZSI + 0.07, f"track {W.METAL * 1e3:.0f} thick (walls {W.WALL_METAL * 1e3:.0f})", fontsize=8
            )
    fig.tight_layout()
    fig.savefig(FIG / "block.png")
    plt.close(fig)


def figure_hole_profile(measured: dict) -> dict:
    """The model's hole spacings and axes against the hole's index, beside van Thiel's SEM and Weaver's Fig. 1d.

    Parameters
    ----------
    measured : dict
        paper/measured.json.

    Returns
    -------
    dict
        The two readings as plotted (`readings.sem_holes`), as lists: "x" in µm to 0.1 nm, the rest in nm to 0.1.
    """
    n = len(X_HOLES) // 2
    idx = np.arange(len(X_HOLES)) - n
    vt, fd = sem_holes(measured, "vanthiel_fig1a"), sem_holes(measured, "weaver_fig1d")
    vt_m, fd_m, fi = measured["vanthiel_fig1a"], measured["weaver_fig1d"], measured["weaver_fig1i"]
    # the holes between the block and the far shield, not those on the resonator side: past the block's orange
    block_end = (vt_m["block_orange_x_px"][1] - vt_m["hole_x_px"][vt_m["centre_index"]]) * vt_m["nm_per_px"] / 1e3
    keep = vt["x"] > block_end
    fig, axes = plt.subplots(2, 1, figsize=(10, 7.5), sharex=True)
    ax = axes[0]
    ax.plot(
        idx,
        SPACING * 1e3,
        "o-",
        color="k",
        label=f"model (Chan taper, M = {W.TAPER['tapering_holes']}, η = {W.TAPER['eta']})",
    )
    ax.plot(
        vt["index"][keep],
        vt["spacing"][keep],
        "s",
        color="#1f77b4",
        mfc="none",
        label=f"van Thiel 2025 Fig. 1a SEM ({vt_m['nm_per_px']:.1f} nm/px; ±0.2 px)",
    )
    ax.plot(
        fd["index"],
        fd["spacing"],
        "^",
        color="#d62728",
        mfc="none",
        label=f"Weaver Fig. 1d (their simulated mode; scaled by the beam's {W.SI_WIDTH * 1e3:.0f} nm, ±3.5 %)",
    )
    scaled = fd["spacing"] * fig1d_rescale(fd)
    ax.plot(
        fd["index"],
        scaled,
        "^",
        color="#ff9896",
        ms=4,
        label=f"Fig. 1d rescaled so its outer period is {MIRROR_PERIOD_NM:.0f}",
    )
    for v, t in ((W.WAVEGUIDE[0], "Table S1 waveguide"), (W.DEFECT[0], "Table S1 defect")):
        ax.axhline(v * 1e3, color="0.6", lw=0.6, ls="--")
        ax.text(n + 0.3, v * 1e3, f"{t} {v * 1e3:.0f}", fontsize=7, va="bottom", ha="right", color="0.4")
    ax.set_ylabel("spacing to the next hole inward (nm)")
    ax.legend(fontsize=7, loc="upper center")
    ax.set_ylim(340, 530)
    ax.set_title("Hole spacing and size against the hole's index from the cavity centre (block side negative)")
    ax = axes[1]
    ax.plot(idx, 2 * SX * 1e3, "o-", color="k", label="model, along the beam")
    ax.plot(idx, 2 * SY * 1e3, "o--", color="0.4", label="model, across")
    ax.plot(vt["index"][keep], vt["along"][keep], "s", color="#1f77b4", mfc="none", label="van Thiel SEM, along (±25)")
    ax.plot(vt["index"][keep], vt["across"][keep], "s", color="#1f77b4", ms=4, label="van Thiel SEM, across (±25)")
    ax.plot(
        fd["index"],
        fd["along"],
        "^",
        color="#d62728",
        mfc="none",
        label=f"Fig. 1d, along ({fd_m['nm_per_px']:.0f} nm px)",
    )
    ax.plot(fd["index"], fd["across"], "^", color="#d62728", ms=4, label="Fig. 1d, across")
    far = [h for h in fi["holes_cavity_side"] if h["along_nm"] > 300]  # past the taper's smaller holes
    if far:
        ax.errorbar(
            [-n - 0.6],
            [far[0]["along_nm"]],
            yerr=10,
            fmt="D",
            color="#2ca02c",
            ms=5,
            label=f"Weaver Fig. 1i, first waveguide holes ({fi['nm_per_px']:.1f} nm/px)",
        )
        ax.errorbar([-n - 0.6], [far[0]["across_nm"]], yerr=10, fmt="D", color="#2ca02c", ms=3)
    for v in (*W.WAVEGUIDE[1:], *W.DEFECT[1:]):  # Table S1's hole axes
        ax.axhline(v * 1e3, color="0.6", lw=0.5, ls="--")
    ax.set_ylabel("hole axis (nm)")
    ax.set_xlabel("hole index from the cavity centre")
    ax.legend(fontsize=7, ncol=2, loc="upper center")
    ax.set_ylim(130, 400)
    fig.tight_layout()
    fig.savefig(FIG / "hole_profile.png")
    plt.close(fig)

    def rounded(holes):  # the centres in µm to 0.1 nm, the rest in nm to 0.1 nm
        return {k: np.round(v, 4 if k == "x" else 1).tolist() for k, v in holes.items()}

    return {"vanthiel": rounded(vt), "fig1d": rounded(fd)}


def image(path: Path) -> np.ndarray:
    """An image as an RGB array."""
    return np.asarray(Image.open(path).convert("RGB"))


def imshow_um(ax, img: np.ndarray, nm_per_px: float, origin_px: tuple[float, float], rotate: int = 0) -> None:
    """Show an RGB array with axes in µm: `origin_px` (column, row) at (0, 0), rows downward.

    `rotate` is the number of quarter turns counter-clockwise, made first: 0, 1 or 3 (-1); `origin_px` is given in
    the unrotated image.
    """
    h, w = img.shape[:2]
    cx, cy = origin_px
    s = nm_per_px / 1e3
    if rotate % 4 == 1:  # counter-clockwise: column c -> row (w - 1 - c), row r -> column r
        img = np.rot90(img, 1)
        cx, cy = cy, (w - 1 - cx)
        h, w = w, h
    elif rotate % 4 == 3:
        img = np.rot90(img, 3)
        cx, cy = (h - 1 - cy), cx
        h, w = w, h
    elif rotate % 4 != 0:
        raise ValueError(f"rotate = {rotate}: 0, 1 or 3 quarter turns")
    ax.imshow(
        img, extent=(-(cx + 0.5) * s, (w - cx - 0.5) * s, (h - cy - 0.5) * s, -(cy + 0.5) * s), interpolation="lanczos"
    )


def figure_cavity(measured: dict) -> None:
    """The cavity's holes: Fig. 1d, the model and van Thiel's SEM, one above the other at the same scale."""
    fd = measured["weaver_fig1d"]
    vt = measured["vanthiel_fig1a"]
    fig, axes = plt.subplots(3, 1, figsize=(14, 5.6), sharex=True)
    left, top = fd["crop_px"][:2]  # the crop's corner in the raster the readings are in
    centre_d = fd["y_px"][fd["centre_index"]] - top
    beam_d = (fd["beam_columns"][0] + fd["beam_columns"][1]) / 2 - left
    imshow_um(axes[0], image(PAPER / "weaver_fig1d.png"), fd["nm_per_px"], (beam_d, centre_d), rotate=1)
    axes[0].set_title(
        f"Weaver Fig. 1d: their simulated optical mode with the hole outlines (scaled by the beam's "
        f"{W.SI_WIDTH * 1e3:.0f} nm; which end faces the block is not shown)",
        fontsize=9,
    )
    top_view(axes[1])
    for i in range(len(X_HOLES) - 1):
        if abs(X_HOLES[i]) < 3.6 and abs(X_HOLES[i + 1]) < 3.6:
            xm = (X_HOLES[i] + X_HOLES[i + 1]) / 2
            axes[1].text(xm, 0.36, f"{(X_HOLES[i + 1] - X_HOLES[i]) * 1e3:.0f}", ha="center", fontsize=7)
    axes[1].text(
        0, -0.42, f"centre hole {2e3 * SX[len(SX) // 2]:.0f} × {2e3 * SY[len(SY) // 2]:.0f}", ha="center", fontsize=7
    )
    axes[1].text(-3.1, -0.42, f"waveguide holes {2e3 * SX[0]:.0f} × {2e3 * SY[0]:.0f}", ha="center", fontsize=7)
    axes[1].set_title("phofo_sim: weaver2024.beam(), spacings in nm", fontsize=9)
    c = vt["hole_x_px"][vt["centre_index"]]
    first, last = vt["strip_rows_px"]
    strip = image(PAPER / "vanthiel_fig1a_raw.png")[first:last]
    imshow_um(axes[2], strip, vt["nm_per_px"], (c, vt["beam_row_px"] - first))
    x = np.array(vt["hole_x_px"])
    sp = np.diff(x) * vt["nm_per_px"]
    for i in range(len(x) - 1):
        xm = ((x[i] + x[i + 1]) / 2 - c) * vt["nm_per_px"] / 1e3
        if abs(xm) < 3.6:
            axes[2].text(xm, -0.5, f"{sp[i]:.0f}", ha="center", fontsize=7, color="w")
    axes[2].set_title(
        f"van Thiel 2025 Fig. 1a, the raw SEM in the PDF ({vt['nm_per_px']:.1f} nm/px from its 10 µm data bar); "
        "spacings in nm",
        fontsize=9,
    )
    for ax in axes:
        ax.set_xlim(-3.7, 3.7)
        ax.set_ylim(0.75, -0.75)
        ax.set_aspect("equal")
        ax.axvline(0, color="y", lw=0.6, ls=":")
    axes[2].set_xlabel("x (µm) from the cavity centre")
    fig.tight_layout()
    fig.savefig(FIG / "compare_cavity.png")
    plt.close(fig)


def vertical(xy: np.ndarray, x_ref: float) -> np.ndarray:
    """Model (x, y) to a panel's frame with the beam running down the page: column = y, row = x - x_ref."""
    return np.c_[xy[:, 1], xy[:, 0] - x_ref]


def figure_sem_block(measured: dict) -> None:
    """Fig. 1i, Fig. 1e and Fig. 1h beside the model, the beam vertical, each pair at the same scale."""
    fi, fh, fe = measured["weaver_fig1i"], measured["weaver_fig1h"], measured["weaver_fig1e"]
    fig, axes = plt.subplots(1, 6, figsize=(16, 7.2), gridspec_kw=dict(width_ratios=[1, 1, 0.45, 0.45, 1, 1]))
    # Fig. 1i: align the orange (the block's top face) start row with the model's top face start
    rows, cols = fi["block_orange"]["rows"], fi["block_orange"]["columns"]
    imshow_um(axes[0], image(PAPER / "weaver_fig1i.png"), fi["nm_per_px"], ((cols[0] + cols[1]) / 2, rows[0]))
    top_view(axes[1], transform=lambda xy: vertical(xy, XB0 + INSET))
    for ax in axes[:2]:
        ax.set_xlim(-1.75, 1.75)
        ax.set_ylim(2.0, -1.45)
    axes[0].set_title(f"Weaver Fig. 1i\n({fi['nm_per_px']:.2f} nm/px; the {FIG1_BLOCK_NM} nm block)", fontsize=9)
    axes[1].set_title(f"model, same scale\n({W.BLOCK[1] * 1e3:.0f} nm block; top face dashed)", fontsize=9)
    # Fig. 1e: base start row and beam centre column, in the native raster's pixels less the crop's corner
    r = fe["read_by_eye_native_px"]
    left, top = fe["crop_px"][:2]
    imshow_um(
        axes[2],
        image(PAPER / "weaver_fig1e.png"),
        fe["nm_per_px"],
        (np.mean(r["beam_lines_x"]) - left, r["base_y"][0] - top),
    )
    top_view(axes[3], transform=lambda xy: vertical(xy, XB0))
    for ax in axes[2:4]:
        ax.set_xlim(-0.42, 0.42)
        ax.set_ylim(1.6, -0.3)
    axes[2].set_title(f"Fig. 1e\n({fe['nm_per_px']:.2f} nm/px by\nthe beam)", fontsize=9)
    axes[3].set_title("model", fontsize=9)
    # Fig. 1h: the block's orange centre row, on the beam's axis
    centre_row = np.mean(fh["block_orange_rows"])
    imshow_um(axes[4], image(PAPER / "weaver_fig1h.png"), fh["nm_per_px"], (fh["block_orange_column"], centre_row))
    top_view(axes[5], transform=lambda xy: vertical(xy, (XB0 + XB1) / 2), lw=0.2)
    for ax in axes[4:]:
        ax.set_xlim(-4, 4)
        ax.set_ylim(15.0, -5.0)
        ax.axhline((X1 - (XB0 + XB1) / 2), color="y", lw=0.6, ls=":")
    axes[4].set_title(f"Fig. 1h\n({fh['nm_per_px']:.1f} nm/px)", fontsize=9)
    axes[5].set_title("model\n(yellow: the model's far clamp)", fontsize=9)
    for ax in axes:
        ax.set_aspect("equal")
        ax.tick_params(labelsize=7)
    for ax in axes[::2]:
        ax.set_ylabel("µm along the beam")
    fig.tight_layout()
    fig.savefig(FIG / "compare_block_sems.png")
    plt.close(fig)


def main() -> None:
    FIG.mkdir(exist_ok=True)
    measured = load_measured()
    figure_top_view()
    figure_block()
    profiles = figure_hole_profile(measured)
    figure_cavity(measured)
    figure_sem_block(measured)
    numbers = {
        "recipe": {k: v for k, v in RECIPE.items()},
        "block_start_x": XB0,
        "block_end_x": XB1,
        "block_end_to_cavity_centre": -XB1,
        "first_hole_from_block_base": float(X_HOLES[0] - XB1),
        "holes": len(X_HOLES),
        "hole_centres_in_shape": len(HOLE_CENTRES),
        "hole_x": np.round(X_HOLES, 4).tolist(),
        "spacing_nm": np.round(SPACING * 1e3, 1).tolist(),
        "cell_nm": np.round(PERIOD * 1e3, 1).tolist(),
        "along_nm": np.round(2e3 * SX, 1).tolist(),
        "across_nm": np.round(2e3 * SY, 1).tolist(),
        "sidewall_inset_nm": INSET * 1e3,
        "track_nm": W.METAL * 1e3,
        "wall_film_nm": W.WALL_METAL * 1e3,
        "film_shift_nm": SHIFT * 1e3,
        "top_face_nm": [(W.BLOCK[0] - 2 * INSET) * 1e3, (W.BLOCK[1] - 2 * INSET) * 1e3],
        "light_x": float(points(EXTRA["air"], 5)[:, 0].max()),
        "pml_x": float(points(EXTRA["pml"], 5)[:, 0].max()),
        "sem_profiles": profiles,
    }
    (FIG / "model_numbers.json").write_text(json.dumps(numbers, indent=1, default=float), encoding="utf-8")
    print(
        json.dumps({k: v for k, v in numbers.items() if k not in ("sem_profiles", "hole_x")}, indent=1, default=float)
    )


if __name__ == "__main__":
    main()
