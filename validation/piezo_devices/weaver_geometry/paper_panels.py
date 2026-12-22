"""Crop the paper panels of Weaver 2024 and van Thiel 2025 that fix the transducer's geometry, and measure them.

Reads the three PDFs you give it (Weaver et al., Nat. Nanotechnol. 19, 166 (2024), doi 10.1038/s41565-023-01515-y,
its Supplementary Information, and van Thiel et al., Nat. Phys. 21, 401 (2025), doi 10.1038/s41567-024-02742-3;
not included), renders the pages with pdftoppm, extracts the embedded rasters with pdfimages, and writes the crops
to ``paper/`` and the readings to ``paper/measured.json`` (the one in the repository is what it wrote). The crop
origins and the reference rows that geometry_figures.py needs to place the crops go into measured.json too. Run from
the repository root::

    python -X utf8 validation/piezo_devices/weaver_geometry/paper_panels.py --weaver weaver2024.pdf \\
        --weaver-si weaver2024_si.pdf --van-thiel vanthiel2025.pdf

Needs poppler's pdftoppm and pdfimages on PATH. Scales:

- Weaver Fig. 1f-i: vector scale bars, measured on the 600 dpi render (the SEM raster under them is 300 ppi).
- Weaver Fig. 1d, 1e: no scale bar; scaled by the beam's width in the drawing, Table S1's 530 nm.
- van Thiel Fig. 1a: the raw SEM image embedded in the PDF, scaled by its own 10 µm data bar (11 ticks).
"""

from __future__ import annotations

import argparse
import json
import subprocess
import tempfile
from pathlib import Path

import numpy as np
from PIL import Image
from scipy import ndimage

HERE = Path(__file__).resolve().parent
OUT = HERE / "paper"
WORK = Path(tempfile.gettempdir()) / "weaver_geometry_pages"  # rendered pages and extracted rasters
PDFS = {  # name: (command-line option, what it is)
    "weaver": ("--weaver", "Weaver 2024 main text (journal p. 166 = PDF p. 1)"),
    "weaver_si": ("--weaver-si", "Weaver 2024 SI (printed page = PDF page - 1)"),
    "van_thiel": ("--van-thiel", "van Thiel 2025 main text"),
}
PATHS: dict[str, Path] = {}  # name: the PDF given on the command line (main)

TABLE_S1_BEAM_NM = 530.0  # Weaver SI Table S1: the Si beam's width, the scale of Fig. 1d and 1e (no bar)
WHITE = 235  # grey level above which a pixel is paper or a scale bar
# The block's orange (LiNbO3) in each panel: R above, G above (and below), B below these
ORANGE = {
    "weaver_fig1h": dict(r_min=200, g_min=130, b_max=110),
    "weaver_fig1i": dict(r_min=200, g_min=130, g_max=210, b_max=110),
    "vanthiel_fig1a": dict(r_min=180, g_min=120, b_max=120),
}
NATIVE_FIG1BE = (1349, 427)  # px: the size of Weaver's embedded Fig. 1b-e raster, which picks it out of the page's
FIG1D_CROP = (880, 0, 960, 427)  # (left, top, right, bottom) of Fig. 1d in that raster
FIG1D_STRIP = (896, 942)  # its columns searched for the beam's two outline edges
FIG1E_CROP = (1170, 55, 1320, 395)  # Fig. 1e in that raster
VAN_THIEL_RAW = (1047, 785)  # px: the size of van Thiel's embedded Fig. 1a SEM
VAN_THIEL_STRIP = (300, 395)  # rows of the raw SEM about the transducer beam, shown in compare_cavity.png
VAN_THIEL_BEAM_ROW = 346.0  # the beam's centre row in the raw SEM, read by eye


def pdf(name: str) -> Path:
    """The PDF of `name` (a key of `PDFS`), as given on the command line.

    Raises
    ------
    FileNotFoundError
        If the file does not exist.
    """
    option, what = PDFS[name]
    path = PATHS[name]
    if not path.is_file():
        raise FileNotFoundError(f"{what}: {path} not found (given as {option})")
    return path


def run(*args) -> None:
    subprocess.run([str(a) for a in args], check=True)


def _stale(target: Path, source: Path) -> bool:
    """Whether `target` is missing or older than `source`."""
    return not target.exists() or target.stat().st_mtime < source.stat().st_mtime


def render(source: Path, page: int, dpi: int, stem: str) -> Image.Image:
    """Page `page` of `source` at `dpi`, rendered once and cached in `WORK` by stem, page and dpi."""
    target = WORK / f"{stem}-{page}-{dpi}.png"
    if _stale(target, source):
        run("pdftoppm", "-r", dpi, "-f", page, "-l", page, "-png", "-singlefile", source, target.with_suffix(""))
    return Image.open(target)


def rasters(source: Path, page: int, stem: str) -> list[Path]:
    """The rasters embedded in page `page` of `source`, extracted once and cached in `WORK` by stem."""
    found = sorted(WORK.glob(f"{stem}-*.png"))
    if not found or any(_stale(p, source) for p in found):
        run("pdfimages", "-f", page, "-l", page, "-png", source, WORK / stem)
    return sorted(WORK.glob(f"{stem}-*.png"))


def orange(rgb: np.ndarray, r_min: float, g_min: float, b_max: float, g_max: float | None = None) -> np.ndarray:
    """The pixels of an RGB array in the block's orange (`ORANGE`)."""
    R, G, B = rgb[..., 0], rgb[..., 1], rgb[..., 2]
    mask = (R > r_min) & (G > g_min) & (B < b_max)
    return mask if g_max is None else mask & (G < g_max)


def scale_bar(panel: np.ndarray, bottom: float = 0.2) -> int:
    """Length in px of the longest run of white in the bottom part of an RGB panel: the scale bar."""
    white = panel.min(axis=2) > WHITE
    best = 0
    for row in white[int(len(white) * (1 - bottom)) :]:
        lab, n = ndimage.label(row)
        if n:
            best = max(best, int(np.bincount(lab)[1:].max()))
    return best


def holes_in(gray: np.ndarray, threshold: float, nm: float, axis: int, min_px: int = 6, max_px: int = 4000):
    """Dark blobs fully inside `gray`: centre along `axis` (px), and full axes along and across it (nm, 4σ)."""
    lab, n = ndimage.label(gray < threshold)
    found = []
    for i in range(1, n + 1):
        m = lab == i
        ys, xs = np.nonzero(m)
        if ys.min() == 0 or xs.min() == 0 or ys.max() == m.shape[0] - 1 or xs.max() == m.shape[1] - 1:
            continue
        if not min_px <= m.sum() <= max_px:
            continue
        along, across = (xs, ys) if axis == 1 else (ys, xs)
        found.append((along.mean(), 4 * along.std() * nm, 4 * across.std() * nm, 2 * np.sqrt(m.sum() / np.pi) * nm))
    return sorted(found)


def symmetric_centre(x: np.ndarray, depth: int = 7) -> int:
    """The hole about which the spacings run most nearly the same both ways (the first `depth` on each side).

    Raises
    ------
    ValueError
        If there are fewer than 2 `depth` + 1 holes.
    """
    if len(x) < 2 * depth + 1:
        raise ValueError(f"{len(x)} holes found: the centre needs at least {2 * depth + 1}")
    s = np.diff(x)
    best, score = 0, np.inf
    for c in range(depth, len(x) - depth):
        left, right = s[c - depth : c][::-1], s[c : c + depth]
        value = float(np.sum((left - right) ** 2))
        if value < score:
            best, score = c, value
    return best


def sem_panels(gray: np.ndarray, s: float, y0, y1, x0, x1, fill=0.3) -> list[tuple[int, int, int, int]]:
    """The SEM panels in a band of a page: bounding boxes of the columns that are mostly not white.

    `y0`-`y1`, `x0`-`x1` are the band in 200-dpi page pixels, `s` the render's pixels per those.
    """
    ink = gray[int(y0 * s) : int(y1 * s), int(x0 * s) : int(x1 * s)] < WHITE
    rows = np.nonzero(ink.mean(axis=1) > fill)[0]
    top, bottom = rows.min() + int(y0 * s), rows.max() + int(y0 * s)
    cols = (gray[top:bottom, int(x0 * s) : int(x1 * s)] < WHITE).mean(axis=0) > fill
    lab, n = ndimage.label(cols)
    return [
        (int(np.nonzero(lab == i)[0].min() + x0 * s), top, int(np.nonzero(lab == i)[0].max() + x0 * s) + 1, bottom + 1)
        for i in range(1, n + 1)
    ]


def fig1h(rgb: np.ndarray, entry: dict) -> None:
    """Weaver Fig. 1h: the block (orange) and the far end of the beam (where the trench beside it stops)."""
    nm = entry["nm_per_px"]
    oy, ox = np.nonzero(orange(rgb, **ORANGE["weaver_fig1h"]))
    beam_x = int(round(ox.mean()))
    trench = rgb[:, beam_x + 9 : beam_x + 13].mean(axis=(1, 2))  # the trench right of the beam
    far = int(np.nonzero(trench[oy.max() + 100 :] > 130)[0][0]) + oy.max() + 100
    entry["block_orange_rows"] = [int(oy.min()), int(oy.max())]
    entry["block_orange_length_nm"] = float((oy.max() - oy.min() + 1) * nm)
    entry["far_end_row"] = far
    entry["block_end_to_far_end_nm"] = float((far - oy.max()) * nm)
    entry["note"] = "native raster 63.7 nm/px: lengths ±0.1 µm; the holes are not counted (1-2 px each)"
    entry["block_orange_column"] = float(ox.mean())  # the beam's axis in the panel


def fig1i(rgb: np.ndarray, entry: dict) -> None:
    """Weaver Fig. 1i: the block (orange), the tracks (magenta), the beam (cyan) and the holes; the beam vertical."""
    nm = entry["nm_per_px"]
    R, G, B = rgb[..., 0], rgb[..., 1], rgb[..., 2]
    lab, _ = ndimage.label(orange(rgb, **ORANGE["weaver_fig1i"]))
    big = np.argmax(np.bincount(lab.ravel())[1:]) + 1
    ys, xs = np.nonzero(lab == big)
    rows = [np.sum(lab[y] == big) for y in range(ys.min(), ys.max() + 1)]
    entry["block_orange"] = {
        "length_nm": float((ys.max() - ys.min() + 1) * nm),
        "width_nm_median_row": float(np.median(rows) * nm),
        "rows": [int(ys.min()), int(ys.max())],
        "columns": [int(xs.min()), int(xs.max())],
    }
    centre_x = int(round(xs.mean()))
    magenta = (R > 170) & (G < 150) & (B > 120)
    cyan = (G > 150) & (B > 150) & (R < 150)
    track_rows = []
    for y in range(max(ys.min() - 220, 5), ys.min() - 20, 10):  # rows on the resonator side, above the block
        lab_r, n_r = ndimage.label(magenta[y, centre_x - 120 : centre_x + 120])
        runs = sorted(np.bincount(lab_r)[1:] * nm) if n_r else []
        track_rows.append({"row": int(y), "magenta_runs_nm": [round(float(r)) for r in runs]})
    entry["resonator_side_rows"] = track_rows
    widths = []
    for y in range(ys.max() + 40, min(ys.max() + 260, rgb.shape[0] - 60), 6):  # below the block
        lab_b, n_b = ndimage.label(cyan[y, centre_x - 120 : centre_x + 120])
        if n_b:
            first, last = np.nonzero(lab_b)[0][[0, -1]]
            widths.append((last - first + 1) * nm)
    gray = rgb.mean(axis=2)
    for side, (r0, r1) in {
        "resonator_side": (40, ys.min() - 5),
        "cavity_side": (ys.max() + 5, rgb.shape[0] - 40),
    }.items():
        found = holes_in(gray[r0:r1, centre_x - 60 : centre_x + 60], 100.0, nm, axis=0, min_px=300)
        entry[f"holes_{side}"] = [
            {"centre_row": round(h[0] + r0, 1), "along_nm": round(h[1]), "across_nm": round(h[2])} for h in found
        ]
    entry["beam_width_nm_below_block"] = {
        "median": float(np.median(widths)),
        "max": float(np.max(widths)),
        "n": len(widths),
        "note": "outer cyan edges per row, holes included; the max is the width beside a hole-free row",
    }


def fig1d(native: Image.Image) -> dict:
    """Weaver Fig. 1d, their optical mode with the hole outlines: the holes' centres and axes, by the beam's width."""
    arr = np.asarray(native.convert("RGB")).astype(float)
    gray, sat = arr.mean(axis=2), arr.max(axis=2) - arr.min(axis=2)
    outline = (gray < 170) & (sat < 60)
    strip = outline[:, FIG1D_STRIP[0] : FIG1D_STRIP[1]]
    edge_cols = np.nonzero(strip.sum(axis=0) > 0.6 * strip.shape[0])[0] + FIG1D_STRIP[0]
    left, right = int(edge_cols.min()), int(edge_cols.max())
    nm = TABLE_S1_BEAM_NM / (right - left)
    lab, n = ndimage.label(~outline[:, left + 2 : right - 1])
    holes = []
    for i in range(1, n + 1):
        m = lab == i
        yy, xx = np.nonzero(m)
        if yy.min() == 0 or yy.max() == m.shape[0] - 1 or xx.min() == 0 or xx.max() == m.shape[1] - 1 or m.sum() < 15:
            continue
        yy, xx = np.nonzero(ndimage.binary_dilation(m, iterations=1))  # out to the middle of the outline
        holes.append((yy.mean(), (yy.max() - yy.min() + 1) * nm, (xx.max() - xx.min() + 1) * nm))
    holes.sort()
    y = np.array([h[0] for h in holes])
    return {
        "nm_per_px": nm,
        "scale": "beam width in the drawing = 530 nm (Table S1); outline-to-outline, ±1 px = ±3.5 %",
        "beam_columns": [left, right],
        "centre_index": symmetric_centre(y),
        "y_px": [round(float(v), 2) for v in y],
        "along_nm": [round(float(h[1])) for h in holes],
        "across_nm": [round(float(h[2])) for h in holes],
        "spacing_nm": [round(float(v), 1) for v in np.diff(y) * nm],
        "crop_px": list(FIG1D_CROP),
    }


def fig1e() -> dict:
    """Weaver Fig. 1e, the block's wireframe: read by eye on the native raster (3x zoom), px."""
    read = {
        "beam_lines_x": [1193.3, 1294.3],
        "base_x": [1187.3, 1300.0],
        "base_y": [112.3, 328.3],
        "top_face_x": [1202.3, 1285.7],
        "top_face_y": [125.7, 314.3],
        "hole_above_centre_y": 87.3,
        "hole_below_centre_y": 354.0,
        "hole_above_axes_px": [48.3, 35.0],
    }
    return {
        "read_by_eye_native_px": read,
        "scale": "beam width in the drawing = 530 nm (Table S1); a top view, perhaps not orthographic",
        "nm_per_px": TABLE_S1_BEAM_NM / (read["beam_lines_x"][1] - read["beam_lines_x"][0]),
        "crop_px": list(FIG1E_CROP),
    }


def weaver_fig1(measured: dict) -> None:
    """Weaver Fig. 1: the SEM panels f-i at 600 dpi (scale bars, Fig. 1h, Fig. 1i) and the raster of b-e (1d, 1e)."""
    source = pdf("weaver")
    page = render(source, 3, 600, "weaver")  # journal p. 168 (A4: 4961 x 6591 px at 600 dpi)
    s = page.width / 1654  # 200-dpi page pixels to this render's
    sems = sem_panels(np.asarray(page.convert("L")), s, 640, 980, 240, 1480)  # f, g, h, i
    assert len(sems) == 4, sems
    page.crop((sems[0][0], sems[0][1], sems[3][2], sems[3][3])).save(OUT / "weaver_fig1f-i.png")
    page.crop((int(300 * s), int(330 * s), int(1380 * s), sems[0][1] - int(10 * s))).save(OUT / "weaver_fig1b-e.png")
    panels = {"h": sems[2], "i": sems[3]}
    bars_nm = {"h": 10_000.0, "i": 1_000.0}
    rgb = {}
    for name, box in panels.items():
        crop = page.crop(box)
        crop.save(OUT / f"weaver_fig1{name}.png")
        rgb[name] = np.asarray(crop.convert("RGB")).astype(float)
        bar = scale_bar(rgb[name])
        measured[f"weaver_fig1{name}"] = {
            "scale_bar_px": bar,
            "bar_nm": bars_nm[name],
            "nm_per_px": bars_nm[name] / bar,
        }
    fig1h(rgb["h"], measured["weaver_fig1h"])
    fig1i(rgb["i"], measured["weaver_fig1i"])
    # Fig. 1b-e raster (native 300 ppi): panels d (optical mode with the hole outlines) and e (the block)
    native = Image.open(next(p for p in rasters(source, 3, "weaver_img") if Image.open(p).size == NATIVE_FIG1BE))
    native.crop(FIG1D_CROP).save(OUT / "weaver_fig1d.png")
    native.crop(FIG1E_CROP).save(OUT / "weaver_fig1e.png")
    measured["weaver_fig1d"] = fig1d(native)
    measured["weaver_fig1e"] = fig1e()


def weaver_tables() -> None:
    source = pdf("weaver_si")
    page = render(source, 3, 300, "si")  # SI p. 2
    page.crop((1460, 200, 2360, 1095)).save(OUT / "weaver_si_tableS1.png")
    page = render(source, 5, 300, "si")  # SI p. 4
    page.crop((530, 190, 2110, 1120)).save(OUT / "weaver_si_tableS2.png")


def _cross(col: np.ndarray, i0: int, i1: int, level: float) -> float:
    """Where `col` first crosses `level` going from index `i0` towards `i1`, interpolated; nan if it does not."""
    step = 1 if i1 > i0 else -1
    for i in range(i0, i1, step):
        a, b = col[i], col[i + step]
        if (a - level) * (b - level) <= 0 and a != b:
            return i + step * (level - a) / (b - a)
    return np.nan


def van_thiel(measured: dict) -> None:
    """van Thiel Fig. 1a, the raw SEM: its scale, the holes, the block, the beam's far end and width."""
    raw = next(p for p in rasters(pdf("van_thiel"), 2, "vt_img") if Image.open(p).size == VAN_THIEL_RAW)
    img = Image.open(raw)
    img.save(OUT / "vanthiel_fig1a_raw.png")
    rgb = np.asarray(img.convert("RGB")).astype(float)
    # the data bar: 11 ticks over 10 µm, under the label "10.0µm"
    white = rgb[740:742, 600:1040].min(axis=2).max(axis=0) > WHITE  # the tick row, above the label's text
    lab, n = ndimage.label(white)
    ticks = [float(np.mean(np.nonzero(lab == i)[0])) + 600 for i in range(1, n + 1) if np.sum(lab == i) <= 4]
    pitch = float(np.median(np.diff(ticks)))
    nm = 1000.0 / pitch
    bright = rgb.max(axis=2)
    ya, yb, xa, xb = 322, 372, 235, 960  # the transducer beam, the block at x ~ 340-385 px
    found = holes_in(bright[ya:yb, xa:xb], 120.0, nm, axis=1, max_px=400)
    x = np.array([h[0] + xa for h in found])
    oy, ox = np.nonzero(orange(rgb[300:400, 200:500], **ORANGE["vanthiel_fig1a"]))
    block = (int(ox.min()) + 200, int(ox.max()) + 200)
    # the far end: where the trench above the beam stops (the shield's Si begins)
    trench = bright[327:331, 880:1000].mean(axis=0)
    end = int(np.nonzero(trench > 150)[0][0]) + 880
    # beam width beside the holes (columns > 5 px from a hole centre), in the waveguide and the mirror
    widths = []
    for j in range(395, 930):
        if np.min(np.abs(x - j)) <= 5:
            continue
        col = bright[326:368, j]
        level = 0.5 * (np.median(col[:4]) + np.median(np.sort(col)[-8:]))
        widths.append((_cross(col, len(col) - 1, len(col) // 2, level) - _cross(col, 0, len(col) // 2, level)) * nm)
    measured["vanthiel_fig1a"] = {
        "nm_per_px": nm,
        "tick_pitch_px": pitch,
        "ticks_px": [round(t, 1) for t in ticks],
        "block_orange_x_px": block,
        "block_orange_length_nm": (block[1] - block[0] + 1) * nm,
        "beam_far_end_x_px": end,
        "hole_x_px": [round(float(v), 2) for v in x],
        "along_nm": [round(h[1]) for h in found],
        "across_nm": [round(h[2]) for h in found],
        "spacing_nm": [round(float(v), 1) for v in np.diff(x) * nm],
        "centre_index": symmetric_centre(x),
        "beam_width_nm": {"median": float(np.nanmedian(widths)), "std": float(np.nanstd(widths))},
        "note": "holes are 7-13 px across: their axes from second moments carry about ±25 nm; centres ±0.2 px",
        "strip_rows_px": list(VAN_THIEL_STRIP),
        "beam_row_px": VAN_THIEL_BEAM_ROW,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    for name, (option, what) in PDFS.items():
        parser.add_argument(option, dest=name, type=Path, required=True, help=f"the PDF of {what}")
    args = parser.parse_args()
    PATHS.update({name: getattr(args, name) for name in PDFS})
    OUT.mkdir(exist_ok=True)
    WORK.mkdir(exist_ok=True)
    measured: dict = {}
    weaver_fig1(measured)
    weaver_tables()
    van_thiel(measured)
    (OUT / "measured.json").write_text(json.dumps(measured, indent=1, default=float), encoding="utf-8")
    for key, value in measured.items():
        if isinstance(value, dict):
            print(key, {k: v for k, v in value.items() if not isinstance(v, list) or len(v) < 6})


if __name__ == "__main__":
    main()
