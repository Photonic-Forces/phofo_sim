"""Write YF4_single_device.gds: the zipper YF4 drawn in the plane from its design file, as a GDS layout.

YF4 is the zipper of Jansen, Kersul & Verhagen, ACS Photonics (2026), doi 10.1021/acsphotonics.5c03092: device 3
(numbered from 0; the paper's names number from 1) of the design file (JSON) of the published devices,
``YF_gapsweep_sepsweep_plus1tethdisp.json`` in this folder. Notebook 7 reads the layout written here with
``slab.from_gds``.

This is **not** the layout that went to the e-beam. That one is written by the group's layout code, with the
waveguide, the supports and the numbering around the device. This script draws only what
``nanobeam.tethered_zipper`` builds from the same file, in the same places: the two beams with their elliptical
holes, the mini-tethers between each beam and its notch block, the notch blocks across the gap, and the tethers
along the middle of the gap, at both ends. The tethers end where the model clamps them.

The drawing is made from phofo_sim's own shapes (``geom.primitives``: rectangles for the silicon, ellipses for the
holes) as a ``slab.SlabDesign``, centred on the middle of the cavity. As in a layout:

* each hole is a polygon, with a corner at least every 8 nm and one at each end of its axes;
* each piece of silicon is one polygon with a cut to each of its holes (``gdstk.boolean``);
* the coordinates are in metres (unit 1 m) on a 0.1 nm grid (precision 1e-10 m), on layer 0, datatype 0;
* the cell's origin is the far end of the left tether, on the middle of the gap, so the middle of the cavity lies
  at (x, y) = (half the device's length, 0).

Run it from anywhere, with phofo_sim and gdstk installed::

    python write_yf4_gds.py

It writes ``YF4_single_device.gds`` next to itself and checks that ``slab.from_gds`` reads back the holes, the
beams and the gap of the design file to 0.1 nm.
"""

from __future__ import annotations

from pathlib import Path

import gdstk
import numpy as np

from phofo_sim.geom import nanobeam, slab
from phofo_sim.geom import primitives as P

HERE = Path(__file__).resolve().parent
FAB_JSON = HERE / "YF_gapsweep_sepsweep_plus1tethdisp.json"
DEVICE = 3  # YF4: gap 200 nm
GDS = HERE / "YF4_single_device.gds"
SPACING = 0.008  # µm: the largest distance between neighbouring corners of a hole
GRID = 1e-4  # µm: the layout's grid, 0.1 nm


def drawing() -> tuple[slab.SlabDesign, float]:
    """YF4 in the plane, centred on the middle of the cavity, as ``nanobeam.tethered_zipper`` builds it.

    Returns
    -------
    design : slab.SlabDesign
        The whole device: the beams with their holes, the mini-tethers, the notch blocks and the tethers.
    tether_end : float
        The distance (µm) from the middle of the cavity to the far end of each tether.
    """
    beam, gap = nanobeam.zipper_from_fab_json(FAB_JSON, structure=DEVICE)
    parts = nanobeam.zipper_parts_from_fab_json(FAB_JSON, structure=DEVICE)
    holes = beam.holes()
    x, sx, sy, period = (np.asarray(v, float) for v in (holes.x, holes.semi_x, holes.semi_y, holes.period))
    w = holes.width
    # the places of tethered_zipper (geom/nanobeam.py)
    beam_end = float(x.max() + period[np.argmax(x)] / 2)  # the design file's beam_length_right
    notch_start = beam_end + parts["miniteth_length"]
    notch_end = notch_start + parts["notch_length"]
    tether_end = notch_end + parts["tether_length"]
    y_low, y_high = gap / 2, gap / 2 + w
    y_beam = (y_low + y_high) / 2
    bridge_y = y_beam + parts["miniteth_disp"] * (w - parts["miniteth_width"]) / 2  # +1: the outer edge

    def box(x0: float, x1: float, y0: float, y1: float) -> P.Polygon:
        return P.rectangle(x1 - x0, y1 - y0, centre=((x0 + x1) / 2, (y0 + y1) / 2))

    outline, drilled = [], []
    for side in (1, -1):  # the upper beam, then its mirror image
        outline.append(box(-beam_end, beam_end, *sorted((side * y_low, side * y_high))))
        drilled += [P.ellipse(xc, side * y_beam, a, b) for xc, a, b in zip(x, sx, sy)]
        for end in (1, -1):  # the mini-tethers at both ends
            half = parts["miniteth_width"] / 2
            outline.append(
                box(*sorted((end * beam_end, end * notch_start)), side * bridge_y - half, side * bridge_y + half)
            )
    for end in (1, -1):  # the notch blocks across the gap and the tethers along it
        outline.append(box(*sorted((end * notch_start, end * notch_end)), -y_high, y_high))
        half = parts["tether_width"] / 2
        outline.append(box(*sorted((end * notch_end, end * tether_end)), -half, half))
    design = slab.SlabDesign(
        outline,
        drilled,
        thickness=beam.thickness,
        name="YF4",
        source=f"{FAB_JSON.name}, device {DEVICE}, drawn by {Path(__file__).name}",
    )
    return design, tether_end


def write(path: Path = GDS) -> Path:
    """Write the layout of `drawing` to `path`.

    Parameters
    ----------
    path : Path, default GDS
        The file to write.

    Returns
    -------
    Path
        The file written.
    """
    design, tether_end = drawing()
    silicon = [np.asarray(piece.vertices, float) for piece in design.pieces]
    holes = [hole.points(spacing=SPACING)[:-1, :2] for hole in design.holes]
    # one polygon per piece of silicon, with a cut to each hole, rounded to the grid (in µm)
    polygons = gdstk.boolean(silicon, holes, "not", precision=GRID, layer=0, datatype=0)
    cell = gdstk.Cell("YF4")
    for polygon in polygons:
        polygon.translate(tether_end, 0.0)  # the cell's origin: the far end of the left tether
        polygon.scale(1e-6)  # µm to m
        cell.add(polygon)
    library = gdstk.Library("YF4", unit=1.0, precision=GRID * 1e-6)
    library.add(cell)
    library.write_gds(str(path), max_points=8190)  # 8190: the most a GDS polygon may have
    return path


def check(path: Path = GDS) -> None:
    """Read the layout back with ``slab.from_gds`` and compare it with the design file, to 0.1 nm.

    Parameters
    ----------
    path : Path, default GDS
        The layout written by `write`.

    Raises
    ------
    AssertionError
        If a hole, the beams' width or the gap differs from the design file by more than 0.1 nm.
    """
    design, tether_end = drawing()
    beam, gap = nanobeam.zipper_from_fab_json(FAB_JSON, structure=DEVICE)
    read = slab.from_gds(path, centre=(tether_end, 0.0))  # the whole device, the middle of the cavity at the origin
    assert len(read.pieces) == 1, "the device is one piece of silicon"
    # the holes of the beams, and one more: the slot, the air between the beams and the notch blocks
    ellipses = [hole for hole in read.holes if hole.kind == "ellipse"]
    assert len(ellipses) == len(design.holes) and len(read.holes) == len(design.holes) + 1
    worst = 0.0
    for drawn in design.holes:
        nearest = min(ellipses, key=lambda hole: np.hypot(hole.x - drawn.x, hole.y - drawn.y))
        errors = [abs(getattr(nearest, name) - getattr(drawn, name)) for name in ("x", "y", "semi_x", "semi_y")]
        worst = max(worst, *errors)
    assert worst <= GRID, f"a hole is read back {worst * 1e3:.3f} nm off"
    beam_end = design.pieces[0].bounds()[2]
    window = (tether_end - beam_end, -1.0, tether_end + beam_end, 1.0)  # the beams alone, in the layout's coordinates
    beams = slab.from_gds(path, window=window, centre=(tether_end, 0.0)).pieces
    read_gap = beams[0].region().distance(beams[1].region())
    widths = [piece.bounds()[3] - piece.bounds()[1] for piece in beams]
    assert len(beams) == 2 and abs(read_gap - gap) <= GRID and all(abs(v - beam.width) <= GRID for v in widths)
    print(f"{path.name}: one piece of silicon, {len(ellipses)} elliptical holes within {worst * 1e3:.3f} nm, a slot")
    print(f"gap {read_gap * 1e3:.2f} nm, beams {widths[0] * 1e3:.2f} nm wide, device {2 * tether_end:.3f} µm long")


if __name__ == "__main__":
    check(write())
