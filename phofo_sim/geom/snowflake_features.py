"""The features of the snowflake models that the mesh must resolve (phofo_sim.model.features).

What geom.snowflake declares for a crystal cell, a period of a C-hole line, and a C-hole cavity.

Functions
---------
_cell_features
    A crystal cell: slab thickness, the webs between arm tips, the arms, the hole outline.
_line_cell_features
    A period of a C-hole line: the C-hole, the webs beside it, the snowflakes next to the strip.
_cavity_features
    A cavity: every C-hole and web of the line, the nearest snowflakes over the defect, the PML.
_chole_features, _snowflake_web, _arm_end
    One C-hole, one web between snowflakes: what the others are made of.

Notes
-----
Each feature is a probe line across something thin (a web, an arm, a gap, the PML) or the points along a hole's
outline; the mesher makes the elements there small enough. Lengths in µm.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from ..model import features as ft
from . import primitives as P
from .primitives import PERIMETER_INSET
from .snowflake_designs import chole_outline, snowflake_outline, snowflake_points

if TYPE_CHECKING:
    from numpy.typing import ArrayLike

    from .snowflake_designs import CHole, CHoleCavity, SnowflakeCrystal


def _cell_features(crystal: SnowflakeCrystal, z_probe: float) -> list[ft.Feature]:
    """The critical dimensions of the cell: slab thickness, the webs between arm tips, the arm width (air), and the
    hole outline."""
    r, w, t = crystal.radius, crystal.width, crystal.thickness
    a1, a2 = (np.array(v) for v in crystal.lattice_vectors())
    island = (a1 + a2) / 3  # the centre of a triangular island, between three holes
    features = [ft.thickness("slab thickness", island[0], island[1], t, "si")]
    # Each web is cut in the middle by a side of the cell (or, along a2 - a1, by its corner), so the segment from
    # an arm tip to the side is half of it: mirrored=True doubles its count, as for a web cut by a mirror plane.
    # The other half lies on the far side of the cell, beside the opposite arm. Both halves are segments: netgen
    # meshes one face of a periodic pair and copies it to the other, so both sides need the refinement.
    for label, middle in (("a1", a1 / 2), ("a2", a2 / 2), ("a2 - a1", (a2 - a1) / 2)):
        tip = r * middle / np.linalg.norm(middle)
        segments = [((*side * tip[:2], z_probe), (*side * middle[:2], z_probe)) for side in (1, -1)]
        features.append(
            ft.across(f"web between arm tips, along {label}", segments, group="web", region="si", mirrored=True)
        )
    for k in range(6):  # each arm, at 60% of its length: the elements across the air of the arm
        angle = np.radians(60 * k)
        along, across = np.array([np.cos(angle), np.sin(angle), 0.0]), np.array([-np.sin(angle), np.cos(angle), 0.0])
        middle = 0.6 * r * along + np.array([0.0, 0.0, z_probe])
        features.append(
            ft.across(
                f"arm width, arm at {60 * k}°",
                [(middle - w / 2 * across, middle + w / 2 * across)],
                group="width",
                region="air",
            )
        )
    points = snowflake_outline(crystal).points(z_probe, inset=PERIMETER_INSET)
    features.append(ft.perimeter("snowflake outline", points, region="si"))
    return features


def _arm_end(design: CHoleCavity, chole: CHole) -> float:
    """y of the end of a C-hole's +x arm (on the +y side): the strip edge, or off it for arms of unequal length."""
    return design.gap / 2 + (chole.back - chole.arm_length_right)


def _chole_features(
    design: CHoleCavity,
    x: float,
    chole: CHole,
    label: str,
    z_probe: float,
    halved: bool = False,
    below: bool = False,
    partner: CHole | None = None,
) -> list[ft.Feature]:
    """The critical dimensions of one C-hole at x, probed on its +x arm: the strip beside it (under the arm,
    from the mirror plane y = 0, or with `partner`, the C-hole below the line in a model of both sides, from the
    end of that one's arm), the width of the arm (air), the air between the pad and the back of the C, and its
    outline. halved: the C-hole is cut in half by the mirror plane x = 0. below: the C-hole is on the -y side;
    its strip is counted with its partner above."""
    y0, sign = design.gap / 2, -1.0 if below else 1.0
    arm_x = x + chole.pad_width / 2 + chole.arm_width_right / 2
    end = _arm_end(design, chole)
    middle = end + chole.arm_length_right / 2  # half way along the +x arm
    x_pad = x + (1e-3 * chole.pad_width if halved else 0.0)  # off the mirror plane
    points = chole_outline(design, chole, x, below).points(z_probe, inset=PERIMETER_INSET)
    if halved:
        points = points[points[:, 0] > x]
    features = []
    if not below:
        start = 0.0 if partner is None else -_arm_end(design, partner)
        features.append(
            ft.across(
                f"strip beside {label}",
                [((arm_x, start, z_probe), (arm_x, end, z_probe))],
                group="width",
                region="si",
                mirrored=partner is None,
            )
        )
    arm = (x + chole.pad_width / 2, x + chole.reach[1])
    return features + [
        ft.across(
            f"arm width, {label}",
            [((arm[0], sign * middle, z_probe), (arm[1], sign * middle, z_probe))],
            group="width",
            region="air",
        ),
        ft.across(
            f"pad to back, {label}",
            [((x_pad, sign * (y0 + chole.pad_length), z_probe), (x_pad, sign * (y0 + chole.back), z_probe))],
            group="gap",
            region="air",
        ),
        ft.perimeter(f"{label} outline", points, region="si", fraction=0.5 if halved else 1.0),
    ]


def _snowflake_web(
    crystal: SnowflakeCrystal, start: ArrayLike, end: ArrayLike, name: str, z_probe: float
) -> ft.Feature:
    """The web between the arm tips of two neighbouring snowflakes centred at start and end (x, y)."""
    start, end = np.asarray(start, float), np.asarray(end, float)
    along = (end - start) / np.linalg.norm(end - start)
    r = crystal.radius
    return ft.across(name, [((*(start + r * along), z_probe), (*(end - r * along), z_probe))], group="web", region="si")


def _line_cell_features(design: CHoleCavity, chole: CHole) -> list[ft.Feature]:
    """The critical dimensions of one period of a C-hole line: slab thickness, the web between C-holes (cut in
    the middle by the periodic faces), the C-hole's dimensions, the webs between the snowflake arm tips next to
    the strip, the outline of the snowflake above the C-hole."""
    period, t, y0 = design.period, design.thickness, design.gap / 2
    z_probe = t / 4
    web_y = y0 + chole.back / 2
    features = [
        ft.thickness("slab thickness", 0.0, y0 / 2, t, "si"),
        # cut in the middle by the periodic faces, so each segment is half of it (as the crystal cell's webs)
        ft.across(
            "web between C-holes",
            [
                ((chole.reach[1], web_y, z_probe), (period / 2, web_y, z_probe)),
                ((-period / 2, web_y, z_probe), (-chole.reach[0], web_y, z_probe)),
            ],
            group="web",
            region="si",
            mirrored=True,
        ),
        *_chole_features(design, 0.0, chole, "the C-hole", z_probe),
    ]
    crystal = design.crystal
    y_row0, y_row1 = design.strip / 2 + design.row_pitch / 2, design.strip / 2 + 1.5 * design.row_pitch
    a = crystal.lattice
    features += [
        _snowflake_web(crystal, (-a / 2, y_row0), (a / 2, y_row0), "web, nearest row", z_probe),
        _snowflake_web(crystal, (-a / 2, y_row0), (0.0, y_row1), "web, nearest row to the next, at 60°", z_probe),
        _snowflake_web(crystal, (a / 2, y_row0), (0.0, y_row1), "web, nearest row to the next, at 120°", z_probe),
        ft.perimeter("snowflake outline, second row", snowflake_points(crystal, (0.0, y_row1), z=z_probe), region="si"),
    ]
    return features


def _cavity_features(
    design: CHoleCavity,
    x_low: float,
    air_x: tuple[float, float],
    z_air: float,
    outer: tuple[float, float, float],
    low: tuple[float, float, float],
    mirror_y: bool = True,
) -> list[ft.Feature]:
    """The critical dimensions of a C-hole cavity: slab thickness; the web between each pair of neighbouring
    C-holes in the model (from the mirror plane x = 0 to the first in an octant centred between two); each
    C-hole's dimensions (_chole_features); the webs between the arm tips of the nearest snowflake row over the
    defect, and those snowflakes' outlines; the PML thickness at each end, in y, z and in the slab at the side.
    Without mirror_y, the C-holes, webs and snowflakes below the line too, and the PML at -y. x_low: where the
    model starts (0 in an octant); air_x: where the air ends at -x and +x; low, outer: the model's corners."""
    t, y0, side = design.thickness, design.gap / 2, design.side
    z_probe = t / 4
    mirrored = x_low == 0.0
    sides = [(1.0, "", False)] + ([] if mirror_y else [(-1.0, ", below", True)])
    lines = {
        below: [(n, x, c) for n, x, c in design.line(below) if x > -1e-12 or not mirrored] for _, _, below in sides
    }
    line = lines[False]
    n0, x0, c0 = min(line, key=lambda item: abs(item[1]))
    beside_x = x0 + c0.pad_width / 2 + c0.arm_width_right / 2  # under an arm: the strip at its narrowest
    features = [ft.thickness("slab thickness", beside_x, y0 / 2, t, "si")]
    for sign, where, below in sides:
        line = lines[below]
        if mirrored and line[0][1] > 1e-12:  # centred between two C-holes: the web on the mirror plane
            _, x1, c1 = line[0]
            y = sign * (y0 + c1.back / 2)
            features.append(
                ft.across(
                    f"web, C-holes {-line[0][0]} to {line[0][0]}{where}",
                    [((0.0, y, z_probe), (x1 - c1.reach[0], y, z_probe))],
                    group="web",
                    region="si",
                    mirrored=True,
                )
            )
        for (n, x, c), (m, x2, c2) in zip(line[:-1], line[1:]):
            y = sign * (y0 + min(c.back, c2.back) / 2)
            start, end = x + c.reach[1], x2 - c2.reach[0]
            features.append(
                ft.across(
                    f"web, C-holes {n} to {m}{where}",
                    [((start, y, z_probe), (end, y, z_probe))],
                    group="web",
                    region="si",
                )
            )
        partners = dict((n, c) for n, _, c in lines[True]) if not mirror_y and not below else {}
        for n, x, c in line:
            features += _chole_features(
                design,
                x,
                c,
                f"C-hole {n}{where}",
                z_probe,
                halved=mirrored and abs(x) < 1e-12,
                below=below,
                partner=partners.get(n),
            )

    crystal = design.crystal
    region = design.defect_region()
    y_row0 = design.strip / 2 + design.row_pitch / 2
    ends = design.extent()
    reach = crystal.radius + crystal.width  # more than any part of the outline reaches
    nearest = sorted(  # over the defect, and whole on the slab (not cut by its free ends)
        xs
        for xs, _, row in design.snowflakes(max(region[0], x_low), region[1])
        if row == 0 and max(region[0], x_low) - 1e-9 < xs <= region[1] and ends[0] + reach < xs < ends[1] - reach
    )
    for sign, where, below in sides:
        y = sign * y_row0
        for left, right in zip(nearest[:-1], nearest[1:]):
            features.append(
                _snowflake_web(crystal, (left, y), (right, y), f"web, nearest row{where}, x = {left:.3f}", z_probe)
            )
        for xs in nearest:
            points = snowflake_points(crystal, (xs, y), design.stretch, z=z_probe, below=below)
            halved = mirrored and abs(xs) < 1e-9  # cut by the mirror plane x = 0
            if halved:
                points = points[points[:, 0] > 0]
            features.append(
                ft.perimeter(
                    f"snowflake outline, nearest row{where}, x = {xs:.3f}",
                    points,
                    region="si",
                    fraction=0.5 if halved else 1.0,
                )
            )

    # The PML: its lines through the air pass over the crystal, half way to the side at +y; the slab runs on into
    # the PML at its side (both sides without mirror_y), probed half way along the slab.
    cut = [axis for axis, there in (("x", mirrored), ("y", mirror_y)) if there]  # the mirror planes of the model
    slab_x = (x_low + design.extent()[1]) / 2
    walls = {(1, sign): [(slab_x, sign * side)] for sign in (1, -1)}
    air_low, air_high = (air_x[0], 0.0 if mirror_y else -side), (air_x[1], side)
    middle = ((air_x[0] + air_x[1]) / 2, side / 2)
    names = {"PML along y, +y": "PML along y", "PML in the slab, +y": "PML in the slab"}
    names["PML in the slab, y"] = "PML in the slab"
    features += P.box_pml_features(
        "si_pml", walls, air_low, air_high, low, outer, z_air, outer[2], t, cut, middle, names
    )
    return features
