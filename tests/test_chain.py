"""geom.chain: blocks on tethers. The outlines against the polygons the three benchmarks drew by hand before they
used chain (chiappina2023, jiang2019, arrangoiz_arriola2018; the vertex lists are copied here), and their cells
against the solids those hand-built cells made (volume per region, face names, extent, recorded from that code).
No meshing; the meshes were compared once (VALIDATION.md)."""

import numpy as np
import pytest

from phofo_sim.geom import chain
from phofo_sim.materials import Silicon


def summary(structure):
    """Volume per region, the number of faces of each name, and the extent of the vertices."""
    volumes, names = {}, {}
    for solid in structure.geometry.solids:
        volumes[solid.name] = volumes.get(solid.name, 0.0) + solid.mass
    for face in structure.geometry.faces:
        names[face.name] = names.get(face.name, 0) + 1
    vertices = np.array([[v.p.x, v.p.y, v.p.z] for v in structure.geometry.vertices])
    return volumes, names, vertices.min(axis=0), vertices.max(axis=0)


def assert_recorded(structure, volumes, names, low, high):
    """The structure has these volumes per region (to 1e-12), these face names (counts) and this extent."""
    v_ours, n_ours, low_ours, high_ours = summary(structure)
    assert sorted(v_ours) == sorted(volumes)
    for region, volume in volumes.items():
        assert v_ours[region] == pytest.approx(volume, rel=1e-12), region
    assert n_ours == names
    assert np.allclose(low_ours, low, atol=1e-6) and np.allclose(high_ours, high, atol=1e-6)


def hand_drawn(length, block, width, tether, fillets, half=False):
    """The cell outline as chiappina2023.shield_outline and arrangoiz_arriola2018.cell_outline drew it by hand."""
    from phofo_sim.geom import primitives as P

    s, h, b, w = tether / 2, length / 2, block / 2, width / 2
    convex, concave = fillets
    upper = [(-h, s), (-b, s), (-b, w), (b, w), (b, s), (h, s)]
    radii = [0, concave, convex, convex, concave, 0]
    if half:
        return P.polygon([(-h, 0.0), *upper, (h, 0.0)], [0, *radii, 0])
    return P.polygon([*upper, *[(x, -y) for x, y in upper[::-1]]], [*radii, *radii[::-1]])


def hand_drawn_chain(xc, y0, sign, overlap=0.02):
    """chiappina2023.chain_outline as drawn by hand: five shield cells along ±y from the box's edge."""
    from phofo_sim.benchmarks import chiappina2023 as chiappina
    from phofo_sim.geom import primitives as P

    shield, cells = chiappina.SHIELD, chiappina.SHIELD_CELLS
    s, hb = shield["ty"] / 2, shield["by"] / 2
    convex, concave = chiappina.SHIELD_FILLETS
    a, bx = shield["a"], shield["bx"]
    end = y0 + cells * a
    right = [(hb, y0, 0.0), (s, y0, concave)]
    for i in range(cells):
        yb = y0 + (a - bx) / 2 + i * a
        right += [(s, yb, concave), (hb, yb, convex), (hb, yb + bx, convex), (s, yb + bx, concave)]
    right.append((s, end, 0.0))
    left = [(-dx, y, r) for dx, y, r in right[::-1]]
    points = [(-hb, y0 - overlap, 0.0), (hb, y0 - overlap, 0.0), *right, *left]
    vertices = [(xc + dx, y0 + sign * (y - y0)) for dx, y, _ in points]
    radii = [r for *_, r in points]
    if sign < 0:
        vertices, radii = vertices[::-1], radii[::-1]
    return P.polygon(vertices, radii)


# ------------------------------------------------------------------------------------------------- outlines


def chiappina_cell():
    from phofo_sim.benchmarks import chiappina2023 as chiappina

    s = chiappina.SHIELD
    return chain.ChainCell(s["a"], (s["bx"], s["by"]), s["ty"], chiappina.SHIELD_FILLETS)


def arrangoiz_cell(period=1.0, block_width=None):
    from phofo_sim.benchmarks import arrangoiz_arriola2018 as arrangoiz

    width = arrangoiz.BLOCK_WIDTH if block_width is None else block_width
    return chain.ChainCell.from_tether(period, arrangoiz.STRUT, width, arrangoiz.FILLETS)


def test_the_outlines_are_the_hand_drawn_polygons_and_the_shield_cell_the_recorded_solids():
    """The cells and chains of chiappina2023 and arrangoiz_arriola2018 as they drew them by hand; Chiappina's
    shield cell with the recorded volumes, face names and extent."""
    from phofo_sim.benchmarks import arrangoiz_arriola2018 as arrangoiz
    from phofo_sim.benchmarks import chiappina2023 as chiappina

    cell, shield = chiappina_cell(), chiappina.SHIELD
    by_hand = (shield["a"], shield["bx"], shield["by"], shield["ty"], chiappina.SHIELD_FILLETS)
    assert cell.outline().key() == hand_drawn(*by_hand).key() == chiappina.shield_outline(half=False).key()
    assert cell.outline(half=True).key() == hand_drawn(*by_hand, half=True).key() == chiappina.shield_outline().key()
    box = chiappina.box_dimensions()
    for sign in (1, -1):  # the chains that hold the piezo box, up and down from its edge
        xc, y0 = 0.3, sign * box["si_y"]
        ours = cell.outline(
            chiappina.SHIELD_CELLS, start=(xc, y0), direction="+y" if sign > 0 else "-y", ends=("wall", "cut")
        )
        assert ours.key() == hand_drawn_chain(xc, y0, sign).key() == chiappina.chain_outline(xc, y0, sign).key()
    for period, width in ((arrangoiz.PERIOD, arrangoiz.BLOCK_WIDTH), arrangoiz.DEFECT):
        theirs = hand_drawn(period, period - arrangoiz.STRUT[0], width, arrangoiz.STRUT[1], arrangoiz.FILLETS)
        assert arrangoiz_cell(period, width).outline().key() == theirs.key()
        assert arrangoiz.cell_outline(period, period - arrangoiz.STRUT[0], width).key() == theirs.key()

    cell = chiappina.shield_cell()
    assert_recorded(cell, {"si": 0.00840382969296811, "nb": 0.003055938070170221},
                    {"free": 22, "periodic_x": 4, "sym_y": 2}, [-0.2225, 0.0, 0.0], [0.2225, 0.1325, 0.3])  # fmt: skip
    assert [f.name for f in cell.features] == ["nb thickness", "tether width"]


def test_a_row_of_different_cells_steps_where_the_tethers_differ():
    """Steps on both sides between the blocks; `half` keeps y > 0 along ±x and x > 0 along ±y (DIRECTIONS
    mirrors, it does not turn)."""
    narrow = chain.ChainCell(1.0, (0.6, 0.5), 0.1)
    wide = narrow.replace(tether=0.2)
    outline = chain.row_outline([narrow, wide, narrow])
    low_x, low_y, high_x, high_y = outline.bounds()
    assert (low_x, high_x) == pytest.approx((-1.5, 1.5)) and (low_y, high_y) == pytest.approx((-0.25, 0.25))
    assert len(outline.vertices) == 2 * (2 + 3 * 4 + 2 * 2)  # ends, blocks, two steps on each side
    assert outline.mirrored("x").key() == outline.key()

    cell = chain.ChainCell(0.5, (0.3, 0.3), 0.1)
    for direction, axis in (("+x", 1), ("-x", 1), ("+y", 0), ("-y", 0)):
        low = cell.outline(direction=direction, half=True).bounds()[axis]
        assert low == pytest.approx(0.0, abs=1e-12), direction


def test_bad_cells_are_refused():
    with pytest.raises(ValueError, match="shorter than the period"):
        chain.ChainCell(0.4, (0.45, 0.3), 0.07)
    with pytest.raises(ValueError, match="wider than"):
        chain.ChainCell(0.5, (0.3, 0.06), 0.07)
    with pytest.raises(ValueError, match="do not fit"):
        chain.ChainCell(0.5, (0.3, 0.3), 0.07, fillets=(0.06, 0.06))
    with pytest.raises(ValueError, match="half the tether"):
        chain.ChainCell(0.5, (0.4, 0.3), 0.07, fillets=(0.0, 0.06))
    # a wall end puts two root fillets on half a tether: once an outline that ran backwards
    on_a_wall = chain.ChainCell(0.5, (0.4, 0.3), 0.07, fillets=(0.0, 0.04))
    on_a_wall.outline(ends=("cut", "cut"))  # fits between two blocks
    with pytest.raises(ValueError, match="two root fillets"):
        on_a_wall.outline(ends=("wall", "cut"))
    with pytest.raises(ValueError, match="anchor_width"):
        on_a_wall.replace(fillets=(0.0, 0.02)).outline(ends=("cut", "wall"), anchor_width=0.08)


# ------------------------------------------------------------------------------------------------- cells


@pytest.mark.slow
def test_jiang_and_arrangoiz_cells_have_the_recorded_solids():
    """Jiang's shield cell with sloped walls and aluminium, Arrangoiz-Arriola's mirror cell and cavity beam (1 s;
    chain's sloped and layered cells are checked in the default run below)."""
    from phofo_sim.benchmarks import jiang2019 as jiang

    cell = jiang.shield_cell()
    assert_recorded(cell, {"ln": 0.14936605312471174, "al": 0.040749999999999995, "vacuum": 2.8764890436474992},
                    {None: 22, "electrode_al": 24, "outer": 4, "periodic_x": 6}, [-0.5, -0.958314093, -0.75],
                    [0.5, 0.958314093, 0.85])  # fmt: skip
    (width,) = [f for f in cell.features if f.name == "tether width"]
    s, widening = jiang.SHIELD, jiang.THICKNESS * np.tan(np.radians(jiang.EDGE_WALL))
    (start, end) = np.asarray(width.segments[0])  # across the connector at mid-height: half the widening a side
    assert abs(start[1] - end[1]) == pytest.approx(s["connector"] + widening, rel=1e-9)

    from phofo_sim.benchmarks import arrangoiz_arriola2018 as arrangoiz

    assert_recorded(arrangoiz.unit_cell(), {"ln": 0.06255021589036215, "vacuum": 1.2973697841096377},
                    {None: 38, "outer": 3, "periodic_x": 4, "sym_z": 3}, [-0.5, -0.955, 0.0],
                    [0.5, 0.955, 0.712])  # fmt: skip
    assert_recorded(arrangoiz.cavity(cells=2), {"ln": 0.3303574794518105, "vacuum": 16.019850520548186},
                    {None: 158, "electrode_left": 4, "electrode_right": 4, "outer": 7, "sym_z": 3},
                    [-2.8, -2.1, 0.0], [2.8, 2.1, 0.712])  # fmt: skip
    t, ln = arrangoiz.THICKNESS, {"ln": arrangoiz.material()}
    mirror, defect = arrangoiz_cell(), arrangoiz_cell(*arrangoiz.DEFECT)
    beam = chain.row([mirror] * 2 + [defect] + [mirror] * 2, None, [("ln", -t / 2, t / 2)], ln, {}, mirrors=("z",))
    assert beam.geometry.mass == pytest.approx(0.3303574794518105, rel=1e-12)


# ------------------------------------------------------------------------------------------------- rows


def test_a_row_is_clamped_at_its_ends_and_may_be_halved_and_a_sloped_cell_stays_periodic():
    """A row clamped at its ends, its octant an eighth of it; a cell with a sloped layer and a metal layer on top
    stays periodic and halves on its mirror planes, its tether's width at mid-height."""
    cell = chain.ChainCell(0.5, (0.3, 0.3), 0.08, fillets=(0.03, 0.03))
    layers, materials = [("si", -0.11, 0.11)], {"si": Silicon()}
    whole = chain.row(cell, 3, layers, materials, {"mechanics": 5e9})
    names = {face.name for face in whole.geometry.faces}
    assert names == {"outer", "free"} and not whole.lattice
    ends = [face for face in whole.geometry.faces if face.name == "outer"]
    assert sorted(round(face.center.x, 9) for face in ends) == [-0.75, 0.75]
    octant = chain.row(cell, 3, layers, materials, {"mechanics": 5e9}, mirrors=("x", "y", "z"))
    assert octant.geometry.mass == pytest.approx(whole.geometry.mass / 8, rel=1e-12)
    assert {f"sym_{a}" for a in "xyz"} <= {face.name for face in octant.geometry.faces}
    with pytest.raises(ValueError, match="mirror image"):
        chain.row([cell, cell.replace(tether=0.1)], None, layers, materials, {}, mirrors=("x",))
    with pytest.raises(ValueError, match="periodic"):
        chain.unit_cell(cell, layers, materials, {}, mirrors=("x",))
    with pytest.raises(ValueError, match="no material"):
        chain.unit_cell(cell, [("ln", 0, 0.1)], materials, {})

    cell = chain.ChainCell(0.5, (0.3, 0.3), 0.08, fillets=(0.03, 0.03))
    layers = [("si", -0.11, 0.11, 85.0), ("metal", 0.11, 0.15)]
    materials = {"si": Silicon(), "metal": Silicon()}
    whole = chain.unit_cell(cell, layers, materials, {"mechanics": 5e9}, vacuum=0.3)
    quarter = chain.unit_cell(cell, layers, materials, {"mechanics": 5e9}, vacuum=0.3, mirrors=("y",))
    for structure, factor in ((whole, 1), (quarter, 2)):
        volumes = summary(structure)[0]
        assert volumes["si"] * factor == pytest.approx(summary(whole)[0]["si"], rel=1e-7)
        vertices = np.array([[v.p.x, v.p.y, v.p.z] for v in structure.geometry.vertices])
        assert vertices[:, 0].min() == pytest.approx(-0.25) and vertices[:, 0].max() == pytest.approx(0.25)
        assert "periodic_x" in {face.name for face in structure.geometry.faces}
    # the tether's mid-height width: 80 nm at the bottom less the inset over half the layer
    (width,) = [f for f in whole.features if f.name == "tether width"]
    inset = 0.22 / np.tan(np.radians(85.0))
    (start, end), *_ = width.segments
    assert end[1] - start[1] == pytest.approx(0.08 - inset)
