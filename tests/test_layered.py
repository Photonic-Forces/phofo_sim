"""geom.layered: the layered Bloch cell of the piezo benchmarks (surface_waves, plate_waves, sarabalis2020).

The IDT cell against the boxes sarabalis2020 drew by hand before it used the builder (the same solids in the same
order, face names, element sizes); the surface- and plate-wave cells by their faces and solids. No meshing.
"""

import numpy as np
import pytest

from phofo_sim.geom import layered
from phofo_sim.geom import primitives as P
from phofo_sim.materials import Silicon, Vacuum, electrode_metal


def summary(structure):
    """What the mesher sees of a structure: solids in order with their volume and maxh, the faces' names in order,
    the extent, the regions, mirrors, lattice and zones."""
    solids = [(solid.name, round(solid.mass, 12), round(solid.maxh, 9)) for solid in structure.geometry.solids]
    faces = [face.name for face in structure.geometry.faces]
    vertices = np.array([[v.p.x, v.p.y, v.p.z] for v in structure.geometry.vertices])
    lattice = {name: np.asarray(vector).tolist() for name, vector in structure.lattice.items()}
    extent = np.round([vertices.min(axis=0), vertices.max(axis=0)], 12).tolist()
    return solids, faces, extent, sorted(structure.materials), list(structure.mirrors), lattice, structure.zones


def test_sarabalis_cell_is_the_hand_drawn_one():
    """sarabalis2020.unit_cell as it was drawn by hand (to 16 December 2026), box by box."""
    from netgen.occ import Glue

    from phofo_sim.benchmarks import sarabalis2020 as sarabalis
    from phofo_sim.model import Structure

    ours = sarabalis.unit_cell(-30.0)
    period, slab, width, height, cell = (sarabalis.PERIOD, sarabalis.SLAB, sarabalis.FINGER_WIDTH,
                                         sarabalis.FINGER_HEIGHT, 0.2)  # fmt: skip
    half, bottom, top = period / 2, -3.0 * period, slab + period
    ln = P.box((0, 0, 0), (half, cell, slab)).mat("ln")
    finger = P.box(((half - width) / 2, 0, slab), ((half + width) / 2, cell, slab + height)).mat("al")
    for face in finger.faces:
        face.name = "electrode"
    substrate = P.box((0, 0, bottom), (half, cell, 0)).mat("sapphire")
    air = (P.box((0, 0, slab), (half, cell, top)) - finger).mat("vacuum")
    shape = Glue([substrate, ln, finger, air])
    P.name_outside_faces(shape, periodic={"x": half, "y": cell}, outer={"z": (bottom, top)})
    materials = {"ln": Silicon(), "al": electrode_metal("Al"), "sapphire": Silicon(), "vacuum": Vacuum()}
    theirs = Structure(shape, materials, periodic={"x": half, "y": cell}, zones=dict(ours.zones))
    assert summary(ours) == summary(theirs)
    assert ours.zones == {"ln": 0.1, "al": 0.1, "sapphire": 0.8, "vacuum": 1.6} and not ours.features


def test_surface_and_plate_wave_cells():
    """Open and shorted, with a mirror plane y = 0 or periodic in y: the solids, their sizes and the face names."""
    for surface in ("open", "shorted"):
        for mirror in (False, True):
            check_wave_cells(surface, mirror)


def check_wave_cells(surface, mirror):
    from phofo_sim.benchmarks import plate_waves, surface_waves

    crystal, wavelength, is_open = Silicon(), surface_waves.WAVELENGTH, surface == "open"
    side = {"sym_y"} if mirror else {"periodic_y"}
    cell = surface_waves.cell(crystal, surface, mirror, 5.0, 2.0, speed=5000.0)
    a, b = wavelength / 4, wavelength / 10
    expected = [("crystal", a * b * 5.0 * wavelength)] + ([("vacuum", a * b * 2.0 * wavelength)] if is_open else [])
    assert [(s.name, pytest.approx(s.mass)) for s in cell.geometry.solids] == expected
    names = {face.name for face in cell.geometry.faces}
    assert names == {"periodic_x", "outer", *side} | ({None} if is_open else {"electrode_top"})  # None: inner
    assert all(s.maxh == pytest.approx(wavelength / 8) for s in cell.geometry.solids if s.name == "vacuum")
    plate = plate_waves.cell(crystal, surface, mirror, 1.3, 2.0)
    thickness = 1.3 * wavelength / (2 * np.pi)
    expected = [("plate", wavelength / 8 * b * thickness)] + [("vacuum", wavelength / 8 * b * 2.0 * wavelength)] * (
        2 if is_open else 0
    )
    assert [(s.name, pytest.approx(s.mass)) for s in plate.geometry.solids] == expected
    names = {face.name for face in plate.geometry.faces}
    assert names == {"periodic_x", *side} | ({"outer", None} if is_open else {"electrode_top", "electrode_bottom"})


def test_features_and_refusals():
    metal = electrode_metal("Al")
    cell = layered.cell(
        (1.0, 0.1), [("substrate", 2.0, Silicon()), ("film", 0.3, Silicon())], {"mechanics": 1e9},
        fingers=[(0.1, 0.4, 0.05, "electrode_a"), (0.6, 0.9, 0.05, "electrode_b")], finger_material=metal,
        vacuum=(0.0, 1.0),
    )  # fmt: skip
    expected = ["substrate thickness", "film thickness", "finger 0 height", "finger 1 height"]
    assert [f.name for f in cell.features] == expected
    names = {face.name for face in cell.geometry.faces}
    assert names == {"electrode_a", "electrode_b", "outer", "periodic_x", "periodic_y", None}  # None: inner faces
    with pytest.raises(ValueError, match="within"):
        layered.cell((1.0, 0.1), [("s", 1.0, Silicon())], {}, fingers=[(0.8, 1.2, 0.1, "e")], finger_material=metal)
    with pytest.raises(ValueError, match="finger_material"):
        layered.cell((1.0, 0.1), [("s", 1.0, Silicon())], {}, fingers=[(0.2, 0.4, 0.1, "e")])
    with pytest.raises(ValueError, match="low y at 0"):
        layered.cell((1.0, 0.1), [("s", 1.0, Silicon())], {}, origin=(0.0, -0.05, 0.0), mirror_y=True)
