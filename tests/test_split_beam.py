"""phofo_sim/geom/split_beam.py: Primo 2020's split beam, as their finite-element model has it; no meshing here.

The holes against their model (Fig. 3's model file in Zenodo 3981647, and the mesh saved with it:
13 holes per half, hole 0 at a_min = 400.68 nm with semi-axes 36 and 132.5 nm, beside the 72 nm slot; their Move that
would put hole 0 on the slot is switched off), the regions and held regions of the structure, the halves' offset
along z, and the structure a saved recipe makes again.
"""

import dataclasses

import numpy as np
import pytest

from phofo_sim.benchmarks import primo2020
from phofo_sim.geom import registry
from phofo_sim.geom import split_beam as sb


def test_the_holes_taper_as_in_primo_s_model():
    """And a split beam needs two holes and a known design."""
    d = sb.design("Primo2020")
    assert d.period_min == pytest.approx(0.40067527473695394, rel=1e-12)  # their x of hole 0
    assert d.tapered(0, d.hole_x, d.hole_x_min) == pytest.approx(0.036) and d.gap == pytest.approx(2 * 0.036)
    assert d.tapered(0, d.hole_y, d.hole_y_min) == pytest.approx(0.1325)
    x, rx, ry = d.hole_table()
    assert len(x) == 13 and x[0] == pytest.approx(d.period_min, rel=1e-12) and rx[0] == pytest.approx(0.036)
    assert x[1] - x[0] == pytest.approx(0.355 * sb.PRIMO_SCALE - (0.003 * sb.PRIMO_SCALE) * 2 ** (-1 / 16), rel=1e-12)
    # centres and half-widths along y = 5 nm in their saved mesh (a polygon inside each ellipse: 0.2 to 0.8 nm less)
    assert x[[0, 6, 12]] == pytest.approx([0.4008, 2.8130, 5.2368], abs=3e-4)
    assert rx[[0, 6, 12]] == pytest.approx([0.0358, 0.0980, 0.1142], abs=1e-3)
    assert np.all(np.diff(rx) > 0) and np.all(np.diff(ry) > 0) and rx[-1] < d.hole_x and ry[-1] < d.hole_y
    assert d.length == pytest.approx(5.6410175, rel=1e-6)  # their L_beam (its geomScale: 5.641017531e-6 m)
    with pytest.raises(ValueError, match="at least 2 holes"):
        dataclasses.replace(d, holes=1)
    with pytest.raises(KeyError, match="Primo2020"):
        sb.design("Wu2014")


def test_the_moving_half_is_up_and_the_held_half_down_and_a_recipe_makes_the_beam_again():
    """Every argument off its default, so that one the recipe forgot shows; Primo's silicon; three holes a half, to
    build fast."""
    design = dataclasses.replace(sb.design("Primo2020"), holes=3)
    offset, nominal = 0.0125, {"optics": 180e12}
    structure = sb.cavity(
        design, offset, air=0.8, air_x=0.5, pml=0.6, pml_strength=1.5j, anchor=0.2, pml_size=0.2,
        material=primo2020.silicon(), nominal=nominal,
    )  # fmt: skip
    assert structure.materials["si"].name == "Si (Primo 2020)" and structure.materials["si"].permittivity == 11.7
    assert set(structure.materials) == {"si", "si_held", "anchor", "air", "pml"}
    assert structure.held == ("si_held", "anchor") and structure.solid_regions() == ["si"]
    assert tuple(structure.mirrors) == ("y",)
    t = design.thickness
    for name, centre, side in (("si", offset / 2, 1), ("si_held", -offset / 2, -1)):
        (solid,) = [s for s in structure.geometry.solids if s.name == name]
        box = solid.bounding_box
        assert box[0].z == pytest.approx(centre - t / 2, abs=2e-5) and box[1].z == pytest.approx(
            centre + t / 2, abs=2e-5
        )
        assert side * (box[0].x + box[1].x) > 0
    assert structure.nominal == {"optics": 180e12, "mechanics": sb.NOMINAL["mechanics"]}  # a part of it is enough
    again = registry.structure_from(structure.recipe)
    assert again.recipe == structure.recipe and again.held == structure.held and again.nominal == structure.nominal
    assert again.zones == structure.zones and again.pml == structure.pml and again.name == structure.name
    assert "12.5 nm" in structure.name  # not rounded to 12
