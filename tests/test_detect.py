"""phofo_sim/experimental/detect.py: thin features found from the CAD faces, added to a structure's features by hand
(detect.add_features) and then refined and measured as every feature is."""

import numpy as np
from small_models import HALF_THICKNESS, strip

from phofo_sim.experimental import detect
from phofo_sim.mesh import preset


def test_a_strip_without_declarations_is_found_thin_and_refined():
    """The strip's half-thickness (110 nm against sym_z) and half-width (250 nm against sym_y) are found, the
    thickness as a half feature; the thickness that the strip declares (whole region) is not new. Added to a strip
    without declarations, the mesh refines them to their targets."""
    structure = strip([])
    found = detect.detected_features(structure, preset("smoke"))
    lengths = sorted(round(f.length, 4) for f in found if f.region == "si")
    assert np.isclose(lengths[0], 2 * HALF_THICKNESS), lengths
    new = detect.new_features(strip().features, found)
    thickness = [f for f in found if f.region == "si" and abs(f.length / (2 * HALF_THICKNESS) - 1) < 0.05]
    assert thickness and not any(f in new for f in thickness)
    added = detect.add_features(structure, "smoke")
    assert added and [f.group for f in structure.features] == ["auto"] * len(added)
    assert detect.add_features(structure, "smoke") == []  # what is added counts as declared
    model = structure.mesh("smoke", quiet=True)
    auto = [m for m in model.report.features if m.feature.group == "auto"]
    assert len(auto) == len(added) and all(m.found and not m.low for m in auto), [
        (m.feature.name, m.elements) for m in auto
    ]
    assert "auto" in model.report.table()
