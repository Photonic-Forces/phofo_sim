"""ps.check_structure: the builder contract tests on any Structure. It passes a hand-made one and lists every
problem of a broken one. tests/geometry runs it on every builder."""

import pytest
from small_models import strip

import phofo_sim as ps
from phofo_sim import features


def test_a_hand_made_structure_passes_and_a_broken_one_lists_every_problem():
    """A feature in the wrong region and no nominal mechanics frequency: both listed. No features at all, or a face
    without a canonical name: refused."""
    assert isinstance(ps.check_structure(strip()), ps.Model)
    wrong_region = features.across("width", [((0.5, 0, 0.05), (0.5, 0.2, 0.05))], group="width", region="air")
    structure = strip([wrong_region])
    structure.nominal = {"optics": 194e12}
    with pytest.raises(ps.StructureError) as error:
        ps.check_structure(structure)
    problems = error.value.problems
    assert len(problems) == 2, problems
    assert "'width' is not found in the mesh" in problems[0] and "region 'air'" in problems[0]
    assert "No nominal mechanics frequency" in problems[1]
    with pytest.raises(ps.StructureError, match="No features are declared"):
        ps.check_structure(strip([]))
    with pytest.raises(ps.StructureError, match="no canonical name"):
        ps.check_structure(strip(name_outer=False))
