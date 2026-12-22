"""phofo_sim/sweep: a sweep builds, meshes and measures a structure on a grid of parameters; a point that fails is
kept with its error; the study saves, reloads and plots. The band characteristics a design sweep reads off are
tested in tests/test_results.py."""

import numpy as np
import pytest

import phofo_sim as ps
from phofo_sim.geom import nanobeam

CHAN = nanobeam.published("Chan2012")


def build(semi_y, period):
    holes = nanobeam.HoleList(
        x=(0.0,), semi_x=(0.1,), semi_y=(semi_y,), period=(period,), width=CHAN.width, thickness=CHAN.thickness
    )
    return nanobeam.unit_cell(holes, 0)


def measure(model):
    return {"elements": model.mesh.ne, "fill": float(np.pi * 0.1 * model.structure.recipe["design"]["semi_y"][0])}


def test_a_sweep_keeps_every_point_and_the_failures(tmp_path):
    study = ps.sweep(build, {"semi_y": [0.15, 0.30], "period": [0.40, 0.45]}, measure, preset="smoke", quiet=True)
    assert len(study.points) == 4
    failed = study.failed()  # a hole 0.6 µm across does not fit the 0.53 µm beam
    assert len(failed) == 2 and all("does not fit" in p.error for p in failed)
    assert all(p.parameters["semi_y"] == 0.30 for p in failed)
    assert study.values("fill").shape == (2, 2) and np.all(np.isnan(study.values("fill")[1]))
    assert np.allclose(study.values("fill")[0], np.pi * 0.1 * 0.15)
    assert "does not fit" in study.table() and "mesh smoke" in study.table()
    again = ps.load_sweep(study.save(tmp_path / "sweep"))
    assert again.quantities == study.quantities
    assert np.allclose(again.values("elements"), study.values("elements"), equal_nan=True)
    assert (tmp_path / "sweep" / "sweep.csv").read_text().startswith("semi_y,period,elements,fill")
    pytest.importorskip("matplotlib")
    import matplotlib

    matplotlib.use("Agg")
    ax = study.plot("period", "elements", by="semi_y")
    assert len(ax.lines) == 2
