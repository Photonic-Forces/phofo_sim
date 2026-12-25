"""The piezo-optomechanical device benchmarks at smoke level, only with `pytest -m slow` (one geometry each), and
the helpers they share (fast).

Each test runs one benchmark and asserts every comparison but the ones known to fail (VALIDATION.md, "Piezoelectric
devices", says why each fails); a known failure that starts to pass is not an error. A comparison that passes by
construction (``Comparison.by_construction``) is asserted like the others but not counted in `PASSING`, which
counts over ``BenchmarkReport.checked``. Times on the office desktop, 4 threads, 15 December 2026: 3 to 150 s each,
22 minutes in all.
"""

import importlib

import pytest

RUNS = {
    # id: (module, function, keyword arguments, the quantities known to fail)
    "arrangoiz-cell": ("arrangoiz_arriola2018", "run_unit_cell", {}, ()),
    "arrangoiz-cavity": ("arrangoiz_arriola2018", "run_cavity", {}, ()),
    "stockill-capacitance": ("stockill2022", "run_capacitance", {}, ()),
    "stockill-coupling": ("stockill2022", "run_coupling", {}, ("k² from f_oc and f_sc", "k² = C_m / (C0 + C_m)")),
    "weaver-block": ("weaver2024", "run_block", {}, ()),  # Z at -30°, the sense WALL_METAL is fitted at
    "bochmann-extensional": ("bochmann2013", "run_extensional", {}, ()),
    "bochmann-tuning": ("bochmann2013", "run_tuning", {"electrode_length": 50.0}, ()),
    "chiappina-cells": ("chiappina2023", "run_unit_cells", {}, ()),
    "chiappina-shield": ("chiappina2023", "run_shield_cell", {}, ()),
    "chiappina-box": (
        "chiappina2023",
        "run_piezo_box",
        # the level's 0.4 µm needs 8.6 GB, more than half of a 16 GB computer (conftest.py's limit); f moves by 0.1%,
        # g by 2%
        {"vacuum": 0.35},
        ("g_pe/2π, U_m the whole energy (Eq. 1 literally) (Hz)",),
    ),
    "mirhosseini-cells": (
        "mirhosseini2020",
        "run_unit_cells",
        {},
        ("ED Fig. 3 as computed, modified 189 x 320 (chan Si): mechanical band 2, bottom (Hz)",),
    ),
    "mirhosseini-omc": ("mirhosseini2020", "run_omc", {}, ()),
    "jiang-cell": (
        "jiang2019",
        "run_unit_cell",
        {},
        # our bands above their highest, still under 1.04 x it: 5.01 GHz at X (theirs end at 4.94), 4.98 and 5.12 GHz
        # at Γ (theirs end at 4.93)
        ("y-symmetric bands at X below 5.14 GHz (count)", "y-antisymmetric bands at Γ below 5.13 GHz (count)"),
    ),
    "jiang-optical": ("jiang2019", "run_optical_bands", {}, ()),
    "jiang-shield": (
        "jiang2019",
        "run_shield",
        {},
        ("shield's complete gap, lower edge (Hz)", "shield's complete gap, upper edge (Hz)"),
    ),
    "jiang-g0": ("jiang2019", "run_g0", {}, None),
    "jiang2020-cell": (
        "jiang2020",
        "run_unit_cell",
        {},
        # 13 of ours for 12: ours at 3.486 GHz (x 0.93) lies between their highest, 3.43, and 1.04 times it
        ("window at X, lower edge (Hz)", "bands at X below 3.57 GHz (count)"),
    ),
    "dahmani-idt": ("jiang2020", "run_idt_cell", {}, ()),
    "shao": (
        "shao2019",
        "run",
        {},
        ("|Δn0 EO| (1e-12)", "|Δn0 tot| (1e-12)", "VπL (V cm)", "g0/2π, their α = 2 x_zpf (Hz)"),
    ),
    "shao-their-n5": ("shao2019", "run", {"prefactor": "mode"}, ("|Δn0 EO| (1e-12)",)),
    "sarabalis": ("sarabalis2020", "run", {}, ("Rayleigh k²_eff at θx = 24°, ours - theirs (%, abs.)",)),
    "han": ("hbar", "run_han", {}, ()),
    "chu": ("hbar", "run_chu", {}, ()),
}

# None above: the run's own list, as most of its comparisons fail at smoke (Jiang's short cavity); these are how many
# pass and must keep passing, not counting those that pass by construction (p'_22, tensor algebra)
PASSING = {
    "jiang-g0": 1,
}


def test_missing_band_edges_become_nan():
    import numpy as np

    from phofo_sim.benchmarks.shared import edges_or_nan, or_nan

    assert np.isnan(or_nan(None)) and or_nan(2.0) == 2.0
    assert np.isnan(edges_or_nan(None)).all() and np.isnan(edges_or_nan((1.0, None))[1])


def test_band_count_fails_on_a_missing_or_an_extra_band():
    import numpy as np

    from phofo_sim.benchmarks.jiang2019 import band_count, band_deviation

    theirs = [1.0, 2.0, 3.0]
    for ours, passes, mean in (
        ([1.0, 2.1, 3.0, 9.0], True, 0.1 / 6),  # 9 GHz lies beyond 1.04 x 3 GHz: not counted
        ([1.0, 3.0], False, 1 / 6),  # 2 GHz missing: nearest gives it 1 or 3 GHz, the mean as before
        ([1.0, 1.5, 2.0, 3.0], False, 0.0),  # 1.5 GHz extra: the mean misses it
    ):
        deviation = band_deviation(np.array(ours) * 1e9, theirs)
        assert deviation.in_order == passes and deviation.mean == pytest.approx(mean)
        row = band_count(deviation, theirs, "bands at X", "test")
        assert row.passed == passes and row.reference == 3 and row.ours == len([f for f in ours if f < 3.12])
        assert row.quantity == "bands at X below 3.12 GHz (count)"


@pytest.mark.slow
@pytest.mark.parametrize("name", list(RUNS))
def test_device_benchmark_at_smoke(name):
    module, function, kwargs, failing = RUNS[name]
    run = getattr(importlib.import_module(f"phofo_sim.benchmarks.{module}"), function)
    report = run("smoke", **kwargs)
    print(report.table())
    if failing is None:
        passing = sum(c.passed for c in report.checked)
        assert passing >= PASSING[name], report.table()
        return
    unexpected = [c.quantity for c in report.comparisons if not c.passed and c.quantity not in failing]
    assert not unexpected, report.table()
    names = {c.quantity for c in report.comparisons}
    assert set(failing) <= names, f"known failures no longer compared: {set(failing) - names}"
