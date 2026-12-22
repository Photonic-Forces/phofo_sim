"""phofo_sim/results: the band gaps of a table of bands, and the band characteristics a design sweep reads off
(the interval free of modes, the guided range, a band followed through the wavevectors, crossings)."""

import numpy as np


def test_band_gaps_of_a_table_with_missing_modes_and_a_band_leaving_the_window():
    from phofo_sim.results import band_gaps

    nan = np.nan
    table = np.array([[1.0, 4.0, nan], [2.0, 5.0, 9.0], [1.5, 4.5, 8.0]])  # 3 wavevectors, up to 3 bands
    assert band_gaps(table) == [(2.0, 4.0), (5.0, 8.0)]
    assert band_gaps(table, upper=6.0) == [(2.0, 4.0), (5.0, 6.0)]  # cut at the top of the searched window
    assert band_gaps(table, min_width=2.5) == [(5.0, 8.0)]
    # leaving through the top between two wavevectors, a band passes through every frequency above its last value:
    # here the second band of one class (columns 0 and 1) rises out of the window past the band of another (column 2)
    table = np.array([[1.0, 6.0, 9.5], [2.0, nan, 9.6]])
    assert band_gaps(table, upper=10.0) == [(2.0, 6.0)]  # not 6-9.5 too


def test_tables_show_flexural_modes_in_mhz():
    from phofo_sim.results import CouplingTable
    from phofo_sim.units import format_frequency, frequency_unit

    assert frequency_unit([5.2e6, 36e6], "mechanics") == "MHz"
    assert frequency_unit([5.2e6, 5.1e9], "mechanics") == "GHz"  # a mixed table keeps GHz
    assert frequency_unit([193e12], "optics") == "THz"
    assert [format_frequency(f) for f in (194e12, 5.1e9, 5.22e6)] == ["194 THz", "5.1 GHz", "5.22 MHz"]
    row = dict(
        optical=0,
        mechanical=0,
        optical_frequency=192.39e12,
        mechanical_frequency=5.2245e6,
        g_mb=3.9e6,
        g_pe=1.6e3,
        g_mb_surface=3.9e6,
        effective_mass=4.4e-15,
        x_zpf=1.9e-14,
    )
    table = CouplingTable([row]).table()
    assert "f (MHz)" in table and "5.2245" in table


def test_band_characteristics_from_a_window_that_does_not_start_at_zero():
    from phofo_sim.results import Bands

    k = np.linspace(0, 1, 5)
    # a falling guided band (measure 0.9) through 10 GHz, and a flat crystal band (0.1) at 10.5 GHz
    guided = 10.4e9 - 0.6e9 * k
    bands = Bands(physics="mechanics", k=np.c_[k, 0 * k, 0 * k], distance=k, ticks=[], tick_labels=[],
                  lattice=[np.array([np.pi, 0, 0])], window=(9.5e9, 10.8e9))  # fmt: skip
    bands.add_class(
        "s", {}, [np.array([g, 10.5e9]) for g in guided], [np.zeros(2)] * 5,
        measures={"strip": [np.array([0.9, 0.1])] * 5},
    )  # fmt: skip
    assert bands.free_interval(10.6e9) == (10.5e9, 10.8e9)
    assert bands.guided_range("strip") == (guided.min(), guided.max())
    crossings = bands.crossings(10.08e9, "strip")
    assert len(crossings) == 1
    assert np.isclose(crossings[0]["fraction"], 0.32 / 0.6)
    assert np.isclose(crossings[0]["group_velocity"], 2 * np.pi * -0.6e9 / 1e6)  # dω/dk with k in µm⁻¹
    assert len(bands.crossings(10.5e9 + 1)) == 0  # the flat band does not cross anything

    # a guided band falls through 10.08 GHz while, between the same wavevectors, another band rises out of the
    # window above: counted by modes below and above the frequency they would cancel; matched by frequency, the
    # crossing stays one
    k = np.linspace(0, 1, 3)
    guided = np.array([10.2e9, 9.9e9, 9.7e9])
    leaving = [np.array([10.95e9]), np.array([]), np.array([])]  # gone above the 11 GHz window after k = 0
    bands = Bands(physics="mechanics", k=np.c_[k, 0 * k, 0 * k], distance=k, ticks=[], tick_labels=[],
                  lattice=[np.array([np.pi, 0, 0])], window=(9.0e9, 11.0e9))  # fmt: skip
    bands.add_class("s", {}, [np.r_[g, x] for g, x in zip(guided, leaving)], [np.zeros(2), np.zeros(1), np.zeros(1)])
    crossings = bands.crossings(10.08e9)
    assert len(crossings) == 1 and np.isclose(crossings[0]["fraction"], 0.2)


def test_a_guided_band_is_followed_while_another_lies_in_the_window():
    from phofo_sim.results import Bands

    k = np.linspace(0, 1, 5)
    falling = 10.4e9 - 0.6e9 * k  # the guided band through 10.08 GHz
    second = 9.3e9 + 0.1e9 * k  # another strip band lower down
    bands = Bands(physics="mechanics", k=np.c_[k, 0 * k, 0 * k], distance=k, ticks=[], tick_labels=[],
                  lattice=[np.array([np.pi, 0, 0])], window=(9.0e9, 11.0e9))  # fmt: skip
    bands.add_class(
        "s", {}, [np.array([b, a, 10.9e9]) for a, b in zip(falling, second)], [np.zeros(3)] * 5,
        measures={"strip": [np.array([0.9, 0.8, 0.1])] * 5},
    )  # fmt: skip
    assert bands.guided_range("strip") == (second.min(), falling.max())  # mixes the two
    band = bands.track("strip", start=10.08e9)
    assert np.allclose(band, falling)
    crossing = bands.crossings_of(band, 10.08e9)
    assert len(crossing) == 1 and np.isclose(crossing[0]["fraction"], 0.32 / 0.6)


def test_no_gap_is_shaded_where_a_band_steps_across_it_between_wavevectors():
    """A guided band steps from 9.9 to 10.3 GHz between two wavevectors while a crystal band comes into the 9.0 GHz
    bottom of the window: the j-th lowest modes of the two then belong to different bands, and read as bands they
    leave a false gap 9.9-10.3 GHz. Lined up from wavevector to wavevector, only the real gaps are left."""
    from phofo_sim.results import Bands, band_gaps, line_up

    nan = np.nan
    entering = [nan, nan, 9.1, 9.3]  # below the window at the first two wavevectors
    guided = [9.5, 9.9, 10.3, 10.7]
    rows = [np.array([e, g, 9.7, 11.0]) * 1e9 for e, g in zip(entering, guided)]
    table = np.array([np.sort(row) for row in rows])
    assert band_gaps(table, upper=11.2e9) == [(9.9e9, 10.3e9)]  # columns read as bands: the false gap
    bands, below = line_up(table, 9.0e9, 11.2e9)
    assert below[:, 0].tolist() == [True, True, False, False] and np.allclose(bands[2:, 0], [9.1e9, 9.3e9])
    k = np.linspace(0, 1, 4)
    cell = Bands(physics="mechanics", k=np.c_[k, 0 * k, 0 * k], distance=k, ticks=[], tick_labels=[],
                 lattice=[np.array([np.pi, 0, 0])], window=(9.0e9, 11.2e9))  # fmt: skip
    cell.add_class("s", {}, [row[np.isfinite(row)] for row in rows], [np.zeros(4)] * 4)
    assert np.allclose(cell.gaps(), [(9.3e9, 9.5e9), (10.7e9, 11.0e9)])
    assert cell.free_interval(10.1e9) is None  # sampled modes lie at 9.9 and 10.3 GHz, the band between them
    assert cell.free_interval(10.8e9) == (10.7e9, 11.0e9)
    assert cell.free_interval(11.1e9) == (11.0e9, 11.2e9)


def test_highest_q_is_a_mode_set_of_the_one_mode_with_the_highest_q():
    from phofo_sim.results.modes import Mode, ModeSet

    frequencies = (194e12 - 1e9j, 195e12 - 1e7j, 196e12 - 1e8j)  # Q 9.7e4, 9.75e6, 9.8e5
    modes = ModeSet("optics", [Mode("optics", i, f, 1e-9, {}, None, 0.0, "") for i, f in enumerate(frequencies)])
    best = modes.highest_q()
    assert isinstance(best, ModeSet) and len(best) == 1
    assert best[0].number == 1


def test_full_gap_is_the_overlap_of_every_class_and_widest_gap_the_widest_inside_a_range():
    from phofo_sim.results import Bands

    k = np.linspace(0, 1, 5)
    bands = Bands(physics="mechanics", k=np.c_[k, 0 * k, 0 * k], distance=k, ticks=[], tick_labels=[],
                  lattice=[np.array([np.pi, 0, 0])], window=(0.0, 10e9))  # fmt: skip
    # class "a": bands 1-2, 4-5 and 8-9 GHz (gaps 2-4 and 5-8); class "b": 1-3 and 6-7 GHz (gaps 3-6 and 7-10)
    bands.add_class("a", {}, [np.array([1 + q, 4 + q, 8 + q]) * 1e9 for q in k], [np.zeros(3)] * 5)
    bands.add_class("b", {}, [np.array([1 + 2 * q, 6 + q]) * 1e9 for q in k], [np.zeros(2)] * 5)
    assert bands.full_gap(3.5e9) == (3e9, 4e9)
    assert bands.full_gap(5.5e9) == (5e9, 6e9)
    assert np.isnan(bands.full_gap(1.5e9)).all()  # inside a band of both
    assert np.isnan(bands.full_gap(6.5e9)).all()  # a gap of "a" only
    assert bands.widest_gap((0.0, 10e9), "a") == (5e9, 8e9)
    assert bands.widest_gap((1.5e9, 7e9), "a") == (2e9, 4e9)  # 5-8 GHz reaches past the range
    assert np.isnan(bands.widest_gap((4.2e9, 4.8e9), "a")).all()
