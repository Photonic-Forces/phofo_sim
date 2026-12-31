"""phofo_sim/benchmarks at smoke level.

On 4 threads: elastic_box about 1 s per case, heated_bar under a second, thermoelastic_damping 2 s; the
piezoelectric benchmarks are in tests/test_piezo_benchmarks.py; the heat-in-time and nanoparticle cases are in
HEAT_CASES with their times. chan2012 (about 3 s), carmon2004 (4 s), safavi_naeini2014 (about 10 s), the Mie g0
overlaps (about 10 s), balram2014 (about 13 s), the antisymmetric elastic box and the HEAT_CASES over 2 s run only
with `pytest -m slow`. In the default run the bands keep the empty hexagonal lattice and the other exact cells of
tests/test_eigenvalue_bloch.py, the thermo-optic steady states and scans keep tests/test_thermal.py, heat in time
keeps tests/test_thermal_time.py, and g0 keeps tests/test_optomechanics.py.
"""

import pytest

from phofo_sim.benchmarks import (
    baffou2011,
    carmon2004,
    duh2020,
    duh2020_steady,
    ekici2008,
    elastic_box,
    fiedler2025,
    heat_in_time,
    heat_interfaces,
    heated_bar,
    kanellopulos2025,
    mie_absorption,
    mie_sphere,
    panais2023,
    panais2024,
    park2012,
    plasmon_modes,
    radiating_plate,
    references,
    rouxel2020,
    setoura2013,
    thermoelastic_damping,
    zograf2017,
)


@pytest.mark.parametrize("faces", ["symmetric", pytest.param("antisymmetric", marks=pytest.mark.slow)])
def test_elastic_box_matches_the_exact_modes(faces):
    report = elastic_box.run("smoke", faces=faces)
    print(report.table())
    assert report.passed, report.table()


def test_heated_bar_matches_the_exact_temperature():
    """The heat equation: static and driven temperature, R_th and the thermal mode times."""
    report = heated_bar.run("smoke")
    print(report.table())
    assert report.passed, report.table()


# The heat-in-time and nanoparticle cases: the id, the run, its seconds at smoke on 4 threads
# of the office desktop, and what passes or fails. Those over 2 s run only with `pytest -m slow`; pick one with
# `pytest -m slow -k zograf2017`. All of them in one process hold several GB by the end.
HEAT_CASES = [
    ("heat_in_time-bar", heat_in_time.run_bar, 1, "the bar switched on and under a rectangle, two routes"),
    ("heat_in_time-slab", heat_in_time.run_slab, 3, "a flux and a Gaussian pulse through a face"),
    ("heat_in_time-stepped", heat_in_time.run_stepped, 3, "thermal.transient on the bar, the slab, the insulated bar"),
    (
        "radiating_plate",
        radiating_plate.run_radiating,
        2,
        "the radiating plate held, heated (the T⁴ balance), switched on",
    ),
    ("kanellopulos2025", kanellopulos2025.run, 12, "SiN strings in prisms, radiating: τ₁ exact"),
    (
        "heat_interfaces-spheres",
        heat_interfaces.run_spheres,
        45,
        "a sphere in a medium and a nanosphere, through G, three routes",
    ),
    ("heat_interfaces-stack", heat_interfaces.run_stack, 8, "metal on glass under a modulated spot, through G"),
    ("mie_absorption", mie_absorption.run, 28, "Q_abs, Q_ext of a silicon and a gold sphere against Mie"),
    ("mie_absorption-substrate", mie_absorption.run_substrate, 53, "Q_abs through the layered background"),
    ("baffou2011", baffou2011.run, 240, "a gold sphere from the plane wave to its temperature"),
    ("ekici2008", ekici2008.run, 20, "the equal sphere through G exactly, the rod by two routes"),
    ("zograf2017", zograf2017.run, 240, "the chain over air against Mie and the monopole; Fig. 6b on glass"),
    ("setoura2013", setoura2013.run, 10, "the half-embedded sphere against Eq. 1 with the mean k"),
    ("fiedler2025", fiedler2025.run, 35, "the membrane against the radial law"),
    ("rouxel2020", rouxel2020.run, 120, "the disk on a sink against the exact series; Fig. 4c, 4d"),
    ("panais2023", panais2023.run, 45, "the disk on a sink against the exact transfer; Fig. 3"),
    ("panais2024", panais2024.run, 50, "the bare membrane against Eq. 1 over the footprint; Fig. 3"),
    ("park2012", park2012.run, 120, "the isothermal rod on a sink against the exponential"),
    ("duh2020", duh2020.run, 120, "the stepper from a warm start against the reduced model's impulse"),
    ("duh2020_steady", duh2020_steady.run, 370, "under CW light: the crossing against direct solves"),
]


@pytest.mark.parametrize(
    "run",
    [
        pytest.param(run, id=name, marks=[pytest.mark.slow] if seconds > 2 else [])
        for name, run, seconds, _ in HEAT_CASES
    ],
)
def test_heat_and_nanoparticle_benchmarks_pass_at_smoke(run):
    report = run("smoke")
    print(report.table())
    assert report.passed, report.table()


@pytest.mark.parametrize(
    "run",
    [
        pytest.param(plasmon_modes.run_crystal, id="crystal"),  # 5 s
        pytest.param(plasmon_modes.run_surface, id="surface", marks=pytest.mark.slow),  # 9 s
        pytest.param(plasmon_modes.run_antenna, id="antenna", marks=pytest.mark.slow),  # 30 s
        pytest.param(plasmon_modes.run_rod, id="rod", marks=pytest.mark.slow),  # 6 s
        pytest.param(plasmon_modes.run_rod_spectrum, id="rod_spectrum", marks=pytest.mark.slow),  # 10 s
    ],
)
def test_plasmons_with_epsilon_at_their_own_frequency_match_the_papers(run):
    """Lalanne 2019's crystal and antenna, Sauvan 2013's rod (its mode, and a driven sweep) and the exact plasmon of a flat face."""
    report = run("smoke")
    print(report.table())
    assert report.passed, report.table()


def test_the_exact_pole_of_a_dispersive_sphere_is_the_published_one():
    """The reference of tests/test_dispersive.py against the supplement of Sauvan 2013: 0.607 + 0.239i µm."""
    wavelength = plasmon_modes.sphere_wavelength()
    published = references("sauvan2013_sphere")["wavelength_um"]
    assert (round(wavelength.real, 3), round(wavelength.imag, 3)) == tuple(published)


@pytest.mark.slow
def test_thermo_optic_bistability_and_triangle_match_carmon2004():
    """The steady states of a cavity with a thermo-optic shift, their stability and a laser scan (thermo_optic)."""
    report = carmon2004.run("smoke")
    print(report.table())
    assert report.passed, report.table()


def test_thermoelastic_damping_matches_lifshitz_roukes():
    """The complex thermal response and the photothermal overlap, run backwards: strain heats, heat pushes."""
    report = thermoelastic_damping.run("smoke")
    print(report.table())
    assert report.passed, report.table()


@pytest.mark.slow
def test_mie_g0_overlaps_match_the_exact_dilation():
    """Moving boundary (volume and surface forms) and photoelastic term against exact answers, TM: both MB terms."""
    report = mie_sphere.run_g0("smoke", polarization="TM")
    print(report.table())
    assert report.passed, report.table()


@pytest.mark.slow
def test_mie_complex_g0_matches_the_exact_dilation():
    """The complex coupling (moving boundary, both forms; photoelastic) of the sphere under a dilation,
    dω̃/ω̃ = -1 so dκ/κ = -1, and the photoelastic term's complex exact shift; TM_5, Q 5100 (7 s)."""
    report = mie_sphere.run_g0_complex("smoke", polarization="TM")
    print(report.table())
    assert report.passed, report.table()


@pytest.mark.slow
def test_chan2012_unit_cell_band_gaps_match_the_paper():
    """The mirror-cell gaps agree with Chan 2012 (the group's earlier bands are reported beside them)."""
    from phofo_sim.benchmarks import chan2012

    report = chan2012.run_unit_cell("smoke")
    print(report.table())
    assert report.passed, report.table()


@pytest.mark.slow
def test_pennec2011_corrugated_cell_band_gaps_match_the_papers():
    """The corrugated nanobeam cell: the full phononic gap against Oudich 2014, the oe gap's lower edge against
    Pennec 2011."""
    from phofo_sim.benchmarks import pennec2011

    report = pennec2011.run_unit_cell("smoke")
    print(report.table())
    assert report.passed, report.table()


@pytest.mark.slow
def test_safavi_naeini2014_crystal_band_gaps_match_the_paper():
    """The snowflake crystal's photonic pseudo-gap and phononic gap agree with the paper."""
    from phofo_sim.benchmarks import safavi_naeini2014

    report = safavi_naeini2014.run_unit_cell("smoke")
    print(report.table())
    assert report.passed, report.table()


@pytest.mark.slow
def test_balram2014_disk_has_mb_and_pe_of_the_same_sign():
    """The Balram disk signs pass, and the sizes of MB, PE and g0 match the paper's figure."""
    from phofo_sim.benchmarks import balram2014

    report = balram2014.run_disk("smoke")
    print(report.table())
    assert report.passed, report.table()


def test_stiff_solves_keeps_the_residuals_and_shows_every_other_warning():
    """shared.StiffSolves, without a solve: the warnings of inaccurate linear solves are held back and their
    residuals kept, over several blocks; any other warning is shown, once; the note counts them. A residual above
    the bound is not the conductivity's doing: an error, with the residual in it. An error of the block itself comes
    through unchanged."""
    import warnings

    from phofo_sim.benchmarks import shared
    from phofo_sim.messages import InaccurateSolveWarning, SimulationWarning

    stiff = shared.StiffSolves("a rod")
    assert list(stiff.note().values()) == ["none"]
    with warnings.catch_warnings(record=True) as shown:
        warnings.simplefilter("always")
        with stiff:
            warnings.warn(InaccurateSolveWarning("inaccurate", 1.1e-8))
            for _ in range(3):
                warnings.warn("something else", SimulationWarning)
        with stiff:
            warnings.warn(InaccurateSolveWarning("inaccurate", 4.5e-8))
    assert stiff.residuals == [1.1e-8, 4.5e-8]
    assert [str(w.message) for w in shown] == ["something else"]
    ((key, found),) = stiff.note().items()
    assert key.startswith("a rod: ") and found == "2, the largest 4.5e-08"

    with pytest.raises(RuntimeError, match=r"a rod: a linear solve left \|A x - b\| / \|b\| = 3.0e-01"):
        with shared.StiffSolves("a rod"):
            warnings.warn(InaccurateSolveWarning("inaccurate", 0.3))
    with pytest.raises(RuntimeError, match="nan"):
        with shared.StiffSolves("a rod"):
            warnings.warn(InaccurateSolveWarning("inaccurate"))
    with pytest.raises(ValueError, match="its own"):
        with shared.StiffSolves("a rod"):
            warnings.warn(InaccurateSolveWarning("inaccurate", 0.3))
            raise ValueError("its own")


def test_a_report_without_comparisons_fails():
    """A report that compared nothing has checked nothing: it does not pass (a wave cell that lost its modes)."""
    from phofo_sim.benchmarks import BenchmarkReport, Comparison

    report = BenchmarkReport("empty", "smoke")
    assert not report.passed
    report.comparisons.append(Comparison("x", 1.0, 1.0, 1e-9))
    assert report.passed


def test_bracketed_roots_finds_each_sign_change_and_stops_at_nan():
    """shared.bracketed_roots on sin: every root, the first two, the one nearest a point, none past a NaN."""
    import numpy as np

    from phofo_sim.benchmarks.shared import bracketed_roots

    trials = np.linspace(0.5, 10.0, 200)
    values = np.sin(trials)
    roots = bracketed_roots(np.sin, trials, values, xtol=1e-12)
    assert roots == pytest.approx([np.pi, 2 * np.pi, 3 * np.pi], abs=1e-10)
    assert bracketed_roots(np.sin, trials, values, xtol=1e-12, count=2) == pytest.approx(roots[:2])
    assert bracketed_roots(np.sin, trials, values, xtol=1e-12, nearest=6.0) == pytest.approx([2 * np.pi])
    values[trials > 5.0] = np.nan
    assert bracketed_roots(np.sin, trials, values, xtol=1e-12) == pytest.approx([np.pi])


def test_the_pzt_helpers_keep_every_mode_of_an_empty_list_and_refuse_a_ratio_without_a_reference():
    """pzt_cube.active_modes: a mode with no partner in the other list moves; an empty list leaves all of the other
    moving (no numpy error). pzt_disks.run with a d/t the reference does not have: an error, not a report without
    comparisons."""
    import numpy as np

    from phofo_sim.benchmarks import pzt_disks
    from phofo_sim.benchmarks.pzt_cube import active_modes

    moved, opened = active_modes(np.array([1.0, 2.0, 3.0]), np.array([2.0, 3.5]))
    assert moved.tolist() == [1.0, 3.0] and opened.tolist() == [3.5]
    moved, opened = active_modes(np.array([1.0, 2.0]), np.array([]))
    assert moved.tolist() == [1.0, 2.0] and len(opened) == 0
    with pytest.raises(ValueError, match="0.25"):
        pzt_disks.run("smoke", ratios=[0.25])


def test_the_free_spectral_range_is_the_median_spacing():
    """hbar.free_spectral_range: one mode missing from 24 leaves it as it is (the mean moved by 4.5%)."""
    import numpy as np

    from phofo_sim.benchmarks.hbar import free_spectral_range

    modes = 10e9 + 9.12e6 * np.arange(24)
    assert free_spectral_range(modes) == pytest.approx(9.12e6)
    assert free_spectral_range(np.delete(modes, 11)) == pytest.approx(9.12e6)
    with pytest.raises(ValueError):
        free_spectral_range(modes[:1])


def test_the_nist_drums_families_and_stepped_section():
    """nist_drums.peterson_families: (1,1) from the classes odd in x or y alone, (2,1) the lower of its pair in the
    even and the odd-odd classes, (0,2) the third even mode. nist_drums.step_section: the film's underside out to
    the flange and its top back, the flats a thickness apart (pure geometry, the stepped drum of the validation
    scripts)."""
    import numpy as np

    from phofo_sim.benchmarks import nist_drums
    from phofo_sim.benchmarks.nist_drums import peterson_families

    even, odd = "symmetric", "antisymmetric"
    by_class = {
        (even, even): [1.0, 2.23, 2.42],
        (odd, even): [1.62, 2.9, 3.1],
        (even, odd): [1.63, 2.9, 3.1],
        (odd, odd): [2.24, 3.5, 3.8],
    }
    assert peterson_families(by_class) == {"(1,1)": 1.62, "(2,1)": 2.23, "(0,2)": 2.42}

    clamp = nist_drums.Clamp()
    corners = np.array(nist_drums.step_section(10.0, clamp))
    assert len(corners) == 12
    high = nist_drums.BOTTOM_PLATE + nist_drums.SACRIFICIAL
    assert corners[0].tolist() == [0.0, high]
    assert corners[-1] == pytest.approx([0.0, high + nist_drums.THICKNESS])
    assert corners[5].tolist() == [10.0 + clamp.flange, 0.0]
    assert corners[6] == pytest.approx([10.0 + clamp.flange, nist_drums.THICKNESS])
    x, z = corners.T
    assert 0.5 * abs(np.dot(x, np.roll(z, 1)) - np.dot(z, np.roll(x, 1))) > 0  # a polygon with an area


def test_the_wave_cells_mirror_planes_follow_from_the_crystal():
    """surface_waves and plate_waves: Case.mirror comes from sagittal_components, as the cases were set by hand."""
    from phofo_sim.benchmarks import plate_waves, surface_waves

    assert {k: c.mirror for k, c in surface_waves.CASES.items()} == {
        "gaas_110": True, "gaas_100": True, "linbo3_yz": True, "linbo3_128yx": False, "quartz_st": False,
    }  # fmt: skip
    assert {k: c.mirror for k, c in plate_waves.CASES.items()} == {"gaas_110": True, "linbo3_x_cut": False}
