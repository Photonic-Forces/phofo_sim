"""phofo_sim/benchmarks at smoke level: the piezoelectric ones, and the cooldown ones with `pytest -m slow`.

Apart from tests/test_benchmarks.py so that a worker of its own runs them (conftest.py groups the tests by file). The
default run keeps bulk_waves (1.1 s on one thread, 15 December 2026) and the surface waves of GaAs (001)[110], the
group's crystal (3.6 s); tests/test_piezo.py checks the plate, the statics, the circuits and a Bloch cell against
exact answers. Only with `pytest -m slow`: the other surface cuts, YZ LiNbO3 (3.3 s), GaAs along [100], LiNbO3 128°
Y-X and ST-X quartz (3-4 s each); the plates, X-cut LiNbO3 (4.6 s) and GaAs (6.4 s); the three published LiNbO3
plates (3.7 s); piezo_statics (2 s); pzt_cube (2.6 s); the PZT-5H disks, two (3.7 s) or all six (12 s); and the
cooldown benchmarks (on 4 threads, 18 December 2026: youssefi2025 1 s, nist_drums 17 s, pla2018 26 s, conti2024
58 s).
"""

import pytest

from phofo_sim.benchmarks import (
    bulk_waves,
    conti2024,
    nist_drums,
    piezo_statics,
    pla2018,
    plate_waves,
    pzt_cube,
    pzt_disks,
    surface_waves,
    youssefi2025,
)

DEFAULT_CUTS = ("gaas_110",)  # the group's crystal; the rest with -m slow


def test_bulk_waves_match_the_stiffened_christoffel_equation():
    """Piezoelectric bulk waves in a periodic cell: LiNbO3 along z, y and x, GaAs along [111], AlN off its axis."""
    report = bulk_waves.run("smoke")
    print(report.table())
    assert report.passed, report.table()


@pytest.mark.parametrize(
    "case",
    [pytest.param(case, marks=[] if case in DEFAULT_CUTS else [pytest.mark.slow]) for case in surface_waves.CASES],
)
def test_surface_waves_match_the_half_space(case):
    """Piezoelectric surface waves, free and metallized, in a Bloch cell: GaAs (and its null along [100]), LiNbO3,
    ST-X quartz."""
    report = surface_waves.run("smoke", cases=[case])
    print(report.table())
    assert report.passed, report.table()


@pytest.mark.parametrize(
    "case",
    [pytest.param(case, marks=pytest.mark.slow) for case in plate_waves.CASES],
)
def test_plate_waves_match_the_exact_plate(case):
    """Piezoelectric plates, free and metallized: the lowest guided waves of GaAs and X-cut LiNbO3 at kh = 1.5."""
    report = plate_waves.run("smoke", cases=[case])
    print(report.table())
    assert report.passed, report.table()


@pytest.mark.slow
def test_the_exact_plate_matches_the_published_linbo3_plate():
    """The exact LiNbO3 plates against Ostrovskii et al.'s Z-cut table, Joshi & Jin's Y-Z plates and Kuznetsova et
    al.'s Y-X plates."""
    comparisons = plate_waves.ostrovskii() + plate_waves.joshi_jin() + plate_waves.kuznetsova()
    assert all(c.passed for c in comparisons), [(c.quantity, c.ours, c.reference) for c in comparisons]


@pytest.mark.slow
def test_piezo_statics_match_the_exact_and_published_deflections():
    """Static piezoelectricity: a PZT-4 strip in pure bending (exact), a PVDF bimorph, a shear-actuated beam."""
    report = piezo_statics.run("smoke")
    print(report.table())
    assert report.passed, report.table()


@pytest.mark.slow
def test_the_pzt_cube_matches_the_measured_resonances():
    """A PZT-4 cube shorted and open: its two breathing modes against the measurement and Abaqus."""
    report = pzt_cube.run("smoke")
    print(report.table())
    assert report.passed, report.table()


@pytest.mark.slow
@pytest.mark.parametrize("ratios", [pytest.param([0.2, 3.0], id="two"), pytest.param(None, id="all")])
def test_pzt_disks_match_kunkel(ratios):
    """PZT-5H disks: the lowest series resonances against Kunkel et al.'s, a tall rod and a disk of d/t = 3 by
    default, d/t 0.2 to 5 with -m slow."""
    report = pzt_disks.run("smoke", ratios=ratios)
    print(report.table())
    assert report.passed, report.table()


@pytest.mark.slow
@pytest.mark.parametrize(
    "module", [youssefi2025, nist_drums, pla2018, conti2024], ids=lambda m: m.__name__.split(".")[-1]
)
def test_cooldown_benchmarks_pass_at_smoke(module):
    """The cooldown stress: Al drums on Si (Youssefi 2025) and on sapphire (the NIST drums, Peterson's modes), the
    strain under an Al wire (Pla 2018), the stress between Al contacts (Conti 2024)."""
    report = module.run("smoke")
    print(report.table())
    assert report.passed, report.table()
