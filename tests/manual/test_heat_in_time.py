"""Heat in time at smoke level, not part of the default run: the 3D spot (about 5 s) and the claw (about a minute).

A Gaussian pulse on a Gaussian spot on the face of a half-space, the centre of the spot against the exact integral;
the Hauer claw switched on at 4.2 K, stepped along its curves, against Kirchhoff's transform and the paper's τ.

python -m pytest tests/manual/test_heat_in_time.py -s
"""

from phofo_sim.benchmarks import hauer2019, heat_in_time


def test_a_gaussian_spot_matches_the_exact_centre_temperature():
    report = heat_in_time.run_spot("smoke")
    print(report.table())
    assert report.passed, report.table()


def test_the_hauer_claw_stepped_along_its_curves_matches_kirchhoff():
    report = hauer2019.run_transient("smoke")
    print(report.table())
    assert report.passed, report.table()
