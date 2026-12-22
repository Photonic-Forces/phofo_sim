"""The Chan 2012 cavity benchmark at smoke level: 3-4 minutes and about 5 GB, so not part of the default run.

python -m pytest tests/manual/test_chan2012_cavity.py -s
"""

from phofo_sim.benchmarks import chan2012


def test_chan2012_cavity_matches_the_paper():
    report = chan2012.run_cavity("smoke")
    print(report.table())
    print(report.results["coupling"].table())
    assert report.passed, report.table()
