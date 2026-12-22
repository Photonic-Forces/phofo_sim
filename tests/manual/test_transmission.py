"""The transmission benchmarks (phofo_sim/benchmarks/transmission.py): a straight waveguide between two ports
(about 3 minutes on 4 threads) and the Chan 2012 cavity between two waveguides (about 15 minutes, 7 GB), so not part
of the default run.

python -m pytest tests/manual/test_transmission.py -s
"""

from phofo_sim.benchmarks import transmission


def test_a_straight_waveguide_transmits_everything_with_the_phase_of_its_mode():
    report = transmission.run_straight("smoke")
    print(report.table())
    assert report.passed, report.table()


def test_the_cavitys_transmission_is_its_eigenmode_coupled_to_two_ports():
    report = transmission.run_cavity("smoke")
    print(report.table())
    assert report.passed, report.table()
