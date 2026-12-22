"""The photothermal device benchmarks at smoke level: not part of the default run.

Primo 2021, Jansen 2026 (with the light over 8 holes), Hauer 2019 and Burek 2016's diamond cavity run on an
office computer in minutes (Burek's optics twice, about 4.3 GB each, the second on Ortiz's longer beam). Ortiz 2024
factorizes 13 GB even at smoke, so it is skipped here unless PHOFO_BIG=1.

python -m pytest tests/manual/test_photothermal_devices.py -s
"""

import os

import pytest

from phofo_sim.benchmarks import burek2016, hauer2019, jansen2026, ortiz2024, primo2021


def check(report):
    print(report.table())
    assert report.passed, report.table()


def test_primo2021_slowest_thermal_mode():
    check(primo2021.run_thermal("smoke"))


def test_primo2021_force_on_the_breathing_mode():
    check(primo2021.run("smoke"))


def test_jansen2026_thermal_mode_times():
    check(jansen2026.run_thermal("smoke"))


def test_jansen2026_photothermal_backaction():
    """With the light over 8 holes, not the benchmark's 10: it then fits half the memory of a 16 GB computer (the
    10 holes need 9.7 GB with the model)."""
    check(jansen2026.run("smoke", optical_holes=8))


@pytest.mark.skipif(os.environ.get("PHOFO_BIG") != "1", reason="13 GB at smoke: a simulation computer (PHOFO_BIG=1)")
def test_ortiz2024_static_heating():
    check(ortiz2024.run("smoke"))


def test_hauer2019_cold_claw_heats_along_its_curve():
    check(hauer2019.run("smoke"))


ORTIZ_HEATING_REL_TOL = 0.05  # Ortiz 2024 give neither the diamond beam's length nor its expansion or n(T)


def test_burek2016_diamond_cavity_and_its_heating():
    """The optical, flapping and swelling modes against Burek 2016; the heating on Ortiz's beam beside Ortiz 2024
    (notes in the report, which compares nothing there): within 5% of their deformation and of their shift's tangent
    at 293.15 K (1.4% and 0.6% on 17 December)."""
    import numpy as np

    from phofo_sim.benchmarks import references

    report = burek2016.run("smoke")
    check(report)
    ortiz = references("burek2016_cavity")
    deformation, shift, _, _ = report.results["heating"]
    _, light = report.results["heating_cavity"]
    per_frequency = shift / (2 * np.pi * light[0].frequency.real)
    assert abs(deformation / ortiz["ortiz_deformation_pm_per_K"] - 1) < ORTIZ_HEATING_REL_TOL
    assert abs(per_frequency / ortiz["ortiz_shift_per_K_tangent"] - 1) < ORTIZ_HEATING_REL_TOL
