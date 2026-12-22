"""The Mie sphere benchmark at smoke level: the frequency and Q of a silicon sphere's TE_5 mode against the exact
values, which checks the optical form and the PML together. About 250k unknowns, 4.4 GB and 80 s on 4 threads, so
not part of the default run.

python -m pytest tests/manual/test_mie_sphere.py -s

The driven benchmarks (run_dipole, run_driven) are octants and take under a minute each. The coated sphere's complex
coupling (run_g0_coated) is an octant too: 6 to 12 s a case. So are the complex mode volume
(run_mode_volume, 10 s) and the beads beside the sphere (run_perturber, 70 s).
"""

import pytest

from phofo_sim.benchmarks import mie_sphere


def test_mie_sphere_frequency_and_q_match_the_exact_values():
    report = mie_sphere.run("smoke")
    print(report.table())
    assert report.passed, report.table()


def test_a_current_element_radiates_the_exact_power_of_a_dipole():
    """The driven solve: a current element in the sphere's model with air for silicon (an octant; 20 s)."""
    report = mie_sphere.run_dipole("smoke")
    print(report.table())
    assert report.passed, report.table()


def test_aaa_of_the_driven_sphere_finds_the_exact_resonance_and_the_eigenmodes():
    """The driven response across TE_5, decomposed by AAA and onto the eigenmodes (an octant; 40 s)."""
    report = mie_sphere.run_driven("smoke")
    print(report.table())
    assert report.passed, report.table()


@pytest.mark.parametrize("case", ["TM5", "TE5", "TM3", "TE3"])
def test_the_coated_sphere_complex_g0_matches_the_layered_mie_root(case):
    """One face of a coated sphere moving (outer face, interface) and the photoelastic term of each layer: the
    complex shift dω̃/ω̃ and dκ/κ against the exact layered Mie root (Q 47 to 2800)."""
    report = mie_sphere.run_g0_coated("smoke", angular_number=int(case[2:]), polarization=case[:2])
    print(report.table())
    assert report.passed, report.table()


@pytest.mark.parametrize("angular_number", [3, 5])
def test_the_complex_mode_volume_matches_the_exact_one(angular_number):
    """optics.ModeVolume of TE_3 and TE_5 on the z axis (in the sphere, near it, in the air) against the exact Mie
    field and norm (an octant; 10 s)."""
    report = mie_sphere.run_mode_volume("smoke", angular_number)
    print(report.table())
    assert report.passed, report.table()


def test_a_small_bead_shifts_the_resonance_as_eq_4_says():
    """Two silicon beads in the air and a denser one in the sphere (Q rises): the full solves' complex shift of
    TE_3 against eq 4 with the mode volume (an octant, four solves; 70 s)."""
    report = mie_sphere.run_perturber("smoke")
    print(report.table())
    assert report.passed, report.table()
