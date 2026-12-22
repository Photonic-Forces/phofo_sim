"""The experimental phonon model of silicon's conductivity (experimental/phonon_conductivity.py)."""

import numpy as np
import pytest

from phofo_sim.experimental import phonon_conductivity as pc
from phofo_sim.experimental import phonon_conductivity_benchmark as bench
from phofo_sim.materials.silicon import (
    SILICON_DENSITY,
    casimir_length,
    silicon_bulk_conductivity,
    silicon_heat_capacity,
)
from phofo_sim.units import BOLTZMANN, HBAR


def test_the_dispersion_is_pop_2004():
    la, ta = pc.ACOUSTIC
    lo, to = pc.OPTICAL
    # Pop et al. 2004, p. 5001: TA and TO flat at the zone edge, LO meeting LA there
    assert ta.group_velocity(pc.Q_X) == pytest.approx(0.0, abs=2.0)
    assert to.group_velocity(pc.Q_X) == pytest.approx(0.0, abs=2.0)
    assert lo.omega(pc.Q_X) == pytest.approx(la.omega(pc.Q_X), rel=2e-3)
    assert la.omega(pc.Q_X) / (2 * np.pi) == pytest.approx(12.3e12, rel=0.01)  # 51 meV in their Fig. 4


def test_the_heat_capacity_has_the_right_limits():
    # Debye's T³ of the slopes v_s when cold, 3 k_B per atom (8/a³ of them) when hot
    debye = 2 * np.pi**2 * BOLTZMANN**4 / (15 * HBAR**3) * (1 / 9010.0**3 + 2 / 5230.0**3)
    assert pc.heat_capacity(0.1)[0] / 0.1**3 == pytest.approx(debye, rel=3e-3)  # the curvature: +0.2%, 2% at 1 K
    assert pc.heat_capacity(1e5)[0] == pytest.approx(3 * BOLTZMANN * 8 / pc.LATTICE_CONSTANT**3, rel=1e-3)
    # and Desai's within -2% and +23% from 2 to 300 K (the check of the dispersion)
    for T in (2, 10, 30, 100, 300):
        ratio = pc.heat_capacity(T)[0] / (SILICON_DENSITY * silicon_heat_capacity(T))
        assert 0.98 < ratio < 1.24


def test_fuchs_sondheimer():
    """Against the quadrature of its integral, and below δ = 1e-5 (1-p) the thin-film series: the quadrature alone
    was 31% low at δ = 1e-9, 2e7 times too high at δ = 1e-13 (it cancels). Against Sondheimer's
    (3δ/4)(ln(1/δ) + 1 - γ) + δ²/2 for p = 0, and for p > 0 against the series with the sum
    S(p) = Σ m² p^(m-1) ln m taken term by term."""
    from scipy.integrate import quad

    for delta, p in ((0.01, 0.0), (0.3, 0.0), (1.0, 0.5), (5.0, 0.0)):
        integral = quad(lambda t: (t**-3 - t**-5) * (1 - np.exp(-delta * t)) / (1 - p * np.exp(-delta * t)), 1, np.inf)[
            0
        ]
        assert pc.fuchs_sondheimer(np.array(delta), p) == pytest.approx(1 - 1.5 * (1 - p) / delta * integral, rel=1e-5)
    assert pc.fuchs_sondheimer(np.array(1e4)) == pytest.approx(1 - 3 / 8e4, rel=1e-6)  # 1 - 3/(8δ) when thick
    assert pc.fuchs_sondheimer(np.array(0.1), 1.0) == 1.0
    with pytest.raises(ValueError, match="positive"):
        pc.fuchs_sondheimer(np.array([0.1, 0.0]))
    with pytest.raises(ValueError, match="0 to 1"):
        pc.fuchs_sondheimer(np.array(0.1), -0.1)
    for delta in (1e-6, 1e-9, 1e-13):
        thin = 0.75 * delta * (np.log(1 / delta) + 1 - np.euler_gamma) + delta**2 / 2
        assert pc.fuchs_sondheimer(np.array(delta)) == pytest.approx(thin, rel=1e-9)
    m = np.arange(2, 20000, dtype=float)
    for p in (0.5, 0.99):
        r = 1 - p
        constant = 1 - np.euler_gamma - r**3 * np.sum(m**2 * p ** (m - 1) * np.log(m)) / (1 + p)
        delta = 1e-10
        series = 0.75 * delta * (1 + p) / r * (np.log(1 / delta) + constant) + delta**2 / 2 * (1 + 4 * p + p * p) / r**2
        assert pc.fuchs_sondheimer(np.array(delta), p) == pytest.approx(series, rel=1e-9)
    # continuous at the switch, to the quadrature's accuracy there; unchanged above it
    for p in (0.0, 0.3):
        switch = pc.THIN_FILM_DELTA * (1 - p)
        below, above = pc.fuchs_sondheimer(np.array([switch * (1 - 1e-12), switch * (1 + 1e-12)]), p)
        assert below == pytest.approx(above, rel=1e-8)


def test_the_bulk_fit_and_its_misfit_to_the_bulk_curve():
    """The numbers of conductivity's Notes: M / k_bulk 0.81-1.20 over the fit, 3-600 K; below it down to 0.52."""
    rates, misfit = pc.fit_to_bulk()
    assert rates.umklapp == pytest.approx(pc.BULK_FIT.umklapp, rel=1e-3)
    assert rates.umklapp_temperature == pytest.approx(pc.BULK_FIT.umklapp_temperature, rel=1e-3)
    assert rates.sample_length == pytest.approx(pc.BULK_FIT.sample_length, rel=1e-3)
    assert 0.8 < misfit.min() and misfit.max() < 1.21
    misfit = pc.bulk_misfit()
    assert (round(misfit.min(), 2), round(misfit.max(), 2)) == (0.81, 1.20)
    assert pc.bulk_misfit(temperatures=[1.0, 2.0, 2.3, 3.0]) == pytest.approx([0.52, 0.63, 0.73, 0.97], abs=0.005)
    # so a beam far thicker than the samples' free path is not the bulk curve when cold, and is above 3 K
    assert pc.conductivity(2.0, casimir_length=1e6)[0] / pc.conductivity(2.0)[0] == pytest.approx(0.63, abs=0.005)
    assert pc.conductivity(5.0, casimir_length=1e6)[0] / pc.conductivity(5.0)[0] == pytest.approx(0.96, abs=0.005)


def test_inputs_are_checked():
    length = casimir_length(0.335, 0.22)
    for bad in (dict(casimir_length=-0.3), dict(casimir_length=0.0), dict(thickness=-0.2), dict(thickness=0.0)):
        with pytest.raises(ValueError, match="positive length"):
            pc.conductivity(30.0, **bad)
        with pytest.raises(ValueError, match="positive length"):
            pc.model_conductivity(30.0, **bad)
    with pytest.raises(ValueError, match="roughness"):
        pc.conductivity(30.0, casimir_length=length, roughness=-1e-3)  # was taken as 0, diffuse
    for T in (0.5, 700.0, np.nan):
        with pytest.raises(ValueError, match="1-600 K"):
            pc.model_conductivity(T)
        with pytest.raises(ValueError, match="1-600 K"):
            pc.accumulation(T, [1.0])
    with pytest.raises(ValueError, match="one temperature"):
        pc.accumulation([30.0, 300.0], [1.0])


def test_temperatures_of_any_shape():
    length = casimir_length(0.335, 0.22)
    T = np.array([[5.0, 30.0], [100.0, 300.0]])
    for kwargs in ({}, dict(casimir_length=length), dict(thickness=0.2)):
        k = pc.conductivity(T, **kwargs)
        assert k.shape == (2, 2)
        assert k.ravel() == pytest.approx(pc.conductivity(T.ravel(), **kwargs), rel=1e-14)
    assert pc.model_conductivity(30.0).shape == (1,)  # one value: an array of one, as before
    lengths = np.array([[0.05, 0.3], [1.0, 10.0]])
    assert pc.accumulation(300.0, lengths).ravel() == pytest.approx(pc.accumulation(300.0, lengths.ravel()))


def test_the_limits_of_a_structure():
    T = np.array([5.0, 30.0, 300.0])
    # no structure: the measured curve; a thick film: nearly it
    assert pc.conductivity(T) == pytest.approx([silicon_bulk_conductivity(t) for t in T])
    assert pc.conductivity(300.0, thickness=1e4)[0] == pytest.approx(silicon_bulk_conductivity(300.0), rel=1e-3)
    # a cold beam is at its Casimir limit: the boundary alone, whatever the bulk curve
    length = casimir_length(0.335, 0.22)
    cold = pc.model_conductivity(2.0, length, intrinsic=False)[0]
    assert pc.conductivity(2.0, casimir_length=length)[0] == pytest.approx(cold, rel=1e-3)
    # specular surfaces lengthen the path
    assert pc.conductivity(5.0, casimir_length=length, roughness=1e-3)[0] > 1.5 * cold * (5 / 2) ** 3
    with pytest.raises(ValueError, match="1-600 K"):
        pc.conductivity(700.0, casimir_length=length)
    with pytest.raises(ValueError, match="not both"):
        pc.model_conductivity(300.0, casimir_length=length, thickness=0.2)


def test_the_benchmark_pass_counts_and_zipper_values_are_pinned():
    """A pin, not a pass: the spectral report fails by design (VALIDATION.md); a change of the model moves these."""
    spectral, gray = bench.run(model="spectral"), bench.run(model="gray")
    assert sum(c.passed for c in spectral.comparisons) == 17
    assert sum(c.passed for c in gray.comparisons) == 2
    # the zipper's beam at 30 K: about half the gray value
    assert spectral.notes["zipper beam 335 x 220 nm, 30 K (W/(m K))"] == pytest.approx(12.09, abs=0.01)
    assert gray.notes["zipper beam 335 x 220 nm, 30 K (W/(m K))"] == pytest.approx(23.00, abs=0.01)
