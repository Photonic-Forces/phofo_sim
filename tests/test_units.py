"""phofo_sim/units.py: frequencies as text."""

from phofo_sim.units import format_frequency


def test_format_frequency():
    """The size picks the unit (THz down to Hz, also for negative values, 0, inf and NaN) unless a unit is given;
    rounding to 1000 of a unit stays in it."""
    cases = [
        (194e12, None, "194 THz"),
        (1e15, None, "1000 THz"),
        (999.99e9, None, "1000 GHz"),
        (5.22e6, None, "5.22 MHz"),
        (float("inf"), None, "inf THz"),
        (5e3, "MHz", "0.005 MHz"),
        (194e12, "GHz", "1.94e+05 GHz"),
        (-5e9, "MHz", "-5000 MHz"),
        (999_999.0, None, "1000 kHz"),
        (12.3, None, "12.3 Hz"),
        (0.0, None, "0 Hz"),
        (-5e3, None, "-5 kHz"),
        (float("nan"), None, "nan Hz"),
    ]
    for hz, unit, text in cases:
        assert format_frequency(hz, unit) == text, (hz, unit)
