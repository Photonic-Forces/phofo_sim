"""phofo_sim/physics/optics/outcoupling.py: the table of a mode's loss rates, the channels' checks, and (slow) the
split of κ on a standing wave whose flux is known."""

from types import SimpleNamespace

import numpy as np
import pytest

from phofo_sim.physics.optics.outcoupling import WALLS, Channel, LossRates

F = 194.1234e12 - 2.5e9j  # Hz: κ = 4π |Im f| = 3.14e10 rad/s, Q = 38825


def rates() -> LossRates:
    return LossRates(F, {"waveguide": 2.0e10, "-x": 1.0e10, "+y": 1.0e9, "+z": 0.0})


def test_kappa_share_and_q():
    """And `without` scales the parts left to the eigenfrequency; a lossless mode."""
    r = rates()
    assert r.kappa == pytest.approx(4 * np.pi * 2.5e9)
    assert r.kappa_flux == pytest.approx(3.1e10)
    assert r.Q == pytest.approx(F.real / (2 * 2.5e9))
    assert r["waveguide"] == 2.0e10
    assert r.share("waveguide") == pytest.approx(2.0 / 3.1)
    assert sum(r.share(name) for name in r.parts) == pytest.approx(1.0)
    # the intrinsic loss: the share of the flux that does not go into the waveguide, times κ from the eigenfrequency
    assert r.without("waveguide") == pytest.approx(r.kappa * 1.1 / 3.1)
    assert r.without() == pytest.approx(r.kappa)
    assert r.without(*r.parts) == pytest.approx(0.0, abs=1e-6)
    with pytest.raises(ValueError, match="No part"):
        r.without("fiber")
    lossless = LossRates(194e12 + 0j, {"-x": 0.0, "+x": 0.0})
    assert lossless.kappa == 0 and lossless.Q == np.inf
    assert lossless.share("-x") == 0.0
    assert lossless.table().splitlines()[1] == "f = 194.0000 THz, lossless"


def test_table():
    """And the units of a rate: κ/2π in GHz at most (2 THz shown as 2000 GHz), then MHz, kHz and Hz, negative ones
    too."""
    lines = rates().table().splitlines()
    assert lines[0] == "mesh: unknown"
    assert lines[1] == (
        "f = 194.1234 THz, Q = 3.882e+04: κ/2π = 5 GHz from the eigenfrequency, 4.934 GHz from the outgoing power "
        "(98.7%)"
    )
    assert lines[3].split() == ["waveguide", "3.183", "GHz", "64.5%", "6.099e+04"]
    assert lines[6].split() == ["+z", "0", "Hz", "0.0%", "inf"]  # no power: Q alone is infinite
    assert str(rates()) == rates().table()
    r = LossRates(194e12 - 1e12j, {"a": 2 * np.pi * 2e12, "b": 2 * np.pi * 3.2e6, "c": 2 * np.pi * 12.5e3, "d": -6.0})
    table = r.table()
    for text in ("2000 GHz", "3.2 MHz", "12.5 kHz", "-0.9549 Hz"):
        assert text in table


def test_channel_checks():
    assert WALLS == ("-x", "+x", "-y", "+y", "-z", "+z")
    Channel("-x", (0.5, 0.0), 0.6)
    with pytest.raises(ValueError, match="side must be one of"):
        Channel("x", (0.5, 0.0), 0.6)
    with pytest.raises(ValueError, match="positive"):
        Channel("+y", (0.5, 0.0), 0.0)


# ------------------------------------------------------------------------------------------------------- slow


def _air_box():
    """An air box 0-1.2 µm in x, 0-0.6 in y and z (mirrors at 0), with a 0.4 µm PML beyond each."""
    from netgen.occ import Glue

    import phofo_sim as ps
    from phofo_sim.geom import primitives as P

    inner, pml = (1.2, 0.6, 0.6), 0.4
    air = P.box((0, 0, 0), inner)
    whole = P.box((0, 0, 0), tuple(a + pml for a in inner))
    shape = Glue([air.mat("air"), (whole - air).mat("pml")])
    P.name_outside_faces(shape, mirrors=("x", "y", "z"), outer={a: inner[i] + pml for i, a in enumerate("xyz")})
    return ps.Structure(
        shape,
        {"air": ps.materials.Air(), "pml": ps.materials.Air()},
        mirrors=("x", "y", "z"),
        pml=ps.PMLSpec(regions=("pml",), thickness=pml, start=inner),
        nominal={"optics": 194e12},
        name="air box",
    )


@pytest.mark.slow
def test_a_standing_wave_leaves_through_the_wall_it_runs_into():
    """E = ŷ cos(kx), k = 2πf/c at a complex frequency, solves Maxwell's equations in vacuum, so ∇·S = κ w holds
    exactly, and no power crosses the mirror planes (H_z = 0 at x = 0; S has no y or z component): the flux through
    the band before the +x wall, over the stored energy, is κ = 4π |Im f|, and none goes through +y and +z. (A
    travelling wave exp(ikx) would not do: its power comes in through the mirror plane x = 0.) The field is set, not
    solved: 5 s, most of it the mesh."""
    from ngsolve import CF, GridFunction, HCurl, cos, x

    from phofo_sim.physics.optics.outcoupling import loss_rates
    from phofo_sim.units import SPEED_OF_LIGHT

    model = _air_box().mesh("smoke", quiet=True)
    frequency = 194e12 - 2e12j  # Q = 48.5: a strongly decaying field, so that its growth along x is resolved
    k = 2 * np.pi * frequency / (SPEED_OF_LIGHT * 1e6)  # 1/µm
    space = HCurl(model.mesh, order=3, complex=True)
    field = GridFunction(space)
    field.Set(CF((0, cos(k * x), 0)))
    mode = SimpleNamespace(physics="optics", frequency=frequency, field=field)
    channel = {"middle": Channel("+x", (0.0, 0.0), 0.3)}
    r = loss_rates(model, mode, channel)
    assert set(r.parts) == {"middle", "+x", "+y", "+z"}
    assert r.kappa_flux == pytest.approx(r.kappa, rel=1e-3)
    assert abs(r["+y"]) + abs(r["+z"]) < 1e-3 * r.kappa
    # The flux is uniform in y and z, and counted with the weights of the +y and +z walls, which fall from 1 to 0
    # over their last 0.3 µm (to 1/2 on average): the quarter disc of radius 0.3 at the axis, all of it at weight 1,
    # takes π 0.3² / 4 of the wall's (0.3 + 0.3 / 2)².
    assert r.share("middle") == pytest.approx(np.pi * 0.09 / 4 / 0.45**2, rel=0.03)
