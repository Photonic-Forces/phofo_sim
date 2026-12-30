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


def test_what_a_region_stores_and_absorbs():
    """Re[ε + ω ∂ε/∂ω] and Im ε at the real frequency, of the ε a mode was solved with: 2 (ω_p/ω)² of a Drude metal is
    the electrons'. In the e^{+iωt} convention (Im ω > 0) an ε with Im ε < 0 absorbs."""
    from phofo_sim.materials import Air, DrudeModel, Isotropic
    from phofo_sim.physics.optics.outcoupling import _permittivities

    data, frequency = DrudeModel(1.0, 1e15, 1e12), 500e12 - 5e12j
    model = SimpleNamespace(materials={"metal": Isotropic(permittivity=-3 + 0.1j), "air": Air()})
    mode = SimpleNamespace(frequency=frequency, permittivities={"metal": data.at(frequency)})
    stored, absorbing = _permittivities(model, mode, ["metal", "air"], 1.0)
    assert stored["metal"] == pytest.approx(1 + 4, rel=1e-3) and list(absorbing) == ["metal"]
    assert absorbing["metal"] == pytest.approx(data.at(500e12)[0].imag, rel=0.05)
    # an ordinary mode: the one ε of the material, the same at every frequency
    mode = SimpleNamespace(frequency=frequency)
    assert _permittivities(model, mode, ["metal"], 1.0) == ({"metal": -3.0}, {"metal": 0.1})
    assert _permittivities(model, mode, ["metal"], -1.0)[1] == {"metal": -0.1}


def test_the_table_names_the_absorbed_power():
    r = LossRates(F, {"-x": 2.0e10, "absorbed in particle": 1.0e10})
    assert "from the outgoing and absorbed power" in r.table()
    assert r.without("absorbed in particle") == pytest.approx(r.kappa * 2 / 3)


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


@pytest.mark.slow
def test_a_standing_wave_in_a_dispersive_metal_loses_what_leaves_and_what_is_absorbed():
    """The same field in a Drude medium with ε(ω) = 3.34: the flux and the absorption add up to κ, and the absorption is
    that of the electrons, whose energy ¼ ε₀ (ω_p/|ω + iγ|)² |E|² is lost at 2γ. Without ω ∂ε/∂ω the sum is 1.5 κ."""
    from ngsolve import CF, GridFunction, HCurl, cos, x

    from phofo_sim.materials import Drude
    from phofo_sim.physics.optics.outcoupling import DEFAULT_RAMP, loss_rates
    from phofo_sim.units import SPEED_OF_LIGHT, VACUUM_PERMEABILITY, VACUUM_PERMITTIVITY

    plasma, damping, frequency = 2.5e14, 4e12, 194e12 - 2e12j
    metal = Drude(5.0, plasma, damping, wavelength=1.545)
    structure = _air_box()
    structure.materials.update(air=metal, pml=metal)
    model = structure.mesh("smoke", quiet=True)
    values = metal.optical_data.at(frequency)
    k = 2 * np.pi * frequency * np.sqrt(values[0]) / (SPEED_OF_LIGHT * 1e6)  # 1/µm
    field = GridFunction(HCurl(model.mesh, order=3, complex=True))
    field.Set(CF((0, cos(k * x), 0)))
    mode = SimpleNamespace(physics="optics", frequency=frequency, field=field, permittivities={"air": values})
    r = loss_rates(model, mode)
    assert set(r.parts) == {"+x", "+y", "+z", "absorbed in air"}
    assert r.kappa_flux == pytest.approx(r.kappa, rel=1e-3)

    along = np.linspace(0, 1.2, 4001)
    u = np.clip((along - 1.2) / DEFAULT_RAMP + 1, 0, 1)
    weight, omega = 1 - 3 * u**2 + 2 * u**3, 2 * np.pi * frequency
    electrons = plasma**2 / abs(frequency + 1j * damping) ** 2
    electric = VACUUM_PERMITTIVITY * abs(np.cos(k * along)) ** 2
    magnetic = abs(k * 1e6 * np.sin(k * along) / omega) ** 2 / VACUUM_PERMEABILITY
    energy = np.trapezoid(weight * ((5 + electrons) * electric + magnetic) / 4, along)
    lost = np.trapezoid(weight * 2 * np.pi * damping * electrons * electric / 2, along)
    assert r["absorbed in air"] == pytest.approx(lost / energy, rel=2e-3)


@pytest.mark.slow
def test_a_plasmon_radiates_and_absorbs_as_the_mie_poles_say():
    """The dipole plasmon of a Drude sphere of radius 20 nm (Q 39), solved with ε at its own frequency. What it radiates is κ of
    the exact pole without damping, 2π 5.58 THz, and what it absorbs the rest of the κ with damping, 2π 9.54 THz: 25 s."""
    from netgen.occ import Glue, Pnt, Sphere

    import phofo_sim as ps
    from phofo_sim import optics
    from phofo_sim.benchmarks import plasmon_modes
    from phofo_sim.geom import primitives as P
    from phofo_sim.materials import Drude, Vacuum

    radius, inner, pml = 0.02, 0.15, 0.3
    metal, lossless = (Drude(1.0, 1.0326e15, damping, wavelength=0.515) for damping in (1e13, 0.0))
    exact, radiating = (plasmon_modes.sphere_pole(m.optical_data, radius, 582e12 - 5e12j) for m in (metal, lossless))
    box, whole = P.box((0, 0, 0), (inner,) * 3), P.box((0, 0, 0), (inner + pml,) * 3)
    sphere = Sphere(Pnt(0, 0, 0), radius) * box
    shape = Glue([sphere.mat("particle"), (box - sphere).mat("air"), (whole - box).mat("pml")])
    P.name_outside_faces(shape, mirrors=("x", "y", "z"), outer=dict.fromkeys("xyz", inner + pml))
    structure = ps.Structure(
        shape,
        {"particle": metal, "air": Vacuum(), "pml": Vacuum()},
        mirrors=("x", "y", "z"),
        pml=ps.PMLSpec(regions=("pml",), thickness=pml, start=(inner,) * 3),
        nominal={"optics": exact.real},
        zones={"particle": 0.01, "air": 0.05, "pml": 0.12},
        name="metal sphere in a box",
    )
    model = structure.mesh("smoke", quiet=True)
    along_z = {"x": "pmc", "y": "pmc", "z": "pec"}
    options = dict(symmetry=along_z, order=3, q_min=0, quiet=True)
    (mode,) = optics.solve(model, near=exact.real, n_modes=1, dispersive=True, **options)
    assert mode.frequency == pytest.approx(exact, rel=1e-3)
    r = optics.outcoupling.loss_rates(model, mode, ramp=0.12)
    assert r.kappa_flux == pytest.approx(r.kappa, rel=2e-3)
    assert r["absorbed in particle"] == pytest.approx(4 * np.pi * (radiating - exact).imag, rel=0.02)
    assert r["+x"] + r["+y"] + r["+z"] == pytest.approx(-4 * np.pi * radiating.imag, rel=0.04)
