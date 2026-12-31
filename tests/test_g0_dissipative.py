"""phofo_sim/physics/optomechanics/g0.py with ``dissipative=True``: the complex coupling of quasinormal modes.

On the three-hole beam of conftest.py, whose optical modes leak (Q 2 and 31), so g_κ is large. Its mechanical modes
have loss of their own (a mechanical PML, Q_m 500 and 820), so they are not real and the phase ambiguity is tested too.
Here: the real g0 is the same with and without the flag, the complex coupling does not depend on the phase of either
mode, and g0 warns on a PML too weak for g_κ and on a PML mesh too coarse for its decay (VALIDATION.md, "Complex
coupling: what g_κ needs"). The finite difference of the complex eigenvalue is in
tests/manual/test_g0_finite_difference.py.

The modes are solved at element order 1, on the smoke mesh, and not taken from conftest.py's three_hole_leaky (order
2): what is checked here holds at any order, and g0's integrals (the shape derivative's rule of order 4, not 6) take a
quarter of the time. The file takes 8 s on one thread, 47 s at order 2. The mechanical frequencies are 12% high, which
the mesh check warns about.
"""

import dataclasses

import numpy as np
import pytest
from ngsolve import GridFunction

from phofo_sim.materials import fastest_sound_speed, slowest_sound_speed
from phofo_sim.mesh.measurements import element_geometry, pml_attenuation, pml_resolution
from phofo_sim.messages import SimulationWarning
from phofo_sim.physics.optomechanics import g0
from phofo_sim.physics.optomechanics.g0 import (
    PHASE_AMBIGUITY_LIMIT,
    PML_ATTENUATION_MIN,
    PML_RESOLUTION_MAX,
    Coupling,
)
from phofo_sim.physics.problem import pml_set
from phofo_sim.physics.thermal.sources import optical_energy
from phofo_sim.results import ModeSet

REAL_KEYS = ("g_mb", "g_pe", "g_mb_surface", "effective_mass", "x_zpf", "symmetry_factor")
COMPLEX_KEYS = ("g_mb_qnm", "g_pe_qnm", "g_mb_surface_qnm", "g_omega", "g_kappa", "g_quadrature")


def rephased(modes, phase):
    """The modes with their fields multiplied by `phase`: new GridFunctions, the fixtures stay as they are."""
    copies = []
    for mode in modes:
        field = GridFunction(mode.field.space)
        field.vec.data = phase * mode.field.vec
        copies.append(dataclasses.replace(mode, field=field))
    return ModeSet(modes.physics, copies, model=modes.model, order=modes.order)


@pytest.fixture(scope="module")
def beam():
    """The three-hole beam of conftest.py, its mechanical modes in the breathing class and its TE-like optical modes,
    at element order 1 (the module): (model, mechanical modes, optical modes). 2 s on one thread."""
    from conftest import BREATHING, three_holes

    from phofo_sim import mechanics, optics
    from phofo_sim.benchmarks import chan2012
    from phofo_sim.geom import nanobeam

    model = nanobeam.cavity(three_holes(), material=chan2012.chan_silicon()).mesh("smoke", quiet=True)
    with pytest.warns(SimulationWarning, match="fewer points per wavelength"):
        sound = mechanics.solve(model, window=(3.0e9, 7.0e9), n_modes=4, symmetry=BREATHING, order=1, quiet=True)
        te_like = {"x": "pec", "y": "pec", "z": "pmc"}
        light = optics.solve(model, near=194e12, n_modes=2, symmetry=te_like, order=1, q_min=0, quiet=True)
    return model, sound[:2], light


@pytest.fixture(scope="module")
def tables(beam):
    """One optical mode with both mechanical modes: the real and the complex g0."""
    _, sound, light = beam
    light = light[:1]
    with pytest.warns(SimulationWarning) as warned:
        complex_ = g0(light, sound, quiet=True, dissipative=True)
    messages = [str(w.message) for w in warned]
    assert any("depends on the moment of the mechanical cycle" in m for m in messages), messages
    assert any("may carry the optical PML's reflection" in m for m in messages), messages  # 2j over 0.5 µm
    assert any("may carry an error of the optical PML's mesh" in m for m in messages), messages  # its silicon
    return light, sound, g0(light, sound, quiet=True), complex_


def test_the_pml_attenuation_and_resolution(beam):
    """pml_attenuation: 2 k Im(α) d over a round trip, k of the wave the PML attenuates least: light in
    the air, the fastest sound wave in the solid. pml_resolution: k Im(α) h, the largest over the PML regions, h the
    mean height of a region's swept prisms and k in its material; linear in the frequency."""
    model = beam[0]
    spec = model.structure.pml
    frequency = 200e12
    expected = 2 * (2 * np.pi * frequency / 299_792_458.0 * 1e-6) * spec.optical_strength.imag * spec.thickness
    assert pml_attenuation(model, "optics", frequency) == pytest.approx(expected, rel=1e-12)
    assert pml_attenuation(model, "optics", frequency) < PML_ATTENUATION_MIN  # so the fixture's g0 warns
    speed = fastest_sound_speed(model.structure.materials["si_pml"])  # the only solid PML region
    expected = 2 * (2 * np.pi * 5e9 / speed * 1e-6) * spec.mechanical_strength.imag * spec.thickness
    assert pml_attenuation(model, "mechanics", 5e9) == pytest.approx(expected, rel=1e-12)

    geometry = element_geometry(model.mesh)
    frequency = 200e12

    def decay(region, wavenumber, strength):
        inside = geometry["region"] == region
        assert geometry["prism"][inside].all()  # swept layers
        return wavenumber * strength.imag * geometry["height"][inside].mean()

    k0 = 2 * np.pi * frequency / 299_792_458.0 * 1e-6
    index = np.sqrt(model.structure.materials["si_pml"].permittivity.real)
    expected = max(decay("pml", k0, spec.optical_strength), decay("si_pml", k0 * index, spec.optical_strength))
    assert pml_resolution(model, "optics", frequency) == pytest.approx(expected, rel=1e-12)
    assert pml_resolution(model, "optics", 2 * frequency) == pytest.approx(2 * expected, rel=1e-12)
    assert pml_resolution(model, "optics", 180e12) > PML_RESOLUTION_MAX  # so the fixture's g0 warns
    speed = slowest_sound_speed(model.structure.materials["si_pml"])
    expected = decay("si_pml", 2 * np.pi * 5e9 / speed * 1e-6, spec.mechanical_strength)
    assert pml_resolution(model, "mechanics", 5e9) == pytest.approx(expected, rel=1e-12)


def test_the_real_g0_is_the_same_with_the_complex_coupling(tables):
    """The flag adds fields and changes none of the others (to round-off: the threads sum in any order). For optical
    modes of Q 2 to 30, g_κ is of the size of g_ω; the lossy mechanical modes make it ambiguous by the share that
    `phase_ambiguity` states, and that share is what the warning is about."""
    light, sound, real, complex_ = tables
    assert not real.dissipative and complex_.dissipative
    assert "dissipative" not in real.settings and complex_.settings["dissipative"] is True
    for row, other in zip(real.rows, complex_.rows):
        assert not set(COMPLEX_KEYS) & set(row)
        for key in REAL_KEYS:
            assert other[key] == pytest.approx(row[key], rel=1e-12, abs=0)
    assert "g_κ" in complex_.table() and "g_κ" not in real.table()

    for row in complex_.rows:
        assert abs(row["g_kappa"]) > 0.1 * abs(row["g_omega"])
        assert row["g_omega"] == pytest.approx((row["g_mb_qnm"] + row["g_pe_qnm"]).real)
        assert row["g_kappa"] == pytest.approx(-2 * (row["g_mb_qnm"] + row["g_pe_qnm"]).imag)
        assert row["phase_ambiguity"] == pytest.approx(2 * abs(row["g_quadrature"]) / abs(row["g_kappa"]))
    assert max(row["phase_ambiguity"] for row in complex_.rows) > PHASE_AMBIGUITY_LIMIT

    # with an empty set of modes, an empty table, with the flag as without (the PML warnings need a frequency)
    assert len(g0(light[:0], sound[:1], quiet=True, dissipative=True)) == 0
    with pytest.warns(SimulationWarning):  # the PML's, as for any optical mode of this beam
        assert len(g0(light[:1], sound[:0], quiet=True, dissipative=True)) == 0


def test_the_complex_coupling_does_not_depend_on_the_phase_of_either_mode(tables):
    """The optical phase cancels (unconjugated numerator and denominator), the mechanical one is taken out."""
    light, sound, _, reference = tables  # one mechanical mode of the two
    with pytest.warns(SimulationWarning):
        turned = g0(rephased(light, np.exp(0.7j)), rephased(sound[:1], np.exp(-2.1j)), quiet=True, dissipative=True)
    for row, expected in zip(turned.rows, reference.rows):
        for key in COMPLEX_KEYS:
            assert row[key] == pytest.approx(expected[key], rel=1e-9, abs=1e-9 * abs(expected["g_mb_qnm"]))
        assert row["phase_ambiguity"] == pytest.approx(expected["phase_ambiguity"], rel=1e-9)


def test_the_in_phase_and_out_of_phase_motions_add_up_to_the_mode(beam):
    """The shifts are linear in the conjugate of u: for w = c u, shifts(w) = shifts(Re w) - i shifts(Im w), and
    shifts(w) = conj(c) shifts(u). Checks the split of `prepare_mechanical`, extension of the parts included."""
    model, sound, light = beam
    optical, mechanical = light[0], sound[0]
    coupling = Coupling.for_modes(light[:1], sound[:1])
    try:
        with pml_set(model.mesh, model.pml("optics")):
            prepared = coupling.prepare_optical(optical)
            motion = coupling.prepare_mechanical(mechanical, dissipative=True)
            whole = coupling.shifts(
                optical.field, prepared, mechanical.field.components, motion["extended"], dissipative=True
            )
            (re, re_v), (im, im_v) = motion["parts"]
            in_phase = coupling.shifts(optical.field, prepared, re.components, re_v, dissipative=True)
            coupling_qnm = coupling.qnm_shifts(optical.field, prepared, re.components, re_v)
            out_of_phase = coupling.shifts(optical.field, prepared, im.components, im_v, dissipative=True)
    finally:
        coupling.close()
    c = motion["phase"]
    assert abs(abs(c) - 1) < 1e-14
    assert 0.01 < motion["phase_residual"] < 0.5  # a mode with a mechanical PML is not real
    assert whole["moving_boundary_qnm"] == whole["moving_boundary"]  # no dispersive material here
    assert in_phase == pytest.approx({**in_phase, **coupling_qnm})  # qnm_shifts alone gives the same
    for key in ("moving_boundary", "photoelastic_qnm", "moving_boundary_surface_qnm", "photoelastic"):
        expected = np.conj(c) * whole[key]
        assert in_phase[key] - 1j * out_of_phase[key] == pytest.approx(expected, rel=1e-10)


def test_a_material_without_photoelastic_constants_can_be_left_out(beam, tables, monkeypatch):
    """As Gold and Aluminium, which have none: g0 raises, and says what to do; with ``photoelastic_regions=[]`` it gives
    the moving boundary as it was, and no photoelastic part."""
    model, sound, light = beam
    plain = tables[3][0]
    for material in model.materials.values():
        monkeypatch.setattr(material, "photoelastic", None)
    with pytest.warns(SimulationWarning), pytest.raises(ValueError, match="leave it out of photoelastic_regions"):
        g0(light[:1], sound[:1], quiet=True, dissipative=True)
    with pytest.warns(SimulationWarning):
        row = g0(light[:1], sound[:1], quiet=True, dissipative=True, photoelastic_regions=[])[0]
    for key in ("g_mb", "g_mb_surface", "g_mb_qnm", "g_mb_surface_qnm"):
        assert row[key] == pytest.approx(plain[key], rel=1e-10, abs=0), key
    assert row["g_pe"] == row["g_pe_qnm"] == 0 and plain["g_pe"] != 0


def test_a_dispersive_material_adds_to_what_the_coupling_is_divided_by(beam, tables):
    """Material.dispersion adds to the denominator of the complex coupling and of the volume form, by its share, and to
    the norm of the real PE and surface terms, by the same factor for both."""
    model, sound, light = beam
    light, sound = light[:1], sound[:1]
    plain = tables[3][0]
    solids = {id(m): m for m in model.materials.values() if m.is_solid}.values()
    try:
        for material in solids:
            material.dispersion = 0.5 * material.permittivity
        with pytest.warns(SimulationWarning):
            row = g0(light, sound, quiet=True, dissipative=True)[0]
        energy = optical_energy(model, light[0])
    finally:
        for material in solids:
            material.dispersion = 0.0
    assert abs(row["dispersion_share"]) > 0.05 and plain["dispersion_share"] == 0
    left = 1 - row["dispersion_share"]
    assert row["g_mb"] == pytest.approx(plain["g_mb"] * left, rel=1e-10, abs=0)
    # Of |E|², which for a leaky mode is not that of E·E; to 1e-5, as `optical_energy` has another quadrature order.
    of_norm = optical_energy(model, light[0]) / energy
    assert 0.9 < of_norm < 0.95
    for key in ("g_pe", "g_mb_surface"):
        assert row[key] == pytest.approx(plain[key] * of_norm, rel=1e-5, abs=0)
    for key in ("g_mb_qnm", "g_pe_qnm", "g_mb_surface_qnm"):
        assert row[key] == pytest.approx(plain[key] * (1 - row["dispersion_share"]), rel=1e-10)
