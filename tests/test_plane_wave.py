"""driven.plane_wave: the source, its background field, its symmetry class, what it refuses, and the absorbed density
and the cross sections of a field that is known. No solve here.

A sphere against Mie is a FEM solve: tests/manual/test_plane_wave_sphere.py at the benchmark's smoke level, and the
benchmark itself benchmarks/mie_absorption.py (``pytest -m slow`` in test_benchmarks.py).
"""

from __future__ import annotations

from types import SimpleNamespace

import numpy as np
import pytest

from phofo_sim import driven
from phofo_sim.materials import Isotropic, Silicon

SPEED_OF_LIGHT = 299_792_458.0  # m/s
VACUUM_IMPEDANCE = 376.730313412  # Ω
VACUUM_PERMITTIVITY = 8.8541878128e-12  # F/m


def test_a_plane_wave_refuses_what_it_cannot_be():
    """A zero direction, a polarization along it, a lossy background or substrate, oblique incidence on a substrate;
    a metal is no background (no wave travels in it, and I₀ would be 0), and a lossy substrate says what to give;
    the cross sections need a plane wave."""
    with pytest.raises(ValueError, match="must not be zero"):
        driven.plane_wave((0, 0, 0))
    with pytest.raises(ValueError, match="not perpendicular"):
        driven.plane_wave((0, 0, 1), (1, 0, 1))
    with pytest.raises(ValueError, match="background must be lossless"):
        driven.plane_wave(background=2.0 + 0.1j)
    with pytest.raises(ValueError, match="background must be lossless"):
        driven.plane_wave(background=Isotropic("lossy", permittivity=2.0 + 0.1j))
    with pytest.raises(NotImplementedError, match="normal incidence"):
        driven.plane_wave((0, 1, -1), (1, 0, 0), substrate=2.0)
    wave = driven.plane_wave((0, 0, 2), (3, 0, 0), background=1.77)
    assert np.allclose(wave.direction, (0, 0, 1)) and np.allclose(wave.polarization, (1, 0, 0))
    assert wave.intensity() == pytest.approx(0.5 * np.sqrt(1.77) / VACUUM_IMPEDANCE, rel=1e-9)
    with pytest.raises(ValueError, match="background must have a permittivity above 0"):
        driven.plane_wave(background=-4.0)
    with pytest.raises(ValueError, match="substrate must have a permittivity above 0"):
        driven.plane_wave((0, 0, -1), substrate=0.0)
    with pytest.raises(ValueError, match="substrate must be lossless.*real part"):
        driven.plane_wave((0, 0, -1), substrate=Silicon(wavelength=0.8, thermal=None))  # Green: 13.5 + 0.04i
    with pytest.raises(ValueError, match="plane wave"):
        driven.cross_sections(SimpleNamespace(source=None))


def test_the_intensity_is_that_of_the_medium_the_wave_comes_from():
    """I₀ = ½ n ``|E₀|²`` / Z₀ with n of the water for a wave from above, of the glass for one from below."""
    from_above = driven.plane_wave((0, 0, -1), (1, 0, 0), background=1.77, substrate=2.25)
    from_below = driven.plane_wave((0, 0, 1), (1, 0, 0), background=1.77, substrate=2.25, amplitude=2.0)
    assert from_above.intensity() == pytest.approx(0.5 * np.sqrt(1.77) / VACUUM_IMPEDANCE, rel=1e-9)
    assert from_below.intensity() == pytest.approx(0.5 * 1.5 * 2.0**2 / VACUUM_IMPEDANCE, rel=1e-9)


def test_the_symmetry_class_follows_the_polarization():
    model = SimpleNamespace(mirrors=("x", "y"))
    assert driven.plane_wave((0, 0, 1), (1, 0, 0)).symmetry_class(model) == {"x": "pec", "y": "pmc"}
    assert driven.plane_wave((0, 0, -1), (0, 1, 0)).symmetry_class(model) == {"x": "pmc", "y": "pec"}
    with pytest.raises(ValueError, match="crosses the mirror plane x"):
        driven.plane_wave((1, 0, 0), (0, 0, 1)).symmetry_class(model)
    with pytest.raises(ValueError, match="neither along"):
        driven.plane_wave((0, 0, 1), (1, 1, 0)).symmetry_class(model)


def _at(cf, mesh, point):
    return np.array(cf(mesh(*point)))


@pytest.fixture(scope="module")
def box():
    """A box of a few tetrahedra, to evaluate coefficient functions in."""
    from netgen.occ import Box, OCCGeometry, Pnt
    from ngsolve import Mesh

    return Mesh(OCCGeometry(Box(Pnt(-1, -1, -1), Pnt(1, 1, 1))).GenerateMesh(maxh=1.0))


def test_the_fresnel_field_is_continuous_with_its_derivative_across_the_interface(box):
    """From above and from below: E and H (∝ dE/dz at normal incidence) continuous, |t| = 2 n₁ / (n₁ + n₂)."""
    for direction in ((0, 0, -1), (0, 0, 1)):
        check_fresnel_field(box, direction)


def check_fresnel_field(box, direction):
    frequency, z0, h = 300e12, 0.2, 1e-6
    wave = driven.plane_wave(direction, (0, 1, 0), background=1.33**2, substrate=2.25, interface=z0)
    field = wave.incident(frequency)
    below, above = _at(field, box, (0.1, 0.1, z0 - h)), _at(field, box, (0.1, 0.1, z0 + h))
    assert np.allclose(below, above, atol=1e-5)
    slope = [
        (_at(field, box, (0.1, 0.1, z + h)) - _at(field, box, (0.1, 0.1, z - h))) / (2 * h)
        for z in (z0 - 3 * h, z0 + 3 * h)
    ]
    assert np.allclose(slope[0], slope[1], rtol=1e-4)  # H, ∝ dE/dz at normal incidence, is continuous
    # beyond the interface the wave is transmitted, t = 2 n₁ / (n₁ + n₂) of the amplitude, n₁ the side it comes from
    n1, n2 = (1.5, 1.33) if direction[2] > 0 else (1.33, 1.5)
    beyond = z0 + 0.5 * direction[2]
    assert abs(_at(field, box, (0, 0, beyond))[1]) == pytest.approx(2 * n1 / (n1 + n2), rel=1e-9)


def test_the_wave_travels_along_its_direction(box):
    """With exp(-iωt) the phase grows along the direction of travel: a quarter of a wavelength on, E is i E; up and
    down.

    The complex conjugate of the field (the wave running backwards) is as continuous across an interface and has
    the same ``|t|``; a sphere absorbs the same from it. Only the phase tells them apart.
    """
    for sign in (1, -1):
        check_travel(box, sign)


def check_travel(box, sign):
    frequency = 300e12
    quarter = 0.25 * SPEED_OF_LIGHT / frequency * 1e6  # µm: a quarter of the vacuum wavelength
    wave = driven.plane_wave((0, 0, sign), (1, 0, 0), background=1.77)
    field = wave.incident(frequency)
    here, ahead = (_at(field, box, (0.1, 0.2, z))[0] for z in (0.0, sign * quarter / np.sqrt(1.77)))
    assert ahead / here == pytest.approx(1j, abs=1e-9)
    # on a substrate: the phase is 0 at the interface; the transmitted wave runs on from there, and on the side the
    # wave comes from the incident wave (-i a quarter wavelength before) meets the reflected one (+i r)
    z0 = 0.2
    n1, n2 = (1.5, 1.33) if sign > 0 else (1.33, 1.5)
    r, t = (n1 - n2) / (n1 + n2), 2 * n1 / (n1 + n2)
    layered = driven.plane_wave((0, 0, sign), (0, 1, 0), background=1.33**2, substrate=2.25, interface=z0)
    field = layered.incident(frequency)
    assert _at(field, box, (0, 0, z0 + sign * quarter / n2))[1] == pytest.approx(1j * t, abs=1e-9)
    assert _at(field, box, (0, 0, z0 - sign * quarter / n1))[1] == pytest.approx(-1j * (1 - r), abs=1e-9)


def test_on_a_substrate_of_the_medium_the_field_is_the_homogeneous_one(box):
    layered = driven.plane_wave((0, 0, -1), (1, 0, 0), background=1.77, substrate=1.77, interface=0.0)
    homogeneous = driven.plane_wave((0, 0, -1), (1, 0, 0), background=1.77)
    for point in [(0.1, 0.2, -0.7), (0.3, 0.1, 0.4)]:
        assert np.allclose(_at(layered.incident(3e14), box, point), _at(homogeneous.incident(3e14), box, point))


@pytest.fixture(scope="module")
def blocks():
    """Four unit cubes: "medium" above "substrate" (z = 0 between them), and beside each its "PML" (x from 1 to 2)."""
    from netgen.occ import Box, Glue, OCCGeometry, Pnt
    from ngsolve import Mesh

    corners = {"medium": (0, 0), "substrate": (0, -1), "pml_medium": (1, 0), "pml_substrate": (1, -1)}
    cubes = [Box(Pnt(x, 0, z), Pnt(x + 1, 1, z + 1)).mat(name) for name, (x, z) in corners.items()]
    return Mesh(OCCGeometry(Glue(cubes)).GenerateMesh(maxh=1.0))


def _model(mesh, mass_factor=1, **permittivities):
    """What a plane wave reads of a Model: its mesh, the ε of its regions, and which of them are the PML."""
    materials = {region: SimpleNamespace(permittivity=value) for region, value in permittivities.items()}
    pml = {region: None for region in permittivities if region.startswith("pml")}
    return SimpleNamespace(
        mesh=mesh,
        materials=materials,
        mass_factor=mass_factor,
        pml=lambda physics: pml,
        optical_regions=lambda: list(permittivities),
    )


def test_the_pml_must_be_the_background_on_its_own_side_of_the_interface(blocks):
    water, glass = 1.77, 2.25
    model = _model(blocks, medium=water, substrate=glass, pml_medium=water, pml_substrate=glass)
    wave = driven.plane_wave((0, 0, -1), (1, 0, 0), background=water, substrate=glass, interface=0.0)
    wave.check(model)  # as it should be
    with pytest.raises(ValueError, match="PML region 'pml_medium' has ε = 1, not the background's"):
        wave.check(_model(blocks, medium=water, substrate=glass, pml_medium=1.0, pml_substrate=glass))
    # the interface given is not where the model's materials change: half a µm too high, or too low
    high = driven.plane_wave((0, 0, -1), (1, 0, 0), background=water, substrate=glass, interface=0.5)
    with pytest.raises(ValueError, match="'pml_medium' .* reaches down to z = .* µm, below the interface at z = 0.5"):
        high.check(model)
    low = driven.plane_wave((0, 0, -1), (1, 0, 0), background=water, substrate=glass, interface=-0.5)
    with pytest.raises(ValueError, match="'pml_substrate' .* reaches up to z = .* µm, above the interface at z = -0.5"):
        low.check(model)
    # the two PML regions with each other's material
    with pytest.raises(ValueError, match="'pml_medium' has the ε of the substrate"):
        wave.check(_model(blocks, medium=water, substrate=glass, pml_medium=glass, pml_substrate=water))
    # without an interface in the background there are no sides: a homogeneous one, or a substrate of the medium
    everywhere = _model(blocks, medium=water, substrate=water, pml_medium=water, pml_substrate=water)
    driven.plane_wave(background=water).check(everywhere)
    driven.plane_wave((0, 0, -1), background=water, substrate=water, interface=0.5).check(everywhere)


def test_a_known_field_gives_the_absorbed_density_and_the_cross_sections(blocks):
    """With no scattered field (the first Born approximation) every integral is known.

    A lossy cube of 1 µm³ in a wave of ``|E|`` = E₀: q = ½ ω ε₀ Im ε E₀² in the cube, and σ_abs = σ_ext = k Im ε V / n
    for the full structure (here two mirror images), σ_sca = 0. It pins the ½ ω ε₀, the µm³ and µm², the images
    and the intensity in a medium of index n, which a sphere against Mie only pins together.
    """
    from ngsolve import CF

    water, cube, frequency, amplitude = 1.77, 2.0 + 0.5j, 3e14, 3.0
    model = _model(blocks, mass_factor=2, medium=water, substrate=cube, pml_medium=water, pml_substrate=water)
    wave = driven.plane_wave((0, 0, 1), (1, 0, 0), background=water, amplitude=amplitude)
    response = SimpleNamespace(
        source=wave,
        model=model,
        order=1,
        frequencies=np.array([frequency], dtype=complex),
        field=lambda i: CF((0, 0, 0)),
        dispersive=False,
        model_at=lambda i: model,
    )
    point = (0.4, 0.5, -0.3)  # in the cube
    assert _at(driven.total_field(response, 0), blocks, point) == pytest.approx(
        _at(wave.incident(frequency), blocks, point)
    )
    q = 0.5 * 2 * np.pi * frequency * VACUUM_PERMITTIVITY * 0.5 * amplitude**2  # W/m³
    assert _at(driven.absorbed_density(response, 0), blocks, point) == pytest.approx(q, rel=1e-8)
    assert _at(driven.absorbed_density(response, 0), blocks, (0.4, 0.5, 0.3)) == 0.0  # in the water
    sigma = driven.cross_sections(response)
    k = 2 * np.pi * frequency / SPEED_OF_LIGHT * 1e-6  # µm⁻¹
    expected = 2 * k * 0.5 * 1.0 / np.sqrt(water)  # µm²: two images of k Im ε V / n
    assert sigma["absorption"][0] == pytest.approx(expected, rel=1e-8)
    assert sigma["extinction"][0] == pytest.approx(expected, rel=1e-8)
    assert sigma["scattering"][0] == pytest.approx(0.0, abs=1e-8 * expected)
