"""phofo_sim/physics/optics/mode_volume.py: the complex mode volume Ṽ and the shift of a small particle (eq 3 and 4
of Wu, Gurioli & Lalanne, ACS Photonics 8, 1522, 2021).

On the three-hole beam's leaky optical modes (Q 2 to 30, with a PML), which the g0 tests share: identities of the
definition, not a geometry. Against exact answers (the Mie sphere) in tests/manual/test_mie_sphere.py.
"""

import dataclasses

import numpy as np
import pytest
from ngsolve import GridFunction

from phofo_sim.mesh.measurements import _element_regions
from phofo_sim.messages import SimulationWarning
from phofo_sim.physics import optics
from phofo_sim.physics.optics import ModeVolume, sphere_polarizability
from phofo_sim.physics.optomechanics.g0 import Coupling
from phofo_sim.physics.problem import pml_set
from phofo_sim.plotting.modes import _cut_points

# µm, in the model and off its mirror planes (on one a point is on element faces, where the normal E jumps)
POINTS = np.array([[0.05, 0.1, 0.05], [0.45, 0.12, 0.03], [0.3, 0.4, 0.02], [1.0, 0.01, 0.08]])


@pytest.fixture(scope="module")
def leaky(three_hole_leaky):
    """The model, its second-best confined mode (Q 31) and its ModeVolume; the 2j PML of 0.5 µm warns."""
    mode = max(three_hole_leaky, key=lambda m: m.Q)
    with pytest.warns(SimulationWarning, match=r"Im\(1/V\)"):
        volume = ModeVolume(three_hole_leaky.model, mode)
    return three_hole_leaky.model, mode, volume


def test_the_norm_is_the_mass_product_over_every_mirror_image(leaky):
    """N = mass_factor · xᵀ M x: 8 for a mode as optics.solve normalizes it (three mirror planes, no dispersive
    material), the same number as the denominator of the complex g0."""
    model, mode, volume = leaky
    assert model.mass_factor == 8
    assert volume.norm == pytest.approx(8.0, rel=1e-10)
    coupling = Coupling.for_modes(optics_set(model, mode))
    with pml_set(model.mesh, model.pml("optics")):
        denominator = coupling.prepared(mode)["denominator"]
    assert volume.norm == pytest.approx(8 * denominator, rel=1e-12)
    assert volume.dispersion_share == 0


def optics_set(model, mode):
    """A ModeSet of one mode, for Coupling.for_modes."""
    from phofo_sim.results import ModeSet

    return ModeSet("optics", [mode], model=model)


def test_one_over_v_is_permittivity_times_e_dot_e_over_the_norm(leaky):
    """1/Ṽ = ε(r) (E·u)² / N at a point, E unconjugated; isotropic: E·E, the sum over three directions. Ṽ(g r, g u)
    = Ṽ(r, u) for each reflection g of the structure: the point is moved into the model."""
    assert optics.ModeVolume is ModeVolume  # exported
    model, mode, volume = leaky
    located = model.mesh(*POINTS.T)
    field = np.asarray(mode.field(located)).reshape(-1, 3)
    permittivity = np.asarray(volume._permittivity(located)).reshape(-1)
    u = np.array([1.0, 2.0, 0.5])
    expected = permittivity * (field @ (u / np.linalg.norm(u))) ** 2 / volume.norm
    assert np.allclose(volume.inverse(POINTS, 2 * u), expected, rtol=1e-12, atol=0)
    isotropic = volume.inverse(POINTS)
    assert np.allclose(isotropic, sum(volume.inverse(POINTS, e) for e in np.eye(3)), rtol=1e-12, atol=0)
    assert np.allclose(volume.volume(POINTS), 1 / isotropic, rtol=1e-12)
    assert isinstance(volume.inverse(POINTS[0]), complex)
    assert np.isclose(volume.inverse(POINTS[0]), isotropic[0])
    assert not np.allclose(isotropic.imag, 0)  # a leaky mode: E² has a phase
    u = np.array([0.3, 1.0, 0.2])
    for g in model.structure.symmetry_group:
        assert np.allclose(volume.inverse(POINTS @ g.T, g @ u), volume.inverse(POINTS, u), rtol=1e-12)


def test_the_mode_volume_does_not_depend_on_the_phase_of_the_mode(leaky):
    """Ṽ has E² over a norm of E², so a mode times e^{iφ} has the same Ṽ (and V_E)."""
    model, mode, volume = leaky
    field = GridFunction(mode.field.space)
    field.vec.data = np.exp(0.7j) * mode.field.vec
    with pytest.warns(SimulationWarning):  # the PML, as for the fixture
        turned = ModeVolume(model, dataclasses.replace(mode, field=field))
    assert np.allclose(turned.volume(POINTS, (0, 1, 0)), volume.volume(POINTS, (0, 1, 0)), rtol=1e-10)
    assert np.allclose(turned.energy_volume(POINTS), volume.energy_volume(POINTS), rtol=1e-10)


def pml_centroid(model):
    """The centre of an element of the optical PML."""
    regions = _element_regions(model.mesh)
    number = int(np.flatnonzero(np.isin(regions, list(model.pml("optics"))))[0])
    nodes = model.mesh.ngmesh.Elements3D().NumPy()["nodes"][number]
    coordinates = np.array(model.mesh.ngmesh.Coordinates())
    return coordinates[nodes[nodes > 0] - 1].mean(axis=0)


def test_points_in_the_pml_or_outside_the_model_a_mechanical_mode_or_a_foreign_coupling_are_refused(
    leaky, three_hole_beam
):
    model, mode, volume = leaky
    with pytest.raises(ValueError, match="in the PML"):
        volume.inverse(pml_centroid(model))
    with pytest.raises(ValueError, match="outside the model"):
        volume.inverse((100.0, 0.0, 0.0))
    with pytest.raises(ValueError, match="cannot be 0"):
        volume.inverse(POINTS[0], (0, 0, 0))
    _, sound = three_hole_beam
    with pytest.raises(ValueError, match="optical mode"):
        ModeVolume(model, sound[0])
    other = Coupling(model, 2, 6, 6)  # the rule of order 6, for elements of order 2
    with pytest.raises(ValueError, match="another Model"):
        ModeVolume(model, mode, coupling=other)


def test_the_shift_is_eq_4_and_its_linewidth_part_is_the_papers(leaky):
    """Δω̃ = -ω̃ α / (2Ṽ); for a real α, Δκ = ω α [Im(1/Ṽ) - Re(1/Ṽ) / (2Q)] (the paper, below eq 4); the
    perturbed frequency is f + Δω̃/2π and its Q follows."""
    model, mode, volume = leaky
    alpha = sphere_polarizability(0.02, 12.1)
    assert alpha == pytest.approx(4 * np.pi * 0.02**3 * 11.1 / 14.1)
    shift = volume.shift(POINTS, alpha, (0, 1, 0))
    inverse = volume.inverse(POINTS, (0, 1, 0))
    omega = 2 * np.pi * mode.frequency
    assert np.allclose(shift.complex_shift, -omega * alpha * inverse / 2, rtol=1e-12)
    assert np.allclose(shift.frequency_shift, shift.complex_shift.real / (2 * np.pi), rtol=1e-12)
    papers = omega.real * alpha * (inverse.imag - inverse.real / (2 * mode.Q))
    assert np.allclose(shift.linewidth_shift, papers, rtol=1e-12)
    perturbed = mode.frequency + shift.complex_shift / (2 * np.pi)
    assert np.allclose(shift.frequency, perturbed)
    assert np.allclose(shift.quality_factor, perturbed.real / (2 * np.abs(perturbed.imag)))
    one = volume.shift(POINTS[0], alpha, (0, 1, 0))
    assert isinstance(one.quality_factor, float) and one.complex_shift == pytest.approx(shift.complex_shift[0])


def test_the_energy_volume_and_the_volume_in_cubic_wavelengths(leaky):
    """V_E = ∫ ε |E|² / (ε(r) |E·u|²) with the integral outside the PML; Ṽ / (λ/n)³ with n of the material at the
    point (silicon, then air)."""
    model, mode, volume = leaky
    located = model.mesh(*POINTS.T)
    field = np.asarray(mode.field(located)).reshape(-1, 3)
    permittivity = np.real(np.asarray(volume._permittivity(located)).reshape(-1))
    expected = volume.energy / (permittivity * np.abs(field[:, 1]) ** 2)
    assert np.allclose(volume.energy_volume(POINTS, (0, 1, 0)), expected, rtol=1e-12)
    cubic = volume.cubic_wavelengths(POINTS, (0, 1, 0))
    assert np.allclose(cubic, volume.volume(POINTS, (0, 1, 0)) / (volume.wavelength / np.sqrt(permittivity)) ** 3)
    assert volume.wavelength == pytest.approx(299.792458 / (mode.frequency.real / 1e12), rel=1e-12)
    assert volume.cubic_wavelengths(POINTS[0], index=2.0) == pytest.approx(
        volume.volume(POINTS[0]) / (volume.wavelength / 2) ** 3
    )


def test_the_cut_is_one_over_v_on_the_field_cut_without_the_pml(leaky):
    """ModeVolume.cut: ε (E·u)² / N on field_cut's points, unfolded the same, the PML's triangles left out."""
    model, mode, volume = leaky
    plane = ("z", 0.05)
    xy, triangles, inverse = volume.cut(plane, (0, 1, 0), points=60)
    assert triangles.max() < len(xy) and len(np.unique(triangles)) == len(xy)
    assert xy[:, 0].min() < 0 and xy[:, 1].min() < 0  # unfolded across x = 0 and y = 0
    # the centre of each triangle is inside the element it was cut from (folded into the model): none in the PML
    centres = np.abs(xy[triangles].mean(axis=1))
    located = model.mesh(*np.column_stack([centres, np.full(len(centres), plane[1])]).T)
    assert not np.isin(_element_regions(model.mesh)[located["nr"]], list(model.pml("optics"))).any()
    # Not unfolded, the cut is field_cut's points outside the PML, in their order, with ε of each point's element.
    xy_all, triangles_all, meshpoints, numbers, _ = _cut_points(model, mode, plane, 60)
    regions = _element_regions(model.mesh)[numbers]
    permittivity = np.array([model.materials[r].permittivity for r in regions])
    field = np.asarray(mode.field(meshpoints)).reshape(-1, 3)
    outside = ~np.isin(regions, list(model.pml("optics")))
    used = np.unique(triangles_all[outside[triangles_all].all(axis=1)])
    folded_xy, _, folded = volume.cut(plane, (0, 1, 0), points=60, unfold=False)
    assert np.array_equal(folded_xy, xy_all[used])
    assert np.allclose(folded, (permittivity * field[:, 1] ** 2 / volume.norm)[used], rtol=1e-12, atol=0)
    assert len(xy) == 4 * len(folded_xy)  # unfolded across x = 0 and y = 0: four copies


def test_plot_mode_volume_draws_re_and_im_of_one_over_v_per_plane(leaky):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from phofo_sim.plotting import plot_mode_volume

    _, _, volume = leaky
    figure = plot_mode_volume(volume, planes=[("z", 0.05), ("y", 0.01)], polarization=(0, 1, 0), points=40)
    titles = [ax.get_title(loc="left") for ax in figure.axes if ax.get_title(loc="left")]
    assert len(titles) == 4
    assert titles[0].startswith("Re(1/Ṽ) at z = 50 nm, u = (0, 1, 0)") and titles[1].startswith("Im(1/Ṽ)")
    plt.close(figure)
