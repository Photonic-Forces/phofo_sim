"""phofo_sim/geom/ring.py, benchmarks/primo2020.py and what they needed of g0: Primo 2020's ring beside an absorber,
as a wedge of 180°/m.

Fast, without a mesh: the absorber's material (ε and its dispersion ω ∂ε/∂ω, at the mode's frequency), the recipe,
the declared thickness, and the photoelastic tensor that turns with the azimuth. Slow (``pytest -m slow``, on the
smoke mesh): the wedge's regions and walls (the rings' surfaces are interfaces, not walls), g0's displacement
extension on the oblique mirror plane (u · n = 0 there, u unchanged in the ring), and g0 at a 20 nm gap against
Primo's moving-mesh finite differences (Zenodo 4066676, fig_2_MB_mod.txt and fig_2_PE_mod.txt).
"""

import numpy as np
import pytest
from ngsolve import CF, Integrate, x, y
from scipy.constants import epsilon_0

from phofo_sim.benchmarks import primo2020
from phofo_sim.geom import registry, ring
from phofo_sim.physics.optomechanics.g0 import Extension

F_20_NM = 199.994e12  # Primo's optical frequency at a 20 nm gap


@pytest.fixture(scope="module")
def model():
    return primo2020.ring_structure(gap=0.02, frequency=F_20_NM).mesh("smoke", quiet=True)


@pytest.mark.slow
def test_the_wedge_has_walls_outside_only(model):
    structure = model.structure
    assert structure.held == ("absorber",) and structure.solid_regions() == ["ring"]
    assert structure.pml is None
    ngmesh = model.mesh.ngmesh
    names = set()
    for face in ngmesh.FaceDescriptors():
        regions = {ngmesh.GetMaterial(d) if d else None for d in (face.domin, face.domout)}
        names.add(face.bcname)
        if face.bcname == "outer":
            assert None in regions, f"an interface {regions} is a wall"
        if regions == {"ring", "air"}:
            assert face.bcname != "outer"
    assert {"outer", "sym_a", "sym_b", "sym_z"} <= names


def test_the_absorber_is_a_dispersive_conductor_and_the_recipe_makes_the_same_ring_again():
    """The absorber's ε and its dispersion at the mode's frequency; the ring declares its full thickness; the recipe
    makes the same structure with the materials given again; an unknown design is named."""
    frequency = 202.677e12  # Primo's mode at a 150 nm gap
    material = primo2020.doped_gaas(frequency)
    loss = 5e4 / (epsilon_0 * 2 * np.pi * frequency)
    assert material.permittivity == pytest.approx(3.46**2 + 1j * loss)  # e^{-iωt}: Im ε > 0 is loss
    assert material.dispersion == pytest.approx(-1j * loss)  # ω ∂ε/∂ω of iσ/(ε₀ω)
    assert material.photoelastic is None
    plain = primo2020.gaas()
    assert plain.permittivity == pytest.approx(3.46**2) and not plain.dispersion
    assert plain.photoelastic[0, 0] == pytest.approx(-0.165) and plain.photoelastic[3, 3] == pytest.approx(-0.072)
    assert plain.photoelastic_frame == "cylindrical" and primo2020.gaas(rotation=2.57).photoelastic_frame == "fixed"
    structure = primo2020.ring_structure(gap=0.15, frequency=frequency)
    assert structure.materials["absorber"].permittivity == material.permittivity
    assert structure.nominal["optics"] == frequency and structure.nominal["mechanics"] == ring.NOMINAL["mechanics"]

    (thickness,) = [f for f in structure.features if f.group == "thickness"]
    ((start, end),) = thickness.segments
    assert end[2] - start[2] == pytest.approx(ring.design("Primo2020").thickness / 2)  # the half above the mirror z
    assert thickness.scale == 2  # so the report shows the full 250 nm

    materials = {"material": structure.materials["ring"], "absorber": structure.materials["absorber"]}
    again = registry.structure_from({**structure.recipe, **materials})
    assert again.recipe == structure.recipe and again.nominal == structure.nominal and again.held == structure.held
    assert again.name == structure.name
    with pytest.raises(KeyError, match="Primo2020"):
        ring.design("Primo2021")


@pytest.mark.slow
def test_the_extension_keeps_u_normal_zero_on_the_oblique_plane(model):
    angle = np.pi / ring.design("Primo2020").m
    normal = np.array([-np.sin(angle), np.cos(angle), 0.0])  # the plane b
    extension = Extension(model, order=2)
    try:
        radial = CF((x, y, 0))  # a breathing motion: symmetric about every plane through the axis
        field = extension.extend(radial)
    finally:
        extension.close()
    mesh = model.mesh
    in_plane = Integrate((field * CF(tuple(normal))) ** 2, mesh, definedon=mesh.Boundaries("sym_b"))
    size = Integrate(field * field, mesh, definedon=mesh.Boundaries("sym_b"))
    assert abs(in_plane) < 1e-20 * abs(size)
    assert abs(size) > 0  # the air beside the ring moves
    error = Integrate((field - radial) * (field - radial), mesh, definedon=mesh.Materials("ring"))
    assert abs(error) < 1e-20
    still = Integrate(field * field, mesh, definedon=mesh.Materials("absorber"))
    assert abs(still) < 1e-20  # the held absorber does not move


@pytest.mark.slow
def test_g0_at_20_nm_against_primo_s_moving_mesh(model):
    from phofo_sim.physics.optomechanics.g0 import g0

    light, sound = primo2020.ring_modes(model, near=F_20_NM, order=3)  # order 2 on this mesh: Q and g_κ 2% off
    assert light[0].frequency.real == pytest.approx(F_20_NM, rel=2e-3)
    assert light[0].Q == pytest.approx(96.59, rel=0.02)
    assert sound[0].frequency.real == pytest.approx(4.09439e9, rel=1e-3)
    row = g0(light, sound, quiet=True, dissipative=True)[0]
    khz = 2 * np.pi * 1e3
    mb, pe = row["g_mb_qnm"] / khz, row["g_pe_qnm"] / khz
    sign = np.sign(pe.real)  # the sign of x is the eigensolver's: Primo's g_omega_PE_MM is 242.443 (their -Re g0)
    # Primo's moving mesh at 20 nm in phofo_sim's convention (g_omega = -their g_omega, g_kappa = their g_kappa)
    assert sign * mb.real == pytest.approx(90.7774, rel=0.02)
    assert sign * -2 * mb.imag == pytest.approx(-75.0681, rel=0.02)
    assert sign * pe.real == pytest.approx(242.443, rel=0.02)
    assert sign * -2 * pe.imag == pytest.approx(13.3212, rel=0.03)  # needs the dispersion term (+6% without)


def test_a_cylindrical_photoelastic_tensor_turns_with_the_azimuth():
    from ngsolve import H1, GridFunction, z
    from ngsolve.meshes import MakeStructured3DMesh

    from phofo_sim.materials import Material
    from phofo_sim.materials.tensors import cubic_voigt_matrix, rotate_voigt_about_z
    from phofo_sim.physics.mechanics.forms import displacement_gradient
    from phofo_sim.physics.optomechanics.g0 import permittivity_change

    mesh = MakeStructured3DMesh(hexes=False, nx=2, ny=2, nz=2)  # the unit cube
    gradient = np.array([[0.3, -0.2, 0.1], [0.05, -0.4, 0.25], [0.15, 0.2, 0.35]])  # any constant ∂u_i/∂x_j
    space = H1(mesh, order=1)
    components = []
    for row in gradient:
        u = GridFunction(space)
        u.Set(row[0] * x + row[1] * y + row[2] * z)
        components.append(u)
    G = displacement_gradient(components)
    cubic = cubic_voigt_matrix(-0.165, -0.140, -0.072)
    turning = Material("turning", 11.97, photoelastic=cubic, photoelastic_frame="cylindrical")
    angle = 30.0
    fixed = Material("fixed", 11.97, photoelastic=rotate_voigt_about_z(cubic, angle))
    point = mesh(0.6 * np.cos(np.radians(angle)), 0.6 * np.sin(np.radians(angle)), 0.5)
    a = np.array(permittivity_change(turning, G)(point)).reshape(3, 3)
    b = np.array(permittivity_change(fixed, G)(point)).reshape(3, 3)
    assert np.abs(b).max() > 0.1
    assert a == pytest.approx(b, abs=1e-12)
    with pytest.raises(ValueError, match="photoelastic_frame"):
        Material("bad", 1.0, photoelastic_frame="spherical")
