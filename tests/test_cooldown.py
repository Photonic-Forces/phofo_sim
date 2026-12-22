"""The stress of a cooldown (mechanics.Cooldown, release(model, cooldown=...)): the mismatch of each layer's α(T)
against the substrate's, relaxed, with the layers put down in stages.

Exact answers:
* a free block of one material carries no stress and contracts by its mismatch;
* a bilayer cantilever bends as Timoshenko's bimetal strip (J. Opt. Soc. Am. 11, 233 (1925));
* a laterally uniform stack on a substrate (a periodic cell) carries in each layer −E/(1 − ν) ε* in plane, from
  its own stress-free temperature, staged or not;
* a layer put down on a strained surface, with no mismatch after it is put down, carries no stress (staged).
The α(T) here are made up, so that the mismatches are round numbers whatever the measured curves are.
"""

import numpy as np
import pytest
from small_models import block_eighth, cantilever, mesh_of

import phofo_sim as ps
from phofo_sim import mechanics
from phofo_sim.geom import layered
from phofo_sim.geom import primitives as P
from phofo_sim.materials import Isotropic, Silicon, silicon_expansions
from phofo_sim.physics.mechanics.records import prestress_from_record, prestress_record

MISMATCH = -1e-3  # the layer contracts 0.1 % more than silicon between room temperature and 4 K
COLD = 4.0
E_LAYER, NU_LAYER = 70e9, 0.35


def layer_expansion(T):
    """α(T) of a made-up layer: silicon's plus a constant, so that it contracts by MISMATCH more from 293.15 to 4 K."""
    return silicon_expansions(T) - MISMATCH / (293.15 - COLD)


def stepped(extra, above):
    """α(T): silicon's, plus `extra` above the temperature `above` only."""
    return lambda T: silicon_expansions(T) + extra * (np.asarray(T) > above)


SILICON = Isotropic("Si (isotropic)", E=170e9, nu=0.28, rho=2329, thermal_expansion=silicon_expansions)
LAYER = Isotropic("layer", E=E_LAYER, nu=NU_LAYER, rho=2700, thermal_expansion=layer_expansion)

# ------------------------------------------------------------------------------------------------- the mismatch


def test_the_mismatch_is_the_integral_of_the_difference_of_alpha():
    """From each region's own stress-free temperature; none in the substrate's own material."""
    cooldown = mechanics.Cooldown(to=COLD)
    assert np.allclose(cooldown.mismatch("layer", LAYER), [MISMATCH] * 3 + [0] * 3, rtol=1e-6)
    assert not np.any(cooldown.mismatch("si", Silicon()))  # the substrate's own material carries none
    stress = cooldown.eigenstress("layer", LAYER)
    assert np.allclose(stress[:3], -MISMATCH * E_LAYER / (1 - 2 * NU_LAYER))  # −C : (ε* I) = −3K ε*, triaxial
    assert np.allclose(stress[3:], 0)
    cooldown = mechanics.Cooldown(to=COLD, stress_free={"hot": 573.15})
    hot, room = cooldown.mismatch("hot", LAYER)[0], cooldown.mismatch("other", LAYER)[0]
    assert room == pytest.approx(MISMATCH, rel=1e-6)
    assert hot == pytest.approx(MISMATCH * (573.15 - COLD) / (293.15 - COLD), rel=1e-6)
    assert not np.any(mechanics.Cooldown(to=COLD, stress_free=COLD).mismatch("x", LAYER))


def test_an_anisotropic_alpha_gives_an_anisotropic_mismatch():
    """α as six tensor components at each T (a rotated LiNbO3 cut): ε* and σ0 = −C : ε* follow them."""
    rate = -MISMATCH / (293.15 - COLD)

    def tensor(T):
        T = np.asarray(T, dtype=float)
        return silicon_expansions(T)[:, None] * [1, 1, 1, 0, 0, 0] + rate * np.array([1.0, 0.5, 2.0, 0, 0, 0.25])

    crystal = Isotropic("tilted", E=E_LAYER, nu=NU_LAYER, rho=2700, thermal_expansion=tensor)
    strain = mechanics.Cooldown(to=COLD).mismatch("c", crystal)
    assert np.allclose(strain, MISMATCH * np.array([1.0, 0.5, 2.0, 0, 0, 0.25]), rtol=1e-6)
    engineering = strain * [1, 1, 1, 2, 2, 2]
    assert np.allclose(mechanics.Cooldown(to=COLD).eigenstress("c", crystal), -crystal.stiffness @ engineering)


def test_the_stages_put_the_layers_down_in_order_of_falling_temperature():
    cooldown = mechanics.Cooldown(to=COLD, stress_free={"oxide": 1223.15, "metal": 573.15})
    materials = {"si": SILICON, "oxide": LAYER, "metal": LAYER, "top": LAYER}
    stages = cooldown.stages(materials, list(materials))
    assert [(s.start, s.end, s.born) for s in stages] == [
        (1223.15, 573.15, ("oxide",)), (573.15, 293.15, ("metal",)), (293.15, COLD, ("top",)),
    ]  # fmt: skip
    assert stages[0].present == ("si", "oxide")  # the silicon is the substrate: there from the start
    assert stages[-1].present == ("si", "oxide", "metal", "top")
    unstaged = mechanics.Cooldown(to=COLD, stress_free={"oxide": 1223.15, "metal": 573.15}, staged=False)
    assert len(unstaged.stages(materials, list(materials))) == 1


def test_a_cooldown_checks_its_inputs_and_keeps_its_record():
    """A material without α, a temperature at 0 K and an unknown record are refused; a record gives the cooldown
    back, also with a substrate given as α(T): once recorded as "Si" and made again as silicon, now its α(T) goes
    with the record, as samples."""
    with pytest.raises(ValueError, match="needs α"):
        mechanics.Cooldown(to=COLD).mismatch("al", Isotropic("Al", E=70e9, nu=0.35, rho=2700))
    cooldown = mechanics.Cooldown(to=0.02, stress_free={"al": 573.15}, staged=False)
    again = mechanics.Cooldown.from_record(cooldown.record())
    assert again == cooldown and hash(again) == hash(cooldown)  # hashable with a dict of temperatures
    assert np.array_equal(again.mismatch("al", LAYER), cooldown.mismatch("al", LAYER))
    doubled = mechanics.Cooldown(to=COLD, substrate=lambda T: 2 * silicon_expansions(T))
    assert doubled.substrate_name == "custom" and doubled != mechanics.Cooldown(to=COLD)
    again = mechanics.Cooldown.from_record(doubled.record())
    assert again.mismatch("layer", LAYER) == pytest.approx(doubled.mismatch("layer", LAYER), rel=1e-5)
    assert not np.allclose(again.mismatch("layer", LAYER), mechanics.Cooldown(to=COLD).mismatch("layer", LAYER))
    with pytest.raises(ValueError, match="whose α"):  # a record made before it kept α(T)
        mechanics.Cooldown.from_record({"to": COLD, "stress_free": 293.15, "substrate": "my wafer"})
    with pytest.raises(ValueError, match="above 0 K"):
        mechanics.Cooldown(to=0.0)
    with pytest.raises(ValueError, match="above 0 K"):
        mechanics.Cooldown(to=COLD, stress_free={"al": 0.0})
    assert mechanics.Cooldown(to=COLD, stress_free=np.float32(500.0)).stress_free_of("al") == 500.0
    assert mechanics.Cooldown(to=COLD, stress_free=np.int64(500)).record()["stress_free"] == 500.0


# ------------------------------------------------------------------------------------------------- the release


def test_a_free_block_contracts_without_stress():
    model = block_eighth((1.0, 0.5, 0.2), LAYER, region="layer")
    released = mechanics.release(model, order=2, cooldown=mechanics.Cooldown(to=COLD), quiet=True)
    corner = np.array([1.0, 0.5, 0.2])
    assert np.allclose(released.displacement_at(corner), MISMATCH * corner, rtol=1e-6)
    assert np.abs(released.stress_at((0.5, 0.25, 0.1))).max() < 1e-3 * E_LAYER * abs(MISMATCH)
    assert np.abs(released.strain_at((0.5, 0.25, 0.1))).max() < 1e-9
    assert "cooled to 4 K" in released.table()
    record = prestress_record(released)
    assert record["release"]["cooldown"]["to"] == COLD
    again = prestress_from_record(model, record)
    assert np.allclose(again.displacement_at(corner), released.displacement_at(corner), rtol=1e-12)


def test_a_bilayer_cantilever_bends_as_timoshenkos_bimetal_strip():
    """Silicon under the layer, 200 nm each, 10 µm long, clamped at x = 0: tip deflection against
    κ = 6 Δε (1 + m)² / (h (3 (1 + m)² + (1 + m n)(m² + 1/(m n)))) (m = t_si / t_layer, n = E_si / E_layer),
    δ = κ L² / 2. The clamp holds the root's contraction over about one thickness, so 2 % (1.2 % measured, on a mesh
    of 0.2 µm: 1.1 % at 0.1 µm, which takes 14 times as long)."""
    length, t = 10.0, 0.2
    model = cantilever([("si", t, SILICON), ("layer", t, LAYER)], length, maxh=0.2)
    released = mechanics.release(model, order=2, cooldown=mechanics.Cooldown(to=COLD), quiet=True)
    m, n = 1.0, 170e9 / E_LAYER
    curvature = 6 * -MISMATCH * (1 + m) ** 2 / (2 * t * (3 * (1 + m) ** 2 + (1 + m * n) * (m**2 + 1 / (m * n))))
    tip = released.displacement_at((length, 0.05, t))[2]
    assert tip > 0  # the layer on top contracts more: the strip curls up
    assert tip == pytest.approx(curvature * length**2 / 2, rel=0.02)


def test_a_uniform_stack_carries_each_layers_own_mismatch():
    """Silicon, an 'oxide' put down at 1223 K and a 'metal' at 573 K, laterally periodic: each layer carries
    −E/(1 − ν) ε* in plane from its own T₀, none across, the silicon none; staged or not, as the surface is never
    strained."""
    oxide = Isotropic("oxide", E=70e9, nu=0.17, rho=2200, thermal_expansion=stepped(-2e-6, 0.0))
    metal = Isotropic("metal", E=E_LAYER, nu=NU_LAYER, rho=2700, thermal_expansion=layer_expansion)
    layers = [("si", 0.6, SILICON), ("oxide", 0.1, oxide), ("metal", 0.1, metal)]
    structure = layered.cell((0.4, 0.4), layers, {"mechanics": 1e10}, top="free", features=False)
    model = structure.mesh("smoke", quiet=True, coarsening=False)
    for staged in (True, False):
        cooldown = mechanics.Cooldown(to=COLD, stress_free={"oxide": 1223.15, "metal": 573.15}, staged=staged)
        released = mechanics.release(model, order=2, cooldown=cooldown, quiet=True)
        assert len(released.info.get("stages", [None])) == (2 if staged else 1)  # 1223 → 573 → 4 K; Si: substrate
        for region, material, (E, nu) in (("oxide", oxide, (70e9, 0.17)), ("metal", metal, (E_LAYER, NU_LAYER))):
            biaxial = -E / (1 - nu) * cooldown.mismatch(region, material)[0]
            assert np.allclose(released.mean_stress(region), [biaxial, biaxial, 0, 0, 0, 0], atol=1e-6 * abs(biaxial))
        assert np.abs(released.mean_stress("si")).max() < 1e-6 * abs(biaxial)


def test_a_layer_put_down_on_a_bent_strip_is_stress_free_if_nothing_changes_after():
    """Silicon and a layer A that contracts more than silicon only above 573 K, put down at 1223 K: the strip bends
    between 1223 and 573 K. A layer B put down on it at 573 K, with silicon's α below 573 K, sees nothing change
    after it is down: it carries no stress. Taken as present from the start (staged=False) it would carry the
    bending of the strip."""
    a = Isotropic("A", E=E_LAYER, nu=NU_LAYER, rho=2700, thermal_expansion=stepped(-3e-6, 573.15))
    b = Isotropic("B", E=E_LAYER, nu=NU_LAYER, rho=2700, thermal_expansion=stepped(+5e-6, 573.15))
    model = cantilever([("si", 0.2, SILICON), ("a", 0.1, a), ("b", 0.1, b)], maxh=0.2)  # 0.1: 5 x the time
    stress_free = {"a": 1223.15, "b": 573.15}
    staged = mechanics.release(model, order=2, cooldown=mechanics.Cooldown(COLD, stress_free), quiet=True)
    together = mechanics.release(model, order=2, cooldown=mechanics.Cooldown(COLD, stress_free, staged=False),
                                 quiet=True)  # fmt: skip
    scale = np.abs(staged.mean_stress("a")).max()
    assert scale > 1e6  # A carries its mismatch of 650 K x 3e-6
    assert np.abs(staged.stress_at((5.0, 0.05, 0.35))).max() < 1e-6 * scale
    assert np.abs(together.stress_at((5.0, 0.05, 0.35))).max() > 0.05 * scale


def test_a_patterned_layer_in_prisms_cools_as_in_tetrahedra():
    """A layer on the far half of the silicon cantilever only (a pattern), meshed as a stack of prisms whose top
    layer covers one face of the outline (mesh.film.extrude_stack), against the same strip in tetrahedra: the tip
    deflection to 1.5 % (0.7 % measured on a mesh of 0.2 µm, 0.4 % at 0.1 µm, which takes three times as long)."""
    from netgen.occ import Glue, WorkPlane, X

    from phofo_sim.mesh.film import extrude_stack

    length, half_width, t = 10.0, 0.1, 0.2
    bare = WorkPlane().Rectangle(length / 2, half_width).Face()
    pad = WorkPlane().MoveTo(length / 2, 0).Rectangle(length / 2, half_width).Face()
    bare.name, pad.name = "bare", "pad"
    outline = Glue([bare, pad])
    outline.edges.Min(X).name = "outer"
    for edge in outline.edges:
        if abs(edge.center.y) < 1e-9:
            edge.name = "sym_y"
    layers = [("si", t, 4), ("layer", t, 4, ["pad"])]
    prisms = extrude_stack(outline, layers, 0.2, bottom="free")
    model = ps.Model.from_mesh(prisms, {"si": SILICON, "layer": LAYER}, mirrors=("y",), nominal={"mechanics": 1e7})
    assert {"outer", "sym_y", "free"} >= set(model.mesh.GetBoundaries()) - {"si_layer"}

    silicon = P.box((0, 0, 0), (length, half_width, t)).mat("si")
    on_top = P.box((length / 2, 0, t), (length, half_width, 2 * t)).mat("layer")
    shape = Glue([silicon, on_top])
    P.name_outside_faces(shape, mirrors=("y",), outer={"x": 0.0}, free="free")
    tets = ps.Model.from_mesh(
        mesh_of(shape, 0.2), {"si": SILICON, "layer": LAYER}, mirrors=("y",), nominal={"mechanics": 1e7}
    )
    cooldown = mechanics.Cooldown(to=COLD)
    tips = [
        mechanics.release(m, order=2, cooldown=cooldown, quiet=True).displacement_at((length, 0.05, t))[2]
        for m in (model, tets)
    ]
    assert tips[0] > 0
    assert tips[0] == pytest.approx(tips[1], rel=0.015)


def test_metal_and_oxide_expansions_give_back_their_tables():
    """The integral of a metal's α(T) gives back its ΔL/L from 293 to 4 K and to 573 K. Thermal oxide from 1223 K
    to 3 K: 3.5e-3 less than silicon (TPRC 76R, type II from 1300 K), E 72.7 GPa."""
    from phofo_sim.materials import metal_expansion, thermal_oxide

    down, up = np.geomspace(4.0, 293.15, 20000), np.linspace(293.15, 573.15, 20000)
    for material, cold, warm in (
        ("Al", -0.415e-2, 0.710e-2),  # Monograph 29; TPRC 1R
        ("Au", -0.327e-2, 0.420e-2),  # TPRC 19R
        ("Nb", -0.147e-2, 0.211e-2),  # TPRC 35R
        ("Ti", -0.153e-2, 0.264e-2),  # TPRC 57R
    ):
        alpha = metal_expansion(material)
        assert np.expm1(-np.trapezoid(alpha(down), down)) == pytest.approx(cold, rel=3e-3), material
        assert np.expm1(np.trapezoid(alpha(up), up)) == pytest.approx(warm, rel=3e-3), material

    oxide = thermal_oxide()
    mismatch = mechanics.Cooldown(to=3.0, stress_free=1223.15).mismatch("oxide", oxide)
    assert mismatch[:3] == pytest.approx(3.52e-3, rel=0.01)
    assert np.all(mismatch[3:] == 0)


def test_sapphire_substrate_by_name():
    """Al on c-plane sapphire, 293 K to 15 mK: 3.56e-3 in the plane (White & Roberts 1983); the record restores it."""
    from phofo_sim.materials import electrode_metal, sapphire_expansion

    T = np.geomspace(4.0, 293.15, 20000)
    contraction = np.trapezoid(sapphire_expansion()(T), T, axis=0)  # from 293 to 4 K
    assert contraction[:3] == pytest.approx([6.0e-4, 6.0e-4, 7.2e-4], rel=0.01)
    cooldown = mechanics.Cooldown(to=0.015, substrate="sapphire")
    mismatch = cooldown.mismatch("al", electrode_metal("Al"))
    assert mismatch[:2] == pytest.approx([-3.56e-3, -3.56e-3], rel=0.01)
    again = mechanics.Cooldown.from_record(cooldown.record())
    assert again.substrate_name == "sapphire"
    assert again.mismatch("al", electrode_metal("Al")) == pytest.approx(mismatch)
    with pytest.raises(ValueError, match="substrate must be one of"):
        mechanics.Cooldown(to=4.0, substrate="diamond")
