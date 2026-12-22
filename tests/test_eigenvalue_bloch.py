"""phofo_sim/solve/eigen/bloch.py: Bloch bands against exact answers.

Two analytic cases, both a straight periodic channel along x (period a) with walls in y and z:
* optics: a hollow metal waveguide (PEC on all four walls). Its modes are TE_mn and TM_mn with
  k² = (k_x + G)² + (mπ/L_y)² + (nπ/L_z)², G = 2π j / a (the folded copies).
* mechanics: a silicon channel with roller (symmetric) walls. Its modes are the standing waves of the elastic box
  benchmark, with a Bloch wave along x: frequencies from the Christoffel matrix of (k_x + G, jπ/L_y, lπ/L_z).

And a hexagonal lattice: the empty lattice (air between metal plates) at the M and K points, where the modes are
plane waves, f = c |k + G| / 2π.
"""

import itertools

import numpy as np
import pytest
from small_models import assert_same_modes, hexagonal_prism, rhombic_prism, solved_both_ways

from phofo_sim import bloch, mechanics, units
from phofo_sim.geom import primitives as P
from phofo_sim.materials import Silicon, Vacuum, christoffel_matrix
from phofo_sim.model import Structure, symmetry
from phofo_sim.physics.problem import BlochCondition, has_loss, symmetry_of
from phofo_sim.solve.eigen.brillouin_zone import zone_points

PERIOD, LY, LZ = 0.5, 0.6, 0.4  # µm


def channel_shape(region="air"):
    """The channel cell -a/2 < x < a/2, 0 < y < L_y, 0 < z < L_z with canonical names and periodic x faces."""
    shape = P.box((-PERIOD / 2, 0, 0), (PERIOD / 2, LY, LZ)).mat(region)
    return P.name_outside_faces(shape, mirrors=("y", "z"), periodic={"x": PERIOD}, outer={"y": LY, "z": LZ})


@pytest.fixture(scope="module")
def waveguide_model():
    structure = Structure(
        channel_shape(),
        {"air": Vacuum()},
        mirrors=("y", "z"),
        periodic={"x": PERIOD},
        nominal={"optics": 400e12},
        name="metal waveguide",
    )
    return structure.mesh("medium", quiet=True, points_per_wavelength={"optics": 10})


def exact_waveguide_frequencies(k, f_max, folds=2, max_index=6):
    """Every TE_mn and TM_mn frequency (Hz) below f_max at Bloch wavevector k (µm⁻¹), with the folded copies."""
    frequencies = []
    for j, m, n in itertools.product(range(-folds, folds + 1), range(max_index), range(max_index)):
        if m == 0 and n == 0:
            continue
        cutoff = (m * np.pi / LY) ** 2 + (n * np.pi / LZ) ** 2
        kk = np.sqrt((k + 2 * np.pi * j / PERIOD) ** 2 + cutoff)
        f = units.optical_frequency(kk**2).real
        copies = 1 + (m > 0 and n > 0)  # TE_mn always; TM_mn needs m, n >= 1
        frequencies += [f] * copies
    frequencies = np.sort(frequencies)
    return frequencies[frequencies < f_max]


def test_bloch_optics_matches_the_metal_waveguide(waveguide_model):
    k = 0.3 * np.pi / PERIOD
    window = (200e12, 520e12)
    bands = bloch.solve(
        waveguide_model, k=[k], physics="optics", symmetry={"y": "pec", "z": "pec"}, window=window, order=3, quiet=True
    )
    computed = np.sort(bands.classes[bands.labels[0]]["frequencies"][0])
    exact = exact_waveguide_frequencies(k, window[1])
    exact = exact[exact > window[0]]
    assert len(computed) == len(exact), (computed / 1e12, exact / 1e12)
    assert np.max(np.abs(computed / exact - 1)) < 2e-3


def test_modes_at_checks_the_mirrors_and_the_electrodes(waveguide_model):
    """bloch.modes_at refuses what bloch.solve refuses: a wavevector the mirror planes do not keep (k along y, with
    a mirror plane y = 0), and electrodes for the optics."""
    from phofo_sim.physics.piezo.electrostatics import Electrodes

    with pytest.raises(ValueError, match="do not map the wavevector"):
        bloch.modes_at(waveguide_model, (0.0, 1.0, 0.0), "optics", near=400e12, symmetry={"y": "pec", "z": "pec"})
    with pytest.raises(ValueError, match="electrodes are for the mechanics"):
        bloch.modes_at(waveguide_model, (1.0, 0.0, 0.0), "optics", near=400e12, electrodes=Electrodes())


def test_each_wavevector_starts_from_the_modes_of_the_one_before(waveguide_model, monkeypatch):
    from phofo_sim.physics.problem import EigenProblem

    asked, found = [], []
    solve = EigenProblem.solve

    def recording(self, *args, n_modes, **options):
        modes = solve(self, *args, n_modes=n_modes, **options)
        asked.append(n_modes)
        found.append(modes.info["modes_in_radius"])
        return modes

    monkeypatch.setattr(EigenProblem, "solve", recording)
    k, window = 0.3 * np.pi / PERIOD, (200e12, 520e12)
    options = dict(physics="optics", symmetry={"y": "pec", "z": "pec"}, window=window, n_modes=2, quiet=True)
    bands = bloch.solve(waveguide_model, k=[k, k], **options)
    first, second = bands.classes[bands.labels[0]]["frequencies"]
    assert found[0] > 2  # more modes in the window than the first guess
    assert asked == [2, found[0] + 2]
    assert len(first) == len(second) and np.allclose(first, second, rtol=1e-7)


def roller_channel_mesh():
    from netgen.occ import OCCGeometry
    from ngsolve import Mesh

    shape = P.box((-PERIOD / 2, 0, 0), (PERIOD / 2, LY, LZ)).mat("si")
    for face in shape.faces:
        for axis, name in ((1, "y_faces"), (2, "z_faces")):
            if P.on_plane(face, axis, 0.0) or P.on_plane(face, axis, (LY, LZ)[axis - 1]):
                face.name = name
    P.name_outside_faces(shape, periodic={"x": PERIOD})
    mesh = Mesh(OCCGeometry(shape).GenerateMesh(maxh=0.12))
    mesh.Curve(2)
    return mesh


def exact_channel_frequencies(material, k, n_modes, folds=2, max_index=5):
    frequencies = []
    for g, j, l in itertools.product(range(-folds, folds + 1), range(max_index), range(max_index)):
        q = np.array([k + 2 * np.pi * g / PERIOD, j * np.pi / LY, l * np.pi / LZ]) * 1e6  # 1/m
        gamma = christoffel_matrix(material, q)
        present = [0] + [a for a, index in ((1, j), (2, l)) if index != 0]  # u_y vanishes for j = 0, u_z for l = 0
        frequencies += list(
            np.sqrt(np.linalg.eigvalsh(gamma[np.ix_(present, present)]) / material.density) / (2 * np.pi)
        )
    return np.sort(frequencies)[:n_modes]


def test_bloch_mechanics_matches_the_roller_channel():
    mesh = roller_channel_mesh()
    silicon = Silicon()
    k = 0.3 * np.pi / PERIOD
    exact = exact_channel_frequencies(silicon, k, 8)
    condition = BlochCondition(["periodic_x"], bloch.phases(mesh, (k, 0, 0)))
    problem = mechanics.forms(mesh, {"si": silicon}, order=3, symmetric=["y_faces", "z_faces"], bloch=condition)
    assert problem.symmetry == "hermitian"
    modes = problem.solve(window=(0.5 * exact[0], 1.02 * exact[-1]), real_arithmetic=True)
    assert modes.info["factorized_as"] == "hermitian"  # complex phases: complex matrices, even when asked
    computed = np.sort(modes.frequencies.real)[: len(exact)]
    assert np.max(np.abs(computed / exact - 1)) < 1e-3


def test_bloch_at_gamma_and_the_zone_edge_is_factorized_in_real_arithmetic():
    """With phases ±1 the Hermitian matrices are real (at the zone edge too, where exp(iπ) has an imaginary part
    of 1e-16): asked for, A - σM is factorized as real symmetric, and the modes are those of the Hermitian
    factorization."""
    mesh = roller_channel_mesh()
    for k in (0.0, np.pi / PERIOD):
        condition = BlochCondition(["periodic_x"], bloch.phases(mesh, (k, 0, 0)))
        problem = mechanics.forms(mesh, {"si": Silicon()}, order=2, symmetric=["y_faces", "z_faces"], bloch=condition)
        assert problem.symmetry == "hermitian"
        found, declared = solved_both_ways(problem, near=12e9, n_modes=4)
        assert found.info["symmetry"] == "hermitian" and found.info["factorized_as"] == "real_symmetric"
        assert declared.info["factorized_as"] == "hermitian"
        assert_same_modes(found, declared)


def test_the_symmetry_of_a_bloch_problem_follows_its_phases():
    """Real phases (±1, with the round-off of exp(iπ)) keep a PML's complex symmetric matrices; complex phases make
    them general; without a PML a Bloch problem is Hermitian."""
    pml = {"si": object()}
    real = BlochCondition(["periodic_x"], [1.0, complex(np.exp(1j * np.pi))])
    complex_phase = BlochCondition(["periodic_x"], [1.0, complex(np.exp(0.3j * np.pi))])
    assert symmetry_of(pml, real) == "complex_symmetric"
    assert symmetry_of(pml, complex_phase) == "general"
    assert symmetry_of(None, real) == symmetry_of(None, complex_phase) == "hermitian"
    assert symmetry_of(pml, None) == symmetry_of(None, None) == "complex_symmetric"
    # a lossy material does to the matrices what a PML does
    assert symmetry_of(None, real, lossy=True) == "complex_symmetric"
    assert symmetry_of(None, complex_phase, lossy=True) == "general"
    assert symmetry_of(None, None, lossy=True) == "complex_symmetric"
    assert has_loss([1.0, np.eye(3), 2.0 + 0.2j]) and has_loss([np.eye(6) * (1 + 1e-3j)])
    assert not has_loss([1.0, np.eye(3), complex(2.0, 0.0)]) and not has_loss([])


def test_bloch_with_a_pml_at_real_phases_is_solved_as_complex_symmetric():
    """A PML over the top of the channel: at Γ and the zone edge the matrices are complex symmetric, factorized so
    without a fallback warning, and the modes are those of the general solver; inside the zone they are general."""
    import warnings

    from ngsolve import pml

    from phofo_sim import SimulationWarning
    from phofo_sim.linalg import eigen

    mesh = roller_channel_mesh()
    layer = pml.Cartesian(mins=(-1, -1, -1), maxs=(1, 1, LZ / 2), alpha=0.5j)  # the upper half of the channel
    for k in (0.0, np.pi / PERIOD, 0.3 * np.pi / PERIOD):  # Γ, the zone edge, inside
        condition = BlochCondition(["periodic_x"], bloch.phases(mesh, (k, 0, 0)))
        problem = mechanics.forms(
            mesh, {"si": Silicon()}, order=2, symmetric=["y_faces", "z_faces"], bloch=condition, pml={"si": layer}
        )
        real = k != 0.3 * np.pi / PERIOD
        assert problem.symmetry == ("complex_symmetric" if real else "general")
        with warnings.catch_warnings():
            warnings.simplefilter("error", SimulationWarning)
            found = problem.solve(near=12e9, n_modes=4)
        assert found.info["factorized_as"] == problem.symmetry
        if real:
            general = eigen.solve(problem.a, problem.m, problem.eigenvalue_of(12e9), 4, symmetry="general")
            assert general.info["factorized_as"] == "general"
            assert_same_modes(found, general)


def test_bloch_with_a_lossy_material_is_not_declared_hermitian():
    """The metal waveguide filled with ε = 2 + 0.2i, no PML: complex symmetric at Γ and the zone edge, general
    inside the zone, factorized as declared without a fallback warning, the modes those of the general solver and
    scaled to xᵀMx = 1. Declared Hermitian, as it was, the factorization found it is not and warned of a mistake
    in a form."""
    import warnings

    from netgen.occ import OCCGeometry
    from ngsolve import Mesh

    from phofo_sim import SimulationWarning, optics
    from phofo_sim.linalg import eigen
    from phofo_sim.materials import Isotropic

    shape = P.box((-PERIOD / 2, 0, 0), (PERIOD / 2, LY, LZ)).mat("air")
    P.name_outside_faces(shape, periodic={"x": PERIOD})
    mesh = Mesh(OCCGeometry(shape).GenerateMesh(maxh=0.15))
    walls = [name for name in set(mesh.GetBoundaries()) if not name.startswith("periodic")]
    materials = {"air": Isotropic(permittivity=2.0 + 0.2j)}
    for k in (0.0, np.pi / PERIOD, 0.3 * np.pi / PERIOD):  # Γ, the zone edge, inside
        condition = BlochCondition(["periodic_x"], bloch.phases(mesh, (k, 0, 0)))
        problem = optics.forms(mesh, materials, order=2, pec=walls, bloch=condition)
        real = k != 0.3 * np.pi / PERIOD
        assert problem.symmetry == ("complex_symmetric" if real else "general")
        with warnings.catch_warnings():
            warnings.simplefilter("error", SimulationWarning)
            found = problem.solve(near=400e12, n_modes=3)
        assert found.info["factorized_as"] == problem.symmetry
        assert np.all(found.frequencies.imag != 0)  # lossy: every mode decays
        if real:
            general = eigen.solve(problem.a, problem.m, problem.eigenvalue_of(400e12), 3, symmetry="general")
            assert_same_modes(found, general)
        lossless = optics.forms(mesh, {"air": Isotropic(permittivity=2.0)}, order=2, pec=walls, bloch=condition)
        assert lossless.symmetry == "hermitian"


# -------------------------------------------------------------------------------------------- hexagonal lattice

A_HEX, PLATES = 1.0, 0.25  # µm: lattice constant, half the distance between the metal plates


def plane_wave_frequencies(k, lattice, f_max, folds=3):
    """c |k + G| / 2π (Hz) for every reciprocal lattice vector G, below f_max, sorted."""
    b = np.array(symmetry.reciprocal_vectors(lattice))
    values = [
        units.optical_frequency(np.linalg.norm(k + np.array(n) @ b) ** 2).real
        for n in itertools.product(range(-folds, folds + 1), repeat=2)
    ]
    values = np.sort(values)
    return values[values < f_max]


@pytest.fixture(scope="module")
def empty_hexagonal_cell():
    """Vacuum between metal plates, a hexagonal cell; z = 0 is a mirror plane, the plate at z = PLATES is outer."""
    shape, lattice = rhombic_prism(A_HEX, PLATES)
    periodic = {"a1": lattice[0], "a2": lattice[1]}
    P.name_outside_faces(shape, mirrors=("z",), periodic=periodic, outer={"z": PLATES})
    structure = Structure(
        shape,
        {"air": Vacuum()},
        mirrors=("z",),
        periodic=periodic,
        nominal={"optics": 200e12},
        name="empty hexagonal lattice",
    )
    return structure.mesh("medium", quiet=True, points_per_wavelength={"optics": 10})


def test_the_empty_hexagonal_lattice_at_m_and_k(empty_hexagonal_cell):
    """With PEC on z = 0 the lowest modes are plane waves with E along z: f = c |k + G| / 2π, two-fold at M and
    three-fold at K. The modes with field across the plates start at c / (2 PLATES) = 600 THz, outside the window."""
    window = (100e12, 330e12)
    lattice = list(empty_hexagonal_cell.structure.lattice.values())
    for name in ("M", "K"):
        bands = bloch.solve(
            empty_hexagonal_cell, k=name, physics="optics", symmetry={"z": "pec"}, window=window, order=3, quiet=True
        )
        computed = np.sort(bands.classes[bands.labels[0]]["frequencies"][0])
        exact = plane_wave_frequencies(zone_points(lattice)[name], lattice, window[1])
        exact = exact[exact > window[0]]
        assert len(computed) == len(exact), (name, computed / 1e12, exact / 1e12)
        assert np.max(np.abs(computed / exact - 1)) < 2e-3, name
    assert np.isclose(np.linalg.norm(bands.k[0]), 4 * np.pi / (3 * A_HEX))  # the last one: K


def test_a_hexagonal_wigner_seitz_cell_is_refused_away_from_gamma():
    """Three face pairs for two lattice vectors: NGSolve gets the corner phases wrong (VALIDATION.md, "The
    snowflake cell"), so bloch.solve refuses it, except at Γ, where every phase is 1 and the answer is right."""
    shape, vectors = hexagonal_prism(A_HEX, PLATES)
    periodic = dict(zip(("a1", "a2", "a3"), vectors))
    P.name_outside_faces(shape, mirrors=("z",), periodic=periodic, outer={"z": PLATES})
    cell = Structure(
        shape, {"air": Vacuum()}, mirrors=("z",), periodic=periodic, nominal={"optics": 200e12}, name="hexagon"
    )
    model = cell.mesh("medium", quiet=True, points_per_wavelength={"optics": 10})
    with pytest.raises(ValueError, match="pairs of periodic faces"):
        bloch.solve(model, k="M", physics="optics", symmetry={"z": "pec"}, window=(100e12, 330e12), quiet=True)
    k_m = zone_points([np.asarray(v, float) for v in vectors[:2]])["M"]
    with pytest.raises(ValueError, match="pairs of periodic faces"):  # modes_at checks as solve does
        bloch.modes_at(model, k_m, "optics", near=300e12, symmetry={"z": "pec"})
    bands = bloch.solve(
        model, k="Γ", physics="optics", symmetry={"z": "pec"}, window=(300e12, 400e12), order=3, quiet=True
    )
    computed = bands.classes[bands.labels[0]]["frequencies"][0]
    exact = units.optical_frequency((4 * np.pi / (np.sqrt(3) * A_HEX)) ** 2).real  # the six shortest G
    assert len(computed) == 6 and np.max(np.abs(computed / exact - 1)) < 2e-3
