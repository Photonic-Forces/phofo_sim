"""Small models that several test files share (not a test file itself: no test_ prefix).

* strip: a 220 nm silicon slab strip in air, cut by the mirror planes x, y, z = 0, as a Structure
* rhombic_prism: the rhombic cell of a hexagonal lattice, and its two lattice vectors
* ISOTROPIC: isotropic silicon (E = 170 GPa, nu = 0.28), whose modes have exact answers
* the nitride string (STRING_*, NITRIDE_*, STRING): the doubly clamped string of test_prestress.py and test_film.py
* beam_column: the beam-column of the stiffened and nonlinear releases (test_prestress.py, test_io.py, test_view3d.py)
* mesh_of, block_eighth, cantilever: a mesh of a shape, the eighth of a free block (alone or in air) and a layered
  cantilever, for the cooldown and the released shape (test_cooldown.py, test_released_shape.py, test_io.py)
* optical_field: a stand-in optical mode on the heated bar (test_thermal.py, test_thermal_functionals.py)
* solved_both_ways, assert_same_modes: a real problem solved in real arithmetic and in its declared symmetry
  (test_eigenvalue_forms.py, test_eigenvalue_bloch.py)
"""

import numpy as np
import pytest

import phofo_sim as ps
from phofo_sim import features
from phofo_sim.geom import primitives as P
from phofo_sim.materials import Isotropic, Silicon, ThermalConstants, Vacuum

LENGTH, HALF_WIDTH, HALF_THICKNESS, AIR = 1.0, 0.25, 0.11, 0.6


def strip(feature_list=None, name_outer=True):
    from netgen.occ import Glue

    silicon = P.box((0, 0, 0), (LENGTH, HALF_WIDTH, HALF_THICKNESS)).mat("si")
    air = (P.box((0, 0, 0), (LENGTH, HALF_WIDTH + AIR, HALF_THICKNESS + AIR)) - silicon).mat("air")
    shape = Glue([silicon, air])
    outer = {"x": LENGTH, "y": HALF_WIDTH + AIR, "z": HALF_THICKNESS + AIR} if name_outer else {}
    P.name_outside_faces(shape, mirrors=("x", "y", "z"), outer=outer)
    if feature_list is None:
        feature_list = [
            features.across(
                "thickness",
                [((0.5, 0.1, 0), (0.5, 0.1, HALF_THICKNESS))],
                group="thickness",
                region="si",
                mirrored=True,
                whole_region=True,
            ),
            features.across(
                "width", [((0.5, 0, 0.05), (0.5, HALF_WIDTH, 0.05))], group="width", region="si", mirrored=True
            ),
        ]
    return ps.Structure(
        shape,
        {"si": Silicon(), "air": Vacuum()},
        mirrors=("x", "y", "z"),
        features=feature_list,
        nominal={"optics": 194e12, "mechanics": 5e9},
        name="strip",
    )


SIN60, COS60 = np.sin(np.pi / 3), np.cos(np.pi / 3)


ISOTROPIC = Isotropic("isotropic Si", E=170e9, nu=0.28, rho=2329)


def rhombic_prism(a, thickness, region="air"):
    """The rhombus spanned by a1 = (a, 0) and a2 = a (cos 60°, sin 60°), centred on 0, from z = 0 to thickness."""
    from netgen.occ import WorkPlane

    a1, a2 = np.array([a, 0.0]), a * np.array([COS60, SIN60])
    corners = [-(a1 + a2) / 2, (a1 - a2) / 2, (a1 + a2) / 2, (a2 - a1) / 2]
    plane = WorkPlane().MoveTo(*corners[0])
    for corner in corners[1:]:
        plane.LineTo(*corner)
    return plane.Close().Face().Extrude(thickness).mat(region), [(*a1, 0.0), (*a2, 0.0)]


def hexagonal_prism(a, thickness, region="air"):
    """The hexagonal Wigner-Seitz cell of a hexagonal lattice (three pairs of faces), centred on 0, from z = 0 to
    thickness, and its three nearest-neighbour vectors a1, a2, a2 - a1."""
    from netgen.occ import WorkPlane

    radius = a / np.sqrt(3)
    corners = [radius * np.array([np.cos(np.radians(30 + 60 * i)), np.sin(np.radians(30 + 60 * i))]) for i in range(6)]
    plane = WorkPlane().MoveTo(*corners[0])
    for corner in corners[1:]:
        plane.LineTo(*corner)
    vectors = [(a, 0.0, 0.0), (a * COS60, a * SIN60, 0.0), (-a * COS60, a * SIN60, 0.0)]
    return plane.Close().Face().Extrude(thickness).mat(region), vectors


# The nitride string: 10 µm x 200 nm x 100 nm, doubly clamped (test_prestress.py; as a film in test_film.py).
STRING_LENGTH, STRING_WIDTH, STRING_THICKNESS = 10.0, 0.2, 0.1  # µm
NITRIDE_E, NITRIDE_NU, NITRIDE_RHO, NITRIDE_FILM = 250e9, 0.23, 3100.0, 1.1e9  # a high-stress SiN (Pa, kg/m³)
# The string as a beam: stressed_beam.frequency(n, stress, **STRING) and stressed_beam.dilution(n, stress, **STRING)
STRING = dict(length=STRING_LENGTH, thickness=STRING_THICKNESS, modulus=NITRIDE_E, density=NITRIDE_RHO)


COLUMN = dict(length=20.0, width=0.4, thickness=0.2)  # µm: a beam-column bending in y (its width)
COLUMN_E, COLUMN_ALPHA, COLUMN_G = 160e9, 1e-6, 1e-3  # Pa, 1/K, K/µm³: the temperature G y (x² - L²/4)


def beam_column(stress, maxh=0.1):
    """Half of a beam 20 x 0.4 x 0.2 µm along x, clamped at x = ±10 (mirror planes x = 0 and z = 0), with a film
    stress `stress` (Pa) along it only, and its exact centre deflection under the temperature T = G y (x² - L²/4),
    an eigen-curvature α G (x² - L²/4) whose load is uniform, q = -2 E I α G: EI w'''' - N w'' = q with N = stress · w t
    (clamped, nothing of the film relaxes), so w(0) = q L² / (8 N) (1 - tanh(kL/4) / (kL/4)), k² = N / EI, tan for
    N < 0. The constant -L²/4 bends nothing in beam theory; it keeps the temperature zero at the clamps, where the
    clamped face would stop the beam's thermal expansion across its width (with T = G y x² the 3D beam bends 1.1%
    further than beam theory for that, 0.56% at twice the length: an effect of the ends).
    `maxh` (µm) is the mesh size. Returns (model, w(0) exact for N, w(0) exact for N = 0) in µm."""
    from netgen.occ import OCCGeometry
    from ngsolve import Mesh

    length, width, thickness = COLUMN["length"], COLUMN["width"], COLUMN["thickness"]
    shape = P.box((0, -width / 2, 0), (length / 2, width / 2, thickness / 2)).mat("b")
    P.name_outside_faces(shape, mirrors=("x", "z"), outer={"x": length / 2}, free="free")
    mesh = Mesh(OCCGeometry(shape).GenerateMesh(maxh=maxh))
    material = Isotropic("beam", n=2.0, E=COLUMN_E, nu=0.22, rho=2330.0, film_stress=(stress, 0, 0, 0, 0, 0),
                         thermal=ThermalConstants(20.0, 700.0, COLUMN_ALPHA, source="test values"))  # fmt: skip
    model = ps.Model.from_mesh(mesh, {"b": material}, mirrors=("x", "z"), nominal={"mechanics": 5e6})
    inertia = thickness * width**3 / 12
    q = -2 * COLUMN_E * inertia * COLUMN_ALPHA * COLUMN_G
    force = stress * width * thickness
    u = np.sqrt(abs(force) / (COLUMN_E * inertia)) * length / 4
    shape_factor = np.tanh(u) if force > 0 else np.tan(u)
    return model, q * length**2 / (8 * force) * (1 - shape_factor / u), q * length**4 / (384 * COLUMN_E * inertia)


def mesh_of(shape, maxh):
    """The netgen mesh of an OCC shape, as an NGSolve Mesh (not curved)."""
    from netgen.occ import OCCGeometry
    from ngsolve import Mesh

    return Mesh(OCCGeometry(shape).GenerateMesh(maxh=maxh))


def block_eighth(size, material, region="block", maxh=0.2, air=0.0, outer_size=None, nominal=None):
    """The eighth of a block `size` (µm), cut by the mirror planes x, y, z = 0: alone, its other faces "free", or in a
    box of air `air` wider than `outer_size` (default `size`; "outer" outside). Returns the Model (test_cooldown.py,
    test_released_shape.py)."""
    from netgen.occ import Glue

    from phofo_sim.materials import Vacuum

    mirrors = ("x", "y", "z")
    block = P.box((0, 0, 0), size).mat(region)
    shape = block
    if air:
        box = P.box((0, 0, 0), tuple(s + air for s in (outer_size or size)))
        shape = Glue([block, (box - block).mat("air")])
    P.name_outside_faces(shape, mirrors=mirrors, free="outer" if air else "free")
    materials = {region: material} | ({"air": Vacuum()} if air else {})
    return ps.Model.from_mesh(mesh_of(shape, maxh), materials, mirrors=mirrors, nominal=nominal or {"mechanics": 1e9})


def cantilever(layers, length=10.0, half_width=0.1, maxh=0.1):
    """A cantilever of layers [(region, thickness, material)], bottom up, clamped at x = 0 ("outer"), half of it
    (mirror y), its other faces "free" (test_cooldown.py, test_io.py)."""
    from netgen.occ import Glue

    solids, materials, z = [], {}, 0.0
    for region, thickness, material in layers:
        solids.append(P.box((0, 0, z), (length, half_width, z + thickness)).mat(region))
        materials[region] = material
        z += thickness
    shape = Glue(solids)
    P.name_outside_faces(shape, mirrors=("y",), outer={"x": 0.0}, free="free")
    return ps.Model.from_mesh(mesh_of(shape, maxh), materials, mirrors=("y",), nominal={"mechanics": 1e7})


def optical_field(model, frequency=194e12):
    """A stand-in optical mode on the heated bar (benchmarks.heated_bar): E = cos(π x / L) ŷ (an HCurl field), with
    a frequency."""
    from types import SimpleNamespace

    from ngsolve import CF, GridFunction, HCurl, cos, x

    from phofo_sim.benchmarks import heated_bar

    space = HCurl(model.mesh, order=3, complex=True)
    field = GridFunction(space)
    field.Set(CF((0, cos(np.pi * x / heated_bar.LENGTH), 0)))
    return SimpleNamespace(field=field, frequency=frequency)


def solved_both_ways(problem, **options):
    """The modes of an EigenProblem with A - σM factorized in real arithmetic where it is real
    (``real_arithmetic=True``), and as by default, in the declared symmetry."""
    return problem.solve(real_arithmetic=True, **options), problem.solve(**options)


def assert_same_modes(first, second, rtol=1e-10):
    """The same eigenvalues, to `rtol` of the largest (a zero mode is noise of that size), and the same modes up to a
    phase: each mode of `first` lies in the span of the modes of `second` with its eigenvalue (degenerate modes may
    come out as other combinations)."""
    scale = np.abs(second.eigenvalues).max()
    assert np.sort_complex(first.eigenvalues) == pytest.approx(np.sort_complex(second.eigenvalues), abs=rtol * scale)
    for x, value in zip(first.vectors.T, first.eigenvalues):
        same = np.abs(second.eigenvalues - value) < 1e-8 * scale
        basis = second.vectors[:, same]
        coefficients = np.linalg.lstsq(basis, x, rcond=None)[0]
        assert np.linalg.norm(basis @ coefficients - x) < 1e-7 * np.linalg.norm(x)
