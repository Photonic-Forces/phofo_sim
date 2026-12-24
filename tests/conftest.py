"""Shared test setup: thread and memory limits, and small meshes that the physics tests use.

The tests also run from a plain checkout, without `pip install -e python`: the package folder is put on the
Python path here.

They are meant to run on an office computer: 4 threads, half the cores of the office desktop (set
PHOFO_SIM_TEST_THREADS to change it), at most half the memory per factorization (ps.limit_memory), and meshes
of a few thousand to about a hundred thousand unknowns. Under pytest-xdist the workers share those threads: 4
workers have one each.

A plain `pytest` (pyproject.toml: `-n auto --dist loadscope`) runs the default suite on 4 workers, about 45 s on the
office desktop instead of 2 minutes on one process. Any narrower or heavier run, with test paths, -k or another -m
(`pytest -m slow`, tests/manual), runs in one process on all 4 threads, one heavy run at a time; `-n 4` asks for
workers all the same, `-n 0` for none. For the slow tests on 16 cores and 16 GB: PHOFO_SIM_TEST_THREADS=12 with
`-m slow -n 3`; each worker holds up to a few GB.
"""

import os
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import phofo_sim  # noqa: E402  (after the path change above)

TEST_THREADS = int(os.environ.get("PHOFO_SIM_TEST_THREADS", "4"))
WORKERS = int(os.environ.get("PYTEST_XDIST_WORKER_COUNT", "1"))  # set by pytest-xdist in each of its workers
phofo_sim.limit_threads(max(1, TEST_THREADS // WORKERS))
phofo_sim.limit_memory()

# A worker takes a whole group of tests: one test file, so that its module fixtures are built once, or the files that
# share three_hole_leaky, so that the three-hole beam and its light are solved once. The longest groups start first.
# Seconds on one thread, 21 December 2026: piezo 18, the leaky group 14, io 14, g0_dissipative 8, prestress 7,
# periodic 7, eigenvalue_bloch 7, driven 7, benchmarks 6; every other file under 6.5, 154 s in all. (xdist's own
# --dist loadgroup does not group under pytest 9.2: it renames item._nodeid, which pytest no longer reads.)
SHARED_GROUPS = {
    "test_g0_coupling": "leaky",
    "test_mode_volume": "leaky",
    "test_plotting": "leaky",
    "test_view3d": "leaky",
}
HEAT_CASES = "test_heat_and_nanoparticle_benchmarks_pass_at_smoke["  # tests/test_benchmarks.py
LONGEST_FIRST = [
    # the slow heat cases, each a group of its own: they share nothing, and in one group they take 25 minutes
    "duh2020_steady",
    "baffou2011",
    "zograf2017",
    "rouxel2020",
    "park2012",
    "duh2020",
    "mie_absorption-substrate",
    "panais2024",
    "heat_interfaces-spheres",
    "panais2023",
    "fiedler2025",
    "test_piezo",
    "leaky",
    "test_io",
    "test_g0_dissipative",
    "test_prestress",
    "test_periodic",
    "test_eigenvalue_bloch",
    "test_driven",
    "test_benchmarks",
]


def pytest_xdist_auto_num_workers(config):
    """-n auto: 4 workers (at most PHOFO_SIM_TEST_THREADS) for the whole default suite, none for anything else."""
    whole_suite = config.args_source == pytest.Config.ArgsSource.TESTPATHS and not config.option.keyword
    if whole_suite and config.option.markexpr == "not slow":
        return min(4, TEST_THREADS)
    return 0


def _group(nodeid):
    """The group of a test: its file's name without .py, or the group in SHARED_GROUPS that the file is in; a heat case
    of test_benchmarks.py is a group of its own, by its id."""
    if HEAT_CASES in nodeid:
        return nodeid.split(HEAT_CASES, 1)[1].rstrip("]")
    module = nodeid.split("::", 1)[0].rsplit("/", 1)[-1].removesuffix(".py")
    return SHARED_GROUPS.get(module, module)


def pytest_collection_modifyitems(config, items):
    """In the workers of pytest-xdist: the longest groups first. A run without workers keeps the order of the files."""
    if WORKERS > 1:
        rank = {group: i for i, group in enumerate(LONGEST_FIRST)}
        items.sort(key=lambda item: rank.get(_group(item.nodeid), len(rank)))  # stable: files keep their order


def pytest_xdist_make_scheduler(config, log):
    """--dist loadscope with the groups above as its scopes, in the order of the collection (LONGEST_FIRST) instead
    of by their number of tests. Any other --dist is xdist's own."""
    if config.getvalue("dist") != "loadscope":
        return None
    from xdist.scheduler import LoadScopeScheduling

    class FileGroups(LoadScopeScheduling):
        def _split_scope(self, nodeid):
            return _group(nodeid)

    config.option.loadscopereorder = False
    return FileGroups(config, log)


def name_box_faces(shape, outer_corner):
    """Name the outside faces of a box-shaped octant: sym_x, sym_y, sym_z on the planes x, y, z = 0, outer on the
    planes through outer_corner."""
    from phofo_sim.geom import primitives as P

    return P.name_outside_faces(shape, mirrors=("x", "y", "z"), outer=dict(zip("xyz", outer_corner)))


def build_slab_in_air_mesh():
    """One octant of a silicon block in air, with a PML shell: regions si, air, pml.

    The air box is [0, 1]³ µm, the PML reaches to 1.3 µm. Coarse: for testing the forms, not for accuracy.
    """
    from netgen.occ import Box, Glue, OCCGeometry, Pnt
    from ngsolve import Mesh

    silicon = Box(Pnt(0, 0, 0), Pnt(0.5, 0.3, 0.11)).mat("si")
    inner = Box(Pnt(0, 0, 0), Pnt(1, 1, 1))
    air = (inner - silicon).mat("air")
    pml_layer = (Box(Pnt(0, 0, 0), Pnt(1.3, 1.3, 1.3)) - inner).mat("pml")
    shape = name_box_faces(Glue([silicon, air, pml_layer]), (1.3, 1.3, 1.3))
    return Mesh(OCCGeometry(shape).GenerateMesh(maxh=0.3))


def build_beam_with_pml_mesh():
    """One octant of a silicon beam whose end runs into a solid PML: regions si and si_pml (x from 1 to 1.3 µm)."""
    from netgen.occ import Box, Glue, OCCGeometry, Pnt
    from ngsolve import Mesh

    beam = Box(Pnt(0, 0, 0), Pnt(1, 0.25, 0.11)).mat("si")
    beam_pml = Box(Pnt(1, 0, 0), Pnt(1.3, 0.25, 0.11)).mat("si_pml")
    shape = name_box_faces(Glue([beam, beam_pml]), (1.3, 0.25, 0.11))
    return Mesh(OCCGeometry(shape).GenerateMesh(maxh=0.1))


@pytest.fixture(scope="session")
def chan_mirror_cell():
    """The Chan 2012 mirror cell on the smoke mesh (3 s to mesh, so meshed once)."""
    from phofo_sim.geom import nanobeam

    return nanobeam.unit_cell(nanobeam.published("Chan2012"), "mirror").mesh("smoke", quiet=True)


@pytest.fixture(scope="session")
def slab_in_air_mesh():
    return build_slab_in_air_mesh()


@pytest.fixture(scope="session")
def beam_with_pml_mesh():
    return build_beam_with_pml_mesh()


def cartesian_pml(corner, alpha):
    """A Cartesian PML that starts past `corner` (µm) and stretches with strength alpha (imaginary)."""
    from ngsolve import pml

    return pml.Cartesian(mins=(-1e3, -1e3, -1e3), maxs=corner, alpha=alpha)


# The three-hole beam: a whole cavity's builder (nanobeam.cavity) on a mesh of 4,000 elements, for the tests that
# need modes of a real structure (plots, views, animations) and not their accuracy.
BREATHING = {"x": "symmetric", "y": "symmetric", "z": "symmetric"}


def three_holes():
    """The design of the three-hole beam: the Chan 2012 width and thickness, three holes from the centre."""
    from phofo_sim.geom import nanobeam

    chan = nanobeam.published("Chan2012")
    return nanobeam.HoleList.from_half(
        x=(0.0, 0.40, 0.82),
        semi_x=(0.10, 0.11, 0.12),
        semi_y=(0.15, 0.16, 0.17),
        period=(0.40, 0.41, 0.43),
        width=chan.width,
        thickness=chan.thickness,
        name="three holes",
    )


@pytest.fixture(scope="session")
def three_hole_beam():
    """The three-hole beam on the smoke mesh and its mechanical modes in the breathing class (2 s): (model, modes)."""
    from phofo_sim import mechanics
    from phofo_sim.benchmarks import chan2012
    from phofo_sim.geom import nanobeam

    model = nanobeam.cavity(three_holes(), material=chan2012.chan_silicon()).mesh("smoke", quiet=True)
    return model, mechanics.solve(model, window=(3.0e9, 7.0e9), n_modes=4, symmetry=BREATHING, quiet=True)


@pytest.fixture(scope="session")
def three_hole_leaky(three_hole_beam):
    """Three optical modes of the three-hole beam near 194 THz, TE-like, at element order 1 (1 s on one thread; 6 s
    at order 2, which no test here needs). Three holes hold no light: Q is 2 to 30, so these are waves that travel
    out of the beam."""
    from phofo_sim import optics

    model, _ = three_hole_beam
    te_like = {"x": "pec", "y": "pec", "z": "pmc"}
    return optics.solve(model, near=194e12, n_modes=3, symmetry=te_like, order=1, q_min=0, quiet=True)
