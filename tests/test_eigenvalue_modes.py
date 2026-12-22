"""phofo_sim/solve/eigen/modes.py: optics.solve and mechanics.solve on a Model.

An octant of a closed metal box (PEC outside), solved in all 8 symmetry classes: together they must give every
mode of the full box, TE_lmn and TM_lmn with k² = (lπ/L_x)² + (mπ/L_y)² + (nπ/L_z)².
"""

import itertools

import numpy as np
import pytest

from phofo_sim import optics, units
from phofo_sim.geom import primitives as P
from phofo_sim.materials import Vacuum
from phofo_sim.model import Structure

HALF = (0.5, 0.4, 0.3)  # µm: the octant; the full box is twice as large


@pytest.fixture(scope="module")
def box_octant():
    shape = P.box((0, 0, 0), HALF).mat("air")
    P.name_outside_faces(shape, mirrors=("x", "y", "z"), outer=dict(zip("xyz", HALF)))
    structure = Structure(shape, {"air": Vacuum()}, mirrors=("x", "y", "z"), nominal={"optics": 300e12}, name="box")
    return structure.mesh("medium", quiet=True, points_per_wavelength={"optics": 10})


def exact_box_frequencies(f_max, max_index=6):
    """Every TE and TM frequency (Hz) of the full box below f_max: two modes when l, m, n >= 1, one when one is 0."""
    frequencies = []
    for indices in itertools.product(range(max_index), repeat=3):
        zeros = indices.count(0)
        if zeros > 1:
            continue
        k = np.pi * np.sqrt(sum((i / (2 * h)) ** 2 for i, h in zip(indices, HALF)))
        frequencies += [units.optical_frequency(k**2).real] * (2 if zeros == 0 else 1)
    frequencies = np.sort(frequencies)
    return frequencies[frequencies < f_max]


def test_all_symmetry_classes_give_every_mode_of_the_full_box(box_octant):
    from ngsolve import Integrate

    window = (200e12, 340e12)
    modes = optics.solve(box_octant, window=window, order=2, quiet=True)  # 4e-4 off; order 3: 3e-6, twice the time
    exact = exact_box_frequencies(window[1])
    exact = exact[exact > window[0]]
    assert len(modes.runs) == 8
    assert len(modes) == len(exact), (modes.frequencies.real / 1e12, exact / 1e12)
    assert np.max(np.abs(modes.frequencies.real / exact - 1)) < 2e-3
    # The normalization: ∫ ε E·E dx = 1 (no PML here, ε = 1), without a complex conjugate.
    field = modes[0].vector()
    assert abs(Integrate(field * field, box_octant.mesh, order=8) - 1) < 1e-8
    assert len(modes.select(window=(window[0], exact[0] * 1.01))) == np.sum(exact <= exact[0] * 1.01)


def test_predict_memory_is_the_prediction_of_the_solve(box_octant):
    """ps.predict_memory runs PARDISO's analysis and stops: the solve of the same class reports the same predicted
    memory for its factorization, and the same for the eigensolver's vectors. The limit of ps.limit_memory is
    neither checked nor changed."""
    import phofo_sim as ps
    from phofo_sim import environment
    from phofo_sim.linalg import pardiso
    from phofo_sim.solve.eigen.modes import model_forms

    if not pardiso.mkl_available():
        pytest.skip("MKL is not installed: no other solver predicts its memory without factorizing")
    symmetry = {"x": "pmc", "y": "pmc", "z": "pec"}
    limit = environment.memory_limit_gb()
    unknowns, predicted_gb, held_gb = ps.predict_memory(box_octant, "optics", symmetry, near=240e12)
    problem = model_forms(box_octant, "optics", symmetry, box_octant.settings.order)
    info = problem.solve(near=240e12, n_modes=1).info
    solved = info["factorization"]
    assert unknowns == problem.free_dofs == solved["size"]
    assert solved["predicted_gb"] > 0 and info["krylov_gb"] == 44 * unknowns * 16e-9  # 40 vectors and 4 of work
    assert predicted_gb == solved["predicted_gb"] + info["krylov_gb"]
    assert 0.01 < held_gb < environment.total_memory_gb()  # this process: Python, NGSolve and the test's matrices
    assert environment.memory_limit_gb() == limit


def test_a_field_cut_unfolds_to_the_exact_mode_of_the_full_box(box_octant):
    """The lowest mode of the full box, TM_110: E_z = cos(πx/L_x) cos(πy/L_y), in the octant's class x pmc, y pmc,
    z pec. Unfolded across x = 0 and y = 0 with that class, the cut must be that field over the whole box, also
    when the plane is the mirror face z = 0 itself."""
    import matplotlib

    matplotlib.use("Agg")
    from phofo_sim.plotting import field_cut

    modes = optics.solve(box_octant, near=240e12, n_modes=1, symmetry={"x": "pmc", "y": "pmc", "z": "pec"}, quiet=True)
    mode = modes[0]
    xy, triangles, field = field_cut(box_octant, mode, ("z", 0.15), points=40)
    assert np.allclose(xy.min(axis=0), -np.array(HALF[:2]), atol=1e-6)
    assert np.allclose(xy.max(axis=0), HALF[:2], atol=1e-6)
    assert triangles.max() < len(xy)
    exact = np.cos(np.pi * xy[:, 0] / (2 * HALF[0])) * np.cos(np.pi * xy[:, 1] / (2 * HALF[1]))
    ez = field[:, 2] * np.exp(-1j * np.angle(field[np.argmax(np.abs(field[:, 2])), 2]))
    assert np.max(np.abs(ez.real / np.max(ez.real) - exact)) < 2e-2  # order 2: 6e-3; a wrong sign gives 1
    assert np.max(np.abs(field[:, :2])) < 2e-2 * np.max(np.abs(ez))
    # A plane through a vertex of the mesh: the elements that only touch it there give no flat slivers (which
    # Gouraud shading can stretch into streaks across a figure).
    heights = np.array([p.p[2] for p in box_octant.mesh.ngmesh.Points()])
    through_vertex = heights[np.argmin(np.abs(heights - HALF[2] / 2))]
    xy, triangles, _ = field_cut(box_octant, mode, ("z", through_vertex), points=40)
    corners = xy[triangles]
    sides = corners - np.roll(corners, 1, axis=1)
    area = 0.5 * np.abs(sides[:, 0, 0] * sides[:, 1, 1] - sides[:, 0, 1] * sides[:, 1, 0])
    assert np.min(area / np.max(np.linalg.norm(sides, axis=2), axis=1) ** 2) > 1e-6
    # A plane on a mirror face of the octant (the bottom face of the mesh) cuts the elements on it: the same field.
    xy, triangles, field = field_cut(box_octant, mode, ("z", 0), points=40)
    assert np.allclose(xy.min(axis=0), -np.array(HALF[:2]), atol=1e-6)
    exact = np.cos(np.pi * xy[:, 0] / (2 * HALF[0])) * np.cos(np.pi * xy[:, 1] / (2 * HALF[1]))
    ez = field[:, 2] * np.exp(-1j * np.angle(field[np.argmax(np.abs(field[:, 2])), 2]))
    assert np.max(np.abs(ez.real / np.max(ez.real) - exact)) < 2e-2
    with pytest.raises(ValueError, match="does not cut"):
        field_cut(box_octant, mode, ("z", -0.1))
    figure = modes.plot(quantity="Ez", planes=[("z", 0.15), ("x", 0.2), ("y", 0)], points=40)
    assert len(figure.axes) == 4  # three cuts and the colour bar they share


def test_a_cut_on_the_bottom_face_ignores_rounding():
    """The vertices of a swept PML on a mirror plane are off it by ~1e-14 µm: the plane is still the bottom face,
    so a tetrahedron with a face on it is cut there (the Chan 2012 cavity at z = 0 drew only its PML before)."""
    from phofo_sim.plotting.modes import _slice_elements

    coordinates = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, -3e-14], [1, 1, 1]], float)
    elements = np.array([[0, 1, 2, 3], [1, 2, 4, 5]])
    corners, _, numbers = _slice_elements(coordinates, elements, np.ones(2, bool), 2, 0.0)
    assert sorted(set(numbers.tolist())) == [0, 1]
    assert np.allclose(corners[:, :, 2], 0, atol=1e-12)
