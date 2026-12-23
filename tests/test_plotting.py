"""phofo_sim/plotting: a mode in motion in its cuts (animate_modes, ModeSet.animate). A cut must go through its
cycle and back, move no further than plot_modes draws it, and the GIF must hold still around it: the same panels in
every picture."""

from types import SimpleNamespace

import matplotlib
import numpy as np
import pytest

from phofo_sim.plotting.modes import _mode_figure, animate_modes

matplotlib.use("Agg")

DRAWN = dict(planes=None, unfold=True, points=100, outlines=True, crop=0.01, scale_bar=True)


def _cuts(modes, which, quantity, deform=0.25, whole_cycle=False):
    """The _Cuts of modes[which] as plot_modes (whole_cycle=False) or animate_modes draws them."""
    _, panels, _ = _mode_figure(modes, which, quantity, **DRAWN, deform=deform, whole_cycle=whole_cycle, close=True)
    return [cut for _, cut, _ in panels]


def test_a_mechanical_cut_goes_out_and_back_and_no_further_than_plot_modes_draws_it(three_hole_beam):
    _, modes = three_hole_beam
    still = _cuts(modes, 1, "uy")
    moving = _cuts(modes, 1, "uy", whole_cycle=True)
    for drawn, cut in zip(still, moving):
        assert np.allclose(cut.shift, np.real(cut.motion))  # at the start: as plot_modes draws it, maybe smaller
        assert 0 < np.abs(cut.shift).max() <= np.abs(drawn.shift).max() * (1 + 1e-12)  # capped for both halves
        start, values = cut.shift.copy(), cut.values.copy()
        assert np.allclose(values, drawn.values)  # the colours are the same: only the motion is capped
        cut.at(np.pi)
        assert np.allclose(cut.shift, -start) and np.allclose(cut.values, -values)
        cut.at(2 * np.pi)
        assert np.allclose(cut.shift, start) and np.allclose(cut.values, values)


def test_an_optical_component_turns_in_a_cut_that_stays_where_it_is_and_has_its_own_pml(
    three_hole_leaky, three_hole_beam
):
    """The cut stays where it is and the field turns in it (Q is 30: the wave travels). The mesh holds the PML set
    last: after a mechanics solve, the mechanical one (no PML in the air). The cut is the same whichever that is, and
    the mesh is left as it was."""
    cut = _cuts(three_hole_leaky, 2, "Ey", whole_cycle=True)[0]
    assert cut.motion is None and cut.shift is None
    assert np.abs(cut.turning.imag).max() > 0.05  # Q is 30: the wave travels
    values = cut.values.copy()
    cut.at(np.pi)
    assert np.allclose(cut.values, -values)
    cut.at(np.pi / 2)  # a quarter cycle on: what was the imaginary part
    assert np.allclose(cut.values, cut.turning.imag)

    from phofo_sim.physics.problem import current_pml, pml_set
    from phofo_sim.plotting import field_cut

    model, _ = three_hole_beam
    mode = three_hole_leaky[0]  # Q about 5: much of it in the PML
    with pml_set(model.mesh, model.pml("optics")):
        _, _, solved = field_cut(model, mode, ("z", 0.05), points=60)
    with pml_set(model.mesh, model.pml("mechanics")):
        _, _, cut = field_cut(model, mode, ("z", 0.05), points=60)
        assert sorted(current_pml(model.mesh)) == sorted(model.pml("mechanics"))
    assert np.allclose(cut, solved, rtol=0, atol=1e-9 * np.abs(solved).max())


def test_an_optical_mode_is_cut_in_the_pml_as_it_was_solved(three_hole_leaky, three_hole_beam):
    """With the PML set, NGSolve 6.2.2608 evaluates an H(curl) field in it as 0 at a point, but integrates it right.
    So a cut must go on across the start of the PML, in every component (the PML's stretch is 1 there), on its flat
    face and on its cylinder; and in the PML the field must be NGSolve's own mean over each element."""
    from ngsolve import CF, Integrate

    from phofo_sim.mesh.measurements import _element_regions, element_geometry
    from phofo_sim.physics.problem import pml_set
    from phofo_sim.plotting import field_cut
    from phofo_sim.plotting.modes import _cut_points, _field_at_points, _meshpoints

    model, _ = three_hole_beam
    mode, pml = three_hole_leaky[0], model.pml("optics")
    regions = _element_regions(model.mesh)
    for plane in (("z", 0.05), ("x", 0.1)):
        xy, _, field = field_cut(model, mode, plane, points=60, unfold=False)
        there = regions[_cut_points(model, mode, plane, 60)[3]]
        sides = {}  # the points where the PML starts, in one material: {(x, y, solid): [E outside, E in the PML]}
        for point, region, value in zip(np.round(xy, 6), there, field):
            sides.setdefault((*point, region.startswith("si")), [None, None])[int(region in pml)] = value
        outside, inside = map(np.array, zip(*(p for p in sides.values() if p[0] is not None and p[1] is not None)))
        assert len(inside) > 10
        assert np.linalg.norm(inside - outside) < 0.1 * np.linalg.norm(outside), plane

    prisms = np.flatnonzero(np.isin(regions, list(pml)) & element_geometry(model.mesh)["prism"])
    centres = np.tile([1 / 3, 1 / 3, 1 / 2], (len(prisms), 1))
    at_centre = _field_at_points(
        model, mode, _meshpoints(model.mesh, np.array([0.1, 0.1, 0.05]), centres, prisms, np.full(len(prisms), 6))
    )
    with pml_set(model.mesh, pml):
        means = np.array([Integrate(mode.vector()[c], model.mesh, element_wise=True).NumPy()[prisms] for c in range(3)])
        means = (means / Integrate(CF(1 + 0j), model.mesh, element_wise=True).NumPy()[prisms]).T
    assert np.linalg.norm(at_centre - means) < 0.1 * np.linalg.norm(means)  # one point for the mean: 5% here


def test_animate_writes_the_cuts_moving_through_a_cycle_in_panels_that_hold_still(three_hole_beam, tmp_path):
    """Four pictures at 4 per second whose tick labels do not jump, uy changing sign half a cycle on; what animate
    cannot draw (another file type, no deformation, the norm of an optical mode) is refused before anything is
    written."""
    from PIL import Image

    _, modes = three_hole_beam
    path = modes.animate(tmp_path / "mode.gif", which=1, quantity="uy", points=100, frames=4, fps=4, dpi=60)
    assert path == tmp_path / "mode.gif"
    with Image.open(path) as gif:
        assert gif.n_frames == 4  # none dropped as a copy of the one before: every picture differs from the last
        assert gif.info["duration"] == 250  # ms
        pictures = []
        for frame in range(4):
            gif.seek(frame)
            pictures.append(np.asarray(gif.convert("RGB")).astype(int))
    # The tick labels of the y axes, left of every panel, are the same in every picture: nothing jumps.
    left = [picture[:, : picture.shape[1] // 12] for picture in pictures]
    assert all(np.array_equal(left[0], strip) for strip in left[1:])
    # The first panel (top, left of the colour bar), where the beam moves along y: red less blue is the sign of uy,
    # the other way round half a cycle on.
    start, later = (picture[: picture.shape[0] // 2, : picture.shape[1] * 4 // 5] for picture in pictures[0:3:2])
    start, later = (picture[:, :, 0] - picture[:, :, 2] for picture in (start, later))
    assert (start > 60).sum() > 200 and (start < -60).sum() > 200
    # (where the beam is in both pictures: at its edges it has moved, and the background shows)
    both = np.abs(later) > 60
    assert (later[(start > 60) & both] < 0).mean() > 0.9
    assert (later[(start < -60) & both] > 0).mean() > 0.9

    refused = tmp_path / "refused"
    refused.mkdir()
    with pytest.raises(ValueError, match="ends in .gif"):
        modes.animate(refused / "mode.mp4")
    with pytest.raises(ValueError, match="deform > 0"):
        modes.animate(refused / "mode.gif", deform=0)
    for quantity in (None, "|E|"):  # the norm of an optical mode is the same all through the cycle
        with pytest.raises(ValueError, match="component of an optical mode"):
            animate_modes(SimpleNamespace(physics="optics"), refused / "mode.gif", quantity=quantity)
    assert not list(refused.iterdir())


def test_a_field_is_sampled_inside_an_element_whose_map_is_singular_on_an_edge():
    """A swept PML prism can have five of its six corners in one plane (where the layers along x meet those around a
    beam): det J is 0 on an edge, where an H(curl) field is NaN. The cuts and the 3D views sample just inside."""
    from netgen.meshing import Element3D, FaceDescriptor, MeshPoint, Pnt
    from netgen.meshing import Mesh as NetgenMesh
    from ngsolve import CF, GridFunction, HCurl, Mesh

    from phofo_sim.plotting import field_cut
    from phofo_sim.plotting.view3d import _evaluated_at

    ngmesh = NetgenMesh(dim=3)
    ngmesh.Add(FaceDescriptor(surfnr=1, domin=1, bc=1))
    corners = [(0, 0, 0), (0, 1, 0), (0, 0.2, 1), (-0.1, 0, 0), (0, 1.1, 0), (0, 0.3, 1.05)]  # only one off x = 0
    ngmesh.Add(Element3D(1, [ngmesh.Add(MeshPoint(Pnt(*corner))) for corner in corners]))
    mesh = Mesh(ngmesh)
    field = GridFunction(HCurl(mesh, order=2, complex=True))
    constant = (1.0, 0.5, 0.25)
    field.Set(CF(constant))
    model = SimpleNamespace(mesh=mesh, structure=None, pml=lambda physics: None)
    mode = SimpleNamespace(physics="optics", vector=lambda: field)
    _, _, cut = field_cut(model, mode, ("z", 0.5), points=20, unfold=False)  # crosses the edge between corners 1, 2
    assert np.allclose(cut, constant, atol=1e-6)
    nodes = np.arange(6)[None]
    at_corners = _evaluated_at(model, field, np.array(corners, float), nodes, np.zeros(6, int), np.arange(6))
    assert np.allclose(at_corners.reshape(-1, 3), constant, atol=1e-6)
