"""phofo_sim/plotting/view3d.py: the 3D views. Unfolding must mirror the elements right side out, join the halves on the mirror
planes and give the field the parity of its symmetry class; the views must draw what the cuts draw (features on
every mirrored part, a deformation that keeps two materials joined). The tests that draw need pyvista and are
skipped without it; they draw off screen."""

from types import SimpleNamespace

import numpy as np
import pytest
from small_models import AIR, HALF_THICKNESS, HALF_WIDTH, ISOTROPIC, LENGTH

import phofo_sim as ps
from phofo_sim import features, mechanics, view3d
from phofo_sim.geom import primitives as P
from phofo_sim.materials import Silicon, Vacuum
from phofo_sim.mesh.measurements import _element_regions

BREATHING = {"x": "symmetric", "y": "symmetric", "z": "symmetric"}
CAP = 0.04  # µm: the layer on the capped strip, thinner than the half slab under it


@pytest.fixture
def off_screen():
    """Makes plotters that draw without a window, and closes them after the test."""
    pv = pytest.importorskip("pyvista")
    made = []

    def make():
        made.append(pv.Plotter(off_screen=True, window_size=(400, 300)))
        return made[-1]

    yield make
    for plotter in made:
        plotter.close()


def _whole_mesh(model):
    coordinates, nodes = view3d._mesh_arrays(model.mesh)
    part, _, _ = view3d._part(coordinates, nodes, np.arange(len(nodes)))
    return part, coordinates


def _volumes(part):
    """The signed volume of every tetrahedron and of every prism (the mean of its two triangles times the mean of
    its three edges between them: exact for a right prism): the sign tells whether an element is right side out."""
    p = part.points
    edges = [p[part.tetrahedra[:, i]] - p[part.tetrahedra[:, 0]] for i in (1, 2, 3)]
    tetrahedra = np.einsum("ij,ij->i", np.cross(edges[0], edges[1]), edges[2]) / 6
    corners = [p[part.prisms[:, i]] for i in range(6)]
    triangles = sum(np.cross(corners[i + 1] - corners[i], corners[i + 2] - corners[i]) for i in (0, 3)) / 4
    up = sum(corners[i + 3] - corners[i] for i in range(3)) / 3
    return tetrahedra, np.einsum("ij,ij->i", triangles, up)


def test_unfolding_mirrors_the_elements_right_side_out_and_joins_the_halves(three_hole_beam):
    """Across every mirror plane, or across some only, leaving the model open on the others."""
    model, _ = three_hole_beam
    part, coordinates = _whole_mesh(model)
    before = _volumes(part)
    points_before = len(part.points)
    view3d._unfold(part, model.structure, coordinates)
    for volumes, volumes_before in zip(_volumes(part), before):
        assert len(volumes) == 8 * len(volumes_before)  # three mirror planes
        if len(volumes_before):
            assert np.all(np.sign(volumes) == np.sign(volumes_before[0]))  # none inside out
            assert volumes.sum() == pytest.approx(8 * volumes_before.sum(), rel=1e-12)
    # a point on a mirror plane is one point of both halves: no point is there twice
    assert len(np.unique(np.round(part.points, 9), axis=0)) == len(part.points) < 8 * points_before

    part, coordinates = _whole_mesh(model)  # across x only: still cut open on y = 0 and z = 0
    view3d._unfold(part, model.structure, coordinates, only=("x",))
    for volumes, volumes_before in zip(_volumes(part), before):
        assert len(volumes) == 2 * len(volumes_before)
    low, high = part.points.min(axis=0), part.points.max(axis=0)
    assert low[0] == pytest.approx(-high[0])  # both sides of x = 0
    assert low[1] >= -1e-9 and low[2] >= -1e-9


def test_an_unfolded_field_has_the_parity_of_its_class(three_hole_beam):
    """Across a plane of an even class the field mirrors as a vector does (its component along the normal changes
    sign); across a plane of an odd class it is minus that. Mechanics and optics, no plane odd or x or z."""
    model, _ = three_hole_beam
    for physics, even, odd in (("mechanics", "symmetric", "antisymmetric"), ("optics", "pmc", "pec")):
        for odd_axis in (None, "x", "z"):
            part, coordinates = _whole_mesh(model)
            random = np.random.default_rng(1)
            part.vector = random.normal(size=(len(part.points), 3)) + 1j * random.normal(size=(len(part.points), 3))
            symmetry = {axis: odd if axis == odd_axis else even for axis in "xyz"}
            view3d._unfold(part, model.structure, coordinates, SimpleNamespace(symmetry=symmetry, physics=physics))
            index = {tuple(point): i for i, point in enumerate(np.round(part.points, 9))}
            for c, axis in enumerate("xyz"):
                mirror = np.where(np.arange(3) == c, -1, 1)
                off_plane = np.flatnonzero(part.points[:, c] > 1e-6)
                image = np.array([index[tuple(point)] for point in np.round(part.points[off_plane] * mirror, 9)])
                sign = -1 if axis == odd_axis else 1
                assert np.allclose(part.vector[image], sign * mirror * part.vector[off_plane]), (physics, odd_axis)


def _lines(plotter):
    """The meshes of a plotter that are lines only: the declared features."""
    return [mesh for mesh in plotter.meshes if mesh.n_lines and mesh.n_lines == mesh.n_cells]


def test_show_mesh_draws_the_features_on_every_mirrored_part_and_the_clip_widget_as_the_clip(
    three_hole_beam, off_screen
):
    """The features on both sides of every mirror plane; the clip widget starts at the clip and draws as the clip
    does, and dragged it draws the elements up to the new plane in the place of the ones before."""
    model, _ = three_hole_beam
    folded = _lines(view3d.show_mesh(model, plotter=off_screen()))
    unfolded = _lines(view3d.show_mesh(model, unfold=True, plotter=off_screen()))
    assert sum(mesh.n_lines for mesh in folded) == sum(len(m.feature.sample_lines(20)) for m in model.report.features)
    assert sum(mesh.n_lines for mesh in unfolded) == 8 * sum(mesh.n_lines for mesh in folded) > 0
    for mesh in unfolded:
        low, high = np.array(mesh.bounds[::2]), np.array(mesh.bounds[1::2])
        assert np.allclose(low, -high)  # on both sides of every mirror plane

    model, _ = three_hole_beam

    def drawn(plotter):  # of the solids and of the rest: the number of faces, and how far they reach in y
        surfaces = [mesh for mesh in plotter.meshes if "solid" in mesh.cell_data]
        solids, rest = (
            [mesh for mesh in surfaces if mesh.cell_data["solid"].all() == wanted] for wanted in (True, False)
        )
        assert len(solids) == len(rest) == 1  # air and PML apart from the solids, each drawn once
        assert not rest[0].cell_data["solid"].any()
        return [(mesh.n_cells, mesh.bounds[3]) for mesh in (solids[0], rest[0])]

    clipped = view3d.show_mesh(model, parts="all", clip=("y", 0.15), plotter=off_screen())
    dragged = view3d.show_mesh(model, parts="all", clip=("y", 0.15), widget=True, plotter=off_screen())
    assert drawn(dragged) == drawn(clipped)  # the same elements
    whole = view3d.show_mesh(model, parts="all", plotter=off_screen())
    assert drawn(clipped)[0][1] < drawn(whole)[0][1]  # the solids end near the plane (whole elements: just past it)

    # drag the plane to y = 0.05: the elements up to there, drawn in the place of the ones before
    actors = len(dragged.actors)
    plane = dragged.widgets.plane_widgets[0]
    plane.SetOrigin(0.5, 0.05, 0.1)
    plane.InvokeEvent("EndInteractionEvent")
    assert len(dragged.actors) == actors
    assert drawn(dragged)[0][1] < drawn(clipped)[0][1]
    assert drawn(dragged)[1] != drawn(clipped)[1]  # air and PML are clipped with the solids


def test_plot_mode_draws_a_mechanical_mode_deformed_and_moving_no_further(three_hole_beam, off_screen):
    """Unfolded, deformed, coloured by |u|; in motion a surface moves out and back, and no further than plot_mode
    draws it."""
    _, modes = three_hole_beam
    plotter = view3d.plot_mode(modes, which=0, plotter=off_screen())
    surface = next(mesh for mesh in plotter.meshes if "shift" in mesh.point_data and not mesh.n_lines)
    assert np.abs(surface.point_data["shift"]).max() > 0
    assert 0.9 < surface.point_data["|u| / max"].max() <= 1  # 1 is the largest in the mesh, maybe inside the beam
    low, high = np.array(surface.bounds[::2]), np.array(surface.bounds[1::2])
    assert np.allclose(low, -high)  # unfolded: the whole beam
    assert plotter.screenshot(return_img=True).std() > 0  # something is drawn

    settings = dict(which=1, quantity="uy", deform=0.25, unfold=True, planes=None, isosurface=None, crop=0.01)
    _, drawn = view3d._draw_mode(modes, **settings, plotter=off_screen())
    _, moving = view3d._draw_mode(modes, **settings, plotter=off_screen(), whole_cycle=True)
    still, surface = drawn[0], moving[0]
    assert 0 < np.abs(surface.shift).max() <= np.abs(still.shift).max() * (1 + 1e-12)  # capped for both halves
    start, values = surface.surface.points.copy(), surface.surface.point_data[surface.label].copy()
    surface.at(np.pi)
    assert np.allclose(surface.surface.points - surface.rest, -(start - surface.rest))
    assert np.allclose(surface.surface.point_data[surface.label], -values)
    surface.at(2 * np.pi)
    assert np.allclose(surface.surface.points, start)


def capped_strip():
    """The silicon strip of small_models with a thin layer of another solid on top, in air: two solid materials
    that meet in a plane."""
    from netgen.occ import Glue

    top = HALF_THICKNESS + CAP
    silicon = P.box((0, 0, 0), (LENGTH, HALF_WIDTH, HALF_THICKNESS)).mat("si")
    cap = P.box((0, 0, HALF_THICKNESS), (LENGTH, HALF_WIDTH, top)).mat("cap")
    air = (P.box((0, 0, 0), (LENGTH, HALF_WIDTH + AIR, top + AIR)) - silicon - cap).mat("air")
    shape = Glue([silicon, cap, air])
    P.name_outside_faces(shape, mirrors=("x", "y", "z"), outer={"x": LENGTH, "y": HALF_WIDTH + AIR, "z": top + AIR})
    feature_list = [
        features.across(
            "thickness", [((0.5, 0.1, 0), (0.5, 0.1, HALF_THICKNESS))], group="thickness", region="si", mirrored=True
        ),
        features.across("cap", [((0.5, 0.1, HALF_THICKNESS), (0.5, 0.1, top))], group="thickness", region="cap"),
    ]
    return ps.Structure(
        shape,
        {"si": Silicon(), "cap": ISOTROPIC, "air": Vacuum()},
        mirrors=("x", "y", "z"),
        features=feature_list,
        nominal={"optics": 194e12, "mechanics": 5e9},
        name="capped strip",
    )


def test_two_materials_stay_joined_when_a_mode_is_drawn_deformed(off_screen):
    """One deformation scale for all the solids: the points that the two materials share at rest are still shared
    by their two drawn surfaces. show_mesh by material draws each material once, and only the regions asked for."""
    model = capped_strip().mesh("smoke", quiet=True)
    modes = mechanics.solve(model, near=5e9, n_modes=1, symmetry=BREATHING, quiet=True)
    _, nodes = view3d._mesh_arrays(model.mesh)
    regions = _element_regions(model.mesh)
    shared = np.intersect1d(nodes[regions == "si"], nodes[regions == "cap"])
    shared = shared[shared >= 0]
    assert len(shared) > 0

    plotter = view3d.plot_mode(modes, which=0, unfold=False, plotter=off_screen())
    surfaces = [mesh for mesh in plotter.meshes if "shift" in mesh.point_data and not mesh.n_lines]
    assert len(surfaces) == 2  # one per material
    assert min(np.abs(surface.point_data["shift"]).max() for surface in surfaces) > 0
    first, second = (np.round(surface.points, 9) for surface in surfaces)
    drawn_by_both = len(set(map(tuple, first)) & set(map(tuple, second)))
    assert drawn_by_both == len(shared)

    def materials(plotter):  # the surfaces drawn, by the material each shows
        drawn = [mesh for mesh in plotter.meshes if "material" in mesh.cell_data and not mesh.n_lines]
        return sorted(int(mesh.cell_data["material"][0]) for mesh in drawn), drawn

    both, drawn = materials(view3d.show_mesh(model, colour="material", plotter=off_screen()))
    assert both == [0, 1]  # the silicon and the cap, each one surface; the air is not a solid
    for mesh in drawn:
        assert len(np.unique(mesh.cell_data["material"])) == 1
    cap_only, _ = materials(view3d.show_mesh(model, parts=["cap"], colour="material", plotter=off_screen()))
    assert cap_only == [1]
    _, opened = materials(view3d.show_mesh(model, colour="material", unfold="x", plotter=off_screen()))
    for mesh in opened:
        assert mesh.bounds[0] == pytest.approx(-mesh.bounds[1]) and mesh.bounds[2] >= -1e-9
    with pytest.raises(ValueError, match="no region"):
        view3d.show_mesh(model, parts=["oxide"], plotter=off_screen())
    with pytest.raises(ValueError, match="colour"):
        view3d.show_mesh(model, colour="region", plotter=off_screen())


def test_plot_release_draws_the_solids_where_the_release_moves_them(off_screen):
    """The beam-column of the prestress tests, bent across its width by a temperature: drawn 100 times as large, it
    reaches out by 100 times its largest u_y, both halves (unfolded across x = 0) bend the same way, and the colour is
    u_y in nm."""
    from ngsolve import x, y
    from small_models import COLUMN, COLUMN_ALPHA, COLUMN_E, COLUMN_G, beam_column

    model, _, _ = beam_column(10e6, maxh=0.2)
    heating = COLUMN_G * y * (x * x - COLUMN["length"] ** 2 / 4)
    released = mechanics.release(model, order=2, temperature=heating, quiet=True)
    plotter = view3d.plot_release(released, colour="uy", scale=100, plotter=off_screen())
    surfaces = [mesh for mesh in plotter.meshes if "u" in mesh.point_data and not mesh.n_lines]
    assert len(surfaces) == 1  # one material
    surface = surfaces[0]
    uy = surface.point_data["u"][:, 1]
    assert np.abs(uy).max() > 1e-7
    assert surface.point_data["uy (nm)"] == pytest.approx(uy * 1e3)
    assert surface.bounds[2] == pytest.approx(-COLUMN["width"] / 2 + 100 * uy.min(), abs=1e-9)  # bent towards -y
    rest = surface.points - 100 * surface.point_data["u"]
    left, right = rest[:, 0] < -1e-6, rest[:, 0] > 1e-6
    assert np.sort(uy[left]) == pytest.approx(np.sort(uy[right]), abs=1e-12)  # symmetric across x = 0
    assert rest[:, 2].min() == pytest.approx(-COLUMN["thickness"] / 2)  # unfolded across z = 0 too
    with pytest.raises(ValueError, match="colour"):
        view3d.plot_release(released, colour="σxx", plotter=off_screen())
    with pytest.raises(ValueError, match="nothing has moved"):
        view3d.plot_release(released, colour="uy", before=True, plotter=off_screen())
    with pytest.raises(ValueError, match="not solid regions"):
        view3d.plot_release(released, parts=["oxide"], plotter=off_screen())

    # The stress after release: a shear stress xy changes sign across the mirror plane x = 0, von Mises does not.
    plotter = view3d.plot_release(released, colour="von Mises", plotter=off_screen())
    (surface,) = [mesh for mesh in plotter.meshes if "stress (MPa)" in mesh.point_data and not mesh.n_lines]
    stress = surface.point_data["stress (MPa)"]
    assert surface.point_data["von Mises (MPa)"] == pytest.approx(view3d.von_mises(stress))
    rest = surface.points - surface.point_data["u"]
    left, right = rest[:, 0] < -1e-6, rest[:, 0] > 1e-6
    assert np.abs(stress[:, 5]).max() > 1e-4  # some 0.3 kPa
    assert np.sort(stress[left, 5]) == pytest.approx(np.sort(-stress[right, 5]), abs=1e-12)
    # Before release: the film stress along x and the thermal stress -E α T / (1 - 2ν) of the temperature, at rest.
    plotter = view3d.plot_release(released, colour="sxx", before=True, plotter=off_screen())
    (surface,) = [mesh for mesh in plotter.meshes if "stress (MPa)" in mesh.point_data and not mesh.n_lines]
    x_, y_ = surface.points[:, 0], surface.points[:, 1]
    temperature = COLUMN_G * y_ * (x_**2 - COLUMN["length"] ** 2 / 4)
    expected = 10 - COLUMN_E * COLUMN_ALPHA * temperature / (1 - 2 * 0.22) * 1e-6
    assert surface.point_data["sxx (MPa)"] == pytest.approx(expected, abs=1e-9)
    assert np.abs(surface.point_data["stress (MPa)"][:, 3:]).max() < 1e-9  # no shear before release
    assert np.all(surface.point_data["u"] == 0)
    # A scaled release: the film stress and the temperature are each scaled once.
    plotter = view3d.plot_release(released.scaled(0.5), colour="sxx", before=True, plotter=off_screen())
    (surface,) = [mesh for mesh in plotter.meshes if "stress (MPa)" in mesh.point_data and not mesh.n_lines]
    assert surface.point_data["sxx (MPa)"] == pytest.approx(0.5 * expected, abs=1e-9)


def test_animate_writes_a_mode_moving_through_its_cycle(three_hole_beam, off_screen, tmp_path):
    """Eight pictures at 4 per second, the background the same white in each, the beam moving along y through
    zero and back; what animate cannot draw (another file type, the norm of an optical mode, no deformation) is
    refused before anything is written."""
    from PIL import Image

    _, modes = three_hole_beam
    placed = []
    path = view3d.animate(
        modes,
        tmp_path / "mode.gif",
        which=1,
        quantity="uy",
        frames=8,
        fps=4,
        camera=placed.append,
        plotter=off_screen(),
    )
    assert path == tmp_path / "mode.gif"
    assert len(placed) == 1 and placed[0].camera_set  # called once, with the plotter, after the view is set
    with Image.open(path) as gif:
        assert gif.n_frames == 8  # none dropped as a copy of the one before: every picture differs from the last
        assert gif.info["duration"] == 250  # ms
        pictures, backgrounds = [], set()
        for frame in range(8):
            gif.seek(frame)
            pictures.append(np.asarray(gif.convert("RGB")).astype(int))
            backgrounds.add(tuple(pictures[-1][-1, -1]))  # a corner: nothing is drawn there
    assert len(backgrounds) == 1 and min(backgrounds.pop()) >= 250  # white, and the same white in every picture
    pictures = pictures[0:5:2]  # the start, a quarter and half a cycle on
    # the pixels that are red or blue, left of the colour bar: the beam where it moves along y
    coloured = [int((np.ptp(picture[:, : picture.shape[1] * 2 // 3], axis=2) > 60).sum()) for picture in pictures]
    assert coloured[0] > 1000 and coloured[2] > 1000  # uy at its largest, either way
    assert coloured[1] < 0.1 * coloured[0]  # and passing through zero in between (Q is 3,800)
    assert np.abs(pictures[0] - pictures[2]).mean() > 1  # the other half of the cycle is not the first again

    refused = tmp_path / "refused"
    refused.mkdir()
    with pytest.raises(ValueError, match="ends in .gif"):
        view3d.animate(modes, refused / "mode.mp4")
    for quantity in (None, "|E|", "uy"):  # the norm of an optical mode is the same all through the cycle
        with pytest.raises(ValueError, match="component of an optical mode"):
            view3d.animate(SimpleNamespace(physics="optics"), refused / "mode.gif", quantity=quantity)
    with pytest.raises(ValueError, match="deform > 0"):
        view3d.animate(modes, refused / "mode.gif", deform=0)
    assert not list(refused.iterdir())


def test_animate_turns_a_component_of_an_optical_mode_on_its_cuts(three_hole_leaky, off_screen, tmp_path):
    from PIL import Image

    settings = dict(which=2, quantity="Ey", planes=[("z", 0)])
    path = view3d.animate(three_hole_leaky, tmp_path / "optical.gif", **settings, frames=8, plotter=off_screen())
    with Image.open(path) as gif:
        assert gif.n_frames == 8
        pictures = []
        for frame in (0, 4):  # the start and half a cycle on
            gif.seek(frame)
            picture = np.asarray(gif.convert("RGB")).astype(int)
            height, width = picture.shape[:2]  # left of the colour bar and above the axes: both red and blue
            pictures.append(picture[: height * 7 // 10, : width * 2 // 3])
    start, later = (picture[:, :, 0] - picture[:, :, 2] for picture in pictures)  # red less blue: the sign of Ey
    assert (start > 60).sum() > 200 and (start < -60).sum() > 200  # of 80,000 pixels: the cut is small here
    # half a cycle on the field has the other sign: what was red is blue, and the other way round
    assert (later[start > 60] < 0).mean() > 0.9
    assert (later[start < -60] > 0).mean() > 0.9

    _, moving = view3d._draw_mode(
        three_hole_leaky, **settings, deform=0.25, unfold=True, isosurface=None, crop=0.01, plotter=off_screen()
    )
    cut = moving[0]
    assert cut.shift is None and np.abs(cut.value.imag).max() > 0.05  # a cut stays where it is; the wave travels
    points, values = cut.surface.points.copy(), cut.surface.point_data[cut.label].copy()
    cut.at(np.pi)
    assert np.array_equal(cut.surface.points, points)
    assert np.allclose(cut.surface.point_data[cut.label], -values)
    cut.at(np.pi / 2)  # a quarter cycle on: what was the imaginary part
    assert np.allclose(cut.surface.point_data[cut.label], cut.value.imag)


def test_save_html_writes_a_page_with_the_view_buttons(off_screen, tmp_path):
    """The page keeps what the export wrote and gets the view script before its </body>; views=False leaves it out."""
    pytest.importorskip("trame_vtk")
    pv = pytest.importorskip("pyvista")
    plotter = off_screen()
    plotter.add_mesh(pv.Cube())
    view3d.save_html(plotter, tmp_path / "cube.html")
    page = (tmp_path / "cube.html").read_text(encoding="utf-8")
    assert "OfflineLocalView" in page and "phofo-views" in page
    assert page.rindex("phofo-views") < page.rindex("</body>")
    view3d.save_html(plotter, tmp_path / "plain.html", views=False)
    assert "phofo-views" not in (tmp_path / "plain.html").read_text(encoding="utf-8")
