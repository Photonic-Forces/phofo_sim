"""phofo_sim/solve/driven and phofo_sim/solve/modal: driven solves, and their decomposition onto eigenmodes and by
AAA.

The checks are exact properties of the discrete problem (phofo_sim/solve/modal): on each eigenmode the response
has the coefficient x_nᵀ b / (λ_n - λ), and its poles in λ are the eigenvalues, with residues -x_n (x_nᵀ b). On an octant
of a closed metal box (lossless: the power is 0) and on the three-hole beam's mechanics, which has a PML. The
benchmarks against exact answers (a dipole in free space, the Mie sphere) are in phofo_sim/benchmarks/mie_sphere.py
and tests/manual/test_mie_sphere.py.
"""

import numpy as np
import pytest
from conftest import BREATHING

from phofo_sim import driven, modal, optics
from phofo_sim.geom import primitives as P
from phofo_sim.materials import Vacuum
from phofo_sim.model import Structure
from phofo_sim.solve.modal import set_valued_aaa

HALF = (0.5, 0.4, 0.3)  # µm: the octant of the box
Z_CURRENT = {"x": "pmc", "y": "pmc", "z": "pec"}  # E_z even about every plane: a z current at the centre


# ------------------------------------------------------------------------------------------------- AAA alone


def test_aaa_of_one_function_has_the_poles_of_scipys_and_set_valued_aaa_finds_shared_poles():
    """One function: the poles SciPy's AAA finds. Several: the poles they share, and each function's residues."""
    from scipy.interpolate import AAA

    z = np.linspace(-2, 2, 40)
    f = 1 / (z - 0.5 - 0.1j) + 2 / (z + 1.2 - 0.05j) + 0.3 * z
    ours = np.sort_complex(set_valued_aaa(z, f).poles())
    theirs = AAA(z, f).poles()
    for pole in (0.5 + 0.1j, -1.2 + 0.05j):
        assert np.min(np.abs(ours - pole)) < 1e-10
        assert np.min(np.abs(theirs - pole)) < 1e-10

    z = np.linspace(0, 10, 30)
    poles = np.array([3.0 - 0.2j, 3.1 - 0.2j, 7.0 - 0.5j])
    residues = np.array([[1.0, 0.5, 2.0], [0.0, 1.0, -1.0], [3.0, 0.0, 0.5]])  # (functions, poles)
    values = residues @ (1 / (z[None, :] - poles[:, None]))
    fit = set_valued_aaa(z, values)
    found = fit.poles()
    nearest = [int(np.argmin(np.abs(found - p))) for p in poles]
    assert np.allclose(found[nearest], poles, atol=1e-10)
    assert np.allclose(fit.residues(found[nearest]), residues, atol=1e-8)
    assert fit.error < 1e-12


# ------------------------------------------------------------------------------------------------- optics, box


@pytest.fixture(scope="module")
def box():
    """The box octant, its modes between 200 and 600 THz in the class of a z current, and the response to one at
    16 frequencies across them."""
    shape = P.box((0, 0, 0), HALF).mat("air")
    P.name_outside_faces(shape, mirrors=("x", "y", "z"), outer=dict(zip("xyz", HALF)))
    structure = Structure(shape, {"air": Vacuum()}, mirrors=("x", "y", "z"), nominal={"optics": 600e12}, name="box")
    model = structure.mesh("medium", quiet=True, points_per_wavelength={"optics": 10})
    modes = optics.solve(model, window=(200e12, 600e12), symmetry=Z_CURRENT, q_min=0, quiet=True)
    source = driven.current_element((0, 0, 0), (0, 0, 1e-12), 0.05)
    response = driven.solve(model, source, np.linspace(250e12, 550e12, 16), symmetry=Z_CURRENT, quiet=True)
    return model, modes, response


def test_a_driven_box_decomposes_onto_its_modes(box):
    """The coefficients on the modes are those of the identity, and at its resonance the response is that mode; the
    lossless box takes no power and each solve is accurate; AAA finds the mode inside the samples as a pole with its
    shape."""
    _, modes, response = box
    projection = modal.project(response, modes)
    assert projection.identity_error < 1e-9
    near = int(np.argmin(np.abs(response.frequencies.real - modes[1].frequency.real)))
    assert projection.remainder[near] < 0.01
    assert np.all(response.power() == 0)
    assert response.residuals.max() < 1e-10
    resonances = modal.aaa(response)
    inside = modes.select(window=(250e12, 550e12))
    rows = resonances.compare(inside[:1])  # 488 THz; the 556 THz pair is a degenerate pair at the edge
    _, i, eigenvalue_error, shape_error = rows[0]
    assert resonances.inside[i]
    assert eigenvalue_error < 1e-6
    assert abs(shape_error) < 1e-9


def test_a_driven_solve_and_its_projection_are_checked(box):
    """A driven solve needs the class of its source, and a source inside the model; a mode of another class cannot
    be projected. A source takes one region name or several: one name is one region, not its letters (it was
    joined as "a|i|r", which matches no region)."""
    model, _, response = box
    source = driven.current_element((0, 0, 0), (0, 0, 1e-12), 0.05)
    with pytest.raises(ValueError, match="symmetry class"):
        driven.solve(model, source, [300e12], quiet=True)
    with pytest.raises(ValueError, match="gives nothing"):  # a source outside the model
        driven.solve(model, driven.current_element((5, 5, 5), (0, 0, 1e-12), 0.05), [300e12], symmetry=Z_CURRENT)
    other = optics.solve(model, near=400e12, n_modes=2, symmetry={"x": "pec", "y": "pmc", "z": "pec"}, quiet=True)
    with pytest.raises(ValueError, match="another class"):
        modal.project(response, other)
    assert driven.current_element((0, 0, 0), (0, 0, 1e-12), 0.05, regions="air").regions == ("air",)
    assert driven.point_force((0, 0, 0), (0, 1e-9, 0), 0.04, regions=["si", "si_pml"]).regions == ("si", "si_pml")
    assert driven.current_density((0, 0, 1), regions="air").regions == ("air",)
    assert driven.current_element((0, 0, 0), (0, 0, 1e-12), 0.05).regions is None  # wherever the field is


# ------------------------------------------------------------------------------------- mechanics, with a PML


def test_a_driven_beam_in_a_pml_decomposes_onto_its_breathing_mode(three_hole_beam):
    model, modes = three_hole_beam
    mode = modes[0]
    f0, width = mode.frequency.real, mode.frequency.real / mode.Q
    frequencies = f0 + width * np.linspace(-3, 3, 9)
    source = driven.point_force((0.0, 0.15, 0.0), (0, 1e-9, 0), 0.04)  # across the beam, mirrored about y = 0
    response = driven.solve(model, source, frequencies, symmetry=BREATHING, quiet=True)
    assert response.power().min() > 0  # the PML takes what the beam radiates
    assert modal.project(response, modes).identity_error < 1e-9
    resonances = modal.aaa(response)
    _, i, eigenvalue_error, shape_error = resonances.compare(modes[:1])[0]
    assert eigenvalue_error < 1e-6
    assert abs(shape_error) < 1e-6


# ------------------------------------------------------------------------------------- ports

# The transmission of a straight waveguide and of a cavity, through ports, are benchmarks of their own (minutes):
# tests/manual/test_transmission.py. Here what ports.add does to a structure and its mesh, and the port's mode alone.


def test_a_port_is_a_slab_of_copied_regions_with_its_faces_identified():
    from phofo_sim.mesh.measurements import identification_translations
    from phofo_sim.solve.driven import ports

    shape = P.box((-1, 0, 0), (1, 0.3, 0.2)).mat("air")
    P.name_outside_faces(shape, mirrors=("y", "z"), outer={"x": [-1, 1], "y": 0.3, "z": 0.2})
    structure = Structure(shape, {"air": Vacuum()}, mirrors=("y", "z"), nominal={"optics": 200e12}, name="bar")
    with_ports = ports.add(structure, (-0.5, 0.5), 0.3)
    assert sorted(with_ports.materials) == ["air", "air_port1", "air_port2"]
    assert [(p.name, p.direction) for p in with_ports.ports] == [("port1", 1), ("port2", -1)]
    assert with_ports.region_family("air") == {"air", "air_port1", "air_port2"}
    model = with_ports.mesh("smoke", quiet=True)
    translations = identification_translations(model.mesh)
    assert len(translations) == 2 and np.allclose(translations, [(0.3, 0, 0)] * 2)
    assert {"periodic_port1", "periodic_port2"} <= set(model.mesh.GetBoundaries())
    one = ports.add(structure, (0.5,), 0.3)  # a single port launches towards x = 0
    assert one.ports[0].direction == -1


def _bar(**others):
    """A bar of air, 2 x 1 x 0.2 µm, with other boxes of air in it as regions of their own, by name."""
    from netgen.occ import Glue

    air = P.box((-1, 0, 0), (1, 1.0, 0.2))
    for other in others.values():
        air = air - other
    shape = Glue([air.mat("air"), *(other.mat(name) for name, other in others.items())])
    P.name_outside_faces(shape, mirrors=("y", "z"), outer={"x": [-1, 1], "y": 1.0, "z": 0.2})
    return Structure(
        shape, dict.fromkeys(["air", *others], Vacuum()), mirrors=("y", "z"), nominal={"optics": 200e12}, name="bar"
    )


def test_ports_with_windows_share_an_x_and_keep_only_the_walls_inside_the_model():
    from phofo_sim.solve.driven import ports

    windows = [{"y": (-1, 0.4)}, {"y": (0.6, None), "z": (None, 0.1)}]  # the first reaches past the plane y = 0
    structure = ports.add(_bar(), (0.5, 0.5), (0.3, 0.4), windows=windows, directions=(1, -1))
    first, second = structure.ports
    assert first.window == ((None, 0.4), (None, None)) and second.window == ((0.6, None), (None, 0.1))
    assert (first.direction, second.direction, first.length, second.length) == (1, -1, 0.3, 0.4)
    model = structure.mesh("smoke", quiet=True)
    assert {"wall_port1", "wall_port2"} <= set(model.mesh.GetBoundaries())
    numbers = {ports._identification(model, port)[0] for port in structure.ports}
    assert numbers == {0, 1}
    # a second call adds to the ports there are, and the first ones stay periodic
    more = ports.add(ports.add(_bar(), (0.5,), 0.3, windows=windows[0]), (0.5,), 0.4, windows=windows[1])
    assert [p.name for p in more.ports] == ["port1", "port2"]
    model = more.mesh("smoke", quiet=True)
    assert {ports._identification(model, port)[0] for port in more.ports} == {0, 1}


def test_ports_that_cannot_work_are_refused():
    from phofo_sim.solve.driven import ports

    # a guide, uniform, and beside it a block that ends inside the slab: the guide's faces are copies, the rest not
    beside = _bar(guide=P.box((-1, 0.1, 0), (1, 0.3, 0.2)), block=P.box((-0.5, 0.6, 0), (0, 0.8, 0.2)))
    with pytest.raises(ValueError, match="not copies of each other .in air, block"):
        ports.add(beside, (-0.5,), 0.3)
    assert ports.add(beside, (-0.5,), 0.3, windows={"y": (None, 0.5)}).ports  # a window leaves the block out
    for wrong, options in {
        "overlap or touch": dict(positions=(0.5, 0.5)),
        "overlap or touc": dict(positions=(0.5, 0.5), windows=[{"y": (None, 0.5)}, {"y": (0.5, None)}]),
        "nothing of the model": dict(positions=(0.5,), windows={"y": (2, 3)}),
        "low must be below high": dict(positions=(0.5,), windows={"y": (0.5, 0.2)}),
        "limits in y and z": dict(positions=(0.5,), windows={"x": (0.2, 0.5)}),
        "as many windows": dict(positions=(0.5,), windows=[None, None]),
        "same name": dict(positions=(-0.5, 0.5), names=("a", "a")),
        "along .1 or -1": dict(positions=(0.5,), directions=(0,)),
    }.items():
        with pytest.raises(ValueError, match=wrong):
            ports.add(_bar(), length=0.3, **options)


def test_a_window_leaves_the_mode_of_the_guide_and_warns_when_it_cuts_it_off():
    """The Chan 2012 strip: walls 0.5 µm from it move n_eff by less than 1e-3 (order 1), walls at 0.15 µm by more and
    with a warning. A mode that travels against the port, folded back by the slab's length, is not taken."""
    from phofo_sim.geom import nanobeam
    from phofo_sim.linalg.operators import free_dof_indices
    from phofo_sim.messages import SimulationWarning
    from phofo_sim.solve.driven import ports
    from phofo_sim.solve.eigen.modes import model_forms

    te_like = {"y": "pec", "z": "pmc"}

    def mode(margin):
        window = margin and {"y": (None, 0.2645 + margin), "z": (None, 0.11 + margin)}
        model = nanobeam.in_line(None, waveguide=0.8, width=0.529, port_window=window).mesh("smoke", quiet=True)
        problem = model_forms(model, "optics", te_like, 1)
        modes = ports.PortModes(model, problem, free_dof_indices(problem.space), te_like, 1)
        return modes.mode("port1", 194e12)

    whole, wide = mode(None), mode(0.5)
    assert whole.wall_share == 0 and wide.wall_share < ports.WALL_SHARE_LIMIT
    assert abs(wide.effective_index / whole.effective_index - 1) < 1e-2
    with pytest.warns(SimulationWarning, match="walls of its window"):
        cut = mode(0.15)
    assert abs(cut.effective_index - whole.effective_index) > 3 * abs(wide.effective_index - whole.effective_index)


def _strip(width, height, solver="2d", cut=None):
    """A quarter of a strip (n = 3.48) of half-width and half-height given, in a metal box of 0.7 x 0.6 µm half-size,
    0.9 µm long, with one port; `cut` is a box taken out of the strip."""
    from netgen.occ import Glue

    from phofo_sim.materials import Isotropic
    from phofo_sim.solve.driven import ports

    core, box = P.box((0, 0, 0), (0.9, width, height)), P.box((0, 0, 0), (0.9, 0.7, 0.6))
    core = core - cut if cut else core
    shape = Glue([core.mat("core"), (box - core).mat("air")])
    P.name_outside_faces(shape, mirrors=("y", "z"), outer={"x": (0, 0.9), "y": 0.7, "z": 0.6})
    materials = {"core": Isotropic(n=3.48), "air": Vacuum()}
    structure = Structure(shape, materials, mirrors=("y", "z"), nominal={"optics": 194e12}, name="strip")
    return ports.add(structure, (0.45,), 0.79, solver=solver, directions=(1,))


def test_the_2d_modes_of_a_dielectric_layer_are_the_exact_ones():
    """A layer |y| < 0.3 µm of n = 3.48 as high as the box, E along z (metal above and below), metal at y = 0.7 µm. In
    the layer E_z = cos(κy) (even) or sin(κy) (odd), outside it sinh(γ(0.7 - y)): the exact β solve
    κ tan κh = γ coth γd (even) and -κ cot κh = γ coth γd (odd)."""
    from scipy.optimize import brentq

    from phofo_sim.solve.driven import cross_section
    from phofo_sim.solve.driven.scattered import wavenumber

    frequency, half, gap, index = 194e12, 0.3, 0.4, 3.48
    k0 = wavenumber(frequency)

    def exact(branch, odd):
        """The β whose κh lies on the given branch, a quarter turn wide."""

        def mismatch(turn):
            kappa = turn / half
            gamma = np.sqrt((index**2 - 1) * k0**2 - kappa**2 + 0j)
            side = -kappa / np.tan(turn) if odd else kappa * np.tan(turn)
            return (side - gamma / np.tanh(gamma * gap)).real

        low = branch * np.pi / 2
        turn = brentq(mismatch, low + 1e-9, low + np.pi / 2 - 1e-9)
        return np.sqrt((index * k0) ** 2 - (turn / half) ** 2)

    model = _strip(half, 0.6).mesh("smoke", quiet=True)
    even = cross_section.modes(model, "port1", frequency, {"y": "pmc", "z": "pec"}, n_modes=2)
    odd = cross_section.modes(model, "port1", frequency, {"y": "pec", "z": "pec"}, near=exact(1, True))
    assert even[0].wavevector == pytest.approx(exact(0, False), rel=1e-6)
    assert min(abs(mode.wavevector / exact(1, True) - 1) for mode in odd) < 1e-6  # the class has others, with E_y
    # the field: along z, cos κy in the layer
    kappa = np.sqrt((index * k0) ** 2 - even[0].wavevector ** 2)
    y = np.linspace(0.02, 0.28, 5)
    field = even[0].at(y, np.full(5, 0.3))
    assert np.allclose(field[:, 2] / field[0, 2], np.cos(kappa * y) / np.cos(kappa * y[0]), atol=1e-4)
    assert abs(field[:, :2]).max() < 1e-4 * abs(field[:, 2]).max()


def test_a_2d_mode_on_the_slabs_mesh_is_nearly_the_slabs_own():
    """The 2D mode of a strip, put on the port's slab, holds the slab's own mode with all its power, travelling the same
    way, but for the error of the mesh; and the modes of a port with solver="2d" do not search for β."""
    import dataclasses

    from phofo_sim.linalg.operators import free_dof_indices
    from phofo_sim.solve.driven import ports
    from phofo_sim.solve.eigen.modes import model_forms

    te_like = {"y": "pec", "z": "pmc"}
    model = _strip(0.2645, 0.11).mesh("smoke", quiet=True)
    problem = model_forms(model, "optics", te_like, 2)
    modes = ports.PortModes(model, problem, free_dof_indices(problem.space), te_like, 2)
    port = model.structure.ports[0]
    flat = modes._solve(port, 194e12, None, None)
    own = modes._solve(dataclasses.replace(port, solver="slab"), 194e12, None, None)
    assert not flat.steps and len(own.steps) > 1
    assert flat.effective_index == pytest.approx(own.effective_index, rel=1e-2)

    apply, chi = modes.operator(194e12), modes.chi(port.position)

    def share(w, u, reference):
        cut = [ports.commutator(apply, chi, v) for v in (u, reference)]
        return abs((w @ cut[0]) / (w @ cut[1])) ** 2

    for name, other in (("incoming", "outgoing"), ("outgoing", "incoming")):
        launched, same, against = getattr(flat, name), getattr(own, name), getattr(own, other)
        assert share(against, launched, same) == pytest.approx(1, abs=2e-3)  # in the slab's mode, the same way
        assert share(same, launched, against) < 1e-3  # the other way


def test_the_ports_of_a_nanobeam_take_the_solver_asked_for():
    """``nanobeam.in_line(port_solver="2d")``: its ports' modes come from the cross-section, without a search for β.
    n_eff is that of the slab, the default, with elements of order 2 (20 s, so not solved here)."""
    from phofo_sim.geom import nanobeam
    from phofo_sim.linalg.operators import free_dof_indices
    from phofo_sim.solve.driven import ports
    from phofo_sim.solve.eigen.modes import model_forms

    te_like = {"y": "pec", "z": "pmc"}
    default = nanobeam.in_line(None, waveguide=0.8, width=0.529)
    flat = nanobeam.in_line(None, waveguide=0.8, width=0.529, port_solver="2d")
    assert [port.solver for port in default.ports] == ["slab", "slab"]
    assert [port.solver for port in flat.ports] == ["2d", "2d"]
    model = flat.mesh("smoke", quiet=True)
    problem = model_forms(model, "optics", te_like, 1)
    mode = ports.PortModes(model, problem, free_dof_indices(problem.space), te_like, 1).mode("port1", 194e12)
    assert not mode.steps
    assert mode.effective_index == pytest.approx(2.4125, rel=2e-3)


def test_a_2d_mode_needs_a_waveguide_that_does_not_change_along_x():
    hole = P.box((0.4, 0, 0), (0.5, 0.1, 0.11))
    with pytest.raises(ValueError, match="changes along x"):
        _strip(0.2645, 0.11, cut=hole)
    assert _strip(0.2645, 0.11, solver="slab", cut=hole).ports


def test_a_ports_mode_solves_the_waveguides_equation_in_the_pml_too():
    """A narrow guide (300 nm, n_eff 1.3), whose mode reaches into the PML. The port's mode is the slab's, copied onto
    the model: at the unknowns inside the slab it solves A_λ v = 0. Without its part in the PML (NGSolve 6.2.2608
    copies an H(curl) field as 0 there while the PML is set) the transmission of this guide came out 0.6% low."""
    from phofo_sim.geom import nanobeam
    from phofo_sim.linalg.operators import free_dof_indices
    from phofo_sim.solve.driven import ports
    from phofo_sim.solve.eigen.modes import model_forms

    frequency, te_like = 194e12, {"y": "pec", "z": "pmc"}
    model = nanobeam.in_line(None, waveguide=0.8, width=0.3).mesh("smoke", quiet=True)
    problem = model_forms(model, "optics", te_like, 1)
    free = free_dof_indices(problem.space)
    modes = ports.PortModes(model, problem, free, te_like, 1)
    mode = modes.mode("port1", frequency, guess=1.29 * 2 * np.pi * frequency / 2.998e14)

    slab = model.mesh.Materials("|".join(ports.slab_regions(model, mode.port)))
    inside = np.array(problem.space.GetDofs(slab)) & ~np.array(problem.space.GetDofs(~slab))
    in_pml = np.array(problem.space.GetDofs(model.mesh.Materials("|".join(model.pml("optics")))))
    apply = modes.operator(frequency)
    for vector in (mode.incoming, mode.outgoing):
        left = apply(vector)[inside[free]]
        without = apply(np.where(in_pml[free], 0, vector))[inside[free]]  # as it was copied before
        assert np.linalg.norm(left) < 1e-2 * np.linalg.norm(without)
