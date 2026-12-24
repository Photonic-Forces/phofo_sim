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
