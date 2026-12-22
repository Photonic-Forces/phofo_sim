"""The measured asymmetry of every weak form, as recorded in VALIDATION.md ("Symmetry of the forms").

Each form declares what its matrices are: complex symmetric (A = Aᵀ, also with a PML) or Hermitian (A = Aᴴ, a
Bloch problem); the declaration picks the solver path (phofo_sim/linalg/checks.py). This prints, for the A and M
of the optics and the mechanics with a PML, the asymmetry as declared (round-off, about 1e-17) and as the other
kind (large: the two kinds are told apart). Seconds on coarse meshes, on any computer; not a test, as every solve
runs the same check on its own matrix. Writes its table to
validation/form_asymmetries/results/form_asymmetries_<computer>_<date>.txt (run_output.py) as well.

Run from the repository root::

    python validation/form_asymmetries/run_form_asymmetries.py
"""

import argparse
import sys
from pathlib import Path

# The coarse meshes are those of the test suite (tests/conftest.py, which also puts the package on the path).
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tests"))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # validation/: run_output

from conftest import build_beam_with_pml_mesh, build_slab_in_air_mesh, cartesian_pml  # noqa: E402
from run_output import start_output  # noqa: E402

from phofo_sim import mechanics, optics  # noqa: E402
from phofo_sim.linalg import checks, operators  # noqa: E402
from phofo_sim.materials import Silicon, Vacuum  # noqa: E402


def measured_asymmetry(form, kind):
    """Relative asymmetry of an assembled form on its free DOF, for the given kind of symmetry.

    Parameters
    ----------
    form : ngsolve.BilinearForm
        An assembled form.
    kind : {"complex_symmetric", "hermitian"}
        The kind of symmetry to measure against.

    Returns
    -------
    float
        The asymmetry relative to the size of the matrix (checks.symmetry_error): round-off for a matrix of this
        kind.
    """
    free = operators.free_dof_indices(form.space)
    matvec = operators.matvec_on_free_dofs(form.mat, free)
    return checks.symmetry_error(matvec, len(free), kind)


def optics_with_pml(mesh):
    """The optical forms of the slab octant with a Cartesian PML.

    Parameters
    ----------
    mesh : ngsolve.Mesh
        The slab in air of the test suite (conftest.build_slab_in_air_mesh), with regions si, air and pml.

    Returns
    -------
    EigenProblem
        Order 2, PEC on outer and sym_x, PMC on sym_y and sym_z.
    """
    materials = {"si": Silicon(), "air": Vacuum(), "pml": Vacuum()}
    return optics.forms(
        mesh,
        materials,
        order=2,
        pec=["outer", "sym_x"],
        pmc=["sym_y", "sym_z"],
        pml={"pml": cartesian_pml((1, 1, 1), 2j)},
    )


def mechanics_with_pml(mesh, orientation=0.0):
    """The mechanical forms of the beam octant with a PML: symmetric in x and z, antisymmetric in y.

    A crystal turned by an angle that is not a multiple of 45° is not mirror symmetric about x = 0 and y = 0, so then
    those two planes are free surfaces.

    Parameters
    ----------
    mesh : ngsolve.Mesh
        The beam with a PML of the test suite (conftest.build_beam_with_pml_mesh), with regions si and si_pml.
    orientation : float, default 0.0
        The angle the silicon crystal is turned by, in degrees.

    Returns
    -------
    EigenProblem
        Order 2, with the outer surface free.
    """
    silicon = Silicon(orientation=orientation)
    if orientation % 45 == 0:
        planes = dict(symmetric=["sym_x", "sym_z"], antisymmetric=["sym_y"], free=["outer"])
    else:
        planes = dict(symmetric=["sym_z"], free=["outer", "sym_x", "sym_y"])
    return mechanics.forms(
        mesh, {"si": silicon, "si_pml": silicon}, order=2, **planes, pml={"si_pml": cartesian_pml((1, 1e3, 1e3), 1j)}
    )


def bloch_like_form(mesh, wavenumber=2.0):  # the mesh must have no PML set
    """The operator of a Bloch problem, (∇ + i k x̂) u · (∇ - i k x̂) v: Hermitian, not complex symmetric.

    (A minimal Hermitian form, to show that the symmetry test tells the two kinds apart. The real Bloch forms,
    with periodic faces, are tested in tests/test_eigenvalue_bloch.py.)

    Parameters
    ----------
    mesh : ngsolve.Mesh
        A mesh with a boundary named outer and no PML set on it.
    wavenumber : float, default 2.0
        The wavenumber k along x, in µm⁻¹.

    Returns
    -------
    ngsolve.BilinearForm
        The assembled form, on complex H1 of order 2 with u = 0 on outer.
    """
    from ngsolve import CF, H1, BilinearForm, dx, grad

    space = H1(mesh, order=2, complex=True, dirichlet="outer")
    u, v = space.TnT()
    k = CF((wavenumber, 0, 0))
    form = BilinearForm(space)
    form += (grad(u) + 1j * k * u) * (grad(v) - 1j * k * v) * dx
    form.Assemble()
    return form


def all_measurements(slab_mesh, beam_mesh):
    """The asymmetry of every form, as declared and as the other kind.

    Parameters
    ----------
    slab_mesh : ngsolve.Mesh
        The slab in air, for the optics (a PML is set on it).
    beam_mesh : ngsolve.Mesh
        The beam with a PML, for the mechanics.

    Returns
    -------
    list of tuple
        One (description, declared kind, asymmetry as declared, asymmetry as the other kind) per form.
    """
    rows = []
    problem = optics_with_pml(slab_mesh)
    for label, form in (("optics A, Cartesian PML", problem.a), ("optics M, Cartesian PML", problem.m)):
        rows.append(
            (label, problem.symmetry, measured_asymmetry(form, problem.symmetry), measured_asymmetry(form, "hermitian"))
        )
    for angle in (0.0, 30.0):
        problem = mechanics_with_pml(beam_mesh, angle)
        for label, form in ((f"mechanics A, PML, Si at {angle:g}°", problem.a), ("mechanics M, PML", problem.m)):
            rows.append(
                (
                    label,
                    problem.symmetry,
                    measured_asymmetry(form, problem.symmetry),
                    measured_asymmetry(form, "hermitian"),
                )
            )
    form = bloch_like_form(build_slab_in_air_mesh())  # a fresh mesh: the other one has a PML set on it
    rows.append(
        (
            "Bloch-type operator (stand-in)",
            "hermitian",
            measured_asymmetry(form, "hermitian"),
            measured_asymmetry(form, "complex_symmetric"),
        )
    )
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()
    start_output("form_asymmetries", __file__, args.threads)
    slab = build_slab_in_air_mesh()
    beam = build_beam_with_pml_mesh()
    print(f"{'form':<36} {'declared':<18} {'as declared':>12} {'other kind':>12}")
    for label, kind, declared, other in all_measurements(slab, beam):
        print(f"{label:<36} {kind:<18} {declared:>12.1e} {other:>12.1e}")
