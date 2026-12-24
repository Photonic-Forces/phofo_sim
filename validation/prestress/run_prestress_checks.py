"""Prestressed mechanics against exact answers, as recorded in VALIDATION.md ("Prestressed
mechanics against exact answers").

Five small checks of mechanics.release and of mechanics.solve / bloch.solve with prestress=, each against a formula:

1. A doubly clamped silicon nitride string (10 µm x 200 nm x 100 nm, film stress 1.1 GPa): the released stress, and
   the frequencies and dissipation dilution of its flexural modes against the Euler-Bernoulli beam under tension,
   on several meshes and element orders.
2. A cantilever of the same cross-section: its modes must not feel the film stress.
3. The same strip as a periodic cell: the released stress, and the flexural band against
   ρ ω² = σ k² + (E h² / 12) k⁴.
4. A cantilever whose film stress varies through the thickness, σ(z) = γ z: it curls with curvature γ (1 − ν) / E.
5. A silicon cavity with a mechanical PML (the three-hole beam of the test suite) under 39 MPa of compression:
   release, the shift of its GHz modes, and a run folder saved and reloaded.

About a minute on an office computer (4 threads); not a test, the fast ones are in tests/test_prestress.py,
whose string and exact beam this uses. It writes what it prints to
validation/prestress/results/prestress_<arguments>_<computer>_<date>.txt.

Run from the repository root, in the phofo_sim conda environment::

    python validation/prestress/run_prestress_checks.py
"""

import sys
import tempfile
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tests"))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # validation/: run_output

from conftest import BREATHING, three_holes  # noqa: E402  (it also puts the package on the path)
from run_output import start_output  # noqa: E402
from small_models import STRING  # noqa: E402
from test_prestress import (  # noqa: E402
    FILM,
    LENGTH,
    NU,
    OUT_OF_PLANE,
    RHO,
    THICKNESS,
    WIDTH,
    E,
    beam,
)

import phofo_sim as ps  # noqa: E402
from phofo_sim import bloch, mechanics  # noqa: E402
from phofo_sim import mesh as meshing  # noqa: E402
from phofo_sim.benchmarks import stressed_beam  # noqa: E402
from phofo_sim.geom import nanobeam  # noqa: E402
from phofo_sim.geom import primitives as P  # noqa: E402
from phofo_sim.materials import Isotropic, Silicon  # noqa: E402
from phofo_sim.model.model import Model  # noqa: E402
from phofo_sim.physics.mechanics.release import HOLD  # noqa: E402

MIDDLE = (0.5, 0.02, 0.01)


def string():
    """Check 1: print a released string's stress, modes and dilution against the beam under tension, per mesh."""
    print("1. Doubly clamped string, one octant: released stress, modes and dilution against the beam under tension")
    relaxed = FILM * (1 - NU)
    small = THICKNESS / LENGTH * np.sqrt(E / (12 * relaxed))
    print(f"   film {FILM / 1e6:.0f} MPa, σ (1 − ν) = {relaxed / 1e6:.1f} MPa, λ = {small:.4f}")
    print(
        f"   {'order':>5} {'size':>5} {'unknowns':>8} {'σ_xx mid':>9} {'others':>8}   "
        + "   ".join(f"n={n}: f (MHz)  vs beam   D_Q   vs beam  vs 1/(2λ+π²n²λ²)" for n in (1, 3, 5))
    )
    for order, size in ((2, 0.1), (3, 0.1), (4, 0.1), (2, 0.05), (3, 0.05)):
        model = beam(("x", "y", "z"), clamped_at=[LENGTH / 2], length=LENGTH / 2, maxh=size)
        released = mechanics.release(model, order=order, quiet=True)
        stress = released.stress_at(MIDDLE)
        modes = mechanics.solve(
            model, near=20e6, n_modes=4, symmetry=OUT_OF_PLANE, order=order, prestress=released, q_min=0, quiet=True
        )
        columns = []
        for mode, n in zip(modes, (1, 3, 5)):
            exact, dilution = stressed_beam.frequency(n, stress[0], **STRING), mode.diagnostics["dilution"]
            closed = 1 / (2 * small + np.pi**2 * n**2 * small**2)
            columns.append(
                f"{mode.frequency.real / 1e6:>12.4f} {mode.frequency.real / exact - 1:>+8.3%} {dilution:>7.4f} "
                f"{dilution / stressed_beam.dilution(n, stress[0], **STRING) - 1:>+8.2%} "
                f"{dilution / closed - 1:>+10.1%}       "
            )
        print(
            f"   {order:>5} {size:>5} {released.info['unknowns']:>8,} {stress[0] / 1e6:>9.2f} "
            f"{np.abs(stress[1:]).max() / 1e6:>8.1e}   " + "   ".join(columns)
        )


def cantilever():
    """Check 2: print a cantilever's modes without stress, with the released stress and with the film stress."""
    print("\n2. Cantilever (clamped at x = 0, 5 µm long): the film stress must not change its modes")
    model = beam(("y", "z"), clamped_at=[0.0], length=LENGTH / 2)
    released = mechanics.release(model, order=3, quiet=True)
    print(f"   largest stress left at mid-length: {np.abs(released.stress_at((2.5, 0.02, 0.01))).max():.1e} Pa")
    options = dict(near=1e6, n_modes=3, symmetry={"y": "symmetric", "z": "antisymmetric"}, order=3, q_min=0)
    plain = mechanics.solve(model, quiet=True, **options)
    relaxed = mechanics.solve(model, prestress=released, quiet=True, **options)
    of_the_film = mechanics.solve(model, prestress=(FILM, FILM, 0, 0, 0, 0), quiet=True, **options)
    megahertz = lambda modes: ", ".join(f"{f / 1e6:.5f}" for f in modes.frequencies.real)  # noqa: E731
    print(f"   without stress:                 {megahertz(plain)} MHz")
    print(f"   with the released stress:       {megahertz(relaxed)} MHz")
    print(
        f"   relative difference:            {np.abs(relaxed.frequencies.real / plain.frequencies.real - 1).max():.1e}"
    )
    dilutions = ", ".join(f"{mode.diagnostics['dilution']:.6f}" for mode in relaxed)
    print(f"   dilution, released:             {dilutions}")
    print(f"   with the film stress unrelaxed: {megahertz(of_the_film)} MHz (wrong: not in equilibrium)")


def periodic_strip(period=1.0):
    """Check 3: print the released stress of the strip as a periodic cell and its flexural band against the formula.

    Parameters
    ----------
    period : float, default 1.0
        The cell's period along x, in µm.
    """
    print(f"\n3. The strip as a periodic cell (period {period} µm, mirrors y and z): stress and flexural band")
    from netgen.occ import OCCGeometry
    from ngsolve import Mesh

    shape = P.box((0, 0, 0), (period, WIDTH / 2, THICKNESS / 2)).mat("sin")
    P.name_outside_faces(shape, mirrors=("y", "z"), periodic={"x": period})
    for face in shape.faces:
        face.name = face.name or "free"
    nitride = Isotropic("SiN", n=2.0, E=E, nu=NU, rho=RHO, film_stress=FILM)
    structure = ps.Structure(
        shape, {"sin": nitride}, mirrors=("y", "z"), periodic={"x": period}, nominal={"mechanics": 1e8}, name="strip"
    )
    mesh, settings = Mesh(OCCGeometry(shape).GenerateMesh(maxh=0.1)), meshing.preset("smoke")
    model = Model(mesh, structure, settings, meshing.build_report(mesh, structure, settings, title="strip cell"))
    released = mechanics.release(model, order=2, quiet=True)
    stress = released.stress_at((0.3, 0.03, 0.02))
    relaxed = FILM * (1 - NU)
    print(
        f"   σ_xx {stress[0] / 1e6:.6f} MPa for σ (1 − ν) = {relaxed / 1e6:.6f}; "
        f"largest other component {np.abs(stress[1:]).max():.1e} Pa (the cell is held by HOLD = {HOLD:g})"
    )
    print(
        f"   {'k (1/µm)':>9} {'k h':>6} {'f (MHz)':>10} {'beam under tension':>19} {'difference':>11} {'string alone':>13}"
    )
    flexural = {"y": "symmetric", "z": "antisymmetric"}
    for k in (0.25, 0.5, 1.0, 2.0, np.pi / period):
        bands = bloch.solve(
            model,
            k=[k],
            physics="mechanics",
            symmetry=flexural,
            window=(1e6, 700e6),
            order=2,
            n_modes=3,
            prestress=released,
            quiet=True,
        )
        f, wavenumber = bands.all_frequencies()[0][0], k * 1e6
        of_the_beam = np.sqrt((relaxed * wavenumber**2 + E * (THICKNESS * 1e-6) ** 2 / 12 * wavenumber**4) / RHO)
        of_the_string = np.sqrt(relaxed * wavenumber**2 / RHO) / (2 * np.pi)
        of_the_beam /= 2 * np.pi
        print(
            f"   {k:>9.3f} {k * THICKNESS:>6.3f} {f / 1e6:>10.4f} {of_the_beam / 1e6:>19.4f} {f / of_the_beam - 1:>+11.3%} "
            f"{of_the_string / 1e6:>13.4f}"
        )


def curling_cantilever(gradient=2e9, length=5.0):
    """Check 4: print how a cantilever with the film stress σ(z) = γ z curls, against curvature γ (1 − ν) / E.

    Parameters
    ----------
    gradient : float, default 2e9
        The gradient γ, in Pa per µm.
    length : float, default 5.0
        The cantilever's length, in µm.
    """
    print(
        f"\n4. Cantilever with the film stress σ(z) = γ z, γ = {gradient / 1e9:g} GPa/µm (±{gradient * THICKNESS / 2e6:.0f} MPa)"
    )
    from netgen.occ import OCCGeometry
    from ngsolve import Mesh

    shape = P.box((0, 0, -THICKNESS / 2), (length, WIDTH / 2, THICKNESS / 2)).mat("sin")
    P.name_outside_faces(shape, mirrors=("y",))
    for face in shape.faces:
        face.name = face.name or ("outer" if P.on_plane(face, 0, 0.0) else "free")
    mesh = Mesh(OCCGeometry(shape).GenerateMesh(maxh=0.1))
    nitride = Isotropic("SiN", n=2.0, E=E, nu=NU, rho=RHO, film_stress=lambda z: gradient * z)
    model = ps.Model.from_mesh(mesh, {"sin": nitride}, mirrors=("y",), nominal={"mechanics": 30e6})
    released = mechanics.release(model, order=3, quiet=True)
    curvature = gradient * (1 - NU) / E  # 1/µm; tension on top curls the beam upwards
    for x in (length / 2, length):
        u_z = released.displacement_at((x - 1e-6, 0.01, 0.0))[2]
        expected = curvature * x**2 / 2
        print(
            f"   u_z at x = {x:g} µm: {u_z * 1e3:.3f} nm for κ x² / 2 = {expected * 1e3:.3f} nm ({u_z / expected - 1:+.2%})"
        )
    left = np.abs(released.stress_at((length / 2, 0.02, THICKNESS / 2 - 0.005))).max()
    print(f"   largest stress left near the top surface at mid-length: {left:.1e} Pa")


def cavity_with_pml():
    """Check 5: release a three-hole silicon beam with a mechanical PML under −39 MPa, solve, save and reload."""
    print("\n5. Three-hole silicon beam with a mechanical PML, device layer at −39 MPa (Iwase 2012's value)")
    silicon = Silicon(stiffness=(166e9, 64e9, 80e9), film_stress=-39e6)
    model = nanobeam.cavity(three_holes(), material=silicon).mesh("smoke", quiet=True)
    released = mechanics.release(model, quiet=True)
    print("   " + released.table().replace("\n", "\n   "))
    options = dict(window=(3.0e9, 7.0e9), n_modes=4, symmetry=BREATHING, quiet=True)
    plain = mechanics.solve(model, **options)
    stressed = mechanics.solve(model, prestress=released, **options)
    print(f"   f without stress (GHz): {', '.join(f'{f / 1e9:.5f}' for f in plain.frequencies.real)}")
    print(
        f"   relative shift:         {', '.join(f'{s:+.1e}' for s in stressed.frequencies.real / plain.frequencies.real - 1)}"
    )
    print(
        f"   Q without, with:        {', '.join(f'{a:.0f} {b:.0f}' for a, b in zip(plain.quality_factors, stressed.quality_factors))}"
    )
    dilutions = ", ".join(f"{mode.diagnostics['dilution']:.4f}" for mode in stressed)
    print(f"   dilution:               {dilutions}")
    folder = Path(tempfile.mkdtemp()) / "run"
    ps.save(folder, modes=stressed, notes="prestressed modes, saved and reloaded")
    again = ps.load(folder, quiet=True)["modes"]
    print(
        f"   saved and reloaded: the release is solved again ({again.parameters['prestress']}); residuals up to "
        f"{again.residuals.max():.0e} ({stressed.residuals.max():.0e} when solved)"
    )


if __name__ == "__main__":
    start_output("prestress", __file__)
    string()
    cantilever()
    periodic_strip()
    curling_cantilever()
    cavity_with_pml()
