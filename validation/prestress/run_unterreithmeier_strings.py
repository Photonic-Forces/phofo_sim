"""The silicon nitride strings of Unterreithmeier, Faust and Kotthaus, PRL 105, 027205 (2010), as 3D solids.

The strings are solved under their stress and compared with the paper's own model (VALIDATION.md,
"Unterreithmeier 2010 strings").

Seven doubly clamped strings, 200 nm wide and 100 nm high, 35/n µm long (n = 1 ... 7), vibrating out of plane. The
paper measures the frequencies and Q of their modes up to m = 9 (5 to 100 MHz) and gives them as a plot only
(Fig. 2). It fits all of them with one model, an Euler-Bernoulli beam under tension with clamped ends, and prints
that model's parameters: E = 160 GPa, σ0 = 830 MPa (the stress of the released string), ρ = 2800 kg/m³. Its Q is
that of a material that dissipates the bending energy only, Q = Q_int · U / U_bending: our D_Q.

So the reference here is the published model, which "excellently reproduce[s] the measured frequencies", not the
measured points themselves: those are not digitized. Each string is solved as a solid (one octant) with the uniform
stress σ0 along it, and compared mode by mode with the beam's characteristic equation and its
D_Q = 1 / (1 − d ln ω² / d ln σ) (phofo_sim.benchmarks.stressed_beam). The same strings are then released from a
film stress σ0 / (1 − ν), which must give the same modes. ν is not in the paper; 0.23 is assumed (Fedorov 2019).

Under a minute on an office computer (4 threads). It writes what it prints to
validation/prestress/results/unterreithmeier_<arguments>_<computer>_<date>.txt.

Run from the repository root, in the phofo_sim conda environment::

    python validation/prestress/run_unterreithmeier_strings.py
"""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tests"))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # validation/: run_output

import conftest  # noqa: E402, F401  (it puts the package on the path)
from run_output import start_output  # noqa: E402

import phofo_sim as ps  # noqa: E402
from phofo_sim import mechanics  # noqa: E402
from phofo_sim.benchmarks import stressed_beam  # noqa: E402
from phofo_sim.geom import primitives as P  # noqa: E402
from phofo_sim.materials import Isotropic  # noqa: E402

LENGTHS = [35 / n for n in range(1, 8)]  # µm
WIDTH, HEIGHT = 0.2, 0.1  # µm
E, RHO, STRESS = 160e9, 2800.0, 830e6  # the paper's fit: Pa, kg/m³, Pa
NU = 0.23  # not in the paper
HIGHEST_MODE, HIGHEST_FREQUENCY = 9, 100e6  # what the paper measured
ORDER, SIZE = 2, 0.1  # element order and size (µm): converged for these strings (VALIDATION.md)
BEAM = dict(thickness=HEIGHT, modulus=E, density=RHO)


def string(length, film_stress=None, size=SIZE):
    """One octant of a doubly clamped string, as a Model: clamped on its end face.

    Parameters
    ----------
    length : float
        The string's length, in µm.
    film_stress : float, optional
        The nitride's film stress before release, in Pa; None: no film stress.
    size : float, default SIZE
        The element size, in µm.

    Returns
    -------
    Model
        The octant, with mirror planes x = 0, y = 0 and z = 0.
    """
    from netgen.occ import OCCGeometry
    from ngsolve import Mesh

    shape = P.box((0, 0, 0), (length / 2, WIDTH / 2, HEIGHT / 2)).mat("sin")
    P.name_outside_faces(shape, mirrors=("x", "y", "z"))
    for face in shape.faces:
        if not (face.name or "").startswith("sym_"):
            face.name = "outer" if P.on_plane(face, 0, length / 2) else "free"
    mesh = Mesh(OCCGeometry(shape).GenerateMesh(maxh=size))
    nitride = Isotropic("SiN", n=2.0, E=E, nu=NU, rho=RHO, film_stress=film_stress)
    return ps.Model.from_mesh(mesh, {"sin": nitride}, mirrors=("x", "y", "z"), nominal={"mechanics": 50e6})


def out_of_plane_modes(model, prestress, order=ORDER):
    """The out-of-plane flexural modes below HIGHEST_FREQUENCY, lowest first.

    The odd ones are symmetric in the plane x = 0, the even ones antisymmetric.

    Parameters
    ----------
    model : Model
        A string, as `string` gives it.
    prestress : Release or tuple of float
        The prestress: a release, or a uniform stress as six components in Pa, e.g. (STRESS, 0, 0, 0, 0, 0).
    order : int, default ORDER
        The element order.

    Returns
    -------
    list of Mode
        At most HIGHEST_MODE modes, lowest first.
    """
    found = []
    for along in ("symmetric", "antisymmetric"):
        found += list(
            mechanics.solve(
                model,
                window=(1e6, HIGHEST_FREQUENCY),
                n_modes=6,
                symmetry={"x": along, "y": "symmetric", "z": "antisymmetric"},
                order=order,
                prestress=prestress,
                q_min=0,
                quiet=True,
            )
        )
    return sorted(found, key=lambda mode: mode.frequency.real)[:HIGHEST_MODE]


def strings_under_the_fitted_stress():
    """Part 1: print the modes of the seven strings under σ0 along x against the paper's beam model."""
    print(
        f"1. The seven strings under σ0 = {STRESS / 1e6:.0f} MPa along x, order {ORDER}, element size {SIZE} µm, "
        f"against the paper's beam model"
    )
    print(
        f"   {'length':>7} {'λ':>6} {'mode':>4} {'f (MHz)':>9} {'beam':>9} {'difference':>10} {'D_Q':>7} {'beam':>7} {'diff.':>7}"
    )
    worst_f, worst_d, count = 0.0, 0.0, 0
    for length in LENGTHS:
        model = string(length)
        small = HEIGHT / length * np.sqrt(E / (12 * STRESS))
        for m, mode in enumerate(out_of_plane_modes(model, (STRESS, 0, 0, 0, 0, 0)), start=1):
            f, dilution = mode.frequency.real, mode.diagnostics["dilution"]
            of_the_beam = stressed_beam.frequency(m, STRESS, length=length, **BEAM)
            beam_d = stressed_beam.dilution(m, STRESS, length=length, **BEAM)
            worst_f, worst_d = max(worst_f, abs(f / of_the_beam - 1)), max(worst_d, abs(dilution / beam_d - 1))
            count += 1
            print(
                f"   {length:>7.2f} {small:>6.4f} {m:>4} {f / 1e6:>9.4f} {of_the_beam / 1e6:>9.4f} "
                f"{f / of_the_beam - 1:>+10.3%} {dilution:>7.3f} {beam_d:>7.3f} {dilution / beam_d - 1:>+7.2%}"
            )
    print(f"   {count} modes; largest difference {worst_f:.2%} in f, {worst_d:.2%} in D_Q")


def convergence(length=35 / 4):
    """Part 2: print modes 1 and 2 of one string for two element sizes and orders, against the beam.

    Parameters
    ----------
    length : float, default 35 / 4
        The string's length, in µm.
    """
    print(f"\n2. Mesh and order, the {length:g} µm string, modes 1 and 2: f (MHz) and D_Q against the beam")
    headers = "   ".join(f"{'f' + str(m):>9} {'vs beam':>8} {'D_Q':>7} {'vs beam':>8}" for m in (1, 2))
    print(f"   {'order':>5} {'size':>5}   {headers}")
    for order, size in ((2, 0.1), (3, 0.1), (2, 0.05), (3, 0.05)):
        modes = out_of_plane_modes(string(length, size=size), (STRESS, 0, 0, 0, 0, 0), order=order)[:2]
        columns = []
        for m, mode in enumerate(modes, start=1):
            f, dilution = mode.frequency.real, mode.diagnostics["dilution"]
            of_the_beam = stressed_beam.frequency(m, STRESS, length=length, **BEAM)
            beam_d = stressed_beam.dilution(m, STRESS, length=length, **BEAM)
            columns.append(
                f"{f / 1e6:>9.4f} {f / of_the_beam - 1:>+8.3%} {dilution:>7.3f} {dilution / beam_d - 1:>+8.2%}"
            )
        print(f"   {order:>5} {size:>5}   " + "   ".join(columns))


def released_from_the_film():
    """Part 3: release three strings from the film stress σ0 / (1 − ν) and print the stress and the modes it gives."""
    film = STRESS / (1 - NU)
    print(
        f"\n3. Released from a film stress σ0 / (1 − ν) = {film / 1e6:.1f} MPa (ν = {NU}): the stress and the modes it gives"
    )
    print(f"   {'length':>7} {'σ_xx, middle (MPa)':>19} {'f1 (MHz)':>9} {'vs uniform σ0':>14} {'the stress alone':>17}")
    for length in (LENGTHS[0], LENGTHS[3], LENGTHS[-1]):
        model = string(length, film_stress=film)
        released = mechanics.release(model, order=ORDER, quiet=True)
        stress = released.stress_at((0.5, 0.02, 0.01))[0]
        f = out_of_plane_modes(model, released)[0].frequency.real
        uniform = out_of_plane_modes(model, (STRESS, 0, 0, 0, 0, 0))[0].frequency.real
        # what the beam makes of the difference in stress alone
        of_the_stress = stressed_beam.frequency(1, stress, length=length, **BEAM) / stressed_beam.frequency(
            1, STRESS, length=length, **BEAM
        )
        print(
            f"   {length:>7.2f} {stress / 1e6:>19.2f} {f / 1e6:>9.4f} {f / uniform - 1:>+14.3%} {of_the_stress - 1:>+17.3%}"
        )


if __name__ == "__main__":
    start_output("unterreithmeier", __file__)
    strings_under_the_fitted_stress()
    convergence()
    released_from_the_film()
