"""The film as a Reissner-Mindlin plate, beside the Kirchhoff plate of mechanics.film: does the plate theory change
the dilution? (VALIDATION.md, "Shin 2022 spiderweb": the paper's finite-element model uses Mindlin plate elements,
and its Q for the optimised mode is 33% above ours.)

A Mindlin plate has the deflection w and the two rotations θ of the normal as unknowns, and lets the normal tilt
against the surface (shear). With θ defined so that θ = ∇w in the thin limit, divided by ρ h as in film/modes.py::

    A:  ∫ κ(φ) · (h² / 12ρ) Q · κ(θ)  +  ∫ (k_s G / ρ) (∇w − θ) · (∇v − φ)  +  ∫ (σ_ab / ρ) ∂_a w ∂_b v
        bending, κ = (θ_x,x, θ_y,y, θ_x,y + θ_y,x)   shear, k_s = 5/6            the stress, also on ∇θ (h²/12)
    M:  ∫ w v + (h² / 12) θ · φ

H1 elements, w one order above θ. Its dilution is 1 + W_stress / (W_bending + W_shear); beside it the script
evaluates the paper's own formula, which takes the bending energy from the second derivatives of w.

This is a check, not a part of the package: it is not tested, and at the lowest order (w quadratic, θ linear) it
locks, as part 3 shows on purpose.

1. The ribbon of the film checks: Kirchhoff and Mindlin against the beam under tension (and the 3D solid).
2. The trampoline of Reinhardt 2016, mode s1.
3. The spiderweb of Shin 2022: the fundamental and the optimised mode.

The linear release, as when it was run (17 November 2026); the package has the nonlinear release and
the Mindlin plate since 30 November (film.release, film.solve(plate="mindlin"), run_film_nonlinear_check.py).

About ten minutes on an office computer (4 threads). It writes what it prints to
validation/film/results/mindlin_<arguments>_<computer>_<date>.txt.

Run from the repository root, in the phofo_sim conda environment::

    python validation/film/run_mindlin_check.py
"""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tests"))
sys.path.insert(0, str(Path(__file__).resolve().parent))  # the trampoline's and the spiderweb's scripts
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # validation/: run_output

import conftest  # noqa: E402, F401  (it puts the package on the path)
import run_reinhardt2016_trampoline as trampoline_script  # noqa: E402
import run_shin2022_spiderweb as spiderweb_script  # noqa: E402
from ngsolve import H1, BilinearForm, Conj, FESpace, GridFunction, Integrate, TaskManager, dx, grad  # noqa: E402
from run_output import start_output  # noqa: E402
from small_models import STRING  # noqa: E402
from test_film import EVEN, nitride, quarter  # noqa: E402
from test_prestress import LENGTH, THICKNESS, WIDTH  # noqa: E402

from phofo_sim import units  # noqa: E402
from phofo_sim.benchmarks import stressed_beam  # noqa: E402
from phofo_sim.linalg.operators import free_dof_indices, to_scipy  # noqa: E402
from phofo_sim.physics.mechanics import film  # noqa: E402
from phofo_sim.physics.problem import EigenProblem  # noqa: E402

ODD = {"x": "antisymmetric", "y": "antisymmetric"}

SHEAR_FACTOR = 5 / 6


def forms(sheet, symmetry, order, stress):
    """The eigenproblem of a Mindlin plate for one symmetry class of a Film, and its terms as forms of their own.

    Parameters
    ----------
    sheet : Film
        The film.
    symmetry : dict of str to str
        The class in each mirror line of the film, "symmetric" or "antisymmetric", e.g. {"x": "symmetric"}.
    order : int
        The element order of θ; w is of order `order` + 1.
    stress : ngsolve.CoefficientFunction
        The in-plane stress (xx, yy, xy), in Pa.

    Returns
    -------
    problem : EigenProblem
        The eigenproblem of A and M (module docstring).
    parts : dict of str to ngsolve.BilinearForm
        The terms of A, assembled on their own: "bending", "shear" and "geometric".
    """
    mesh, density, h = sheet.mesh, sheet.material.density, sheet.thickness
    kind = symmetry.get
    w_fixed = ["outer"] + [f"sym_{a}" for a in sheet.mirrors if kind(a) == "antisymmetric"]
    # θ_x = ∂_x w: zero on x = 0 for a mode even in x, and on y = 0 for a mode odd in y; θ_y likewise
    tx_fixed = (
        ["outer"]
        + (["sym_x"] if kind("x") == "symmetric" else [])
        + (["sym_y"] if kind("y") == "antisymmetric" else [])
    )
    ty_fixed = (
        ["outer"]
        + (["sym_y"] if kind("y") == "symmetric" else [])
        + (["sym_x"] if kind("x") == "antisymmetric" else [])
    )
    space = FESpace(
        [
            H1(mesh, order=order + 1, dirichlet=sheet.edges(*w_fixed), complex=True),
            H1(mesh, order=order, dirichlet=sheet.edges(*tx_fixed), complex=True),
            H1(mesh, order=order, dirichlet=sheet.edges(*ty_fixed), complex=True),
        ]
    )
    (w, tx, ty), (v, px, py) = space.TnT()
    q = sheet.stiffness * h**2 / (12 * density)
    shear = SHEAR_FACTOR * sheet.stiffness[2, 2] / density

    def curvature(a, b):
        return grad(a)[0], grad(b)[1], grad(a)[1] + grad(b)[0]

    kw, kv = curvature(tx, ty), curvature(px, py)
    terms = {
        "bending": sum(float(q[i, j]) * kw[j] * kv[i] for i in range(3) for j in range(3)) * dx,
        "shear": shear * ((grad(w)[0] - tx) * (grad(v)[0] - px) + (grad(w)[1] - ty) * (grad(v)[1] - py)) * dx,
    }
    s = stress / density
    gw, gv = grad(w), grad(v)
    geometric = s[0] * gw[0] * gv[0] + s[1] * gw[1] * gv[1] + s[2] * (gw[0] * gv[1] + gw[1] * gv[0])
    for a, b in ((tx, px), (ty, py)):  # the stress also works on the rotations: (h² / 12) σ_ab ∂_a θ_c ∂_b φ_c
        ga, gb = grad(a), grad(b)
        geometric += (h**2 / 12) * (
            s[0] * ga[0] * gb[0] + s[1] * ga[1] * gb[1] + s[2] * (ga[0] * gb[1] + ga[1] * gb[0])
        )
    terms["geometric"] = geometric * dx
    a_form, m_form = BilinearForm(space), BilinearForm(space)
    parts = {name: BilinearForm(space) for name in terms}
    for name, term in terms.items():
        a_form += term
        parts[name] += term
    m_form += (w * v + (h**2 / 12) * (tx * px + ty * py)) * dx
    with TaskManager():
        for form in (a_form, m_form, *parts.values()):
            form.Assemble()
    problem = EigenProblem(
        physics="mechanics",
        space=space,
        a=a_form,
        m=m_form,
        symmetry="complex_symmetric",
        eigenvalue_of=units.mechanical_eigenvalue,
        frequency_of=units.mechanical_frequency,
        description=f"film: Mindlin plate, order {order + 1} / {order}",
    )
    return problem, parts


def solve(sheet, symmetry, prestress, order=3, near=None, window=None, n_modes=4):
    """Modes of a Film as a Mindlin plate, under the stress of its release.

    Parameters
    ----------
    sheet : Film
        The film.
    symmetry : dict of str to str
        The class in each mirror line of the film, "symmetric" or "antisymmetric".
    prestress : FilmRelease
        The release of the film: film.release(sheet).
    order : int, default 3
        The element order of θ; w is of order `order` + 1.
    near : float, optional
        The frequency to look around, in Hz: the `n_modes` modes closest to it.
    window : (float, float), optional
        (f_low, f_high) in Hz, in place of `near`: every mode in it.
    n_modes : int, default 4
        The number of modes to ask for (with a window: the first try).

    Returns
    -------
    list of dict
        One dict per mode, by frequency: f (Hz), dilution (D_Q of the Mindlin energies), dilution_from_w (D_Q by the
        Kirchhoff formula on w, as Shin 2022 does), shear_share (the shear's share of the elastic energy) and
        unknowns.
    """
    problem, parts = forms(sheet, symmetry, order, prestress.stress())
    result = problem.solve(near=near, n_modes=n_modes, window=window, q_min=0.0)
    free = free_dof_indices(problem.space)
    matrices = {name: to_scipy(form.mat, free) for name, form in parts.items()}
    mesh, density, h = sheet.mesh, sheet.material.density, sheet.thickness
    q = sheet.stiffness * h**2 / (12 * density)
    modes = []
    for i in range(len(result)):
        x = result.vectors[:, i]
        energy = {name: float(np.real(np.conj(x) @ (matrix @ x))) for name, matrix in matrices.items()}
        field = GridFunction(problem.space)
        field.vec.FV().NumPy()[free] = x
        hesse = field.components[0].Operator("hesse")
        k = (hesse[0, 0], hesse[1, 1], 2 * hesse[0, 1])
        density_of_bending = sum(float(q[a, b]) * k[b] * Conj(k[a]) for a in range(3) for b in range(3))
        with TaskManager():
            from_w = float(np.real(Integrate(density_of_bending, mesh, order=2 * order)))
        elastic = energy["bending"] + energy["shear"]
        modes.append(
            dict(
                f=float(result.frequencies[i].real),
                dilution=1 + energy["geometric"] / elastic,
                dilution_from_w=1 + energy["geometric"] / from_w,
                shear_share=energy["shear"] / elastic,
                unknowns=len(free),
            )
        )
    return sorted(modes, key=lambda mode: mode["f"])


def ribbon():
    """Part 1: the ribbon's modes 1 and 3, Kirchhoff and Mindlin, against the beam under tension."""
    from netgen.occ import Rectangle

    print("1. Ribbon 10 µm x 200 nm x 100 nm, modes 1 and 3 against the beam under tension: f, D_Q")
    print("   the same string as a 3D solid (order 3): f +0.016%, -0.043%; D_Q -0.29%, +0.12%")
    ends = lambda points: "outer" if all(abs(p[0] - LENGTH / 2) < 1e-9 for p in points) else "free"  # noqa: E731
    sheet = quarter(Rectangle(LENGTH / 2, WIDTH / 2).Face(), nitride(), THICKNESS, held=ends, size=0.2)
    released = film.release(sheet, nonlinear=False, quiet=True)
    stress = released.stress_at((0.5, 0.02))[0]
    kirchhoff = film.solve(sheet, near=20e6, n_modes=3, symmetry=EVEN, prestress=released, quiet=True)
    text = "   ".join(
        f"{m.frequency.real / stressed_beam.frequency(n, stress, **STRING) - 1:+.3%}, "
        f"{m.dilution / stressed_beam.dilution(n, stress, **STRING) - 1:+.2%}"
        for m, n in zip(kirchhoff, (1, 3))
    )
    print(f"   {'Kirchhoff, order 3':24} {text}")
    for order in (1, 2, 3):
        modes = solve(sheet, EVEN, order=order, prestress=released, near=20e6, n_modes=3)
        text = "   ".join(
            f"{m['f'] / stressed_beam.frequency(n, stress, **STRING) - 1:+.3%}, "
            f"{m['dilution'] / stressed_beam.dilution(n, stress, **STRING) - 1:+.2%} "
            f"(by the formula on w {m['dilution_from_w'] / stressed_beam.dilution(n, stress, **STRING) - 1:+.2%}; "
            f"shear {m['shear_share']:.1%})"
            for m, n in zip(modes, (1, 3))
        )
        print(f"   {f'Mindlin, order {order + 1} / {order}':24} {text}")


def trampoline():
    """Part 2: mode s1 of Reinhardt 2016's trampoline as a Mindlin plate."""
    print("\n2. Trampoline of Reinhardt 2016, mode s1 (Kirchhoff: 41.007 kHz, D_Q 5,918)")
    sheet = trampoline_script.trampoline()
    released = film.release(sheet, nonlinear=False, quiet=True)
    for order in (2, 3):
        m = solve(sheet, EVEN, order=order, prestress=released, near=41e3, n_modes=1)[0]
        print(
            f"   Mindlin, order {order + 1} / {order}: {m['f'] / 1e3:.3f} kHz, D_Q {m['dilution']:.0f} (by the formula on w "
            f"{m['dilution_from_w']:.0f}; shear {m['shear_share']:.1%}); {m['unknowns']:,} unknowns"
        )


def spiderweb():
    """Part 3: the fundamental and the optimised mode of Shin 2022's spiderweb as a Mindlin plate."""
    print("\n3. Spiderweb of Shin 2022 (Kirchhoff: fundamental 83.288 kHz, D_Q 5,322; optimised 135.489 kHz, 3.808e5;")
    print("   with fillets of 0.5 µm 6,314 and 4.212e5; the paper's simulation: 134.9 kHz, 5.07e5)")
    header = ("", "unknowns", "fundamental (kHz)", "D_Q", "on w", "shear", "optimised (kHz)", "D_Q", "on w", "shear")
    print("   {:32} {:>9} {:>18} {:>7} {:>7} {:>6} {:>16} {:>10} {:>10} {:>6}".format(*header))
    cases = (
        ("order 3 / 2", 2, {}),
        ("order 4 / 3", 3, {}),
        ("order 2 / 1 (locks)", 1, {}),
        ("order 3 / 2, fillets of 0.5 µm", 2, dict(fillet=0.5, joint=0.15)),
    )
    for name, order, geometry in cases:
        sheet = spiderweb_script.spiderweb(**geometry)
        released = film.release(sheet, nonlinear=False, quiet=True)
        low = solve(sheet, EVEN, order=order, prestress=released, near=83e3, n_modes=1)[0]
        high = solve(sheet, ODD, order=order, prestress=released, window=(125e3, 145e3), n_modes=6)
        best = max(high, key=lambda m: m["dilution"])
        print(
            f"   {name:32} {best['unknowns']:>9,} {low['f'] / 1e3:>18.3f} {low['dilution']:>7.0f} {low['dilution_from_w']:>7.0f} "
            f"{low['shear_share']:>6.1%} {best['f'] / 1e3:>16.3f} {best['dilution']:>10.4g} {best['dilution_from_w']:>10.4g} "
            f"{best['shear_share']:>6.1%}",
            flush=True,
        )
    print("   on w: the dilution by the paper's formula, the bending energy from the second derivatives of w")


if __name__ == "__main__":
    start_output("mindlin", __file__)
    ribbon()
    trampoline()
    spiderweb()
