r"""``film.solve``: the out-of-plane modes of a thin film under its stress, with their dissipation dilution.

For the deflection w of a Kirchhoff plate of thickness h under the in-plane stress σ (film/__init__.py), divided
by ρ h and with lengths in µm, so that λ = ω² / 10¹² as for the solids:

.. math::

    A &: \quad \underbrace{\int \kappa(v) \cdot \frac{h^2}{12 \rho} Q \cdot \kappa(w) \, dA}_{\text{bending}}
         + \underbrace{\int \frac{\sigma_{ab}}{\rho} \, \partial_a w \, \partial_b v \, dA}
       _{\text{geometric stiffness}} \\
    M &: \quad \int w v \, dA

κ = (w_xx, w_yy, 2 w_xy). The bending term in the C0 interior penalty form, on H1 elements: inside each element
as written, and on every edge between two elements:

.. math::

    - \{ M_{nn}(w) \} \, [\partial_n v] - \{ M_{nn}(v) \} \, [\partial_n w]
    + \frac{\alpha k^2}{h_e} \, \frac{h^2 Q_{11}}{12 \rho} \, [\partial_n w] \, [\partial_n v]

with M_nn the bending moment about the edge, {·} the mean of the two sides, [·] the jump, k the element order and
h_e the element size. The same terms with the slope itself in place of its jump hold the slope at zero on held
edges and on the mirror lines of even modes. No complex conjugate, as in the solid forms.

The dilution of a mode x is the ratio of its two energies in exactly these matrices,
D_Q = 1 + xᵀ G x / xᵀ K_bending x, so it does not suffer from subtracting two nearly equal numbers when the stress
carries all but 10⁻⁵ of the energy.

**Mindlin plate** (``solve(..., plate="mindlin")``, off by default). The normal may tilt against the surface: the
rotations θ (θ = ∇w in the thin limit) are unknowns beside w, on H1 elements with w one order above θ:

.. math::

    A &: \quad \underbrace{\int \kappa(\phi) \cdot \frac{h^2}{12 \rho} Q \cdot \kappa(\theta)}_{\text{bending}}
         + \underbrace{\int \frac{k_s G}{\rho} \, (\nabla w - \theta) \cdot (\nabla v - \phi)}
           _{\text{shear, } k_s = 5/6} \\
      & \quad + \underbrace{\int \frac{\sigma_{ab}}{\rho} \left( \partial_a w \, \partial_b v
         + \frac{h^2}{12} \, \partial_a \theta \cdot \partial_b \phi \right)}_{\text{geometric stiffness}} \\
    M &: \quad \int w v + \frac{h^2}{12} \, \theta \cdot \phi

with the curvatures κ = (θ_x,x, θ_y,y, θ_x,y + θ_y,x).

D_Q = 1 + W_geometric / (W_bending + W_shear); the effective mass is that of w. On the films of VALIDATION.md
("Stressed films: Mindlin plates and a nonlinear release") it agrees with the Kirchhoff plate to 0.6% in D_Q and
1e-4 in f, and is closer to the 3D solid on a ribbon two thicknesses wide (f +0.008% against the beam, Kirchhoff
+0.10%). It needs w of order 3 or more: at w 2, θ 1 it locks (the shear takes energy that is not there, and the
dilution comes out several times too low). It has about twice the unknowns of the Kirchhoff plate.
"""

from __future__ import annotations

import itertools
from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np
from ngsolve import CF, H1, BilinearForm, FESpace, GridFunction, TaskManager, ds, dx, grad, specialcf

from .... import units
from ....linalg.operators import free_dof_indices, to_scipy
from ....messages import ShowsTable, Status
from ...problem import EigenProblem
from ..release import warn_if_unstable
from .release import FilmRelease

if TYPE_CHECKING:
    from collections.abc import Iterable, Iterator, Sequence
    from typing import Any, Literal

    from ngsolve import CoefficientFunction
    from numpy.typing import NDArray
    from scipy.sparse import csr_matrix

    from ....linalg.eigen import EigenResult
    from ....typehints import SymmetryClass, Window
    from .model import Plate

PENALTY = 8.0
"""α of the interior penalty. The modes do not depend on it once it is large enough for a stable form (VALIDATION.md,
"Thin films": 8 and 32 agree to 1e-5)."""
SHEAR_FACTOR = 5 / 6
"""k_s of the Mindlin plate: Reissner's shear correction."""
PLATES = ("kirchhoff", "mindlin")


@dataclass
class FilmMode:
    """One out-of-plane mode of a film.

    Parameters
    ----------
    frequency : complex
        The frequency in Hz (complex, as for the solids; real for a film without loss).
    symmetry : dict of str to str
        Its class in the film's mirror lines, e.g. ``{"x": "symmetric"}``.
    field : ngsolve.GridFunction
        The deflection w, scaled to 1 where it is largest (at a vertex); for a Mindlin plate the first component
        of the mode (w, θ_x, θ_y).
    dilution : float or None
        D_Q = 1 + W_geometric / W_bending, or None for a film without stress.
    effective_mass : float
        The effective mass in kg, for the whole film and the point of largest deflection:
        ``ρ h ∫ |w|² dA / max |w|²``.
    residual : float
        The residual ``|A x − λ M x| / |A x|``.
    """

    frequency: complex
    symmetry: dict[str, str]
    field: GridFunction
    dilution: float | None
    effective_mass: float
    residual: float


class FilmModes(ShowsTable):
    """The modes ``film.solve`` found, lowest frequency first.

    ``modes[i]`` is a `FilmMode`; ``modes.frequencies``, ``modes.dilutions`` and ``modes.effective_masses`` are
    arrays; ``print(modes)`` shows the table.

    Parameters
    ----------
    film : Plate
        The film the modes are of.
    modes : iterable of FilmMode
        The modes, in any order: they are sorted by frequency.
    order : int
        The element order of the solve.
    prestress : FilmRelease or sequence of 3 float, optional
        The stress the film carried in the solve, as `solve` took it.
    runs : iterable of dict, default ()
        One entry per symmetry class solved: its ``symmetry``, ``unknowns`` and number of ``modes``.
    plate : {"kirchhoff", "mindlin"}, default "kirchhoff"
        The plate model of the solve.
    """

    def __init__(
        self,
        film: Plate,
        modes: Iterable[FilmMode],
        order: int,
        prestress: FilmRelease | Sequence[float] | None = None,
        runs: Iterable[dict[str, Any]] = (),
        plate: Literal["kirchhoff", "mindlin"] = "kirchhoff",
    ) -> None:
        self.film = film
        self.modes = sorted(modes, key=lambda mode: mode.frequency.real)
        self.order = order
        self.prestress = prestress
        self.runs = list(runs)
        self.plate = plate

    def __len__(self) -> int:
        return len(self.modes)

    def __iter__(self) -> Iterator[FilmMode]:
        return iter(self.modes)

    def __getitem__(self, index: int | slice) -> FilmMode | list[FilmMode]:
        return self.modes[index]

    @property
    def frequencies(self) -> NDArray[np.complexfloating]:
        """The frequency of each mode in Hz (complex), lowest first."""
        return np.array([mode.frequency for mode in self.modes])

    @property
    def dilutions(self) -> NDArray[np.floating]:
        """D_Q of each mode; NaN for a film without stress."""
        return np.array([np.nan if mode.dilution is None else mode.dilution for mode in self.modes])

    @property
    def effective_masses(self) -> NDArray[np.floating]:
        """The effective mass of each mode in kg."""
        return np.array([mode.effective_mass for mode in self.modes])

    def table(self) -> str:
        """The modes as text: frequency, D_Q, effective mass, residual and symmetry class of each.

        Returns
        -------
        str
            One line per mode, under a title line and a header.
        """
        film = self.film
        unit = units.frequency_unit(self.frequencies, "mechanics")
        scale = units.FREQUENCY_UNITS[unit]
        lines = [
            f"{len(self)} out-of-plane modes of {film.name}, {film.thickness * 1e3:g} nm thick, "
            + ("Mindlin plate, " if self.plate == "mindlin" else "")
            + f"element order {self.order}"
            + ("" if self.prestress is None else ", under its stress"),
            f"  {'f (' + unit + ')':>12} {'D_Q':>10} {'m_eff (ng)':>11} {'residual':>9}  class",
        ]
        for mode in self.modes:
            dilution = "" if mode.dilution is None else f"{mode.dilution:.4g}"
            lines.append(
                f"  {mode.frequency.real / scale:>12.5g} {dilution:>10} {mode.effective_mass * 1e12:>11.4g} "
                f"{mode.residual:>9.0e}  {_class_label(mode.symmetry)}"
            )
        return "\n".join(lines)

    def __repr__(self) -> str:
        return f"<FilmModes: {len(self)} modes of {self.film.name!r}>"


def solve(
    film: Plate,
    near: float | None = None,
    window: Window | None = None,
    n_modes: int = 6,
    symmetry: SymmetryClass | Sequence[SymmetryClass] | None = None,
    order: int = 3,
    prestress: FilmRelease | Sequence[float] | None = None,
    penalty: float = PENALTY,
    plate: Literal["kirchhoff", "mindlin"] = "kirchhoff",
    quiet: bool = False,
    **solver_options: Any,
) -> FilmModes:
    """The out-of-plane modes of a film near a frequency, or all of them in a frequency window.

    Parameters
    ----------
    film : Plate
        The film.
    near : float, optional
        Frequency in Hz to look around: the `n_modes` modes closest to it. One of `near` and `window` is needed.
    window : (float, float), optional
        (f_low, f_high) in Hz, in place of `near`: every mode in it.
    n_modes : int, default 6
        Modes per symmetry class (with a window: the first try).
    symmetry : dict of str to str, or list of dict, optional
        Which modes, by their class in each mirror line of the film: ``"symmetric"`` (w even: no slope across the
        line) or ``"antisymmetric"`` (w = 0 on it), e.g. ``{"x": "symmetric", "y": "antisymmetric"}``; one class, a
        list of them, or None for all.
    order : int, default 3
        Element order, 2 or more (3: the bending moment is linear in each element); for a Mindlin plate the order
        of w, 3 or more, with θ one order lower.
    prestress : FilmRelease or sequence of 3 float, optional
        The stress the film carries: ``film.release(film)``, or a uniform stress (xx, yy, xy) in Pa, or None for a
        plate without stress.
    penalty : float, default 8.0
        The α of the interior penalty (``PENALTY``; the Kirchhoff plate only).
    plate : {"kirchhoff", "mindlin"}, default "kirchhoff"
        The plate model (module docstring). With ``"mindlin"`` the normal may tilt; about twice the unknowns,
        within 0.6% in D_Q of Kirchhoff on the validated films.
    quiet : bool, default False
        No progress line.
    **solver_options
        For the eigensolver (linalg/eigen.py): ``backend``, ``tolerance``.

    Returns
    -------
    FilmModes
        The modes of every class solved, lowest frequency first.

    Raises
    ------
    ValueError
        If `plate` is not one of the two; if `order` is below 2, or below 3 for a Mindlin plate; or if `prestress`
        is a release made on another film.

    Examples
    --------
    >>> modes = film.solve(sheet, window=(20e3, 200e3), prestress=film.release(sheet))
    """
    if plate not in PLATES:
        raise ValueError(f"plate is one of {PLATES}, not {plate!r}.")
    if order < (3 if plate == "mindlin" else 2):
        raise ValueError(
            f"The Mindlin plate needs w of order 3 or more, not {order}: at order 2 (θ of order 1) it locks."
            if plate == "mindlin"
            else f"The plate needs elements of order 2 or more, not {order}."
        )
    if isinstance(prestress, FilmRelease) and prestress.film is not film:
        raise ValueError("This release was made on another film.")
    stress = _stress(prestress)
    classes = _classes(film, symmetry)
    modes, runs = [], []
    with Status(quiet, indent="film modes: ") as status:
        for chosen in classes:
            label = _class_label(chosen) or "no mirror lines"
            status(f"{label}: assembling")
            problem, bending, geometric, deflection_mass = forms(film, chosen, order, stress, penalty, plate)
            status(f"{label}: solving {problem.free_dofs:,} unknowns")
            result = problem.solve(near=near, n_modes=n_modes, window=window, q_min=0.0, **solver_options)
            warn_if_unstable(result.eigenvalues, label)
            free = free_dof_indices(problem.space)
            k_bending = to_scipy(bending.mat, free)
            k_geometric = None if geometric is None else to_scipy(geometric.mat, free)
            mass = to_scipy(deflection_mass.mat, free)
            for i in range(len(result)):
                modes.append(_mode(film, problem.space, free, result, i, chosen, k_bending, k_geometric, mass))
            runs.append(dict(symmetry=chosen, unknowns=problem.free_dofs, modes=len(result)))
        status.done(f"{len(modes)} modes in {len(classes)} class" + ("es" if len(classes) > 1 else ""))
    return FilmModes(film, modes, order, prestress, runs, plate)


def forms(
    film: Plate,
    symmetry: SymmetryClass,
    order: int,
    stress: CoefficientFunction | None = None,
    penalty: float = PENALTY,
    plate: Literal["kirchhoff", "mindlin"] = "kirchhoff",
) -> tuple[EigenProblem, BilinearForm, BilinearForm | None, BilinearForm]:
    """The eigenproblem of one symmetry class of a film, with the parts of A and the mass that the energies need.

    The elastic (bending, and for a Mindlin plate shear) and geometric parts of A are forms of their own, for the
    energies; the mass of the deflection alone is for the effective mass.

    Parameters
    ----------
    film : Plate
        The film.
    symmetry : dict of str to str
        ``{"x": "symmetric" | "antisymmetric", ...}`` for each mirror line of the film.
    order : int
        Element order; for a Mindlin plate the order of w, with θ one order lower.
    stress : CoefficientFunction, optional
        None, or a coefficient function of the in-plane stress (xx, yy, xy) in Pa.
    penalty : float, default 8.0
        The α of the interior penalty (``PENALTY``; the Kirchhoff plate only).
    plate : {"kirchhoff", "mindlin"}, default "kirchhoff"
        The plate model (module docstring).

    Returns
    -------
    problem : EigenProblem
        The assembled eigenproblem.
    elastic : ngsolve.BilinearForm
        The elastic part of A.
    geometric : ngsolve.BilinearForm or None
        The geometric part of A; None without a `stress`.
    deflection_mass : ngsolve.BilinearForm
        The mass of the deflection alone.
    """
    if plate == "mindlin":
        return _mindlin_forms(film, symmetry, order, stress)
    mesh, density, h = film.mesh, film.material.density, film.thickness
    odd = [f"sym_{axis}" for axis, kind in symmetry.items() if kind == "antisymmetric"]
    even = [f"sym_{axis}" for axis, kind in symmetry.items() if kind == "symmetric"]
    space = H1(mesh, order=order, dirichlet=film.edges("outer", *odd), dgjumps=True, complex=True)
    w, v = space.TnT()
    normal, size = specialcf.normal(2), specialcf.mesh_size
    q = film.stiffness * h**2 / (12 * density)  # bending stiffness over ρ h, per curvature
    stiff = penalty * order**2 * max(q[0, 0], q[1, 1]) / size

    def curvature(u):
        hesse = u.Operator("hesse")
        return hesse[0, 0], hesse[1, 1], 2 * hesse[0, 1]

    def moment(u):  # (M_xx, M_yy, M_xy) / ρ h
        k = curvature(u)
        return tuple(sum(float(q[i, j]) * k[j] for j in range(3)) for i in range(3))

    def moment_about_edge(u):
        mxx, myy, mxy = moment(u)
        return mxx * normal[0] * normal[0] + 2 * mxy * normal[0] * normal[1] + myy * normal[1] * normal[1]

    def slope(u):
        return grad(u) * normal

    def bending_terms():
        inside = sum(m * k for m, k in zip(moment(w), curvature(v))) * dx
        jump_w, jump_v = slope(w) - slope(w.Other()), slope(v) - slope(v.Other())
        mean_w = 0.5 * (moment_about_edge(w) + moment_about_edge(w.Other()))
        mean_v = 0.5 * (moment_about_edge(v) + moment_about_edge(v.Other()))
        between = (-mean_w * jump_v - mean_v * jump_w + stiff * jump_w * jump_v) * dx(skeleton=True)
        terms = [inside, between]
        no_slope = film.edges("outer", *even)
        if no_slope:
            where = ds(skeleton=True, definedon=mesh.Boundaries(no_slope))
            terms.append(
                (-moment_about_edge(w) * slope(v) - moment_about_edge(v) * slope(w) + stiff * slope(w) * slope(v))
                * where
            )
        return terms

    def geometric_term():
        s = stress / density
        gw, gv = grad(w), grad(v)
        return (s[0] * gw[0] * gv[0] + s[1] * gw[1] * gv[1] + s[2] * (gw[0] * gv[1] + gw[1] * gv[0])) * dx

    a, bending, m = BilinearForm(space), BilinearForm(space), BilinearForm(space)
    geometric = None if stress is None else BilinearForm(space)
    for term in bending_terms():
        a += term
        bending += term
    if stress is not None:
        a += geometric_term()
        geometric += geometric_term()
    m += w * v * dx
    with TaskManager():
        for form in (a, bending, m) + (() if geometric is None else (geometric,)):
            form.Assemble()
    problem = EigenProblem(
        physics="mechanics",
        space=space,
        a=a,
        m=m,
        symmetry="complex_symmetric",
        eigenvalue_of=units.mechanical_eigenvalue,
        frequency_of=units.mechanical_frequency,
        description=f"film: Kirchhoff plate, C0 interior penalty, order {order}"
        + ("" if stress is None else ", with the geometric stiffness of its stress"),
    )
    return problem, bending, geometric, m


def _mindlin_forms(
    film: Plate, symmetry: SymmetryClass, order: int, stress: CoefficientFunction | None
) -> tuple[EigenProblem, BilinearForm, BilinearForm | None, BilinearForm]:
    """forms() for the Mindlin plate: w of order `order`, θ of order `order` − 1 (module docstring)."""
    mesh, density, h = film.mesh, film.material.density, film.thickness
    kind = symmetry.get
    w_held = ["outer"] + [f"sym_{axis}" for axis in film.mirrors if kind(axis) == "antisymmetric"]
    # on the mirror line of axis a (a = 0): θ_a = ∂_a w is zero for a mode even in a; the rotation along the line is
    # zero for a mode odd in a (w = 0 along it)
    theta_held = []
    for component, axis in enumerate("xy"):
        other = "yx"[component]
        theta_held.append(
            ["outer"]
            + ([f"sym_{axis}"] if kind(axis) == "symmetric" else [])
            + ([f"sym_{other}"] if kind(other) == "antisymmetric" else [])
        )
    space = FESpace(
        [
            H1(mesh, order=order, dirichlet=film.edges(*w_held), complex=True),
            H1(mesh, order=order - 1, dirichlet=film.edges(*theta_held[0]), complex=True),
            H1(mesh, order=order - 1, dirichlet=film.edges(*theta_held[1]), complex=True),
        ]
    )
    (w, tx, ty), (v, px, py) = space.TnT()
    q = film.stiffness * h**2 / (12 * density)
    shear = SHEAR_FACTOR * film.stiffness[2, 2] / density

    def curvature(a, b):
        return grad(a)[0], grad(b)[1], grad(a)[1] + grad(b)[0]

    def under_stress(a, b):  # (σ_ab / ρ) ∂_a · ∂_b ·
        s, ga, gb = stress / density, grad(a), grad(b)
        return s[0] * ga[0] * gb[0] + s[1] * ga[1] * gb[1] + s[2] * (ga[0] * gb[1] + ga[1] * gb[0])

    kw, kv = curvature(tx, ty), curvature(px, py)
    bending = sum(float(q[i, j]) * kw[j] * kv[i] for i in range(3) for j in range(3))
    bending += shear * ((grad(w)[0] - tx) * (grad(v)[0] - px) + (grad(w)[1] - ty) * (grad(v)[1] - py))
    a, elastic, m, deflection_mass = (BilinearForm(space) for _ in range(4))
    a += bending * dx
    elastic += bending * dx
    geometric = None
    if stress is not None:
        geometric = BilinearForm(space)
        term = under_stress(w, v) + (h**2 / 12) * (under_stress(tx, px) + under_stress(ty, py))
        a += term * dx
        geometric += term * dx
    m += (w * v + (h**2 / 12) * (tx * px + ty * py)) * dx
    deflection_mass += w * v * dx
    with TaskManager():
        for form in (a, elastic, m, deflection_mass) + (() if geometric is None else (geometric,)):
            form.Assemble()
    problem = EigenProblem(
        physics="mechanics",
        space=space,
        a=a,
        m=m,
        symmetry="complex_symmetric",
        eigenvalue_of=units.mechanical_eigenvalue,
        frequency_of=units.mechanical_frequency,
        description=f"film: Mindlin plate, w of order {order}, θ of order {order - 1}"
        + ("" if stress is None else ", with the geometric stiffness of its stress"),
    )
    return problem, elastic, geometric, deflection_mass


def _mode(
    film: Plate,
    space: FESpace,
    free: NDArray[np.integer],
    result: EigenResult,
    index: int,
    symmetry: SymmetryClass,
    k_bending: csr_matrix,
    k_geometric: csr_matrix | None,
    mass: csr_matrix,
) -> FilmMode:
    """The FilmMode of one eigenvector: scaled to 1 at its largest vertex, with its dilution and effective mass."""
    x = result.vectors[:, index]
    field = GridFunction(space)
    field.vec.FV().NumPy()[free] = x
    at_vertices = field.vec.FV().NumPy()[: film.mesh.nv]  # w's vertex values (w comes first in a Mindlin plate)
    largest = at_vertices[np.argmax(np.abs(at_vertices))]
    x = x / largest
    field.vec.FV().NumPy()[:] /= largest

    def energy(matrix):  # xᴴ K x
        return float(np.real(np.conj(x) @ (matrix @ x)))

    dilution = None if k_geometric is None else 1.0 + energy(k_geometric) / energy(k_bending)
    # ∫ |w|² over the mesh in µm², times ρ h and the mirror images, in kg
    effective_mass = film.material.density * film.thickness * film.copies * energy(mass) * 1e-18
    return FilmMode(
        complex(result.frequencies[index]),
        dict(symmetry),
        field.components[0] if len(field.components) > 1 else field,
        dilution,
        effective_mass,
        float(result.residuals[index]),
    )


def _stress(prestress: FilmRelease | Sequence[float] | None) -> CoefficientFunction | None:
    """The in-plane stress (xx, yy, xy) in Pa as a coefficient function, from a FilmRelease or three numbers."""
    if prestress is None:
        return None
    if isinstance(prestress, FilmRelease):
        return prestress.stress()
    values = np.asarray(prestress, dtype=float)
    if values.shape != (3,):
        raise ValueError(
            f"A film's prestress is the result of film.release, or a uniform stress (xx, yy, xy) in Pa; got an "
            f"array of shape {values.shape}."
        )
    return CF(tuple(values))


def _class_label(symmetry: SymmetryClass) -> str:
    """A symmetry class as text: "x symmetric, y antisymmetric"."""
    return ", ".join(f"{axis} {kind}" for axis, kind in symmetry.items())


def _classes(film: Plate, symmetry: SymmetryClass | Sequence[SymmetryClass] | None) -> list[dict[str, str]]:
    """The symmetry classes to solve, each {axis: kind} over the film's mirror lines."""
    kinds = ("symmetric", "antisymmetric")
    if symmetry is None:
        return [dict(zip(film.mirrors, choice)) for choice in itertools.product(kinds, repeat=len(film.mirrors))]
    classes = [symmetry] if isinstance(symmetry, dict) else list(symmetry)
    for chosen in classes:
        if set(chosen) != set(film.mirrors) or any(kind not in kinds for kind in chosen.values()):
            raise ValueError(
                f"A symmetry class names each mirror line of the film ({list(film.mirrors)}) as 'symmetric' or "
                f"'antisymmetric'; got {chosen}."
            )
    return [{axis: chosen[axis] for axis in film.mirrors} for chosen in classes]
