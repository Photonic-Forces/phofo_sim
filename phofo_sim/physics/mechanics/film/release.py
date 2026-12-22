r"""``film.release``: the film stress of a thin film, relaxed in its plane.

The 2D form of ``mechanics.release`` (release.py).

A film is deposited with a biaxial stress σ0. Where it is etched free the stress across a free edge has to vanish,
so the film moves in its plane until it is in equilibrium: a tether keeps σ0 (1 − ν) along it and nothing across,
a wide pad pulls on the tethers that hold it. In plane stress (Q: the film's reduced stiffness, model.py):

.. math::

    \int \varepsilon(v) : Q : \varepsilon(u_s) \, dA = -\int \sigma_0 : \varepsilon(v) \, dA, \qquad
    \sigma = \sigma_0 + Q : \varepsilon(u_s)

with u_s = 0 on the held edges ("outer") and no normal displacement on the mirror lines: the linear release
(``release(film, nonlinear=False)``), and the start of the nonlinear one, the default. The film is assumed to stay
flat. A film that buckles or wrinkles under the compression some outlines leave is not found here; ``film.solve``
warns when a mode of the released film has ω² < 0.

**Geometrically nonlinear** (the default since 30 November 2026). The linear release measures the strain as if the
film did not rotate in its plane. Where a release turns beams in the plane (a ring pulled sideways at its
junctions) the stress there comes out wrong, and with it the dilution of the modes that bend there: on the
spiderweb of Shin 2022 the optimised mode's D_Q is 31% higher released nonlinearly, while the stress along its
beams moves by 0.2% (VALIDATION.md, "Stressed films: Mindlin plates and a nonlinear release"). The nonlinear
release minimizes:

.. math::

    & \int \left( \tfrac{1}{2} E : Q : E + \sigma_0 : E \right) dA, \\
    & E = \tfrac{1}{2} \left( F^T F - I \right) \text{ in the plane}, \quad F = I + \nabla u_s
      \qquad \text{(Green-Lagrange)}

by Newton's method from the linear release (three or four steps: the strains are small, 10⁻³, the rotations are
what the linear strain gets wrong). Its stress is the second Piola-Kirchhoff stress S = σ0 + Q : E, on the outline
before release; for a flat film that is exactly the stress whose geometric stiffness the out-of-plane modes feel.
Left out: the change of the bending stiffness as the film stretches, of order the strain. Where nothing turns in
the plane (a string, a tree whose junctions hold still, a film free to shrink) it is the linear release to 1e-4 or
better. It costs three or four solves the size of the linear one. ``mechanics.release`` does the same for solids
(release.py, "Geometrically nonlinear"), but keeps the linear release as its default: there the nonlinear one is
far more expensive, and a solid can buckle, which it then needs load steps and an imperfection for.
"""

from __future__ import annotations

import time
from typing import TYPE_CHECKING

import numpy as np
from ngsolve import (
    CF,
    H1,
    BilinearForm,
    GridFunction,
    InnerProduct,
    Integrate,
    LinearForm,
    TaskManager,
    Variation,
    dx,
    grad,
)

from ....linalg import linear
from ....linalg.direct import real_symmetry
from ....linalg.operators import free_dof_indices, to_scipy
from ....messages import ShowsTable, Status
from ..release import largest_at_vertices, megapascals
from .model import IN_PLANE, OUT_OF_PLANE

if TYPE_CHECKING:
    from collections.abc import Sequence
    from typing import Any

    from ngsolve import CoefficientFunction, FESpace
    from numpy.typing import NDArray

    from .model import Plate

STRESS_NAMES = ("xx", "yy", "xy")
NEWTON_TOLERANCE = 1e-10
"""The nonlinear release stops when a Newton step changes u_s by less than this, relative to |u_s|."""
NEWTON_ITERATIONS = 20
"""The nonlinear release gives up after this many Newton steps."""


class FilmRelease(ShowsTable):
    """A released film: its in-plane displacement and the stress it carries, from ``film.release``.

    Pass it to ``film.solve(film, prestress=released)``. ``print(released)`` shows what the release did.

    Parameters
    ----------
    film : Plate
        The Plate that was released.
    order : int
        The element order of the solve.
    displacement : ngsolve.GridFunction
        The components u_x, u_y of u_s in µm.
    info : dict
        Unknowns, the solver's checks and the residual of the solve, seconds; for a nonlinear release also
        ``"newton"``, the size of each Newton step relative to ``|u_s|``.
    nonlinear : bool, default False
        True for the geometrically nonlinear release: ``stress()`` is then the second Piola-Kirchhoff stress.
    """

    def __init__(
        self, film: Plate, order: int, displacement: GridFunction, info: dict[str, Any], nonlinear: bool = False
    ) -> None:
        self.film = film
        self.order = order
        self.displacement = displacement
        self.info = info
        self.nonlinear = nonlinear

    def stress(self) -> CoefficientFunction:
        """The relaxed stress in Pa as a coefficient function of three components (xx, yy, xy).

        Returns
        -------
        CoefficientFunction
            The stress (xx, yy, xy) in Pa; for a nonlinear release the second Piola-Kirchhoff stress.
        """
        strain = (_green_lagrange if self.nonlinear else _strain)(self.displacement.components).real
        return _film_stress(self.film) + CF(tuple(self.film.stiffness.ravel()), dims=(3, 3)) * strain

    def stress_at(self, point: Sequence[float]) -> NDArray[np.floating]:
        """The relaxed stress in Pa at a point on the film.

        Parameters
        ----------
        point : sequence of float
            The point (x, y) in µm.

        Returns
        -------
        ndarray of float, shape (3,)
            The stress (xx, yy, xy) in Pa.
        """
        return np.array(self.stress()(self.film.mesh(*point[:2])), dtype=float)

    def displacement_at(self, point: Sequence[float]) -> NDArray[np.floating]:
        """The displacement u_s in µm at a point on the film.

        Parameters
        ----------
        point : sequence of float
            The point (x, y) in µm.

        Returns
        -------
        ndarray of float, shape (2,)
            The displacement (u_x, u_y) in µm.
        """
        return np.array([c(self.film.mesh(*point[:2])).real for c in self.displacement.components])

    @property
    def largest_displacement(self) -> float:
        """The largest ``|u_s|`` (µm) at the vertices of the mesh."""
        return largest_at_vertices(self.film.mesh, self.displacement)

    def mean_stress(self) -> NDArray[np.floating]:
        """The stress averaged over the film, in Pa.

        Returns
        -------
        ndarray of float, shape (3,)
            The mean stress (xx, yy, xy) in Pa.
        """
        mesh = self.film.mesh
        with TaskManager():
            total = Integrate(self.stress(), mesh, order=2 * self.order)
            area = Integrate(CF(1.0), mesh, order=0)
        return np.array(total, dtype=float) / area

    def principal_range(self) -> tuple[float, float]:
        """The lowest and the highest principal stress over the vertices of the mesh.

        Returns
        -------
        lowest : float
            The lowest principal stress in Pa. A negative value is compression: where the film can wrinkle.
        highest : float
            The highest principal stress in Pa.
        """
        mesh, stress = self.film.mesh, self.stress()
        values = np.array([stress(mesh(*vertex.point)) for vertex in mesh.vertices], dtype=float)
        mean, half = (values[:, 0] + values[:, 1]) / 2, (values[:, 0] - values[:, 1]) / 2
        radius = np.sqrt(half**2 + values[:, 2] ** 2)
        return float((mean - radius).min()), float((mean + radius).max())

    def table(self) -> str:
        """What the release did, as text.

        Returns
        -------
        str
            The largest displacement, the film stress and the mean stress left, and the range of the principal
            stress.
        """
        film = self.film
        before, after = film.material.film_stress[IN_PLANE], self.mean_stress()
        lowest, highest = self.principal_range()
        return "\n".join(
            [
                f"release of {film.name}, {film.thickness * 1e3:g} nm thick, element order {self.order}: "
                f"{self.info['unknowns']:,} unknowns, largest displacement {self.largest_displacement * 1e3:.3g} nm"
                + (f", geometrically nonlinear ({len(self.info['newton'])} Newton steps)" if self.nonlinear else ""),
                f"  {'stress (MPa)':<14}" + "".join(f"{name:>10}" for name in STRESS_NAMES),
                f"  {'film':<14}{megapascals(before)}",
                f"  {'mean, after':<14}{megapascals(after)}",
                f"  principal stress at the vertices: {lowest / 1e6:.1f} to {highest / 1e6:.1f} MPa",
            ]
        )

    def __repr__(self) -> str:
        return f"<FilmRelease of {self.film.name!r}: largest displacement {self.largest_displacement:.3g} µm>"


def release(
    film: Plate, order: int = 3, nonlinear: bool = True, quiet: bool = False, backend: str = "auto"
) -> FilmRelease:
    """Release a film: relax the film stress of its material in the plane.

    The film is held at its "outer" edges and its mirror lines.

    Parameters
    ----------
    film : Plate
        A Plate whose material has a film stress (a number, or a Voigt vector with zz = yz = xz = 0).
    order : int, default 3
        Element order. 3: where a tether widens into a pad or a frame the stress varies fast, and the dilution of
        the modes follows the stress there (VALIDATION.md, "Reinhardt 2016 trampoline").
    nonlinear : bool, default True
        True: the geometrically nonlinear release (module docstring), by Newton's method from the linear one,
        which False gives. The two differ where the release turns beams in the plane (a web of rings), and the
        dilution of the modes follows that.
    quiet : bool, default False
        No progress line.
    backend : str, default "auto"
        The direct solver (``"auto"`` or one of ``linalg.direct.BACKENDS``).

    Returns
    -------
    FilmRelease
        The in-plane displacement and the stress the film carries.

    Raises
    ------
    ValueError
        If the film's material has no film stress, one that varies through the thickness, or one with components
        across the thickness (zz, yz, xz); or if nothing holds the film in place: it has no "outer" edge and is not
        cut by both mirror lines.
    """
    _film_stress(film)  # raises now for a stress the film cannot release
    held_x, held_y = film.edges("outer", "sym_x"), film.edges("outer", "sym_y")
    if not film.edges("outer") and not (held_x and held_y):
        raise ValueError(
            "Nothing holds this film in place: it has no held edge ('outer') and is not cut by both mirror lines. "
            "Name the edges where the film is still attached 'outer'."
        )
    started = time.perf_counter()
    with Status(quiet, indent="release: ") as status:
        status("assembling")
        space, a, load = _linear_forms(film, order)
        free = free_dof_indices(space)
        status(f"solving: {len(free):,} unknowns")
        # real (a real stiffness and film stress) on a complex space: solved in real arithmetic
        load_values = load.vec.FV().NumPy()[free].copy()
        solution, info = linear.solve(a.mat, load_values, real_symmetry(a.mat), free, backend)
        displacement = GridFunction(space)
        displacement.vec.FV().NumPy()[free] = solution
        if nonlinear:
            status(f"nonlinear: Newton from the linear release, {len(free):,} unknowns")
            displacement.vec.FV().NumPy()[:] = _newton(film, order, displacement.vec.FV().NumPy().real, info, backend)
        info = dict(info, unknowns=len(free), seconds=time.perf_counter() - started, order=order)
        result = FilmRelease(film, order, displacement, info, nonlinear)
        status.done(
            f"released{' nonlinearly' if nonlinear else ''}: largest displacement "
            f"{result.largest_displacement * 1e3:.3g} nm, {len(free):,} unknowns, {info['seconds']:.0f} s"
        )
    return result


def _newton(
    film: Plate, order: int, start: NDArray[np.floating], info: dict[str, Any], backend: str
) -> NDArray[np.floating]:
    """The displacement of the geometrically nonlinear release (module docstring) by Newton's method from `start`,
    the linear release's DOF vector (real). Adds the Newton steps to `info` under "newton"."""
    space, form = _energy_form(film, order)
    displacement = GridFunction(space)
    values = displacement.vec.FV().NumPy()
    values[:] = start
    residual = displacement.vec.CreateVector()
    free = free_dof_indices(space)
    steps = []
    for _ in range(NEWTON_ITERATIONS):
        with TaskManager():
            form.AssembleLinearization(displacement.vec)
            form.Apply(displacement.vec, residual)
        # the tangent is real and symmetric: given as a scipy matrix, factorized and solved in real arithmetic
        step, _ = linear.solve(
            to_scipy(form.mat, free), -residual.FV().NumPy()[free], "real_symmetric", backend=backend
        )
        values[free] += step.real
        steps.append(float(np.linalg.norm(step) / max(np.linalg.norm(values[free]), 1e-300)))
        if steps[-1] < NEWTON_TOLERANCE:
            info["newton"] = steps
            return values.copy()
    raise RuntimeError(
        f"The nonlinear film release did not converge in {NEWTON_ITERATIONS} Newton steps (last steps "
        f"{', '.join(f'{s:.1e}' for s in steps[-3:])}): the film may buckle in its plane. The linear release "
        "(nonlinear=False) is then not right either."
    )


def _linear_forms(film: Plate, order: int) -> tuple[FESpace, BilinearForm, LinearForm]:
    """The linear release, assembled: (space, its matrix as a BilinearForm, its load as a LinearForm), both divided
    by C11 of the film (numbers of order one)."""
    mesh = film.mesh
    held_x, held_y = film.edges("outer", "sym_x"), film.edges("outer", "sym_y")
    space = H1(mesh, order=order, dirichlet=held_x, complex=True) * H1(
        mesh, order=order, dirichlet=held_y, complex=True
    )
    u, v = space.TnT()
    scale = film.stiffness[0, 0]
    stiffness = CF(tuple((film.stiffness / scale).ravel()), dims=(3, 3))
    a = BilinearForm(space, symmetric=True)
    a += (stiffness * _strain(u)) * _strain(v) * dx
    load = LinearForm(space)
    load += -(_film_stress(film) / scale) * _strain(v) * dx
    with TaskManager():
        a.Assemble()
        load.Assemble()
    return space, a, load


def _energy_form(film: Plate, order: int) -> tuple[FESpace, BilinearForm]:
    """The energy of the nonlinear release (module docstring) as a Variation, divided by C11 of the film, on a
    real space with the DOF of the linear release's: (space, form)."""
    held_x, held_y = film.edges("outer", "sym_x"), film.edges("outer", "sym_y")
    space = H1(film.mesh, order=order, dirichlet=held_x) * H1(film.mesh, order=order, dirichlet=held_y)
    scale = film.stiffness[0, 0]
    stiffness = CF(tuple((film.stiffness / scale).ravel()), dims=(3, 3))
    strain = _green_lagrange(space.TrialFunction())
    energy = 0.5 * InnerProduct(stiffness * strain, strain) + InnerProduct(_film_stress(film) / scale, strain)
    form = BilinearForm(space)
    form += Variation(energy * dx(bonus_intorder=order))
    return space, form


def _strain(u: Sequence[CoefficientFunction]) -> CoefficientFunction:
    """The in-plane strain (ε_xx, ε_yy, 2 ε_xy) of the two components of a displacement."""
    return CF((grad(u[0])[0], grad(u[1])[1], grad(u[0])[1] + grad(u[1])[0]))


def _green_lagrange(u: Sequence[CoefficientFunction]) -> CoefficientFunction:
    """The in-plane Green-Lagrange strain (E_xx, E_yy, 2 E_xy) = ½ (Fᵀ F − I) of the two components of a
    displacement."""
    gradient = CF((grad(u[0]), grad(u[1])), dims=(2, 2))  # row i: the gradient of u_i
    strain = 0.5 * (gradient + gradient.trans + gradient.trans * gradient)
    return CF((strain[0, 0], strain[1, 1], 2 * strain[0, 1]))


def _film_stress(film: Plate) -> CoefficientFunction:
    """The film stress of the film's material as (xx, yy, xy) in Pa, a coefficient function."""
    stress = film.material.film_stress
    if stress is None:
        raise ValueError(
            f"The film's material {film.material.name!r} has no film stress, so there is nothing to release. Give "
            f"it one, e.g. Isotropic('SiN', E=250e9, nu=0.23, rho=3100, film_stress=1.07e9)."
        )
    if callable(stress):
        raise ValueError(
            "A film stress that varies through the thickness bends the film; the film model takes a uniform one."
        )
    if np.any(stress[OUT_OF_PLANE] != 0):
        raise ValueError(f"A film carries no stress across its thickness (zz, yz, xz); the film stress is {stress}.")
    return CF(tuple(float(value) for value in stress[IN_PLANE]))
