r"""Release: what the stress of a film becomes when the structure is etched free.

Before release a film lies on its substrate with a uniform stress σ0 (Material.film_stress), such as silicon
nitride under about 1 GPa of tension, or the buried oxide of SOI under a few hundred MPa of compression (the device
layer itself carries only a few to tens of MPa). That stress is in equilibrium only because the substrate holds the
film. Etching the structure free makes new free surfaces, on
which σ0 would pull with nothing to pull back, so the structure moves by u_s until the stress:

.. math::

    \sigma = \sigma_0 + C : S(u_s)

has zero traction on every free surface: across a string it relaxes to zero, along it to σ0 (1 − ν). The weak form,
with the stiffness matrix A of the mechanical eigenproblem (physics/mechanics/forms.py), is one linear solve:

.. math::

    \int S(v) : C : S(u_s) \, dx = -\int \sigma_0 : S(v) \, dx

for every test displacement v.

How the model is held:

* every mirror plane is "symmetric": a uniform film stress has all the mirrors of the structure, and so has u_s;
* "outer", where it touches a solid, is clamped: the film is still attached there (the end of a tether, the edge of
  the etched window);
* there is no PML: a solid in a PML region is ordinary material here, clamped at the outer wall behind it;
* a periodic cell keeps its period: u_s is periodic, so the cell as a whole neither grows nor shrinks, as in a
  membrane held by a frame. Such a cell is often free to slide along its period (no mirror plane across it): the
  load does not push it that way, and a mass term far below any mode (HOLD) makes the solve unique without
  changing the answer.

**Thermal stress** is the same problem with another σ0. A temperature rise T (K) in a solid of thermal expansion α
(Material.thermal) is an eigenstrain α T I: held at zero strain, the solid would carry:

.. math::

    \sigma_0 = -C : (\alpha T I),

compressive for α > 0. ``release(model, temperature=T)`` relaxes it, alone or on top of a film stress, with the same
conditions: the static thermal deformation u_s and the thermal stress σ, which ``prestress=`` passes to the modes
(the static frequency shift of a heated structure). T must be even under every mirror plane (any heat source is:
its power density ``ε|E|²`` is), so all planes stay "symmetric".

**Cooldown stress** (``release(model, cooldown=Cooldown(to=4.0, ...))``, cooldown.py): each layer's thermal
strain against the substrate's from the temperature where it was stress-free down to `to`, as an eigenstress
−C : (ε* I), relaxed the same way, on its own or on top of the film stress. Its strain (``Release.strain_at``) is
the strain of each lattice against the free material at `to`.

This is the linear release: right while the structure stays close to its shape (displacements small against its
thickness, no buckling). Beyond that: the stiffened and the geometrically nonlinear release below.

**Stiffened release** (``release(model, stiffen=True)``). The linear release bends a structure as if the stress it
leaves did not stiffen it. A beam pulled along its axis resists bending more, one pushed along it less, so where a
force along a beam bends it (pulled or pushed off its axis), the linear release gets the bending wrong by a
factor that grows with the force: for a beam pushed at half its Euler load, by two. The stiffened release adds the
geometric stiffness K_g(σ) of the stress σ the release leaves (prestress.py, as a mode solve on the released
structure does) and solves again, until σ and u_s stop changing:

.. math::

    \int S(v) : C : S(u_s) \, dx + \int \sigma_{jl} \, \partial_j u_{s,k} \, \partial_l v_k \, dx
        &= -\int \sigma_0 : S(v) \, dx, \\
    \sigma &= \sigma_0 + C : S(u_s)

This is the equilibrium of the structure in its deflected shape to first order in the rotations (second-order
theory, as for a beam-column: EI w'''' − N w'' = q). It still leaves out the stretching that a large deflection
causes (displacements against the thickness), and it holds only below buckling: there A + K_g turns indefinite
and the fixed point is an unstable equilibrium, which ``release(stiffen=True)`` checks with one mode solve near
zero. Each pass is one solve; a structure far from buckling settles in two to four, one close to it in more.

**Geometrically nonlinear** (``release(model, nonlinear=True)``; off by default, as it costs a Newton step the size
of the linear release several times over, where ``film.release`` (film/release.py) is nonlinear by default and the
same otherwise). The linear release measures the strain as if nothing turned. Where a release turns or bows part of
the structure, past buckling above all, the stress and the shape come out wrong. The nonlinear release minimizes:

.. math::

    & \int \left( \tfrac{1}{2} E : C : E + \sigma_0 : E \right) dx, \\
    & E = \tfrac{1}{2} \left( F^T F - I \right), \quad F = I + \nabla u_s \qquad \text{(Green-Lagrange)}

by Newton's method from the linear release, as ``film.release`` does. Its stress is the second Piola-Kirchhoff
stress S = σ0 + C : E, on the shape before release: for small rotations the stress a mode solve on it needs
(``mechanics.solve`` with ``prestress=``), for a strongly buckled shape not quite, as the modes are then solved on
the shape before release. For small u it is the linear release, and its tangent carries the geometric stiffness of
S, as the stiffened release does. Left out: nothing of the geometry; the material is Saint Venant-Kirchhoff
(C : E), right for the small strains (10⁻³) of a release.

What a solid needs beyond a film, which stays flat in its plane: it can buckle. Then

* Newton from the linear release would converge onto the unbuckled shape, a saddle, or not at all. So the tangent
  at the linear release is checked first: if it has a negative eigenvalue, the release starts at 1.1 times the
  onset of buckling (the smallest s with K0 + s (K1 − K0) singular, K0 the unloaded tangent, K1 the one at the
  linear release), from s u_lin plus the buckling mode, its amplitude the minimum of the energy along the mode (a
  quartic in it); from there arc-length continuation (Crisfield's, a length in u per step, the load following)
  carries it to the full film stress. Should that fail, the film stress is ramped up from zero instead, s σ0 with s
  from 0 to 1, in steps that grow while Newton converges in a few iterations and are halved when it does not;
* Newton is modified Newton: the tangent is factorized again only when a step on an older one converged slowly;
* each Newton step is cut back (halved) until the energy falls, so that it does not climb onto an unstable branch;
* a perfect structure has no reason to buckle one way rather than another and stays on the unstable straight shape:
  `imperfection` (a displacement field, µm) makes the stress-free shape deviate from the drawn one by that much, as a
  real device's does, E being measured from it, E(u0 + u) − E(u0). A few nm in the shape of the buckling mode picks
  the way; a load that already bends the structure (a beam pushed off its axis) needs none;
* at the end the eigenvalues of the tangent stiffness against the mass, in the release's class, say whether the
  shape found is stable (``info["stable"]``); it warns if not. With MKL PARDISO the negative ones are counted
  exactly (``info["negative_eigenvalues"]``); with another solver only those nearest zero are found
  (``_lowest_eigenvalues``).

The relaxed stress is kept as a field of its own (six Voigt components, discontinuous elements), not as an
expression in the gradient of u_s: a PML set on the mesh stretches every gradient that is evaluated on it, and
would corrupt the stress in the PML regions of a later mode solve.

**Solving on the released shape.** A mode solve with ``prestress=released`` is on the drawn shape: right where the
release moves the structure by much less than the thickness it bends across, or the gaps its light sees. Past that
(a drum sagging by its thickness, a buckled beam, a zipper's gap closing) solve inside ``released.shape()``, on the
mesh moved by the release (shape.py).

This module has the linear and the stiffened release and the stress they leave; the nonlinear release's Newton
method and continuation are in nonlinear.py, and how a release is saved and made again on load in records.py.
"""

from __future__ import annotations

import time
import warnings
from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np
from ngsolve import (
    CF,
    L2,
    FESpace,
    GridFunction,
    Integrate,
    LinearForm,
    TaskManager,
    dx,
    z,
)

from ...linalg import linear
from ...linalg.direct import real_symmetry
from ...linalg.operators import free_dof_indices, shifted_matrix, to_scipy
from ...messages import ShowsTable, Status, UnstableStructureWarning, warn
from ..problem import BlochCondition, quadrature_rule
from .forms import ENGINEERING_SHEAR, TENSOR_SHEAR, forms, reference_density, voigt_strain
from .nonlinear import green_lagrange, newton
from .prestress import uniform_stress

if TYPE_CHECKING:
    from collections.abc import Iterable, Mapping, Sequence
    from contextlib import AbstractContextManager
    from typing import Any

    from ngsolve import BaseMatrix, CoefficientFunction, GridFunction, Mesh
    from numpy.typing import ArrayLike, NDArray

    from ...materials import Material
    from ...model import Model
    from ...results import Mode
    from ...typehints import Physics, SymmetryClass
    from ..problem import EigenProblem
    from ..thermal.curves import ThermalState
    from ..thermal.solve import Heating
    from .cooldown import Cooldown, Stage

VOIGT_NAMES = ("xx", "yy", "zz", "yz", "xz", "xy")

STIFFEN_TOLERANCE = 1e-5
"""release(stiffen=True) stops when a pass changes the displacement by less than this, relative."""
STIFFEN_PASSES = 30
"""release(stiffen=True) gives up after this many passes (each a solve the size of the release)."""
STIFFEN_CHECK_NEAR = 0.02
"""The buckling check of a stiffened release looks for modes near this share of the structure's nominal mechanical
frequency: a negative eigenvalue there means that the stiffened structure buckles."""

HOLD = 1e-8
"""A periodic cell that can slide as a whole is solved with A + HOLD · (|A| / |M|) M in place of A: the load has no
part along the sliding motion, so the solution changes by about HOLD, while the matrix becomes regular."""


class Release(ShowsTable):
    """A released structure: its displacement and the stress it carries, from ``mechanics.release``.

    Pass it to ``mechanics.solve(model, prestress=release)`` for the modes of the released structure.
    ``print(release)`` shows what the release did.

    Parameters
    ----------
    model : Model
        The Model that was released.
    order : int
        The element order of the solve.
    displacement : ngsolve.GridFunction
        The components u_x, u_y, u_z of u_s in µm.
    stress_field : ngsolve.GridFunction
        The relaxed stress in Pa: its six components are the Voigt components (xx, yy, zz, yz, xz, xy), 0 outside
        the solids.
    info : dict
        Unknowns, the solver's checks and the residual of the solve, seconds; for a nonlinear release also
        ``"newton"``, the size of each Newton step relative to ``|u_s|``, ``"load_steps"``, the shares of the film
        stress it was ramped up through (``[1.0]``: none), ``"stable"``, and ``"negative_eigenvalues"``, the number
        of negative eigenvalues of its tangent (None if the solver did not count them).
    temperature : CoefficientFunction, optional
        The temperature rise (K) of a thermal release, a coefficient function, or None.
    scale : float, default 1.0
        The factor on the film stresses and the temperature rise it was made from (`scaled`).
    nonlinear : bool, default False
        True for the geometrically nonlinear release: the stress is then the second Piola-Kirchhoff stress.
    cooldown : Cooldown, optional
        The cooldown it relaxed the stress of (cooldown.py), or None.
    """

    def __init__(
        self,
        model: Model,
        order: int,
        displacement: GridFunction,
        stress_field: GridFunction,
        info: dict[str, Any],
        temperature: CoefficientFunction | None = None,
        scale: float = 1.0,
        nonlinear: bool = False,
        cooldown: Cooldown | None = None,
    ) -> None:
        self.model = model
        self.nonlinear = nonlinear
        self.cooldown = cooldown
        self.temperature = temperature
        self.order = order
        self.displacement = displacement
        self.stress_field = stress_field
        self.info = info
        self.scale = scale  # of the film stresses and the temperature rise it was made from (Release.scaled)

    def scaled(self, factor: float) -> Release:
        """This release from film stresses (and a temperature rise) `factor` times as large.

        The release is linear in them, so the displacement and the stress it leaves are `factor` times this one's.
        The modes at another film stress then need no new release.

        A release made on a prestress (``release(model, prestress=...)``) is an increment on it: the increment
        scales, the prestress it was made on does not. Like the release, it holds while the displacements are small
        and nothing buckles. A stiffened release (``release(stiffen=True)``) is not linear in the film stress:
        release again with the film stress scaled.

        Parameters
        ----------
        factor : float
            The factor on the film stresses and the temperature rise.

        Returns
        -------
        Release
            The scaled release, on the same model.

        Raises
        ------
        ValueError
            If this release is stiffened or nonlinear: it is not linear in the film stress.

        Examples
        --------
        >>> released = mechanics.release(model)                              # the materials' film stress
        >>> half = mechanics.solve(model, near=f, prestress=released.scaled(0.5))
        """
        if "stiffened" in self.info or self.nonlinear:
            raise ValueError(
                "A stiffened or nonlinear release is not linear in the film stress, so it cannot be scaled: release "
                "the model again with the film stress scaled, or scale the linear release (stiffen=False, "
                "nonlinear=False)."
            )
        displacement, stress_field = GridFunction(self.displacement.space), GridFunction(self.stress_field.space)
        displacement.vec.data = factor * self.displacement.vec
        stress_field.vec.data = factor * self.stress_field.vec
        temperature = None if self.temperature is None else factor * self.temperature
        info = dict(self.info, scale=self.scale * factor)
        return Release(
            self.model, self.order, displacement, stress_field, info, temperature, self.scale * factor,
            cooldown=self.cooldown,
        )  # fmt: skip

    def stress(self) -> CoefficientFunction:
        """The relaxed stress in Pa as a coefficient function of six Voigt components.

        Returns
        -------
        CoefficientFunction
            The stress (xx, yy, zz, yz, xz, xy) in Pa; for a nonlinear release the second Piola-Kirchhoff stress.
        """
        return CF(tuple(self.stress_field.components))

    def vector(self) -> CoefficientFunction:
        """The displacement u_s (µm) as one vector-valued coefficient function.

        Returns
        -------
        CoefficientFunction
            The real parts of (u_x, u_y, u_z), in µm.
        """
        return CF(tuple(c.real for c in self.displacement.components))

    def stress_at(self, point: Sequence[float]) -> NDArray[np.floating]:
        """The relaxed stress in Pa at a point inside a solid.

        Parameters
        ----------
        point : sequence of float
            The point (x, y, z) in µm.

        Returns
        -------
        ndarray of float, shape (6,)
            The six Voigt values of the stress, in Pa.
        """
        return np.array(self.stress()(self.model.mesh(*point)), dtype=float)

    def strain(self) -> CoefficientFunction:
        """The elastic strain C⁻¹ : σ of the solids as six Voigt components, with tensor shears.

        The strain of each material's lattice against the material free of stress: the strain from the
        displacement less the eigenstrain (of a cooldown or a temperature rise) that the stress-free material would
        have. In a silicon device layer on a silicon substrate after a cooldown, the strain of the silicon against
        free silicon at the cold temperature: what a donor or a defect sees.

        Returns
        -------
        CoefficientFunction
            (ε_xx, ε_yy, ε_zz, ε_yz, ε_xz, ε_xy), dimensionless; the shears are tensor components (half the
            engineering strains of Voigt notation); 0 outside the solids.
        """
        mesh, materials = self.model.mesh, self.model.materials
        tensor = np.diag(TENSOR_SHEAR)
        compliance = {
            region: CF(tuple((tensor @ np.linalg.inv(materials[region].stiffness)).ravel()), dims=(6, 6))
            for region in self.model.structure.solid_regions()
        }
        return mesh.MaterialCF(compliance, default=CF((0,) * 36, dims=(6, 6))) * self.stress()

    def strain_at(self, point: Sequence[float]) -> NDArray[np.floating]:
        """The elastic strain (`strain`) at a point inside a solid.

        Parameters
        ----------
        point : sequence of float
            The point (x, y, z) in µm.

        Returns
        -------
        ndarray of float, shape (6,)
            (ε_xx, ε_yy, ε_zz, ε_yz, ε_xz, ε_xy), the shears as tensor components.
        """
        return np.array(self.strain()(self.model.mesh(*point)), dtype=float)

    def displacement_at(self, point: Sequence[float]) -> NDArray[np.floating]:
        """The displacement u_s in µm at a point inside a solid.

        Parameters
        ----------
        point : sequence of float
            The point (x, y, z) in µm.

        Returns
        -------
        ndarray of float, shape (3,)
            The displacement (u_x, u_y, u_z) in µm.
        """
        return np.array(self.vector()(self.model.mesh(*point)), dtype=float)

    @property
    def largest_displacement(self) -> float:
        """The largest ``|u_s|`` (µm) at the vertices of the mesh."""
        return largest_at_vertices(self.model.mesh, self.displacement)

    def shape(self, scale: float = 1.0) -> AbstractContextManager[GridFunction]:
        """Solve on the released shape: the mesh moved by this release inside a ``with`` block (shape.py).

        >>> with released.shape():
        ...     modes = mechanics.solve(model, prestress=released)

        Parameters
        ----------
        scale : float, default 1.0
            A factor on the displacement.

        Returns
        -------
        context manager
            It yields the deformation (the extension into the air included); the mesh is as drawn after it.
        """
        from .shape import released_shape

        return released_shape(self, scale)

    def mean_stress(self, region: str) -> NDArray[np.floating]:
        """The stress averaged over one solid region, in Pa.

        With the film stress beside it, it says how much of the stress the release left.

        Parameters
        ----------
        region : str
            The name of a solid region.

        Returns
        -------
        ndarray of float, shape (6,)
            The six Voigt values of the mean stress, in Pa.
        """
        mesh = self.model.mesh
        where = mesh.Materials(region)
        with TaskManager():
            total = Integrate(self.stress(), mesh, definedon=where, order=self.order)
            volume = Integrate(CF(1.0), mesh, definedon=where, order=0)
        return np.array(total, dtype=float) / volume

    def table(self) -> str:
        """What the release did, as text.

        Returns
        -------
        str
            The largest displacement, and per solid region the film stress and the mean stress left.
        """
        materials = self.model.materials
        lines = [
            self.model.report.status_line(),
            f"release of {self.model.structure.name or 'the model'}, element order {self.order}: "
            f"{self.info['unknowns']:,} unknowns, largest displacement {self.largest_displacement * 1e3:.3g} nm"
            + "".join(self._how()),
            f"  {'stress (MPa)':<23}" + "".join(f"{name:>10}" for name in VOIGT_NAMES),
        ]
        for region in self.model.structure.solid_regions():
            before = materials[region].film_stress
            if callable(before):
                shown = f"{'a function of z' + ('' if self.scale == 1 else f', × {self.scale:g}'):>60}"
            else:
                shown = megapascals(np.zeros(6) if before is None else self.scale * np.asarray(before, dtype=float))
            lines.append(f"  {region:<10} {'film':<12}{shown}")
            if self.cooldown is not None:
                before = self.scale * self.cooldown.eigenstress(region, materials[region])
                lines.append(f"  {'':<10} {'cooldown':<12}{megapascals(before)}")
            lines.append(f"  {'':<10} {'mean, after':<12}{megapascals(self.mean_stress(region))}")
        return "\n".join(lines)

    def _how(self) -> list[str]:
        """The parts of `table`'s first line that say how the release was solved: what it carries, its scale, and
        how it was stiffened or solved nonlinearly."""
        info, parts = self.info, []
        if self.temperature is not None:
            parts.append(", with the thermal stress of a temperature field")
        if self.cooldown is not None:
            parts.append(f", cooled to {self.cooldown.to:g} K")
        if self.scale != 1:
            parts.append(f", scaled × {self.scale:g} (Release.scaled)")
        if "stiffened" in info:
            stiffened = info["stiffened"]
            parts.append(
                f", stiffened by its own stress in {stiffened['passes']} passes"
                f" (|u| × {stiffened['growth']:.4g} against the linear release)"
            )
        if self.nonlinear:
            steps = f" in {len(info['load_steps'])} load steps" if len(info["load_steps"]) > 1 else ""
            imperfect = ", from an imperfect shape" if info["imperfection"] else ""
            parts.append(f", geometrically nonlinear ({len(info['newton'])} Newton steps{steps}{imperfect})")
            if not info["stable"]:
                parts.append(", UNSTABLE")
        return parts

    def __repr__(self) -> str:
        return f"<Release of {self.model.structure.name!r}: largest displacement {self.largest_displacement:.3g} µm>"


def release(
    model: Model,
    order: int | None = None,
    quiet: bool = False,
    backend: str = "auto",
    temperature: float | CoefficientFunction | Heating | None = None,
    prestress: Release | Sequence[float] | None = None,
    stiffen: bool = False,
    tolerance: float = STIFFEN_TOLERANCE,
    max_passes: int = STIFFEN_PASSES,
    nonlinear: bool = False,
    steps: int = 10,
    imperfection: CoefficientFunction | Sequence[float | CoefficientFunction] | Mode | Release | None = None,
    cooldown: Cooldown | None = None,
) -> Release:
    """Release a structure: relax the film stress of its materials, and the thermal stress of a temperature rise.

    They are relaxed on the model, as held by its mirror planes and its clamped boundary. The model must be held:
    clamped somewhere ("outer" on a solid), or cut by mirror planes in three directions; a periodic cell need not
    be. The module docstring says what is solved, and when this linear release is not enough.

    Parameters
    ----------
    model : Model
        A meshed structure; at least one of its solid materials has a film stress.
    order : int, optional
        Element order. Default: the mesh settings'.
    quiet : bool, default False
        No progress line.
    backend : str, default "auto"
        The direct solver (``"auto"`` or one of ``linalg.direct.BACKENDS``).
    temperature : float, CoefficientFunction or Heating, optional
        A temperature rise in K, a number or a coefficient function (e.g.
        ``thermal.respond(...).static_temperature(power)``): its thermal stress -C : (α T I) is relaxed too (module
        docstring). The solids need thermal constants (``Material.thermal``) for α. Or a Heating
        (``thermal.heat``): then the strain of a material that follows a curve is ∫ α dT from the bath to the local
        temperature (physics/thermal/curves.py), not α(T₀) T.
    prestress : Release or sequence of 6 float, optional
        A stress the structure already carries, as ``mechanics.solve`` takes it (a Release of its film, or six
        Voigt numbers in Pa): its geometric stiffness stiffens this release, which is then the increment on top of
        it, e.g. ``release(model, temperature=heating, prestress=release(model))`` for a tensioned film that
        heats. The materials' film stress is not released again then (it is in the prestress), and the Release's
        displacement and stress are the increment only.
    stiffen : bool, default False
        True: the release stiffened by its own stress (module docstring, "Stiffened release"): solved again with
        the geometric stiffness of the stress the last pass left, until a pass changes the displacement by less
        than `tolerance` (relative), at most `max_passes` passes. Tension then bends a structure less than the
        linear release says, compression more. It warns if the stiffened structure buckles (a mode of negative
        eigenvalue in the class of the release), where it does not hold. Not linear in the film stress:
        ``Release.scaled`` refuses it.
    tolerance : float, default 1e-5
        With `stiffen`: the passes stop when one changes the displacement by less than this, relative
        (``STIFFEN_TOLERANCE``).
    max_passes : int, default 30
        With `stiffen`: the most passes made, each a solve the size of the release (``STIFFEN_PASSES``).
    nonlinear : bool, default False
        True: the geometrically nonlinear release (module docstring), by Newton's method from the linear one, as
        ``film.release``. Past buckling it starts just past the onset along the buckling mode and goes on to the
        full film stress by arc-length continuation; if that fails, the film stress is ramped up from zero, in
        `steps` load steps to start with. For deflections against the thickness and beyond buckling.
        ``info["stable"]`` says whether the shape found is stable: with MKL PARDISO from an exact count of the
        negative eigenvalues of its tangent, with another solver from the eigenvalues nearest zero (a negative one
        far from zero, among many soft modes, can escape that). Not with `prestress`, `stiffen`, oblique mirror
        planes or a periodic cell.
    steps : int, default 10
        With `nonlinear`: where the film stress is ramped up, the first load step is 1/`steps` of it; the steps
        then grow while Newton converges in a few iterations, and are halved when it does not.
    imperfection : CoefficientFunction, sequence, Mode or Release, optional
        With `nonlinear`: a displacement (µm; a vector coefficient function, three numbers or coefficient
        functions, or a Mode or Release, whose ``vector()`` is taken) by which the stress-free shape deviates from
        the drawn one, to pick the way a perfect structure buckles; the displacement is measured from that shape.
    cooldown : Cooldown, optional
        A cooldown (cooldown.py): the stress of each layer's thermal contraction against the substrate's, from its
        stress-free temperature to the cold one, relaxed too. Every solid needs α(T)
        (``Material.thermal_expansion``). Layers with different stress-free temperatures are put down in stages,
        one linear solve each (``Cooldown.stages``); such a release takes neither `nonlinear`, `stiffen` nor
        `prestress`.

    Returns
    -------
    Release
        The displacement and the stress that is left.

    Raises
    ------
    ValueError
        If `nonlinear` is given with `prestress` or `stiffen`; if no solid material has a film stress and no
        `temperature` is given; or if nothing holds the model in place and it is not a periodic cell.
    NotImplementedError
        If `nonlinear` is given for a periodic cell.

    Warns
    -----
    SimulationWarning
        If the stiffened release diverges, does not settle in `max_passes` passes, or buckles; or if the nonlinear
        release ends on an unstable shape.

    Examples
    --------
    >>> nitride = Isotropic("SiN", n=2.0, E=250e9, nu=0.23, rho=3100, film_stress=1.1e9)
    >>> ...
    >>> released = mechanics.release(model)
    >>> print(released)                                             # the displacement, the stress that is left
    >>> modes = mechanics.solve(model, near=5e6, prestress=released)
    """
    mesh, materials = model.mesh, model.materials
    order = order or model.settings.order
    solids = model.structure.solid_regions()
    if nonlinear and (prestress is not None or stiffen):
        raise ValueError("The nonlinear release takes neither prestress= nor stiffen= (it is stiffened by itself).")
    if nonlinear and model.structure.lattice:
        raise NotImplementedError("The nonlinear release of a periodic cell is not here yet; use the linear one.")
    stages = cooldown.stages(materials, solids) if cooldown is not None else []
    if len(stages) > 1 and (nonlinear or stiffen or prestress is not None):
        raise ValueError(
            "A cooldown in stages (layers put down at different temperatures) is a linear release: not with "
            "nonlinear=, stiffen= or prestress=. Give Cooldown(staged=False) for those, every layer present from "
            "the start."
        )
    state = getattr(temperature, "state", None)  # a Heating: the strain along the curves
    if state is not None:
        temperature = state.rise
    elif temperature is not None and not hasattr(temperature, "dims"):
        temperature = CF(float(temperature))
    initial = eigenstresses(materials, solids, temperature, state, film=prestress is None, cooldown=cooldown)
    if not initial:
        raise ValueError(
            "No solid material of this model has a film stress, and no temperature or cooldown was given, so there "
            "is nothing to release. Give the material a film stress, e.g. Isotropic('SiN', E=250e9, nu=0.23, "
            "rho=3100, film_stress=1.1e9), or release(model, temperature=...) or release(model, cooldown=...)."
        )
    setup = _release_setup(model, backend)
    if not setup.held and not model.structure.lattice:
        raise ValueError(
            "Nothing holds this model in place: it has no clamped boundary (no solid reaches 'outer'), and its "
            f"mirror planes {list(model.mirrors)} do not point in three directions, so the released structure "
            "could move as a whole. Model the structure up to where the film is still attached (name those faces "
            "'outer'), or cut it by its mirror planes."
        )

    started = time.perf_counter()
    with Status(quiet, indent="release: ") as status:
        static = prestress_stress(model, prestress)
        if len(stages) > 1:  # `initial` is the whole cooldown's; each stage takes its own share
            displacement, stress_field, info, problem = _staged_release(
                model, order, setup, cooldown, stages, temperature, state, status
            )
        else:
            displacement, info, problem = _solve_release(model, order, setup, initial, static, status)
            status("the stress that is left")
            stress_field = relaxed_stress(mesh, materials, solids, displacement, order, initial)
        if stiffen:
            displacement, stress_field, info = _stiffen(
                model, order, setup, initial, static, status, displacement, stress_field, info, tolerance, max_passes
            )
        if nonlinear:
            status(f"nonlinear: Newton from the linear release, {problem.free_dofs:,} unknowns")
            displacement, shape, info = newton(
                model, order, setup.conditions, initial, displacement.vec.FV().NumPy().real, info, imperfection, steps,
                backend, status,
            )  # fmt: skip
            strain = green_lagrange(displacement.components, shape)
            stress_field = relaxed_stress(mesh, materials, solids, displacement, order, initial, strain=strain)
        info = dict(info, unknowns=problem.free_dofs, symmetry=setup.symmetry, seconds=time.perf_counter() - started,
                    order=order, on_prestress=prestress is not None)  # fmt: skip
        result = Release(
            model, order, displacement, stress_field, info, temperature, nonlinear=nonlinear, cooldown=cooldown
        )
        status.done(
            f"released{' nonlinearly' if nonlinear else ''}: largest displacement "
            f"{result.largest_displacement * 1e3:.3g} nm, {problem.free_dofs:,} unknowns, {info['seconds']:.0f} s"
            + (f", stiffened in {info['stiffened']['passes']} passes" if stiffen else "")
        )
    if stiffen:
        _check_stiffened(result, setup.symmetry)
    return result


@dataclass(frozen=True)
class ReleaseSetup:
    """How a release holds its model (`_release_setup`).

    Attributes
    ----------
    symmetry : dict of str to str
        The class of the release: "symmetric" in every mirror plane.
    conditions : dict of str to list of str
        Its boundary conditions (``Model.mechanical_conditions``), as ``forms`` takes them.
    held : bool
        Whether something holds the model in place (`is_held`); a periodic cell that is not is held by HOLD.
    bloch : BlochCondition or None
        The Bloch condition of a periodic cell at Γ.
    backend : str
        The direct solver.
    """

    symmetry: dict[str, str]
    conditions: dict[str, list[str]]
    held: bool
    bloch: BlochCondition | None
    backend: str = "auto"


def _solve_release(
    model: Model,
    order: int,
    setup: ReleaseSetup,
    initial: Mapping[str, CoefficientFunction],
    static: Sequence[float] | CoefficientFunction | None,
    status: Status,
    softened: Mapping[str, float] | None = None,
) -> tuple[GridFunction, dict[str, Any], EigenProblem]:
    """One linear release: (A + K_g(static)) u = the load of the eigenstresses `initial`. Returns (displacement, the
    solver's info, the problem). `softened`: ``{region: factor}`` on the stiffness of regions (a stage of a
    cooldown)."""
    mesh, materials = model.mesh, model.materials
    status("assembling")
    moving = model.structure.solid_regions()  # not the held ones (Structure.held)
    problem = forms(
        mesh, materials, order=order, pml=None, bloch=setup.bloch, prestress=static, regions=moving,
        stiffness_factors=softened, **setup.conditions,
    )  # fmt: skip
    free = free_dof_indices(problem.space)
    rhs = _release_load(problem, mesh, materials, initial)[free]
    status(f"solving: {problem.free_dofs:,} unknowns")
    matrix = _held_matrix(problem, setup.held)
    # Real (no PML, real stresses; no Bloch condition, or one at Γ) on a complex space: solved in real arithmetic
    if problem.constraint is None:
        solution, info = linear.solve(matrix, rhs, real_symmetry(matrix, problem.symmetry), free, setup.backend)
    else:  # oblique mirror planes: the unknowns are x = P y (physics/mechanics/constraints.py)
        P = problem.constraint
        reduced = (P.T @ to_scipy(matrix, free) @ P).tocsr()
        symmetry = real_symmetry(reduced, problem.symmetry)
        solution, info = linear.solve(reduced, P.T @ rhs, symmetry, backend=setup.backend)
        solution = P @ solution
    displacement = GridFunction(problem.space)
    displacement.vec.FV().NumPy()[free] = solution
    return displacement, info, problem


def _summed(parts: Sequence[CoefficientFunction]) -> CoefficientFunction | None:
    """The sum of the stresses of a region (film, thermal, cooldown), or None for none."""
    return sum(parts[1:], parts[0]) if parts else None


def _staged_release(
    model: Model,
    order: int,
    setup: ReleaseSetup,
    cooldown: Cooldown,
    stages: Sequence[Stage],
    temperature: CoefficientFunction | None,
    state: ThermalState | None,
    status: Status,
) -> tuple[GridFunction, GridFunction, dict[str, Any], EigenProblem]:
    """The release of a cooldown in stages (cooldown.py): one linear solve a stage, with the regions present then,
    the others at UNBORN of their stiffness; each region's stress from the strain of the stages from its own on.

    A material's film stress is relaxed in the stage its region is put down in, a temperature rise in the last.
    Returns (the displacement, the sum of the stages; the stress field; info, the last solve's with ``"stages"``;
    the last problem).
    """
    from .cooldown import UNBORN

    mesh, materials, solids = model.mesh, model.materials, model.structure.solid_regions()
    thermal = eigenstresses(materials, solids, temperature, state, film=False) if temperature is not None else {}
    vectors, put_down, totals, timings = [], {}, {}, []
    for number, stage in enumerate(stages):
        status(f"stage {number + 1} of {len(stages)}: {stage.start:g} → {stage.end:g} K")
        unborn = {region: UNBORN for region in solids if region not in stage.present}
        initial = {}
        for region in stage.present:
            parts = []
            stress = cooldown.eigenstress(region, materials[region], stage.start, stage.end)
            if np.any(stress):
                parts.append(_stress_cf(stress))
            if region not in put_down:
                put_down[region] = number
                if materials[region].film_stress is not None:
                    parts.append(film_stress_cf(materials[region]))
            if number == len(stages) - 1 and region in thermal:
                parts.append(thermal[region])
            if parts:
                initial[region] = _summed(parts)
                totals[region] = totals[region] + initial[region] if region in totals else initial[region]
        began = time.perf_counter()
        displacement, info, problem = _solve_release(model, order, setup, initial, None, status, softened=unborn)
        vectors.append(displacement.vec.FV().NumPy().copy())
        timings.append(time.perf_counter() - began)
    status("the stress that is left")
    space = problem.space
    total = GridFunction(space)
    total.vec.FV().NumPy()[:] = np.sum(vectors, axis=0)
    since = {}
    for first in sorted(set(put_down.values())):
        since[first] = GridFunction(space)
        since[first].vec.FV().NumPy()[:] = np.sum(vectors[first:], axis=0)
    strain = mesh.MaterialCF(
        {region: voigt_strain(since[put_down[region]].components) for region in solids}, default=CF((0,) * 6)
    )
    stress_field = relaxed_stress(mesh, materials, solids, total, order, totals, strain=strain)
    info = dict(
        info,
        stages=[dict(start=s.start, end=s.end, born=list(s.born), seconds=t) for s, t in zip(stages, timings)],
    )
    return total, stress_field, info, problem


def _release_load(
    problem: EigenProblem, mesh: Mesh, materials: Mapping[str, Material], initial: Mapping[str, CoefficientFunction]
) -> NDArray[np.complexfloating]:
    """The load of the eigenstresses `initial` on the release's space, as a numpy vector of every DOF (divided by
    the reference density, as the stiffness matrix is)."""
    _, v = problem.space.TnT()
    strain_v = voigt_strain(v)
    scale = reference_density(materials)
    load = LinearForm(problem.space)
    rule = quadrature_rule(problem.quadrature_order)
    for region, stress in initial.items():
        load += -(stress / scale) * strain_v * dx(definedon=mesh.Materials(region), intrules=rule)
    with TaskManager():
        load.Assemble()
    return load.vec.FV().NumPy().copy()


def _held_matrix(problem: EigenProblem, held: bool) -> BaseMatrix:
    """The release's matrix; for a periodic cell that can slide as a whole, held by a small mass term (HOLD)."""
    matrix = problem.a.mat
    if held:
        return matrix
    ratio = matrix.AsVector().Norm() / problem.m.mat.AsVector().Norm()
    return shifted_matrix(matrix, problem.m.mat, -HOLD * ratio)


def _release_setup(model: Model, backend: str = "auto") -> ReleaseSetup:
    """How a release holds the model: the class of the release (symmetric in every mirror plane), its boundary
    conditions, whether something holds it, and the Bloch condition of a periodic cell at Γ."""
    symmetry = {name: "symmetric" for name in model.mirrors}
    conditions = model.mechanical_conditions(symmetry)
    bloch = model.bloch_condition(np.zeros(3)) if model.structure.lattice else None
    return ReleaseSetup(symmetry, conditions, is_held(model, conditions), bloch, backend)


def _stiffen(
    model: Model,
    order: int,
    setup: ReleaseSetup,
    initial: Mapping[str, CoefficientFunction],
    static: Sequence[float] | CoefficientFunction | None,
    status: Status,
    displacement: GridFunction,
    stress_field: GridFunction,
    info: dict[str, Any],
    tolerance: float,
    max_passes: int,
) -> tuple[GridFunction, GridFunction, dict[str, Any]]:
    """The fixed point of the stiffened release: each pass solves the release again with the geometric stiffness of
    the stress the previous pass left (on top of the prestress `static`, if any). Returns (displacement, stress
    field, info with info["stiffened"] = {"passes", "change", "changes", "growth"}: the passes made, the relative
    change of the displacement in each after the first, and |u| at the end over |u| of the linear release)."""
    mesh, materials, solids = model.mesh, model.materials, model.structure.solid_regions()
    first = displacement.vec.FV().NumPy().copy()
    previous, changes = first, []
    for number in range(2, max_passes + 1):
        status(f"stiffening, pass {number}")
        stress = CF(tuple(stress_field.components))
        total = stress if static is None else _stress_cf(static) + stress
        displacement, info, _ = _solve_release(model, order, setup, initial, total, status)
        stress_field = relaxed_stress(mesh, materials, solids, displacement, order, initial)
        now = displacement.vec.FV().NumPy().copy()
        changes.append(float(np.linalg.norm(now - previous) / max(np.linalg.norm(now), 1e-300)))
        previous = now
        if changes[-1] < tolerance:
            break
        if len(changes) >= 3 and changes[-1] > changes[-2] > changes[-3]:
            warn(
                "The stiffened release diverges (the displacement changed by "
                f"{', '.join(f'{c:.2g}' for c in changes)} from pass to pass): the structure buckles under its own "
                "stress. The last pass is returned; it does not hold. Where it buckles: the modes on the linear "
                "release, scaled (Release.scaled)."
            )
            break
    else:
        last = f"the last changed the displacement by {changes[-1]:.2g}" if changes else "no stiffening pass was made"
        warn(
            f"The stiffened release did not settle in {max_passes} passes ({last}, against a tolerance of "
            f"{tolerance:g}): it is close to buckling, or buckles."
        )
    growth = float(np.linalg.norm(previous) / max(np.linalg.norm(first), 1e-300))
    stiffened = {"passes": len(changes) + 1, "change": changes[-1] if changes else 0.0, "changes": changes,
                 "growth": growth}  # fmt: skip
    return displacement, stress_field, dict(info, stiffened=stiffened)


def _stress_cf(stress: Sequence[float] | CoefficientFunction) -> CoefficientFunction:
    """A static stress as forms takes it (six numbers or a coefficient function), as a coefficient function."""
    return stress if hasattr(stress, "dims") else CF(tuple(float(value) for value in stress))


def _check_stiffened(released: Release, symmetry: SymmetryClass) -> None:
    """Whether the stiffened structure has a mode of negative eigenvalue in the class of the release (the class the
    load excites): then the stiffened release is an unstable equilibrium, which the structure does not keep, and
    this warns. One mode solve near zero. Sets released.info["stiffened"]["buckles"]."""
    from ...solve.eigen.modes import solve as solve_modes

    model = released.model
    near = STIFFEN_CHECK_NEAR * (model.structure.nominal.get("mechanics") or 1e6)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always", UnstableStructureWarning)
        solve_modes(model, "mechanics", near=near, n_modes=2, symmetry=symmetry, quiet=True, prestress=released)
    buckles = False
    for w in caught:  # the solve's other warnings are shown as they were
        if issubclass(w.category, UnstableStructureWarning):
            buckles = True
        else:
            warnings.warn_explicit(w.message, w.category, w.filename, w.lineno)
    released.info["stiffened"]["buckles"] = buckles
    if buckles:
        warn(
            "The stiffened release buckles: under the stress it leaves, the structure has a mode of negative "
            "eigenvalue in the class of the release. Its displacement is then an unstable equilibrium, not the shape "
            "the structure takes, which the geometrically nonlinear release gives (release(nonlinear=True))."
        )


def megapascals(stress: Iterable[float]) -> str:
    """Stresses in Pa as a row of a table in MPa, two decimals (0.00, not -0.00, for what rounds to zero).

    Parameters
    ----------
    stress : iterable of float
        The stresses in Pa.

    Returns
    -------
    str
        The values in MPa, each right-aligned in ten characters.
    """
    return "".join(f"{round(value / 1e6, 2) + 0.0:>10.2f}" for value in stress)


def largest_at_vertices(mesh: Mesh, displacement: GridFunction) -> float:
    """The largest ``|u|`` at the vertices of the mesh, for a displacement of H1 components.

    Parameters
    ----------
    mesh : ngsolve.Mesh
        The mesh the displacement lives on.
    displacement : ngsolve.GridFunction
        The displacement, a GridFunction whose components are H1 fields.

    Returns
    -------
    float
        The largest length of the displacement at a vertex, in the units of the displacement.
    """
    # The first unknowns of an H1 field are its values at the vertices, in the order of the vertices (0 at a
    # vertex outside the solids); the higher-order shape functions vanish there.
    values = np.array([c.vec.FV().NumPy()[: mesh.nv].real for c in displacement.components])
    return float(np.sqrt((values**2).sum(axis=0)).max())


def film_stress_cf(material: Material) -> CoefficientFunction:
    """The film stress of a material as a coefficient function of six Voigt components, in Pa.

    Parameters
    ----------
    material : Material
        A material with a film stress: a Voigt 6-vector, or a function of z (µm) that returns one.

    Returns
    -------
    CoefficientFunction
        The film stress (xx, yy, zz, yz, xz, xy) in Pa.
    """
    stress = material.film_stress
    return CF(tuple(stress(z))) if callable(stress) else CF(tuple(float(value) for value in stress))


def eigenstresses(
    materials: Mapping[str, Material],
    solids: Sequence[str],
    temperature: CoefficientFunction | None = None,
    state: ThermalState | None = None,
    film: bool = True,
    cooldown: Cooldown | None = None,
) -> dict[str, CoefficientFunction]:
    """The stress σ0 that each solid region carries before release, as Voigt coefficient functions in Pa.

    It is the film stress, plus -C : (α T I) for a temperature rise T (K), or -C : (ε_th I) with ε_th = ∫ α dT
    along the curve of a material that follows one, when `state` is given.

    Parameters
    ----------
    materials : dict of str to Material
        ``{region: Material}``.
    solids : sequence of str
        The names of the solid regions.
    temperature : CoefficientFunction, optional
        The temperature rise T in K.
    state : ThermalState, optional
        The temperature rise with the curves of the materials that follow one: their thermal strain is then
        ∫ α dT along the curve.
    film : bool, default True
        False: without the film stress (it is released already).
    cooldown : Cooldown, optional
        A cooldown: −C : (ε* I) of each region's contraction against the substrate's (cooldown.py).

    Returns
    -------
    dict of str to CoefficientFunction
        ``{region: σ0}`` of the solid regions that carry a stress before release.

    Raises
    ------
    ValueError
        If a `temperature` is given and the material of a solid region has no thermal constants or no known
        expansion (``Material.heating_expansion``), or a `cooldown` and it has no α(T)
        (``Material.thermal_expansion``).
    """
    initial = {}
    for region in solids:
        material = materials[region]
        parts = []
        if film and material.film_stress is not None:
            parts.append(film_stress_cf(material))
        if temperature is not None:
            if material.thermal is None:
                raise ValueError(
                    f"A thermal release needs the thermal expansion of every solid; the material of region {region!r} "
                    f"({material.name}) has no thermal constants. Give it a thermal set (Material.thermal)."
                )
            if state is not None and state.follows(region):
                row = -(material.stiffness @ np.array([1, 1, 1, 0, 0, 0.0]))  # -C : I
                parts.append(_stress_cf(row) * state.thermal_strain(region))
            else:
                stress = -(material.stiffness @ (material.heating_expansion() * ENGINEERING_SHEAR))  # -C : α, per K
                if np.any(stress):
                    parts.append(_stress_cf(stress) * temperature.real)
        if cooldown is not None:
            stress = cooldown.eigenstress(region, material)
            if np.any(stress):
                parts.append(_stress_cf(stress))
        if parts:
            initial[region] = _summed(parts)
    return initial


def relaxed_stress(
    mesh: Mesh,
    materials: Mapping[str, Material],
    solids: Sequence[str],
    displacement: GridFunction,
    order: int,
    initial: Mapping[str, CoefficientFunction] | None = None,
    strain: CoefficientFunction | None = None,
) -> GridFunction:
    """The stress σ = σ0 + C : S(u_s) of every solid region, projected on discontinuous elements.

    Parameters
    ----------
    mesh : ngsolve.Mesh
        The mesh of the model.
    materials : dict of str to Material
        ``{region: Material}``.
    solids : sequence of str
        The names of the solid regions.
    displacement : ngsolve.GridFunction
        The displacement u_s: the components u_x, u_y, u_z in µm.
    order : int
        The order of the displacement, which the elements of the stress take.
    initial : dict of str to CoefficientFunction, optional
        ``{region: σ0}`` as `eigenstresses` gives it. Default: the film stress of each material.
    strain : CoefficientFunction, optional
        A Voigt strain in place of S(u_s), e.g. the Green-Lagrange strain of the nonlinear release (whose stress
        is then the second Piola-Kirchhoff stress).

    Returns
    -------
    ngsolve.GridFunction
        A GridFunction whose six components are the Voigt components of the stress in Pa (0 outside the solids).

    Notes
    -----
    Six scalar fields, not one field of dimension 6: NGSolve evaluates the latter through a slow general path,
    with a message on every call, when a PML is set on the mesh.
    """
    strain = voigt_strain(displacement.components) if strain is None else strain
    per_region = {}
    for region in solids:
        material = materials[region]
        stress = (CF(tuple(material.stiffness.ravel()), dims=(6, 6)) * strain).real
        if initial is None and material.film_stress is not None:
            stress = stress + film_stress_cf(material)
        elif initial and region in initial:
            stress = stress + initial[region]
        per_region[region] = stress
    everywhere = mesh.Materials("|".join(solids))
    field = GridFunction(_stress_space(mesh, solids, order))
    with TaskManager():
        for index, component in enumerate(field.components):
            values = mesh.MaterialCF({region: stress[index] for region, stress in per_region.items()}, default=0)
            component.Set(values, definedon=everywhere)
    return field


def is_held(model: Model, conditions: Mapping[str, Sequence[str]]) -> bool:
    """Whether something holds the model in place, so that the static problem has one solution.

    It is held if it is clamped somewhere, or if its mirror planes point in three independent directions (a
    "symmetric" plane stops the motion along its normal, and three of them every rotation too). A model that is
    not held can move as a whole.

    Parameters
    ----------
    model : Model
        The meshed structure.
    conditions : dict of str to list of str
        The mechanical conditions of the release (``Model.mechanical_conditions``); its ``"clamped"`` list is
        what is read.

    Returns
    -------
    bool
        True if the model is clamped somewhere or cut by mirror planes in three independent directions.
    """
    if conditions["clamped"]:
        return True
    normals = np.array([plane.normal for plane in model.mirrors.values()], dtype=float).reshape(-1, 3)
    return bool(np.linalg.matrix_rank(normals, tol=1e-9) == 3)


def prestress_stress(
    model: Model, prestress: Release | Sequence[float] | None, physics: Physics = "mechanics"
) -> CoefficientFunction | tuple[float, ...] | None:
    """The static stress of a ``prestress=`` argument, as ``mechanics.forms`` takes it.

    Parameters
    ----------
    model : Model
        The model that is solved.
    prestress : Release or sequence of 6 float or None
        None, six Voigt numbers in Pa (a uniform stress), or a Release, which must be of this model.
    physics : {"optics", "mechanics"}, default "mechanics"
        The physics of the solve the prestress is given to.

    Returns
    -------
    CoefficientFunction, tuple of float, or None
        The stress field of the Release, the six Voigt numbers, or None.

    Raises
    ------
    ValueError
        If a prestress is given for optics; if the Release was made on another model (another mesh); or if a
        uniform stress is not six numbers.
    """
    if prestress is None:
        return None
    if physics != "mechanics":
        raise ValueError("prestress= is for the mechanics: a static stress does not enter the optical problem.")
    if isinstance(prestress, Release):
        if prestress.model.mesh is not model.mesh:
            raise ValueError(
                "This Release was made on another model (another mesh). Release the model that is solved: "
                "mechanics.release(model)."
            )
        return prestress.stress()
    return uniform_stress(prestress)


def _stress_space(mesh: Mesh, solids: Sequence[str], order: int) -> FESpace:
    """The space of a release's stress field, as relaxed_stress makes it."""
    everywhere = mesh.Materials("|".join(solids))
    return FESpace([L2(mesh, order=order, definedon=everywhere) for _ in VOIGT_NAMES])


def warn_if_unstable(eigenvalues: ArrayLike, label: str = "") -> None:
    """Warn if a prestressed structure has modes of negative eigenvalue: it is unstable under its stress.

    Parameters
    ----------
    eigenvalues : array_like of complex
        The eigenvalues λ = ω² / 10¹² of the modes found.
    label : str, default ""
        What the modes are of, for the message, e.g. their symmetry class.

    Warns
    -----
    SimulationWarning
        If the real part of an eigenvalue is negative: the structure buckles.
    """
    unstable = int(np.sum(np.real(np.asarray(eigenvalues, dtype=complex)) < 0))
    if unstable:
        warn(
            f"{unstable} mechanical mode(s){' of ' + label if label else ''} have a negative eigenvalue (ω² < 0): "
            f"under this stress the structure is unstable, it buckles. The linear release and these modes describe "
            f"the unbuckled shape, which the structure does not keep.",
            UnstableStructureWarning,
        )
