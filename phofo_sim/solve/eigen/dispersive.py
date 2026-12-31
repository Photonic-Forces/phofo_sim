r"""Optical modes with ε at their own frequency: ``optics.solve(..., dispersive=True)``.

>>> modes = optics.solve(model, near=560e12, n_modes=4, q_min=0, dispersive=True)
>>> modes[0].permittivities                              # {"particle": (ε, ω ∂ε/∂ω)} at the frequency of this mode

The eigenproblem of a dispersive material, A x = k² M(ω) x, holds ε at the frequency it is to find. Each solve takes ε at one
frequency ω₀, for which it finds the mode at F(ω₀); the mode of the dispersive structure is where F(ω) = ω.

**The iteration.** Putting F back in as the next ω₀ does not get there for a plasmon. To first order

.. math::

    \frac{d \ln F}{d \ln \omega_0} = -s, \qquad
    s = \frac{\tfrac{1}{2} \int \omega \frac{\partial \varepsilon}{\partial \omega} E \cdot E \, dx}
             {\int \varepsilon \, E \cdot E \, dx},

and the magnitude of s is 3 to 7 for a small gold sphere, whose plasmon follows from ε ≈ -2: each such step ends further
off. s is an integral of the mode's own field, so each step is Newton's on ln ω at no further cost:

.. math::

    \ln \omega_1 = \ln \omega_0 + \frac{\ln F - \ln \omega_0}{1 + s}.

It takes about 5 solves after the first for a plasmon and 2 to 4 for a dielectric, each a factorization,
since ε changes. Steps are at most `STEP_LIMIT`.

**Which mode.** Every mode has a frequency, and so an ε, of its own: each is followed by itself from the first solve, whose ε
is that at `near`. In the next solve it is the mode that overlaps most with it, xᵀ M y, not the nearest in frequency. Where
none overlaps by `OVERLAP_MIN` the step is halved. Two that end at the same mode are kept once.

**How near `near` must be.** The first solve is an ordinary one, and F moves by s times the error of `near`: a plasmon is found
from about 5% off, and from further off it may not exist at that ε at all (a small sphere has none above ε = -2).

A solve that takes the slope of ε along (k² ε linear in k², which is exact for a Drude metal without damping) would find it
from any start. It was tried and dropped: on a metal surface it also finds the plasmons that the mesh makes, bound to its
elements, at every ε around -1 (from -3.5 to -1.8 on the smoke mesh of a sphere), and these crowd out the real one. With ε
held they do not show, since their F moves away as steeply.

**A complex frequency.** A mode with loss has ω = ω' + iω'' (ω'' < 0), and the field that decays with it drives the metal at
that complex frequency. A Drude metal has ε there (`DrudeModel`). Measured data exist at real frequencies only, and are
continued to first order, ε(ω') + i (ω''/ω') ω ∂ε/∂ω (`optical_data`). For the dipole plasmon of a gold-like sphere of radius
50 nm (Q 10.9) that gives the pole to 0.3%; ε at ω' alone gives a Q of 1.5.

**What this does not do.** A window would promise every mode in it, which only an eigensolver of the whole dispersive problem
can: with a Drude-Lorentz ε, auxiliary fields for the polarization make it linear in ω, for all modes at once. That is not
built (and would find the mesh's plasmons too). The modes here each belong to an M of their own, so they are not orthogonal,
and an expansion of a driven response in them (solve/modal) is not made.
"""

from __future__ import annotations

from dataclasses import replace
from typing import TYPE_CHECKING

import numpy as np

from ...linalg import eigen
from ...linalg.operators import matvec_on_free_dofs
from ...messages import warn
from ...physics.optics.dispersion import dispersion_product
from ...physics.optics.forms import mass_form
from ...units import quality_factor

if TYPE_CHECKING:
    from collections.abc import Callable
    from typing import Any

    from numpy.typing import NDArray

    from ...linalg.eigen import EigenResult
    from ...model import Model
    from ...physics.problem import EigenProblem
    from ...typehints import Physics, Window

SETTLED = 1e-7
"""A mode has settled when its frequency and the frequency its ε was taken at differ by less than this share."""
STEP_LIMIT = 0.15
"""The largest change of ln ω in one step."""
MAX_SOLVES = 15
"""The solves after which a mode that has not settled is given up."""
OVERLAP_MIN = 0.6
"""The smallest overlap with the mode of the solve before."""
NEIGHBOURS = 6
"""The modes asked for at a step where the one nearest the expected frequency is not the one followed. Not at once: next to
a plasmon the nearest others are the static fields, thousands at 0 Hz, on which the eigensolver converges slowly."""
SHIFT_OFFSET = 1e-3
"""How far beside the expected eigenvalue (relative) the matrix is factorized: at it the matrix would be singular."""
STATIC = 1e-6
"""An eigenvalue below this share of that of `near` is a static field, a gradient with no curl: not a mode."""


class NotSettledError(RuntimeError):
    """A mode that is not kept.

    Parameters
    ----------
    reason : str
        Why, for the table of dropped modes.
    failed : bool, default True
        Whether it could not be followed to its own frequency (False: it settled, or would, but is not wanted).
    """

    def __init__(self, reason: str, failed: bool = True) -> None:
        super().__init__(reason)
        self.failed = failed


def check_dispersive(model: Model, physics: Physics, window: Window | None) -> None:
    """Raise if a solve cannot take ε at each mode's own frequency.

    Parameters
    ----------
    model : Model
        The model.
    physics : {"optics", "mechanics"}
        The physics of the solve.
    window : (float, float) or None
        The window of the solve.

    Raises
    ------
    ValueError
        For the mechanics; with a window; or if no material of the model has optical data.
    """
    if physics != "optics":
        raise ValueError("dispersive is for the optics.")
    if window is not None:
        raise ValueError(
            "With dispersive=True give near= (and n_modes=), not a window: which modes lie in a window is not known "
            "before each has the ε of its own frequency, so one could be missing."
        )
    require_optical_data(model)


def require_optical_data(model: Model) -> None:
    """Raise if no material of the model has an ε that follows the frequency.

    Parameters
    ----------
    model : Model
        The model.

    Raises
    ------
    ValueError
        If no region with light has a material with ``optical_data``.
    """
    if not model.dispersive_regions():
        names = sorted({m.name for m in model.materials.values()})
        raise ValueError(
            f"dispersive=True, but no material of the model has optical data (Material.optical_data): {names} have the "
            "same ε at every frequency. A material given a permittivity by hand has none."
        )


def settled_modes(
    model: Model,
    problem: EigenProblem,
    near: float,
    n_modes: int,
    q_min: float,
    status: Callable[[str], Any],
    options: dict[str, Any],
) -> tuple[EigenResult, list[dict[str, tuple[complex, complex]]]]:
    """The modes of one symmetry class nearest a frequency, each settled at the ε of its own frequency.

    Parameters
    ----------
    model : Model
        The model.
    problem : EigenProblem
        Its optical problem; its M is assembled again with the ε at `near`.
    near : float
        The frequency to look around, in Hz.
    n_modes : int
        The modes of the first solve.
    q_min : float
        Drop modes that settle at a lower Q.
    status : callable
        Shows the progress.
    options : dict
        For the eigensolver.

    Returns
    -------
    result : EigenResult
        The settled modes, scaled to xᵀ M x = 1 with the M of each; the others in ``dropped``.
    permittivities : list of dict
        ``{region: (ε, ω ∂ε/∂ω)}`` of each mode, of the regions that follow the frequency.

    Warns
    -----
    SimulationWarning
        If a mode did not settle.
    """
    options = {k: v for k, v in options.items() if k not in ("progress", "expected_solves")}
    status("the modes with ε at near")
    start = model.at(near)
    problem = with_materials_of(start, problem)
    eigenvalue = complex(problem.eigenvalue_of(near))
    first = eigen.solve(problem.a, problem.m, eigenvalue, n_modes, symmetry=problem.symmetry, **options)
    solves, factorizations, kept, dropped, failed = first.info["solves"], 1, [], [], []
    for i in range(len(first)):
        if abs(first.eigenvalues[i]) < STATIC * abs(eigenvalue):
            found = complex(problem.frequency_of(first.eigenvalues[i]))
            entry = dict(reason="a static field", eigenvalue=complex(first.eigenvalues[i]), frequency_hz=found)
            dropped.append(dict(entry, residual=float(first.residuals[i]), Q=float(quality_factor(found))))
            continue
        follower = _Follower(model, start, problem, complex(near), first, i, options)
        found = follower.frequency
        prefix = f"mode {i + 1}/{len(first)}, at {found.real / 1e12:.4g} THz with ε at near"
        try:
            while not follower.settled:
                if quality_factor(follower.target) < q_min / 2:  # half: the target is an estimate
                    raise NotSettledError(f"Q below {q_min:g}", failed=False)
                status(f"{prefix}: solve {follower.solves + 1} at {follower.target.real / 1e12:.5g} THz")
                follower.step()
            if quality_factor(follower.frequency) < q_min:
                raise NotSettledError(f"Q below {q_min:g}", failed=False)
            if any(follower.same_as(other) for other in kept):
                raise NotSettledError("settled at a mode found already", failed=False)
            kept.append(follower)
        except NotSettledError as error:
            last = follower.frequency
            entry = dict(reason=str(error), eigenvalue=complex(problem.eigenvalue_of(last)), residual=follower.residual)
            dropped.append(dict(entry, frequency_hz=last, Q=float(quality_factor(last))))
            if error.failed:
                failed.append(f"{found.real / 1e12:.4g} THz ({error})")
        solves += follower.arpack_solves
        factorizations += follower.solves
    if failed:
        warn(
            f"{len(failed)} of the {len(first)} modes found with ε at {near / 1e12:.4g} THz did not settle at the ε of "
            f"their own frequency, and are dropped: {'; '.join(failed)}. Give a near= closer to the mode wanted."
        )
    if all(entry["reason"] == "a static field" for entry in dropped) and not kept:
        warn(
            f"With ε at {near / 1e12:.4g} THz there is no mode nearer than the static fields at 0 Hz. A plasmon exists only "
            "at the ε that its shape needs (about -2 for a small sphere in vacuum): give a near= where the metal has it, "
            "to about 5%."
        )
    result = eigen.EigenResult(
        np.array([problem.eigenvalue_of(f.frequency) for f in kept], dtype=complex),
        np.array([f.vector for f in kept], dtype=complex).reshape(len(kept), len(first.free_dofs)).T,
        first.free_dofs,
        np.array([f.residual for f in kept], dtype=float),
        {**first.info, "solves": solves, "factorizations": factorizations},
        np.array([f.frequency for f in kept], dtype=complex),
        dropped,
    )
    eigen.warn_if_unconverged(result, label="optical")
    return result, [f.permittivities for f in kept]


def with_materials_of(model: Model, problem: EigenProblem) -> EigenProblem:
    """The problem with the M of a model's materials; A does not depend on them.

    Parameters
    ----------
    model : Model
        The model, with the ε to use (``Model.at``, ``Model.for_mode``).
    problem : EigenProblem
        An optical problem of the same mesh.

    Returns
    -------
    EigenProblem
        The same problem with that M, assembled with its quadrature and PML.
    """
    permittivity = {r: m.permittivity for r, m in model.materials.items()}
    return replace(problem, m=mass_form(problem.space, permittivity, model.pml("optics"), problem.quadrature_order))


class _Follower:
    """One mode on its way to the frequency of its own ε.

    ``at`` is the frequency its ε was taken at, ``frequency`` the mode's with that ε, ``target`` Newton's next ``at``, all
    in Hz; ``vector`` its field on the free DOF, scaled to xᵀ M x = 1."""

    def __init__(
        self,
        model: Model,
        start: Model,
        problem: EigenProblem,
        near: complex,
        first: EigenResult,
        index: int,
        options: dict[str, Any],
    ) -> None:
        self.model, self.options, self.free = model, options, first.free_dofs
        self.solves, self.arpack_solves, self.count = 0, 0, 1  # count: the modes asked for
        self._take(start, problem, near, first.vectors[:, index], first.eigenvalues[index], first.residuals[index])

    def _take(
        self,
        model: Model,
        problem: EigenProblem,
        at: complex,
        vector: NDArray[np.complexfloating],
        eigenvalue: complex,
        residual: float,
    ) -> None:
        """Takes a mode of a solve with the ε of `model`, and Newton's step from it."""
        self.problem, self.at, self.residual = problem, at, float(residual)
        self.frequency = complex(problem.frequency_of(eigenvalue))
        self.apply_mass = matvec_on_free_dofs(problem.m.mat, self.free)
        self.vector = vector / np.sqrt(vector @ self.apply_mass(vector))
        self.permittivities = {
            r: (complex(model.materials[r].permittivity), complex(model.materials[r].dispersion))
            for r in model.dispersive_regions()
        }
        self.slope = dispersion_product(model, problem, self.vector, self.free)  # s of the module docstring
        change = np.log(self.frequency / at) / (1 + self.slope)
        self.change = change * min(1.0, STEP_LIMIT / abs(change)) if change else change

    @property
    def settled(self) -> bool:
        return abs(self.frequency / self.at - 1) < SETTLED

    @property
    def target(self) -> complex:
        return complex(self.at * np.exp(self.change))

    def step(self) -> None:
        """One solve with ε at `target`; where the mode is lost, again with the step halved."""
        for _ in range(4):
            if self.solves >= MAX_SOLVES:
                raise NotSettledError(f"not settled after {self.solves} solves")
            target, expected = self.target, self.frequency * np.exp(-self.slope * self.change)
            try:
                model = self.model.at(target)
            except ValueError as error:
                raise NotSettledError(f"outside the optical data: {error}") from None
            problem = with_materials_of(model, self.problem)
            shift = complex(problem.eigenvalue_of(expected)) * (1 + SHIFT_OFFSET)
            for count in range(self.count, NEIGHBOURS + 1, NEIGHBOURS - 1):  # 1 and NEIGHBOURS, or NEIGHBOURS
                self.count = count  # a mode of a multiplet needs them at each step
                result = eigen.solve(problem.a, problem.m, shift, count, symmetry=problem.symmetry, **self.options)
                self.solves += 1
                self.arpack_solves += result.info["solves"]
                if self._continues(result, model, problem, target):
                    return
            self.change = self.change / 2
        raise NotSettledError("lost between two solves")

    def _continues(self, result: EigenResult, model: Model, problem: EigenProblem, target: complex) -> bool:
        """Takes the mode of a solve that continues this one; False if there is none."""
        if not len(result):
            return False
        apply = matvec_on_free_dofs(problem.m.mat, self.free)
        norms = np.array([np.sqrt(x @ apply(x)) for x in result.vectors.T])
        before = apply(self.vector)
        overlaps = result.vectors.T @ before / norms / np.sqrt(self.vector @ before)
        best = int(np.argmax(np.abs(overlaps)))
        # exactly degenerate modes come in any mixture: take the one that continues the mode before
        alike = np.abs(result.eigenvalues / result.eigenvalues[best] - 1) < 1e-9
        if np.linalg.norm(overlaps[alike]) < OVERLAP_MIN:
            return False
        vector = (result.vectors[:, alike] / norms[alike]) @ overlaps[alike]
        self._take(model, problem, target, vector, result.eigenvalues[best], result.residuals[alike].max())
        return True

    def same_as(self, other: _Follower) -> bool:
        """Whether another settled mode is this one."""
        return (
            abs(self.frequency / other.frequency - 1) < 1e-5 and abs(self.apply_mass(self.vector) @ other.vector) > 0.9
        )
