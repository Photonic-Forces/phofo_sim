"""``modal.project``: the coefficients of a driven response on eigenmodes (the identity is in this folder's
__init__.py)."""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np
from ngsolve import CF, BilinearForm, TaskManager, dx

from ...linalg.operators import matvec_on_free_dofs
from ...messages import ShowsTable, mesh_status_line
from ...model import symmetry_label
from ...physics.mechanics.forms import reference_density
from ...physics.problem import pml_set
from ...units import FREQUENCY_UNITS, frequency_unit

if TYPE_CHECKING:
    from collections.abc import Sequence

    from numpy.typing import NDArray

    from ...results.modes import Mode, ModeSet
    from ..driven.solve import Response


def _class_of(response: Response, mode: Mode) -> bool:
    structure = response.model.structure
    return structure.parse_symmetry(mode.symmetry, response.physics) == structure.parse_symmetry(
        response.symmetry, response.physics
    )


def require_one_permittivity(response: Response, what: str) -> None:
    """Raise for a response whose ε followed the frequency (``driven.solve(..., dispersive=True)``).

    Parameters
    ----------
    response : Response
        The driven response.
    what : str
        What needs one ε for all frequencies, for the message.

    Raises
    ------
    ValueError
        If the response is dispersive.
    """
    if response.dispersive:
        raise ValueError(
            f"{what} needs a response with one ε for all frequencies: with dispersive=True the matrix M changes with the "
            "frequency, and the response is no sum over the modes of one eigenproblem. For the resonances use "
            "optics.solve(..., dispersive=True); or solve the sweep without dispersive over a range where ε hardly changes."
        )


def _vector(response: Response, mode: Mode) -> np.ndarray:
    """The mode's coefficients on the response's free DOF, after checking that it is a mode of the same problem."""
    if mode.physics != response.physics:
        raise ValueError(f"A {mode.physics} mode cannot be projected on a {response.physics} response.")
    if not _class_of(response, mode):
        raise ValueError(
            f"Mode {mode.number} is in the class {mode.symmetry_label}, the response in "
            f"{symmetry_label(response.symmetry)}: a mode of another class has no part in it."
        )
    if mode.permittivities:
        raise ValueError(
            f"Mode {mode.number} was solved with dispersive=True, at an ε of its own: it is no mode of the response's "
            "matrices. Solve the modes without it, at the ε of the response."
        )
    values = mode.field.vec.FV().NumPy()
    if len(values) != response.problem.space.ndof:
        raise ValueError(
            f"Mode {mode.number} has {len(values)} degrees of freedom, the response {response.problem.space.ndof}: "
            f"solve both on the same model with the same element order."
        )
    return values[response.free_dofs]


class Projection(ShowsTable):
    """The coefficients of a response on eigenmodes (``modal.project``).

    Parameters
    ----------
    response : Response
        The driven response.
    modes : ModeSet or sequence of Mode
        The eigenmodes.
    coefficients : ndarray of complex, shape (modes, frequencies)
        The coefficients a_n = x_nᵀ M x of the response to the source's density.
    expected : ndarray of complex, shape (modes, frequencies)
        What the identity of modal/__init__.py says a_n must be: x_nᵀ b / (λ_n - λ).
    remainder : ndarray of float
        Share of the response's energy (``ε|E|²`` or ``ρ|u|²``, outside the PML) not in the modes given, at each
        frequency.
    """

    def __init__(
        self,
        response: Response,
        modes: ModeSet | Sequence[Mode],
        coefficients: NDArray[np.complexfloating],
        expected: NDArray[np.complexfloating],
        remainder: NDArray[np.floating],
    ) -> None:
        self.response, self.modes = response, modes
        self.coefficients, self.expected, self.remainder = coefficients, expected, remainder

    @property
    def identity_error(self) -> float:
        """The largest ``|a_n - x_nᵀ b / (λ_n - λ)| / |a_n|`` over the modes and frequencies: the solver's accuracy."""
        return float(np.max(np.abs(self.coefficients - self.expected) / np.abs(self.coefficients)))

    def table(self) -> str:
        """The projection as text: the mesh status, then the coefficients at each frequency.

        Returns
        -------
        str
            The table, one line per frequency: ``|a_n|`` of each mode, and the share of the energy not in them.
        """
        response = self.response
        unit = frequency_unit(response.frequencies.real, response.physics)
        scale = FREQUENCY_UNITS[unit]
        lines = [
            mesh_status_line(response.model.report),
            f"projection on {len(self.modes)} modes; identity a_n = x_nᵀb / (λ_n - λ) to {self.identity_error:.1e}",
            f"  {'f (' + unit + ')':>14} "
            + " ".join(f"{'|a_' + str(m.number) + '|':>11}" for m in self.modes)
            + f" {'not in them':>12}",
        ]
        for i, f in enumerate(response.frequencies):
            values = " ".join(f"{abs(a):>11.4e}" for a in self.coefficients[:, i])
            lines.append(f"  {f.real / scale:>14.8g} {values} {self.remainder[i]:>12.2%}")
        return "\n".join(lines)


def energy_norms(response: Response, vectors: np.ndarray) -> NDArray[np.floating]:
    """The energy of each column of `vectors`, outside the PML.

    ``∫ ε|E|²`` (optics) or ``∫ (ρ/ρ_ref)|u|²`` (mechanics).

    Parameters
    ----------
    response : Response
        The driven response whose model and space the vectors are of.
    vectors : ndarray of complex
        Fields on the free DOF, one in each column.

    Returns
    -------
    ndarray of float
        The integral, for each column.
    """
    model, problem = response.model, response.problem
    space = problem.space
    u, v = space.TnT()
    if response.physics == "optics":
        regions = model.regions("solid", "air")
        weight = model.mesh.MaterialCF({r: float(np.real(model.materials[r].permittivity)) for r in regions}, default=0)
        integrand = weight * u * v
    else:
        regions = model.moving_regions()
        ref = reference_density(model.materials)
        weight = model.mesh.MaterialCF({r: model.materials[r].density / ref for r in regions}, default=0)
        integrand = weight * CF(tuple(u)) * CF(tuple(v))
    with pml_set(model.mesh, None):
        form = BilinearForm(space)
        form += integrand * dx(definedon=model.mesh.Materials("|".join(regions)))
        with TaskManager():
            form.Assemble()
        apply = matvec_on_free_dofs(form.mat, response.free_dofs)
        vectors = np.atleast_2d(vectors.T).T
        return np.array([float(np.real(vectors[:, i].conj() @ apply(vectors[:, i]))) for i in range(vectors.shape[1])])


def project(response: Response, modes: ModeSet | Sequence[Mode]) -> Projection:
    """The coefficients of a driven response on eigenmodes (see this folder's __init__.py).

    Parameters
    ----------
    response : Response
        The driven response.
    modes : ModeSet or sequence of Mode
        Eigenmodes of the same model, physics, class and element order.

    Returns
    -------
    Projection
        The coefficient of each mode at each frequency, with what the identity says it must be and the share of the
        response that is not in the modes.

    Raises
    ------
    ValueError
        If a mode is of another physics, of another symmetry class, or has another number of degrees of freedom
        than the response; or if the response or a mode was solved with ``dispersive=True``.
    """
    require_one_permittivity(response, "modal.project")
    vectors = np.column_stack([_vector(response, mode) for mode in modes])
    mass = matvec_on_free_dofs(response.problem.m.mat, response.free_dofs)
    massed = np.column_stack([mass(vectors[:, n]) for n in range(vectors.shape[1])])  # M x_n
    coefficients = massed.T @ response.solutions  # x_nᵀ M x: no conjugate, the bilinear normalization
    eigenvalues = np.array([complex(response.problem.eigenvalue_of(mode.frequency)) for mode in modes])
    drive = vectors.T @ response.rhs  # x_nᵀ b: one per mode, or per mode and frequency for a port source
    drive = drive[:, None] if drive.ndim == 1 else drive
    expected = drive / (eigenvalues[:, None] - response.eigenvalues[None, :])
    left = response.solutions - vectors @ coefficients
    remainder = energy_norms(response, left) / energy_norms(response, response.solutions)
    return Projection(response, modes, coefficients, expected, remainder)
