"""``modal.aaa``: the poles and residues of a driven response, fitted by set-valued AAA (aaa.py), without an
eigensolve (the identity is in this folder's __init__.py)."""

from __future__ import annotations

from typing import TYPE_CHECKING, NamedTuple

import numpy as np

from ...linalg.operators import matvec_on_free_dofs
from ...messages import ShowsTable, mesh_status_line
from ...units import FREQUENCY_UNITS, frequency_unit, quality_factor
from .aaa import set_valued_aaa
from .project import _vector, energy_norms, require_one_permittivity

if TYPE_CHECKING:
    from collections.abc import Sequence

    from numpy.typing import ArrayLike, NDArray

    from ...results.modes import Mode, ModeSet
    from ..driven.solve import Response
    from .aaa import RationalFit


class Match(NamedTuple):
    """An eigenmode beside the pole nearest to it (`Resonances.compare`).

    Parameters
    ----------
    mode : Mode
        The eigenmode.
    pole : int
        The index of the nearest pole.
    eigenvalue_error : float
        The distance of the two eigenvalues, ``|λ_pole - λ_n| / |λ_n|``.
    shape_error : float
        The pole's mode shape x̃ against the mode: ``1 - |x̃ᵀ M x_n|``.
    """

    mode: Mode  # the eigenmode
    pole: int  # the index of the nearest pole
    eigenvalue_error: float  # |λ_pole - λ_n| / |λ_n|
    shape_error: float  # 1 - |x̃ᵀ M x_n|, the pole's mode shape x̃ against the mode


class Resonances(ShowsTable):
    """The poles and residues of a driven response (``modal.aaa``).

    Parameters
    ----------
    response : Response
        The driven response.
    fit : RationalFit
        The fit (support points, weights, error).
    eigenvalues : ndarray of complex
        The poles in λ, in any order.
    residues : ndarray of complex, shape (free DOF, poles)
        The residue of the response at each pole, on the free DOF (columns): -x_n (x_nᵀ b) for a pole that is an
        eigenvalue.
    norms : ndarray of float
        The size ``|residue|`` of each residue in the energy norm.

    Attributes
    ----------
    frequencies : ndarray of complex
        Complex frequency of each pole (Hz), sorted by real part; `quality_factors` has their Q.
    eigenvalues : ndarray of complex
        The poles in λ, in the order of the frequencies.
    residues : ndarray of complex, shape (free DOF, poles)
        The residues, in the order of the frequencies.
    strength : ndarray of float
        The size ``|residue|`` in the energy norm, relative to the largest of the poles inside the samples: near 0
        for a spurious pole.
    inside : ndarray of bool
        Whether the pole's real frequency lies within the sampled frequencies.
    """

    def __init__(
        self,
        response: Response,
        fit: RationalFit,
        eigenvalues: NDArray[np.complexfloating],
        residues: NDArray[np.complexfloating],
        norms: NDArray[np.floating],
    ) -> None:
        """eigenvalues, residues: the poles and their residues, in any order; norms: ``|residue|`` in the energy
        norm."""
        self.response, self.fit = response, fit
        order = np.argsort(np.asarray(response.problem.frequency_of(eigenvalues)).real)
        self.eigenvalues, self.residues, norms = eigenvalues[order], residues[:, order], norms[order]
        self.frequencies = np.asarray(response.problem.frequency_of(self.eigenvalues), dtype=complex)
        low, high = response.frequencies.real.min(), response.frequencies.real.max()
        self.inside = (self.frequencies.real >= low) & (self.frequencies.real <= high)
        # relative to the strongest pole among the samples: a pole far away stands for the rest of the spectrum, and
        # its residue can be the largest of all
        reference = norms[self.inside].max() if self.inside.any() else norms.max()
        self.strength = norms / reference if reference else norms

    def __len__(self) -> int:
        return len(self.eigenvalues)

    @property
    def quality_factors(self) -> NDArray[np.floating]:
        """The quality factor Q of each pole."""
        return np.asarray(quality_factor(self.frequencies))

    def resonant(self, strength_min: float = 1e-3) -> NDArray[np.integer]:
        """The resonances the samples resolve: the poles inside the sampled frequencies whose residue is not small.

        Parameters
        ----------
        strength_min : float, default 1e-3
            The least residue, as a share of the largest (the ``strength`` of a pole).

        Returns
        -------
        ndarray of int
            The indices of those poles.
        """
        return np.flatnonzero(self.inside & (self.strength >= strength_min))

    def mode_shape(self, i: int) -> NDArray[np.complexfloating]:
        """The mode shape of one pole: its residue scaled to xᵀ M x = 1.

        That is the eigenmode's own normalization, up to its sign.

        Parameters
        ----------
        i : int
            The index of the pole.

        Returns
        -------
        ndarray of complex
            The shape, as a vector on the free DOF.
        """
        residue = self.residues[:, i]
        mass = matvec_on_free_dofs(self.response.problem.m.mat, self.response.free_dofs)
        return residue / np.sqrt(residue @ mass(residue))

    def compare(self, modes: ModeSet | Sequence[Mode]) -> list[Match]:
        """The pole nearest to each eigenmode, and how far the two are apart.

        Parameters
        ----------
        modes : ModeSet or sequence of Mode
            Eigenmodes of the same model, physics, class and element order as the response.

        Returns
        -------
        list of Match
            One (mode, pole, eigenvalue_error, shape_error) for each mode.

        Raises
        ------
        ValueError
            If a mode is of another physics, of another symmetry class, or has another number of degrees of freedom
            than the response.
        """
        mass = matvec_on_free_dofs(self.response.problem.m.mat, self.response.free_dofs)
        rows = []
        for mode in modes:
            eigenvalue = complex(self.response.problem.eigenvalue_of(mode.frequency))
            i = int(np.argmin(np.abs(self.eigenvalues - eigenvalue)))
            vector = _vector(self.response, mode)
            overlap = abs(self.mode_shape(i) @ mass(vector))
            rows.append(Match(mode, i, abs(self.eigenvalues[i] - eigenvalue) / abs(eigenvalue), 1 - overlap))
        return rows

    def table(self) -> str:
        """The resonances as text: the mesh status, the fit, then each pole.

        Returns
        -------
        str
            The table, one line per pole: its frequency, Q and strength, and a note if it lies outside the samples.
        """
        response = self.response
        unit = frequency_unit(self.frequencies.real, response.physics)
        scale = FREQUENCY_UNITS[unit]
        lines = [
            mesh_status_line(response.model.report),
            f"AAA of the {response.physics} response at {len(response)} frequencies: {len(self.fit.support)} support "
            f"points, error {self.fit.error:.1e}; {len(self)} poles",
            f"  {'#':>3} {'f (' + unit + ')':>14} {'Q':>11} {'strength':>9}  ",
        ]
        for i in range(len(self)):
            note = "" if self.inside[i] else "outside the samples"
            lines.append(
                f"  {i:>3} {self.frequencies[i].real / scale:>14.8g} {self.quality_factors[i]:>11.5g} "
                f"{self.strength[i]:>9.1e}  {note}"
            )
        return "\n".join(lines)


def aaa(
    response: Response,
    observables: ArrayLike | None = None,
    projections: int = 16,
    tolerance: float = 1e-12,
    max_terms: int | None = None,
    seed: int = 0,
) -> Resonances:
    """The poles and residues of a driven response, fitted with set-valued AAA in λ.

    The identity it rests on is in this folder's __init__.py.

    Parameters
    ----------
    response : Response
        The driven response.
    observables : array_like of complex, shape (k, n_free), optional
        Rows c: c · x is fitted along with the random projections (field values at points, overlaps).
    projections : int, default 16
        How many random projections of the whole field enter the fit.
    tolerance : float, default 1e-12
        AAA's, relative to each fitted function's largest sample.
    max_terms : int, optional
        The most support points. Default: half the frequencies.
    seed : int, default 0
        The seed of the random projections.

    Returns
    -------
    Resonances
        The poles, sorted by frequency, with the residue of the whole field at each.

    Raises
    ------
    ValueError
        If the response was solved with ``dispersive=True``: it is then no rational function of λ with these residues.
    """
    require_one_permittivity(response, "modal.aaa")
    rows = np.random.default_rng(seed).standard_normal((projections, len(response.free_dofs))) * (1 + 1j)
    if observables is not None:
        rows = np.vstack([np.atleast_2d(observables), rows])
    fit = set_valued_aaa(response.eigenvalues, rows @ response.solutions, tolerance, max_terms)
    eigenvalues = fit.poles()
    residues = fit.residues(eigenvalues, response.solutions)  # (free DOF, poles): the whole field's
    norms = np.sqrt(np.maximum(energy_norms(response, residues), 0))
    return Resonances(response, fit, eigenvalues, residues, norms)
