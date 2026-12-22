r"""k² from eigenfrequencies: the modes with the electrodes shorted and open, paired by their displacement.

>>> found = piezo.shorted_and_open(model, pads, window=(4.9e9, 5.2e9), n_modes=8)     # mechanics.solve twice
>>> best = found.strongest(); best.k2, best.shorted, best.opened                      # (f_p² - f_s²) / f_p²
>>> cell = piezo.shorted_and_open(model, fingers, {"a": "floating"}, k=(0, 0, 0), window=(1.2e9, 2.2e9),
...                               convention="idt")                                   # a periodic cell at Γ

Opening an electrode (floating: no net charge) raises the frequency of every mode that puts charge on it, from the
series resonance f_s (shorted, every electrode grounded) to the parallel resonance f_p. Each shorted mode is paired
with the open mode whose displacement it overlaps most, ``|∫ ρ u_s* · u_p dV|`` over the moving solids, normalized
(the pairs together of the largest total overlap: Hungarian assignment), and k² follows from the pair's frequencies
in one of `CONVENTIONS`:

* ``"effective"``: (f_p² − f_s²) / f_p², the effective coupling of a resonator (IEEE Std 176-1987), C_m / (C0 + C_m)
  of an isolated mode;
* ``"idt"``: (π²/8)(f_p² / f_s² − 1), the k² of a surface or plate wave under an IDT from its cell's standing waves
  (Dahmani et al. 2020, Eq. B3; Sarabalis et al. 2020, Eq. 1);
* ``"ratio"``: f_p² / f_s² − 1, C_m / C0 of an isolated mode.

Per pair this holds where k² f / 2 is well below the spacing of the modes; where the open modes are mixtures of the
shorted ones (two modes within the shift of each other), the pairs mix too. The sum of Ω² over a set of modes is
moved by opening an electrode as one rank-one term, however they mix: `coupling_coefficient` of
f_s and √(f_s² + Σ_i (f_p,i² − f_s,i²)) over the set gives the k² of the coupled mode then (Sarabalis 2020's way).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING, Any

import numpy as np
from ngsolve import Conj

if TYPE_CHECKING:
    from collections.abc import Mapping, Sequence

    from ngsolve import GridFunction
    from numpy.typing import ArrayLike

    from ...model import Model
    from .electrostatics import Electrodes

CONVENTIONS = ("effective", "idt", "ratio")
"""The conventions of `coupling_coefficient` (module docstring)."""


def coupling_coefficient(shorted: float, opened: float, convention: str = "effective") -> float:
    """k² of one mode from its frequency shorted (f_s) and open (f_p), in a named convention (module docstring).

    Parameters
    ----------
    shorted, opened : float
        f_s and f_p in Hz (real parts).
    convention : {"effective", "idt", "ratio"}, default "effective"
        (f_p² − f_s²) / f_p², (π²/8)(f_p² / f_s² − 1) or f_p² / f_s² − 1.

    Returns
    -------
    float
        k².

    Raises
    ------
    ValueError
        For another convention.
    """
    ratio = (opened / shorted) ** 2
    if convention == "effective":
        return float(1 - 1 / ratio)
    if convention == "idt":
        return float(np.pi**2 / 8 * (ratio - 1))
    if convention == "ratio":
        return float(ratio - 1)
    raise ValueError(f"convention must be one of {CONVENTIONS}, not {convention!r}.")


@dataclass
class ModePair:
    """A shorted mode and the open mode it overlaps most.

    Parameters
    ----------
    shorted_index, opened_index : int
        Their places in `ShortedAndOpen.shorted` and `.opened` (rising in frequency).
    shorted, opened : complex
        Their frequencies, Hz.
    overlap : float
        ``|∫ ρ u_s* · u_p| / √(∫ ρ |u_s|² ∫ ρ |u_p|²)``, 1 for the same displacement.
    k2 : float
        `coupling_coefficient` of the two in the convention asked for.
    """

    shorted_index: int
    opened_index: int
    shorted: complex
    opened: complex
    overlap: float
    k2: float


@dataclass
class ShortedAndOpen:
    """The modes of a model shorted and open, and their pairs (`shorted_and_open`).

    Parameters
    ----------
    shorted, opened : list of (complex, ngsolve.GridFunction)
        (frequency in Hz, displacement) of each mode, rising in frequency.
    pairs : list of ModePair
        Each shorted mode that has a partner, in rising order of the shorted frequency.
    convention : str
        Of the pairs' k².
    shorted_modes, opened_modes : object
        What the solver returned: a ModeSet (``mechanics.solve``) or a list of (f, u, φ) (``bloch.modes_at``).
    """

    shorted: list[tuple[complex, GridFunction]]
    opened: list[tuple[complex, GridFunction]]
    pairs: list[ModePair]
    convention: str
    shorted_modes: Any = None
    opened_modes: Any = None

    def strongest(self, window: tuple[float, float] | None = None) -> ModePair:
        """The pair of the largest k², of those whose shorted frequency is inside `window` (Hz) if given.

        Raises
        ------
        ValueError
            If no pair is in the window.
        """
        inside = [p for p in self.pairs if window is None or window[0] < p.shorted.real < window[1]]
        if not inside:
            raise ValueError(
                f"No shorted mode in {window}: {[round(p.shorted.real / 1e9, 5) for p in self.pairs]} GHz."
            )
        return max(inside, key=lambda p: p.k2)


def shorted_and_open(
    model: Model,
    electrodes: Electrodes,
    open_connection: str | Mapping[str, str] = "floating",
    k: ArrayLike | None = None,
    convention: str = "effective",
    **options: Any,
) -> ShortedAndOpen:
    """Solve the coupled modes with every electrode grounded and with some open, pair them, and give each pair's k².

    Parameters
    ----------
    model : Model
        A model with a piezoelectric moving solid.
    electrodes : Electrodes
        The electrodes (their connection is replaced: all grounded, then `open_connection`).
    open_connection : str or dict of str to str, default "floating"
        The open case, as ``Electrodes.with_connection`` takes it: ``"floating"`` for every electrode, or
        ``{"a": "floating"}`` (the others grounded).
    k : array_like of float, shape (3,), optional
        For a periodic cell: the wavevector (µm⁻¹) of ``bloch.modes_at``; default none (``mechanics.solve``).
    convention : {"effective", "idt", "ratio"}, default "effective"
        Of k² (`coupling_coefficient`).
    **options
        To the solver, the same for both cases: ``near``, ``window``, ``n_modes``, ``symmetry``, ``order``,
        ``backend`` (and ``quiet`` for ``mechanics.solve``).

    Returns
    -------
    ShortedAndOpen
        The modes and their pairs.
    """
    if convention not in CONVENTIONS:
        raise ValueError(f"convention must be one of {CONVENTIONS}, not {convention!r}.")
    found = [_solve(model, electrodes.with_connection(c), k, options) for c in ("grounded", open_connection)]
    (shorted, shorted_modes), (opened, opened_modes) = found
    pairs = []
    for i, j, overlap in pair_modes(model, [u for _, u in shorted], [u for _, u in opened]):
        f_s, f_p = shorted[i][0], opened[j][0]
        pairs.append(ModePair(i, j, f_s, f_p, overlap, coupling_coefficient(f_s.real, f_p.real, convention)))
    return ShortedAndOpen(shorted, opened, pairs, convention, shorted_modes, opened_modes)


def _solve(model: Model, electrodes: Electrodes, k: ArrayLike | None, options: Mapping[str, Any]):
    """(frequency, displacement) of each coupled mode, rising, and what the solver returned."""
    if k is None:
        from ..mechanics import solve

        modes = solve(model, piezoelectric=electrodes, **{"quiet": True, **options})
        return [(m.frequency, m.field) for m in modes], modes
    from ...solve.eigen.bloch import modes_at

    modes = modes_at(model, k, "mechanics", electrodes=electrodes, **options)
    return [(f, u) for f, u, _ in modes], modes


def pair_modes(
    model: Model, shorted: Sequence[GridFunction], opened: Sequence[GridFunction]
) -> list[tuple[int, int, float]]:
    """Each shorted displacement paired with an open one, the pairs of the largest total overlap (module docstring).

    Parameters
    ----------
    model : Model
        The model.
    shorted, opened : sequence of ngsolve.GridFunction
        Displacements (u_x, u_y, u_z) on the model's moving solids.

    Returns
    -------
    list of (int, int, float)
        (shorted index, opened index, normalized overlap), in rising order of the shorted index; min(len) pairs.
    """
    from scipy.optimize import linear_sum_assignment

    from ...solve.eigen.modes import integrate

    if not len(shorted) or not len(opened):
        return []
    solids = model.moving_regions()
    density = model.mesh.MaterialCF({r: model.materials[r].density for r in solids}, default=0)
    where = model.mesh.Materials("|".join(solids))

    def inner(a: GridFunction, b: GridFunction) -> complex:
        integrand = density * sum(Conj(p) * q for p, q in zip(a.components, b.components))
        return complex(integrate(integrand, model.mesh, definedon=where))

    norms_s = [np.sqrt(abs(inner(u, u))) for u in shorted]
    norms_p = [np.sqrt(abs(inner(v, v))) for v in opened]
    overlap = np.array(
        [[abs(inner(u, v)) / (ns * npp) for v, npp in zip(opened, norms_p)] for u, ns in zip(shorted, norms_s)]
    )
    rows, columns = linear_sum_assignment(-overlap)
    return [(int(i), int(j), float(overlap[i, j])) for i, j in sorted(zip(rows, columns))]
