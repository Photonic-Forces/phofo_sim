"""ε(ω) in the optical solves: what a small change of ω does to a mode through ε, and the warning for a metal whose ε was
taken far from the frequency where it is used."""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from ...linalg.operators import matvec_on_free_dofs
from ...messages import warn
from ...units import wavelength_um
from .forms import mass_form

if TYPE_CHECKING:
    from collections.abc import Iterable

    from numpy.typing import NDArray

    from ...model import Model
    from ..problem import EigenProblem

METAL_TOLERANCE = 0.1
"""A metal whose ε differs from its data at the frequency used by more than this share of |ε| gets a warning."""


def dispersion_product(
    model: Model, problem: EigenProblem, vector: NDArray[np.complexfloating], free: NDArray[np.integer]
) -> complex:
    """½ ∫ ω ∂ε/∂ω E·E of a field over the regions whose ε follows the frequency, with the quadrature and the PML of M.

    For a mode with xᵀ M x = ∫ ε E·E = 1 it is minus d ln F / d ln ω₀, F the mode's frequency with ε taken at ω₀.

    Parameters
    ----------
    model : Model
        The model, with the ω ∂ε/∂ω of its materials (``Material.dispersion``).
    problem : EigenProblem
        Its optical problem.
    vector : ndarray of complex
        The field on the free DOF.
    free : ndarray of int
        The free DOF.

    Returns
    -------
    complex
        The integral, in the units of xᵀ M x.
    """
    slopes = {r: model.materials[r].dispersion for r in model.dispersive_regions()}
    form = mass_form(problem.space, slopes, model.pml("optics"), problem.quadrature_order, list(slopes))
    return 0.5 * complex(vector @ matvec_on_free_dofs(form.mat, free)(vector))


def warn_if_metals_off(model: Model, frequencies: Iterable[complex], what: str) -> None:
    """Warn for each metal whose ε is not that of its data at the frequencies where it is used.

    A metal's ε grows about as λ²: taken 5% off in wavelength it is 10% off, and a plasmon's frequency then 1 to 4%. Only
    a material with optical data can be judged; one with an ε given by hand is not.

    Parameters
    ----------
    model : Model
        The model as it was solved.
    frequencies : iterable of complex
        The frequencies used, in Hz.
    what : str
        What is at the frequency, for the message: ``"the mode at"``.

    Warns
    -----
    SimulationWarning
        Once per metal that differs by more than `METAL_TOLERANCE`, at the frequency where it differs most.
    """
    frequencies = [float(np.real(f)) for f in frequencies if np.real(f) > 0]
    metals = {id(m): (r, m) for r, m in model.materials.items() if r in model.dispersive_regions()}
    for region, metal in metals.values():
        used = complex(metal.permittivity)
        if used.real >= 0:
            continue
        low, high = metal.optical_data.limits
        worst, at, there = 0.0, 0.0, 0j
        for frequency in frequencies:
            wavelength = float(np.clip(wavelength_um(frequency), low, high))  # beyond the data: against its end
            permittivity = complex(metal.optical_data.real_axis(wavelength)[0])
            off = abs(used - permittivity) / abs(permittivity)
            if off > worst:
                worst, at, there = off, frequency, permittivity
        if worst > METAL_TOLERANCE:
            made = getattr(metal, "wavelength", None)
            warn(
                f"{metal.name} in the region {region!r} has ε = {used:.4g}"
                + (f", at {made:g} µm" if made else "")
                + f", but {what} {at / 1e12:.4g} THz ({wavelength_um(at):.4g} µm) sees ε = {there:.4g}: {worst:.0%} off. "
                "Solve with dispersive=True, which takes ε at each frequency, or give the metal that wavelength."
            )
