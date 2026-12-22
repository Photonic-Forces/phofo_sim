r"""What the two plane-wave solves share: the scattered field E_s that the background field E_b of a wave drives.

A particle in a plane wave (plane_wave.py) and a plane wave on a periodic cell (periodic.py) both solve

.. math::

    \nabla \times \nabla \times E_s - k_0^2 \varepsilon E_s = k_0^2 (\varepsilon - \varepsilon_b) E_b,

with the source outside the PML only, and both measure what the total field E_b + E_s absorbs there. This module
holds their common parts: the vacuum wavenumber, the model's ε, the regions outside the PML, the assembly of the
right-hand side, the absorbed power density and the integrals over the model without its PML.

Integration orders. Each integral is of polynomials of the element order p times plane waves, which vary within an
element; it is taken at the order of its polynomial part plus a bonus for the waves:

* `SOURCE_BONUS_ORDER`, added to NGSolve's own order of ∫ source · v;
* `POWER_BONUS_ORDER`, added to 2p for ``ε |E|²`` and ``(ε − ε_b) E · E_b*`` (the absorbed and extinguished power);
* `PROJECTION_BONUS_ORDER`, added to 2p for ∫ E_s exp(−i k·r), an order's amplitude (periodic.py).
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np
from ngsolve import Conj, Integrate, LinearForm, TaskManager, dx

from ...physics.problem import pml_set
from ...units import METRES_PER_MICROMETRE, SPEED_OF_LIGHT

if TYPE_CHECKING:
    from collections.abc import Sequence

    from ngsolve import CoefficientFunction, FESpace, Region
    from numpy.typing import NDArray

    from ...model import Model

SOURCE_BONUS_ORDER = 4
"""Added to the integration order of ∫ source · v, for the wave E_b within an element."""

POWER_BONUS_ORDER = 2
"""Added to 2 × the element order for the integrals of the absorbed and the extinguished power."""

PROJECTION_BONUS_ORDER = 4
"""Added to 2 × the element order for the integral of E_s against an order's plane wave (periodic.py)."""


def wavenumber(frequency_hz: complex) -> complex:
    """The vacuum wavenumber k₀ = 2πf/c, in µm⁻¹.

    Parameters
    ----------
    frequency_hz : complex
        The frequency, in Hz.

    Returns
    -------
    float or complex
        The wavenumber in µm⁻¹: a float for a real frequency.
    """
    frequency = complex(frequency_hz)
    if frequency.imag == 0:
        return 2 * np.pi * frequency.real / (SPEED_OF_LIGHT / METRES_PER_MICROMETRE)
    return 2 * np.pi * frequency / (SPEED_OF_LIGHT / METRES_PER_MICROMETRE)


def model_permittivity(model: Model) -> CoefficientFunction:
    """The relative permittivity ε of the model's materials, as a coefficient function.

    Parameters
    ----------
    model : Model
        The meshed structure.

    Returns
    -------
    ngsolve.CoefficientFunction
        ε, region by region.
    """
    return model.mesh.MaterialCF({r: m.permittivity for r, m in model.materials.items()}, default=1)


def pml_regions(model: Model) -> list[str]:
    """The model's optical PML regions, sorted; none without a PML.

    Parameters
    ----------
    model : Model
        The meshed structure.

    Returns
    -------
    list of str
        The region names.
    """
    pml = model.pml("optics")
    return sorted(pml) if pml else []


def regions_outside_pml(model: Model) -> list[str]:
    """The optical regions of the model that are not PML: where the source and the measurements are.

    Parameters
    ----------
    model : Model
        The meshed structure.

    Returns
    -------
    list of str
        The region names.
    """
    pml = set(pml_regions(model))
    return [r for r in model.optical_regions() if r not in pml]


def outside_pml(model: Model) -> Region:
    """`regions_outside_pml` as an NGSolve region, for ``definedon``.

    Parameters
    ----------
    model : Model
        The meshed structure.

    Returns
    -------
    ngsolve.Region
        The regions outside the PML.
    """
    return model.mesh.Materials("|".join(regions_outside_pml(model)))


def source_vector(model: Model, space: FESpace, density: CoefficientFunction) -> np.ndarray:
    """The right-hand side ∫ density · v over the model outside the PML, on every DOF of the space.

    Parameters
    ----------
    model : Model
        The meshed structure.
    space : ngsolve.FESpace
        The space of the field.
    density : ngsolve.CoefficientFunction
        The source, a 3-vector: 0 where the model is background.

    Returns
    -------
    ndarray of complex
        The vector, one value per DOF of the space.
    """
    v = space.TestFunction()
    form = LinearForm(space)
    form += density * v * dx(definedon=outside_pml(model), bonus_intorder=SOURCE_BONUS_ORDER)
    with pml_set(model.mesh, None), TaskManager():
        form.Assemble()
    return form.vec.FV().NumPy().copy()


def loss_density(model: Model, field: CoefficientFunction) -> CoefficientFunction:
    """Im ε ``|E|²``: the absorbed power density over ½ ω ε₀, in V²/m².

    Parameters
    ----------
    model : Model
        The meshed structure: its ε.
    field : ngsolve.CoefficientFunction
        The total field E, in V/m.

    Returns
    -------
    ngsolve.CoefficientFunction
        The density; 0 in lossless regions.
    """
    return model_permittivity(model).imag * (field * Conj(field)).real


def integrate_outside_pml(
    cf: CoefficientFunction, model: Model, regions: Sequence[str], order: int
) -> NDArray[np.complexfloating]:
    """∫ cf over some regions, with the mesh's PML off (lengths in µm).

    Parameters
    ----------
    cf : ngsolve.CoefficientFunction
        The integrand.
    model : Model
        The meshed structure.
    regions : sequence of str
        The regions integrated over.
    order : int
        The integration order.

    Returns
    -------
    ndarray of complex
        The integral, one value per component of `cf`.
    """
    with pml_set(model.mesh, None), TaskManager():
        value = Integrate(cf, model.mesh, definedon=model.mesh.Materials("|".join(regions)), order=order)
    return np.atleast_1d(np.asarray(value, dtype=complex))
