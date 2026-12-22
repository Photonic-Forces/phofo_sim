r"""The potential of mechanical modes in a piezoelectric crystal, and the frequency shift it makes.

>>> modes = mechanics.solve(model, near=3e9, symmetry={"x": "symmetric"})
>>> piezo.potentials(modes)                      # every mode gets mode.potential, φ in volts
>>> modes[0].diagnostics["piezo_shift"]          # δf/f to first order

Each mode's strain polarizes the crystal; its potential φ_u solves the electrostatics of physics/piezo/electrostatics.py
with the electrodes as `Electrodes` says (grounded or floating) and the parity of the mode's class on each mirror
plane (`mode_parities`). The field pushes back on the strain: eliminating φ from the coupled equations gives the
stiffness K_uu + K_uφ K_φφ⁻¹ K_φu, whose first-order effect on a mode u is

.. math::

    \delta(\omega^2) = \frac{\int \varepsilon_0 \nabla\varphi_u \cdot \varepsilon_r \nabla\varphi_u \, dV}
                            {\int \rho \, u \cdot u \, dV},
    \qquad \frac{\delta f}{f} = \frac{\delta(\omega^2)}{2 \omega^2}

(both integrals without a complex conjugate, as the mode's normalization; their ratio is the electric energy of the
mode over its kinetic energy). Its error goes as K⁴: accurate for GaAs, GaP and AlN, not for LiNbO3, which needs
the coupled solve. A mode of the coupled solve has its potential already, and its frequency includes the shift:
`potentials` leaves it as it is.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from ...messages import Status
from ..problem import pml_set
from .electrostatics import (
    CAPACITANCE_UNITS,
    CUBIC_MICROMETRE,
    Electrodes,
    PotentialSolver,
    dielectric_constants,
    dielectric_overlap,
    mode_parities,
    piezoelectric_regions,
)

if TYPE_CHECKING:
    from collections.abc import Mapping

    from ngsolve import GridFunction
    from numpy.typing import NDArray

    from ...model import Model
    from ...results.modes import ModeSet

MICROMETRE = 1e-6
"""A displacement in µm to m."""


def potentials(
    modes: ModeSet,
    electrodes: Electrodes | None = None,
    order: int | None = None,
    backend: str = "auto",
    quiet: bool = False,
) -> ModeSet:
    """Give every mechanical mode of an uncoupled solve its potential, and the frequency shift it makes to first order.

    A mode of a coupled solve (``mechanics.solve(..., piezoelectric=...)``, ``diagnostics["piezoelectric"] ==
    "coupled"``) keeps the potential it was solved with, for the electrodes of that solve: it is not recomputed.

    Parameters
    ----------
    modes : ModeSet
        Mechanical modes of a Model with piezoelectric solids.
    electrodes : Electrodes, optional
        The electrodes and how they are connected; default none, with the outer boundary grounded.
    order : int, optional
        Element order of the potential; default the modes'.
    backend : str, default "auto"
        The direct solver.
    quiet : bool, default False
        No progress line.

    Returns
    -------
    ModeSet
        `modes` itself: each mode has ``potential`` (φ in V for its displacement in µm) and, for a mode of an
        uncoupled solve, ``diagnostics["piezo_shift"]`` (δf/f, real) and ``diagnostics["electric_energy_share"]``
        (W_e / W_kinetic).

    Raises
    ------
    ValueError
        If the modes are not mechanical, or the model has no piezoelectric solid.
    """
    if modes.physics != "mechanics":
        raise ValueError("piezo.potentials takes mechanical modes.")
    model = modes.model
    if not piezoelectric_regions(model):
        raise ValueError("The model has no piezoelectric solid (Material.piezoelectric).")
    electrodes = electrodes or Electrodes()
    order = order or modes.order
    by_class = {}
    for mode in modes:
        if mode.diagnostics.get("piezoelectric") == "coupled":
            continue
        key = tuple(sorted(mode_parities(model, mode.symmetry).items()))
        by_class.setdefault(key, []).append(mode)
    with Status(quiet, indent="piezo: ") as status:
        for key, members in by_class.items():
            status(f"potentials of {len(members)} modes, potential {dict(key) or 'without mirrors'}")
            with PotentialSolver(model, electrodes, dict(key), order=order, backend=backend) as solver:
                for mode in members:
                    mode.potential = solver.potential_of(mode.field.components)
                    share = electric_energy_share(model, mode, dielectric=solver.dielectric)
                    mode.diagnostics["electric_energy_share"] = share
                    mode.diagnostics["piezo_shift"] = share / 2
        status.done(f"piezo: potentials of {sum(len(m) for m in by_class.values())} of {len(modes)} modes")
    return modes


def electric_energy_share(
    model: Model,
    mode,
    potential: GridFunction | None = None,
    dielectric: Mapping[str, NDArray[np.floating]] | None = None,
) -> float:
    """δ(ω²)/ω² of a mode: ∫ ε₀ ∇φ · ε_r ∇φ over ω² ∫ ρ u · u (module docstring), real part.

    Parameters
    ----------
    model : Model
        The model.
    mode : Mode
        A mechanical mode.
    potential : ngsolve.GridFunction, optional
        Its potential; default ``mode.potential``.
    dielectric : dict of str to ndarray, shape (3, 3), optional
        ε_r of every region; default `dielectric_constants`.

    Returns
    -------
    float
        The ratio.
    """
    from ...solve.eigen.modes import integrate

    phi = mode.potential if potential is None else potential
    eps = dielectric if dielectric is not None else dielectric_constants(model)
    electric = dielectric_overlap(model, eps, phi, phi) * CAPACITANCE_UNITS  # J per (V of φ)², SI
    u = mode.vector()
    solids = model.moving_regions()
    density = model.mesh.MaterialCF({r: model.materials[r].density for r in solids}, default=0)
    order = 2 * mode.field.components[0].space.globalorder + 2  # the mass matrix's quadrature (mechanics.forms)
    with pml_set(model.mesh, None):
        kinetic = complex(
            integrate(density * (u * u), model.mesh, order=order, definedon=model.mesh.Materials("|".join(solids)))
        )
    kinetic *= MICROMETRE**2 * CUBIC_MICROMETRE  # u in µm squared, times µm³
    omega = 2 * np.pi * mode.frequency
    return float(np.real(electric / (omega**2 * kinetic)))
