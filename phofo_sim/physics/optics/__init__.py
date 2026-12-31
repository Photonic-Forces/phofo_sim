"""Optical eigenmodes: ``optics.solve(model, ...)`` for a Model, ``optics.forms`` for the weak forms on a mesh,
``optics.ModeVolume`` for the complex mode volume of a mode and the shift a small particle causes, and
``optics.outcoupling.loss_rates`` for where a leaky mode's light leaves through the PML or is absorbed (κ split by wall, by
waveguide and by region)."""

from __future__ import annotations

from typing import TYPE_CHECKING

from ..problem import DEFAULT_Q_MIN
from . import outcoupling
from .forms import forms
from .mode_volume import ModeVolume, PerturberShift, sphere_polarizability

if TYPE_CHECKING:
    from collections.abc import Sequence
    from typing import Any

    from ...model import Model
    from ...results import ModeSet
    from ...typehints import SymmetryClass, Window


def solve(
    model: Model,
    near: float | None = None,
    window: Window | None = None,
    n_modes: int = 8,
    symmetry: SymmetryClass | Sequence[SymmetryClass] | None = None,
    order: int | None = None,
    q_min: float = DEFAULT_Q_MIN,
    quiet: bool = False,
    strict: bool = False,
    dispersive: bool = False,
    **solver_options: Any,
) -> ModeSet:
    """The optical modes of a Model near a frequency, or all of them in a frequency window.

    Parameters
    ----------
    model : Model
        A meshed structure, e.g. ``nanobeam.cavity(design).mesh("medium")``.
    near : float, optional
        Frequency in Hz to look around, e.g. 194e12: the `n_modes` modes closest to it are found. Default, when no
        `window` is given either: the structure's nominal optical frequency.
    window : (float, float), optional
        (f_low, f_high) in Hz, e.g. ``(180e12, 210e12)``, in place of `near`: every mode in it, and only those.
    n_modes : int, default 8
        Modes per symmetry class (with a window: the first try; the search widens until it covers the window).
    symmetry : dict of str to str, or list of dict, optional
        Which modes, by their symmetry in each mirror plane of the model: ``"pec"`` (tangential E = 0 on the
        plane) or ``"pmc"`` (tangential H = 0), e.g. ``{"y": "pec", "z": "pmc"}``. One class, a list of classes,
        or None for every class of the mirror planes: together those hold every mode of the full structure. Each
        class is a solve of its own.
    order : int, optional
        Element order. Default: the mesh settings'.
    q_min : float, default 50
        Drop modes of lower Q (they are listed in ``ModeSet.dropped``); 0 keeps all. The default,
        ``DEFAULT_Q_MIN`` of physics/problem.py, drops the PML and air-box modes (Q of order 10), which crowd
        every frequency.
    quiet : bool, default False
        No progress line.
    strict : bool, default False
        Raise instead of warning when the mesh misses its points-per-wavelength target.
    dispersive : bool, default False
        Take the ε of each material with optical data (`Gold`, `Aluminium`, `Drude`, the dielectrics with a dispersion;
        ``Material.optical_data``) at each mode's own frequency, complex for a mode with loss, instead of at the
        wavelength the material was made with. The modes nearest `near` are found with ε at `near`; then each is solved
        again, 2 to 5 times, until its frequency and its ε agree (solve/eigen/dispersive.py). Each mode
        keeps its ε and ω ∂ε/∂ω (``Mode.permittivities``), which g0, the mode volume and the heating then use. For a
        metal, or a mode far from the wavelength of a material. Needs `near`, not `window`.
    **solver_options
        For the eigensolver (linalg/eigen.py): ``backend``, the direct solver (``"auto"`` or one of
        ``linalg.direct.BACKENDS``), and ``tolerance``, ARPACK's (1e-8).

    Returns
    -------
    ModeSet
        The modes of every symmetry class solved, sorted by frequency.

    Raises
    ------
    ValueError
        If neither `near` nor `window` is given and the structure has no nominal optical frequency; if both are
        given; with `strict`, if the mesh misses its points-per-wavelength target; or, with `dispersive`, if a window is
        given, if no material has optical data, or if `near` is outside the data of one.

    Warns
    -----
    SimulationWarning
        Without `dispersive`, if the ε of a metal was taken at a wavelength far from a mode's
        (physics/optics/dispersion.py). With it, for each mode that did not settle; it is in ``ModeSet.dropped``.

    Examples
    --------
    >>> modes = optics.solve(model, near=194e12, n_modes=8, symmetry={"x": "pec", "y": "pec", "z": "pmc"})

    The plasmons of a gold particle, each with gold's ε at its own frequency; their Q is of order 10, so keep all:

    >>> plasmons = optics.solve(model, near=560e12, n_modes=4, q_min=0, dispersive=True)
    """
    from ...solve.eigen.modes import solve as solve_modes  # here: modes.py imports this package for its forms

    return solve_modes(
        model,
        "optics",
        near=near,
        window=window,
        n_modes=n_modes,
        symmetry=symmetry,
        order=order,
        q_min=q_min,
        quiet=quiet,
        strict=strict,
        dispersive=dispersive,
        **solver_options,
    )
