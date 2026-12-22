"""Mechanical eigenmodes: ``mechanics.solve(model, ...)`` for a Model, ``mechanics.forms`` for the weak forms on a mesh.

.. For readers of the code; the site lists these itself.

    forms.py
        The weak forms of anisotropic elasticity, and the mirror and clamped conditions.
    constraints.py
        Mirror conditions on planes not normal to x, y or z, as an exact constraint on the unknowns.
    prestress.py
        The geometric stiffness of a static stress (a released film), and the dissipation dilution of a mode.
    cooldown.py
        ``mechanics.Cooldown``: the stress of layers that contract by different amounts as a device is cooled, for
        ``mechanics.release(model, cooldown=...)``.
    release.py
        ``mechanics.release(model)``: the film stress of the materials, relaxed on the released structure; its result is
        the prestress of ``mechanics.solve``.
    shape.py
        ``Release.shape()``: the mesh moved to the released shape (the air following), for mechanical and optical
        solves about a structure that its release moves by its thickness or a gap's width.
    film/
        ``mechanics.film``: thin films (trampolines, membranes) as plates, with a release and a solve of their own.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

from ..problem import DEFAULT_Q_MIN
from . import film
from .cooldown import Cooldown
from .forms import forms
from .prestress import dilution
from .release import Release, release

if TYPE_CHECKING:
    from collections.abc import Sequence
    from typing import Any

    from ...model import Model
    from ...results import ModeSet
    from ...typehints import SymmetryClass, Window
    from ..piezo.electrostatics import Electrodes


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
    prestress: Release | Sequence[float] | None = None,
    piezoelectric: bool | Electrodes = False,
    **solver_options: Any,
) -> ModeSet:
    """The mechanical modes of a Model near a frequency, or all of them in a frequency window.

    The arguments are those of ``optics.solve``, but for `symmetry` and `prestress`; `near` defaults to the
    structure's nominal mechanical frequency.

    Parameters
    ----------
    model : Model
        A meshed structure, e.g. ``nanobeam.cavity(design).mesh("medium")``.
    near : float, optional
        Frequency in Hz to look around: the `n_modes` modes closest to it are found. Default, when no `window` is
        given either: the structure's nominal mechanical frequency.
    window : (float, float), optional
        (f_low, f_high) in Hz, in place of `near`: every mode in it, and only those.
    n_modes : int, default 8
        Modes per symmetry class (with a window: the first try; the search widens until it covers the window).
    symmetry : dict of str to str, or list of dict, optional
        Which modes, by their symmetry in each mirror plane of the model: ``"symmetric"`` (normal displacement = 0
        on the plane) or ``"antisymmetric"`` (tangential displacement = 0), e.g.
        ``{"y": "symmetric", "z": "antisymmetric"}``. One class, a list of classes, or None for every class.
    order : int, optional
        Element order. Default: the mesh settings'.
    q_min : float, default 50
        Drop modes of lower Q (they are listed in ``ModeSet.dropped``); 0 keeps all. The default
        (``DEFAULT_Q_MIN``) drops the PML and air-box modes (Q of order 10), which crowd every frequency.
    quiet : bool, default False
        No progress line.
    strict : bool, default False
        Raise instead of warning when the mesh misses its points-per-wavelength target.
    prestress : Release or sequence of 6 float, optional
        The static stress the structure carries: ``mechanics.release(model)``, the film stress of its materials
        relaxed on the released structure; or a uniform stress as six Voigt values in Pa (xx, yy, zz, yz, xz, xy),
        e.g. ``(830e6, 0, 0, 0, 0, 0)`` for a string along x whose stress is known. It adds the geometric
        stiffness (prestress.py), and each mode gets its dissipation dilution factor D_Q
        (``mode.diagnostics["dilution"]``, a column of the table): Q = D_Q · Q_int.
    piezoelectric : bool or piezo.Electrodes, default False
        Solve the displacement and the electric potential together, for piezoelectric solids
        (physics/piezo/coupled.py): True for no electrodes and a grounded outer boundary, or the electrodes and how
        they are connected (grounded: the series resonance; floating: the parallel one). Each mode gets
        ``mode.potential``, φ in volts. Mirror planes give the potential its parity from the mode's class and the
        crystal (`piezo.mode_parities`).
    **solver_options
        For the eigensolver (linalg/eigen.py), as for ``optics.solve``: ``backend``, the direct solver
        (``"auto"`` or one of ``linalg.direct.BACKENDS``), and ``tolerance``, ARPACK's (1e-8).

    Returns
    -------
    ModeSet
        The modes of every class solved, sorted by frequency.

    Examples
    --------
    >>> modes = mechanics.solve(
    ...     model, window=(4.5e9, 5.7e9), symmetry={"x": "symmetric", "y": "symmetric", "z": "symmetric"}
    ... )
    """
    from ...solve.eigen.modes import solve as solve_modes  # here: modes.py imports this package for its forms

    return solve_modes(
        model,
        "mechanics",
        near=near,
        window=window,
        n_modes=n_modes,
        symmetry=symmetry,
        order=order,
        q_min=q_min,
        quiet=quiet,
        strict=strict,
        prestress=prestress,
        piezoelectric=piezoelectric,
        **solver_options,
    )
