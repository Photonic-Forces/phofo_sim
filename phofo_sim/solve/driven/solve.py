"""``driven.solve``: the response of a Model to a Source at a list of frequencies, in one symmetry class."""

from __future__ import annotations

import time
from typing import TYPE_CHECKING

import numpy as np
from ngsolve import CF, LinearForm, TaskManager, dx

from ...linalg import linear
from ...linalg.operators import free_dof_indices
from ...messages import Status
from ...model import symmetry_label
from ...physics.mechanics.forms import reference_density
from ...physics.mechanics.release import prestress_stress
from ...physics.optics.dispersion import warn_if_metals_off
from ...units import FREQUENCY_UNITS, frequency_unit
from ..eigen.dispersive import require_optical_data
from ..eigen.modes import grid_function, model_forms, symmetry_classes
from . import periodic
from .periodic import Incidence
from .plane_wave import PlaneWave, cross_sections
from .ports import PortModes, PortSource
from .sweep import SweepResponse, done_line, step

if TYPE_CHECKING:
    from collections.abc import Sequence
    from typing import Any

    from ngsolve import GridFunction
    from numpy.typing import ArrayLike, NDArray

    from ...model import Model
    from ...physics.mechanics.release import Release
    from ...physics.problem import EigenProblem
    from ...typehints import Physics, SymmetryClass
    from .sources import Source

DENSITY_BONUS_ORDER = 6
"""Added to the integration order of ∫ density · v of a source (`right_hand_side`): a Gaussian current or force
density (driven.sources) varies within an element."""


def solve(
    model: Model,
    source: Source | PortSource | PlaneWave | Incidence,
    frequencies: ArrayLike,
    symmetry: SymmetryClass | None = None,
    order: int | None = None,
    prestress: Release | Sequence[float] | None = None,
    quiet: bool = False,
    backend: str = "auto",
    dispersive: bool = False,
) -> Response:
    """The response of a Model to a source at each of a list of frequencies.

    Parameters
    ----------
    model : Model
        A meshed structure.
    source : Source, PortSource, PlaneWave or Incidence
        What drives the model (``driven.current_element``, ``driven.point_force``, ``driven.plane_wave``, ...):
        its physics is the physics solved. For a plane wave the field solved is the scattered one
        (solve/driven/plane_wave.py). An `Incidence` (``driven.incidence``) is a plane wave on a periodic cell,
        solved by ``driven.periodic.solve`` (solve/driven/periodic.py), which returns a `PeriodicResponse`.
    frequencies : array_like of complex
        The frequencies in Hz, real or complex; each is a factorization of A - λM of its own.
    symmetry : dict of str to str, optional
        The one symmetry class of the mirror planes that the source belongs to (a dict, as for ``optics.solve``);
        None for a model without mirror planes, or for a plane wave, whose class is its own
        (``PlaneWave.symmetry_class``).
    order : int, optional
        Element order. Default: the mesh settings'.
    prestress : Release or sequence of 6 float, optional
        Mechanics: the static stress (``mechanics.release``, or six Voigt values in Pa), as for
        ``mechanics.solve``.
    quiet : bool, default False
        No progress line.
    backend : str, default "auto"
        The direct solver, ``"auto"`` or one of ``linalg.direct.BACKENDS``.
    dispersive : bool, default False
        Optics: ε of every material with optical data (``Material.optical_data``) at each frequency, instead of the one
        value it was made with (this package's docstring, "Materials whose ε follows the frequency").

    Returns
    -------
    Response or PeriodicResponse
        The solution at each frequency, with its residual; for an `Incidence`, a PeriodicResponse.

    Raises
    ------
    ValueError
        If the model has mirror planes and no `symmetry` is given; if `symmetry` is not one class; if the source
        gives nothing in that class (it lies outside the regions of the field, or only on its fixed degrees of
        freedom); or if `prestress` is given for optics. With `dispersive`: for the mechanics; if no material has
        optical data; or if a frequency is outside the data of one (before the first is solved).
    NotImplementedError
        If the model has oblique mirror planes, or is a Bloch cell.

    Warns
    -----
    SimulationWarning
        Without `dispersive`, for a metal whose ε was taken far from one of the frequencies (`optics.dispersion`).

    Examples
    --------
    >>> response = driven.solve(model, driven.current_element((0, 0, 0), (0, 0, 1e-12), 0.05), frequencies,
    ...                         symmetry={"x": "pmc", "y": "pmc", "z": "pec"})
    """
    if isinstance(source, Incidence):
        if symmetry is not None or prestress is not None:
            raise ValueError("A plane wave on a periodic cell takes no symmetry class and no prestress.")
        return periodic.solve(
            model, source, frequencies, order=order, quiet=quiet, backend=backend, dispersive=dispersive
        )
    physics = source.physics
    stress = prestress_stress(model, prestress, physics)
    frequencies = np.atleast_1d(np.asarray(frequencies, dtype=complex))
    models = models_at(model, frequencies, physics, dispersive)
    wave = isinstance(source, PlaneWave)
    if wave:
        for at_frequency, f in zip(models, frequencies) if dispersive else [(model, None)]:
            _check_wave(source, at_frequency, f)
        own = source.symmetry_class(model)
        if symmetry is not None and dict(symmetry) != own:
            raise ValueError(f"The plane wave is in the symmetry class {own}, not {dict(symmetry)}.")
        symmetry = own or None
    if symmetry is None and model.mirrors:
        raise ValueError(
            f"The model has the mirror planes {sorted(model.mirrors)}: give the symmetry class the source belongs "
            f"to, e.g. one of {model.symmetry_classes(physics)[:2]}."
        )
    classes = symmetry_classes(model, physics, symmetry)
    if len(classes) != 1:
        raise ValueError("A driven solve is in one symmetry class: give one class (a dict), not a list.")
    symmetry_class = classes[0]
    order = order or model.settings.order
    started = time.perf_counter()
    label = symmetry_label(symmetry_class)
    with Status(quiet, indent=f"driven {physics}, {label}: ") as status:
        status("assembling")
        problem = model_forms(model, physics, symmetry_class, order, prestress=stress)
        if problem.constraint is not None:
            raise NotImplementedError("Driven solves on a model with oblique mirror planes are not supported yet.")
        if problem.symmetry != "complex_symmetric":
            raise NotImplementedError(f"Driven solves of {problem.symmetry} problems (Bloch cells) are not supported.")
        free = free_dof_indices(problem.space)
        port_modes = PortModes(model, problem, free, dict(symmetry_class), order, dispersive)  # kept for ports.measure
        from_port = isinstance(source, PortSource)  # its b follows the port's mode, frequency by frequency
        per_frequency = from_port or wave  # a plane wave's b follows its wavelength
        rhs = None if per_frequency else right_hand_side(model, problem, source)[free]
        if rhs is not None and not np.any(rhs):
            raise ValueError(
                f"The source gives nothing in the class {label}: it lies outside the regions of the field, or only on "
                f"its fixed (PEC) degrees of freedom."
            )
        solutions, residuals, factor_gb = np.empty((len(free), len(frequencies)), dtype=complex), [], []
        columns = []
        # A - λM has the same sparsity pattern at every frequency: its ordering is found once (linalg/linear.py)
        solver = linear.ShiftedSolver(problem.a.mat, problem.m.mat, problem.symmetry, free, backend)
        try:
            for i, frequency in enumerate(frequencies):
                prefix = step(i, len(frequencies))
                if dispersive:
                    status(prefix + "assembling ε at this frequency")
                    solver.replace_m(port_modes.at(frequency)[1].m.mat)
                if from_port:
                    status(prefix + f"the mode of {source.port}")
                    rhs = source.vector(port_modes, frequency)
                    columns.append(rhs)
                elif wave:
                    rhs = (source.at(frequency) if dispersive else source).vector(models[i], problem, free, frequency)
                    if i == 0 and not np.any(rhs):
                        raise ValueError(
                            "The plane wave drives nothing: no region outside the PML differs from the background."
                        )
                    columns.append(rhs)
                status(prefix + f"factorizing {len(free):,} unknowns")
                solutions[:, i], info = solver.solve(problem.eigenvalue_of(frequency), rhs)
                residuals.append(info["residual"])
                factor_gb.append(info.get("factor_gb"))
        finally:
            solver.close()
        seconds = time.perf_counter() - started
        status.done(done_line(f"driven {physics}, {label}", len(frequencies), len(free), residuals, seconds))
    return Response(
        model,
        problem,
        source,
        dict(symmetry_class),
        order,
        frequencies,
        solutions,
        np.column_stack(columns) if per_frequency else rhs,
        free,
        np.array(residuals),
        dict(seconds=seconds, factor_gb=factor_gb, prestress=prestress is not None),
        port_modes,
        dispersive,
    )


def models_at(model: Model, frequencies: NDArray[np.number], physics: Physics, dispersive: bool) -> list[Model]:
    """The model of each frequency of a driven solve.

    Parameters
    ----------
    model : Model
        The model.
    frequencies : ndarray
        The frequencies, in Hz.
    physics : {"optics", "mechanics"}
        The physics solved.
    dispersive : bool
        Whether each frequency takes the ε of the materials at that frequency.

    Returns
    -------
    list of Model
        ``Model.at`` of each frequency, or without `dispersive` the model itself for each.

    Raises
    ------
    ValueError
        With `dispersive`: for the mechanics; if no material has optical data; or if a frequency is outside it.

    Warns
    -----
    SimulationWarning
        Without `dispersive`, for a metal whose ε was taken far from a frequency (`optics.dispersion`).
    """
    if not dispersive:
        if physics == "optics":
            warn_if_metals_off(model, frequencies, "the light at")
        return [model] * len(frequencies)
    if physics != "optics":
        raise ValueError("dispersive is for the optics.")
    require_optical_data(model)
    return [model.at(f) for f in frequencies]


def _check_wave(wave: PlaneWave, model: Model, frequency: complex | None) -> None:
    """``PlaneWave.check``; at one frequency of a dispersive solve (else None) with what to do about it."""
    if frequency is None:
        return wave.check(model)
    try:
        wave.at(frequency).check(model)
    except ValueError as error:
        raise ValueError(
            f"With dispersive=True, at {frequency.real / 1e12:.6g} THz: {error} Give plane_wave the materials of the "
            "model's background themselves (background=, substrate=), not their ε: only then does it follow the frequency."
        ) from None


def right_hand_side(model: Model, problem: EigenProblem, source: Source) -> np.ndarray:
    """The right-hand side b = ∫ density · v over the source's regions, on every DOF of the space.

    The frequency factor is left out; b is divided by ρ_ref for the mechanics, as A and M are.

    Parameters
    ----------
    model : Model
        A meshed structure.
    problem : EigenProblem
        Its assembled problem, whose space b is in.
    source : Source
        The source; without regions of its own it is integrated wherever the field is.

    Returns
    -------
    ndarray
        The vector b, one value per DOF of the space.
    """
    space = problem.space
    v = space.TestFunction()
    if problem.physics == "mechanics":
        v = CF(tuple(v))
        density = source.density / reference_density(model.materials)
        regions = source.regions or tuple(model.moving_regions())
    else:
        density = source.density
        regions = source.regions or tuple(model.optical_regions())
    form = LinearForm(space)
    form += density * v * dx(definedon=model.mesh.Materials("|".join(regions)), bonus_intorder=DENSITY_BONUS_ORDER)
    with TaskManager():
        form.Assemble()
    return form.vec.FV().NumPy().copy()


class Response(SweepResponse):
    """The response of a Model to a Source (``driven.solve``), at each frequency.

    Parameters
    ----------
    model : Model
        The model solved.
    problem : EigenProblem
        Its assembled problem: A, M and the space.
    source : Source, PortSource or PlaneWave
        The source.
    symmetry : dict of str to str
        The symmetry class solved.
    order : int
        Element order.
    frequencies : ndarray of complex
        The frequencies in Hz (complex, as given).
    solutions : ndarray of complex, shape (free DOF, frequencies)
        (A - λM)⁻¹ b on the free DOF, one column per frequency: the response to the source's density, without its
        frequency factor (``Source.factor``). The field is factor × solution: E in V/m (for a plane wave the
        scattered field E_s), u in µm.
    rhs : ndarray
        The right-hand side b on the free DOF; for a port source or a plane wave, one column per frequency (the
        port's mode and the wave's phase depend on it).
    free_dofs : ndarray of int
        The indices of the free DOF in the space.
    residuals : ndarray of float
        ``|(A - λM) x - b| / |b|`` of each solve.
    info : dict
        How the solve went: ``seconds``, ``factor_gb`` of each frequency, and whether there was a ``prestress``.
    ports : PortModes
        The guided modes of the model's ports, as far as solved (``driven.ports.PortModes``). Kept as
        ``port_modes``.
    dispersive : bool, default False
        Whether each frequency was solved with the ε of the materials at that frequency (`model_at`; the M of each:
        ``port_modes.at(frequency)[1].m``). `problem` then holds the M of the model's own ε, used at none of them.

    Attributes
    ----------
    physics : str
        The physics solved, that of the problem.
    eigenvalues : ndarray of complex
        λ of each frequency (k² in µm⁻², or ω² / 10¹²).
    factors : ndarray of complex
        The source's frequency factor at each frequency.
    port_modes : PortModes
        The guided modes of the model's ports, as far as solved.
    """

    def __init__(
        self,
        model: Model,
        problem: EigenProblem,
        source: Source | PortSource | PlaneWave,
        symmetry: SymmetryClass,
        order: int,
        frequencies: NDArray[np.complexfloating],
        solutions: NDArray[np.complexfloating],
        rhs: np.ndarray,
        free_dofs: NDArray[np.integer],
        residuals: NDArray[np.floating],
        info: dict[str, Any],
        ports: PortModes,
        dispersive: bool = False,
    ) -> None:
        self.dispersive = dispersive
        self.model, self.problem, self.source = model, problem, source
        self.physics = problem.physics
        self.symmetry, self.order = symmetry, order
        self.frequencies = frequencies
        self.eigenvalues = np.array([complex(problem.eigenvalue_of(f)) for f in frequencies])
        self.solutions, self.rhs, self.free_dofs = solutions, rhs, free_dofs
        self.residuals, self.info = residuals, info
        self.factors = np.array([complex(source.factor(f)) for f in frequencies])
        self.port_modes = ports

    def rhs_at(self, i: int) -> np.ndarray:
        """The right-hand side b at ``frequencies[i]``.

        The same for every frequency, but for a port source or a plane wave.

        Parameters
        ----------
        i : int
            The index of the frequency.

        Returns
        -------
        ndarray
            The vector b on the free DOF.
        """
        return self.rhs[:, i] if self.rhs.ndim == 2 else self.rhs

    def field(self, i: int) -> GridFunction:
        """The field at ``frequencies[i]``.

        Parameters
        ----------
        i : int
            The index of the frequency.

        Returns
        -------
        ngsolve.GridFunction
            E (V/m), or the components of u (µm).
        """
        return grid_function(self.problem.space, self.factors[i] * self.solutions[:, i], self.free_dofs)

    def power(self) -> NDArray[np.floating]:
        """The power the source gives the field at each frequency, for the full structure (every mirror image).

        Optics: ``-½ Re ∫ J* · E``; mechanics: ``½ Re ∫ f* · ∂u/∂t``. With a PML or another loss it is what is
        radiated or lost; in a lossless closed model it is 0 at a real frequency.

        Returns
        -------
        ndarray of float
            The power in W, one value per frequency.

        Raises
        ------
        ValueError
            If the source is a port source: it launches unit power, and ``driven.ports.measure`` measures what
            leaves.
        """
        if isinstance(self.source, PortSource):
            raise ValueError("A port source launches unit power: measure what leaves with driven.ports.measure.")
        if isinstance(self.source, PlaneWave):
            raise ValueError("A plane wave has no power of its own: its cross sections are driven.cross_sections.")
        drive = self.rhs.conj() @ (self.solutions * self.factors)  # ∫ density* · field over the model (µm³)
        volume = 1e-18 * self.model.mass_factor  # µm³ -> m³, and every mirror image
        if self.physics == "optics":
            return -0.5 * (drive * volume).real
        omega = 2 * np.pi * self.frequencies
        # rhs is ∫ f · v / ρ_ref; ∂u/∂t = -iω u, u in µm
        return 0.5 * (-1j * omega * reference_density(self.model.materials) * drive * 1e-6 * volume).real

    def table(self) -> str:
        """The response as text: the mesh status, then the power (W) and the residual at each frequency.

        For a plane wave the cross sections σ_abs, σ_sca and σ_ext (µm²) stand in place of the power; they are
        integrated when the table is made (``driven.cross_sections``).

        Returns
        -------
        str
            The table, one line per frequency.
        """
        unit = frequency_unit(self.frequencies.real, self.physics)
        scale = FREQUENCY_UNITS[unit]
        if isinstance(self.source, PlaneWave):
            sigma = cross_sections(self)
            columns = {
                "σ_abs (µm²)": sigma["absorption"],
                "σ_sca (µm²)": sigma["scattering"],
                "σ_ext (µm²)": sigma["extinction"],
            }
        else:
            columns = {"power (W)": self.power()}
        lines = self.table_header(
            f"driven {self.physics}, {symmetry_label(self.symmetry)}, element order {self.order}: "
            f"{self.source.description}"
        )
        lines.append(f"  {'f (' + unit + ')':>14} " + " ".join(f"{name:>12}" for name in columns) + f" {'residual':>9}")
        for j, (f, r) in enumerate(zip(self.frequencies, self.residuals)):
            row = " ".join(f"{values[j]:>12.4e}" for values in columns.values())
            lines.append(f"  {f.real / scale:>14.8g} {row} {r:>9.1e}")
        return "\n".join(lines)
