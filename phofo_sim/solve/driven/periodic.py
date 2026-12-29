r"""A plane wave on a periodic cell: gratings, metasurfaces and photonic-crystal slabs, at any angle of incidence.

>>> from phofo_sim import driven
>>> from phofo_sim.geom import metasurface
>>> model = metasurface.cell(...).mesh("smoke")
>>> wave = driven.incidence(theta=20, phi=0, polarization="p")         # from above, 20° from the normal
>>> response = driven.solve(model, wave, frequencies)
>>> print(response.table())                      # reflectance, transmittance, absorptance, their sum, per frequency
>>> response.efficiency("above", 0, 0)            # the specular order; response.amplitude(...) its complex amplitude

The cell is planar layers along z (the model's `Stack`, ``Structure.stack``) with a pattern in some of them,
periodic in the plane, with a PML above and below. The formulation is that of Demésy, Zolla, Nicolet & Commandré,
JOSA A 27, 878 (2010):

* **Background and scattered field.** Without the pattern the field is that of the plane wave on the stack, E_b,
  known exactly (solve/driven/layers.py). With it, E = E_b + E_s, and the scattered field E_s solves

  .. math::

      \nabla \times \nabla \times E_s - k_0^2 \varepsilon E_s = k_0^2 (\varepsilon - \varepsilon_b) E_b,

  with the source only in the pattern, where ε differs from the stack's ε_b. E_s leaves the cell upward and
  downward into the PMLs.
* **Bloch condition.** E_b, and so E_s, is quasi-periodic with the wave's in-plane wavevector:
  E_s(r + T) = exp(i k∥·T) E_s(r) on the cell's periodic faces (NGSolve's Periodic space, as for the bands). At a
  fixed angle k∥ = n k₀ sin θ (cos φ, sin φ) changes with the frequency, so each frequency has its own space and
  factorization. A wave given by its k∥ (``incidence(k_parallel=...)``) keeps it, and its angle changes instead;
  it and normal incidence (k∥ = 0) assemble the matrices once for every frequency. With the PML the matrices
  are general (unsymmetric), except at k∥ = 0 (more generally when every phase is ±1): there they are complex
  symmetric (``physics.problem.symmetry_of``), so they are factorized as such, and the sweep keeps the ordering of
  its first frequency for the others (``linalg.linear.ShiftedSolver``).
* **Diffraction orders.** Above and below the pattern, in the homogeneous regions between it and the PMLs, the
  field is a sum of plane waves, one per order (m, n), with k∥ + m b₁ + n b₂ (b the reciprocal lattice). Each
  order's amplitude is E_s projected on it over the whole region (the projection averages over its height, which
  lowers the discretization error), plus the stack's own reflected or transmitted wave for (0, 0). An order that
  travels carries the share ``|E_mn|²`` k_z,mn / (``|E_inc|²`` k_z,inc) of the incident power through z: its
  efficiency.
* **Absorption.** ½ ω ε₀ ∫ Im ε ``|E_b + E_s|²`` over the cell outside the PMLs, over the incident power on the
  cell.

Lossless cells give ΣR + ΣT = 1; the table shows the sum with the absorptance, which is the check of the mesh and
the PML. The PML does not absorb every order equally: a travelling order is damped on its way through and back by
exp(−2 Im α k_z d) (α the PML's strength, d its thickness), which goes to 1 near a Rayleigh anomaly (k_z → 0,
an order grazing the cell); an evanescent order is not damped by it at all, only by its own decay exp(−κ z). Each
order's return to the pattern is estimated from the PML (`PMLSide`) times the order's amplitude in the scattered
field, the only field the PML sees; what comes back with more than `PML_RETURN_WARNING` of the incident amplitude is
flagged: the orders and the balance are off by about that much there. An order the pattern does not excite returns
nothing, whatever the PML would do to it.

Lengths in µm, frequencies in Hz, time dependence exp(−iωt), as everywhere.
"""

from __future__ import annotations

import time
from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np
from ngsolve import CF, exp, x, y, z

from ...linalg import linear
from ...linalg.operators import free_dof_indices
from ...messages import Status, warn
from ...model.symmetry import independent_vectors
from ...model.symmetry import reciprocal_vectors as lattice_reciprocal
from ...units import FREQUENCY_UNITS, frequency_unit
from ..eigen.dispersive import with_materials_of
from ..eigen.modes import grid_function, model_forms, optical_model_space
from .layers import checked_side, p_direction, s_direction, z_wavenumber
from .scattered import (
    POWER_BONUS_ORDER,
    PROJECTION_BONUS_ORDER,
    integrate_outside_pml,
    loss_density,
    model_permittivity,
    pml_regions,
    regions_outside_pml,
    source_vector,
    wavenumber,
)
from .sweep import SweepResponse, done_line, step

if TYPE_CHECKING:
    from collections.abc import Iterator, Sequence

    from ngsolve import CoefficientFunction, GridFunction
    from numpy.typing import ArrayLike, NDArray

    from ...model import Model
    from ...physics.problem import EigenProblem
    from .layers import Stack, StackField

PML_RETURN_WARNING = 1e-3
"""The amplitude, as a share of its own, with which an order may come back to the pattern through the PML before it
is flagged (`PMLSide.returned`). The default PML (one vacuum wavelength at α = 2i) passes it for travelling orders
down to k_z / n k₀ ≈ 0.27: the transmitted wave of a film on glass lit from below at 40° (k_z / n k₀ = 0.265)
comes back with 1.3e-3, and its dT stayed at 1.7e-3 from smoke to fine meshes while the other waves converged."""

BALANCE_WARNING = 1e-2
"""|ΣR + ΣT + A − 1| above which a frequency's energy balance is flagged in the table."""


@dataclass(frozen=True)
class Incidence:
    """A plane wave falling on a periodic cell: the source of ``driven.solve`` on a cell with a `Stack`.

    Make one with `incidence`.

    Parameters
    ----------
    theta : float or None
        The polar angle from the normal, in degrees, in the medium the wave comes from; None when `k_parallel`
        is given.
    phi : float
        The azimuth of the plane of incidence, in degrees from x.
    polarization : (complex, complex)
        E along ŝ and along p̂ (layers.py), normalized to unit length.
    side : {"above", "below"}
        Where the wave comes from.
    amplitude : float
        ``|E|`` of the incident wave, in V/m.
    k_parallel : tuple of 2 float or None
        A fixed in-plane wavevector, in µm⁻¹, instead of a fixed angle.
    """

    theta: float | None
    phi: float
    polarization: tuple[complex, complex]
    side: str
    amplitude: float = 1.0
    k_parallel: tuple[float, float] | None = None

    @property
    def description(self) -> str:
        """One line, for tables."""
        where = (
            f"θ = {self.theta:g}°, φ = {self.phi:g}°"
            if self.k_parallel is None
            else f"k∥ = ({self.k_parallel[0]:g}, {self.k_parallel[1]:g}) µm⁻¹"
        )
        return f"plane wave from {self.side}, {where}, {self.polarization_name}-polarized"

    @property
    def polarization_name(self) -> str:
        """``"s"`` or ``"p"`` for a wave of one of them, else its two amplitudes as text."""
        s, p = self.polarization
        return "s" if p == 0 else "p" if s == 0 else f"({_complex(s)}) s + ({_complex(p)}) p"

    def k_parallel_at(self, frequency_hz: float, n: float) -> NDArray[np.floating]:
        """The in-plane wavevector at one frequency.

        Parameters
        ----------
        frequency_hz : float
            The frequency, in Hz.
        n : float
            The refractive index of the medium the wave comes from.

        Returns
        -------
        ndarray of float, shape (2,)
            (k_x, k_y) in µm⁻¹.
        """
        if self.k_parallel is not None:
            return np.array(self.k_parallel, dtype=float)
        k = n * wavenumber(frequency_hz) * np.sin(np.radians(self.theta))
        phi = np.radians(self.phi)
        return np.array([k * np.cos(phi), k * np.sin(phi)])

    def background(self, stack: Stack, frequency_hz: float) -> StackField:
        """The field of the wave on the stack, without the pattern, at one frequency.

        Parameters
        ----------
        stack : Stack
            The cell's layers.
        frequency_hz : float
            The frequency, in Hz.

        Returns
        -------
        StackField
            E_b.

        Raises
        ------
        ValueError
            If the wave does not travel in the medium it comes from at this frequency (a fixed k∥ beyond n k₀).
        """
        k_par = self.k_parallel_at(frequency_hz, stack.index_of(self.side))
        amplitudes = tuple(self.amplitude * p for p in self.polarization)
        return stack.field(float(wavenumber(frequency_hz)), k_par, amplitudes, self.side, np.radians(self.phi))


def _complex(value: complex) -> str:
    value = complex(value)
    return f"{value.real:g}" if value.imag == 0 else f"{value:g}"


def incidence(
    theta: float | None = None,
    phi: float = 0.0,
    polarization: str | tuple[complex, complex] = "p",
    side: str = "above",
    amplitude: float = 1.0,
    k_parallel: ArrayLike | None = None,
) -> Incidence:
    """A plane wave falling on a periodic cell.

    Parameters
    ----------
    theta : float, optional
        The angle from the normal, in degrees, in the medium the wave comes from (0 to < 90). Default: 0 (normal
        incidence), or none when `k_parallel` is given.
    phi : float, default 0.0
        The azimuth of the plane of incidence, in degrees from x: 0 is the xz plane. It also sets ŝ and p̂ at
        normal incidence: from above with φ = 0, s is along y and p along x.
    polarization : {"s", "p"} or (complex, complex), default "p"
        s (TE: E perpendicular to the plane of incidence), p (TM: E in it), or the complex amplitudes along ŝ and
        p̂ (normalized here), e.g. ``(1, 1j)`` for circular polarization.
    side : {"above", "below"}, default "above"
        The half-space the wave comes from: the superstrate or the substrate.
    amplitude : float, default 1.0
        ``|E|`` of the incident wave, in V/m.
    k_parallel : array_like of 2 float, optional
        (k_x, k_y) in µm⁻¹, fixed at every frequency, instead of `theta` and `phi` (for maps of the reflectance
        against frequency and wavevector, as bands are drawn). φ still sets ŝ when k∥ = 0.

    Returns
    -------
    Incidence
        The wave.

    Raises
    ------
    ValueError
        If `theta` is not in [0, 90), or is given together with `k_parallel`; if the polarization is not s, p or
        two numbers not both 0; or if `side` is not "above" or "below".
    """
    checked_side(side)
    if theta is not None and k_parallel is not None:
        raise ValueError("Give the angle theta or the in-plane wavevector k_parallel, not both.")
    if theta is not None and not 0 <= theta < 90:
        raise ValueError(
            f"theta must be at least 0° and below 90°, not {theta}°: give side='below' to light from below."
        )
    if isinstance(polarization, str):
        if polarization not in ("s", "p"):
            raise ValueError(f'polarization must be "s", "p" or two complex amplitudes, not {polarization!r}.')
        pair = (1.0 + 0j, 0j) if polarization == "s" else (0j, 1.0 + 0j)
    else:
        pair = tuple(complex(v) for v in polarization)
        norm = np.sqrt(abs(pair[0]) ** 2 + abs(pair[1]) ** 2) if len(pair) == 2 else 0
        if norm == 0:
            raise ValueError(f"polarization must be two complex amplitudes (s, p), not both 0: {polarization!r}.")
        pair = (pair[0] / norm, pair[1] / norm)
    if k_parallel is not None:
        k_parallel = tuple(float(v) for v in np.asarray(k_parallel, dtype=float).reshape(2))
        return Incidence(None, float(phi), pair, side, float(amplitude), k_parallel)
    return Incidence(float(theta or 0.0), float(phi), pair, side, float(amplitude))


@dataclass(frozen=True)
class Order:
    """One travelling diffraction order of a periodic cell at one frequency.

    Parameters
    ----------
    side : {"above", "below"}
        Where it leaves: into the superstrate or the substrate.
    m, n : int
        Its indices: k∥ + m b₁ + n b₂.
    efficiency : float
        The share of the incident power it carries through z.
    amplitude : (complex, complex)
        Its E along its own ŝ and p̂ (layers.py) at the reference plane (the stack's outer interface on its side),
        over the incident wave's ``|E|``.
    direction : tuple of 3 float
        The unit vector it travels along.
    grazing : float
        The ratio k_z / (n k₀): near 0 it grazes the cell (a Rayleigh anomaly).
    """

    side: str
    m: int
    n: int
    efficiency: float
    amplitude: tuple[complex, complex]
    direction: tuple[float, float, float]
    grazing: float

    @property
    def angles(self) -> tuple[float, float]:
        """(θ, φ) of its direction in degrees: θ from the normal on its side, φ the azimuth from x."""
        d = np.asarray(self.direction)
        theta = np.degrees(np.arccos(min(1.0, abs(d[2]))))
        phi = np.degrees(np.arctan2(d[1], d[0])) if np.hypot(d[0], d[1]) > 1e-12 else 0.0
        return float(theta), float(phi)


@dataclass(frozen=True)
class PMLSide:
    """The PML on one side of a cell, as an order sees it on its way from the pattern through the PML and back.

    NGSolve's Cartesian PML stretches z beyond its start to z + α (z − z_start); its outer face reflects. An order
    exp(i k_z z) leaving the stack's outer interface comes back to it with the factor
    exp(2i k_z (gap + (1 + α) d)): exp(−2 Im α k_z d) for a travelling order, exp(−2κ (gap + d)) for an evanescent
    one (k_z = iκ), which an imaginary α does not damp.

    Parameters
    ----------
    gap : float
        The distance from the stack's outer interface to the start of the PML, in µm.
    thickness : float
        The PML's thickness d, in µm.
    strength : complex
        Its stretching α.
    """

    gap: float
    thickness: float
    strength: complex

    def returned(self, kz: complex) -> float:
        """The amplitude with which an order of wavenumber k_z comes back, as a share of its own.

        Parameters
        ----------
        kz : complex
            Its k_z in µm⁻¹, on the branch Im k_z ≥ 0 (layers.z_wavenumber).

        Returns
        -------
        float
            ``|exp(2i k_z (gap + (1 + α) d))|``.
        """
        return float(abs(np.exp(2j * kz * (self.gap + (1 + self.strength) * self.thickness))))

    def decay_reach(self, limit: float) -> float:
        """The largest decay rate κ (µm⁻¹) at which an evanescent order still comes back with more than `limit`.

        Parameters
        ----------
        limit : float
            The share of its amplitude.

        Returns
        -------
        float
            κ = ln(1 / limit) / (2 (gap + d)).
        """
        return float(np.log(1 / limit) / (2 * (self.gap + self.thickness)))


def pml_sides(model: Model, stack: Stack) -> dict[str, PMLSide]:
    """The PML above and below a cell, from its Structure's `PMLSpec`; none that is not a Cartesian PML along z.

    Parameters
    ----------
    model : Model
        The cell.
    stack : Stack
        Its layers.

    Returns
    -------
    dict of str to PMLSide
        ``{"above": ..., "below": ...}``, for the sides that have such a PML.
    """
    spec = model.structure.pml
    if spec is None or spec.radius is not None:
        return {}
    starts = {"above": spec.start[2], "below": spec.start_low[2]}
    gaps = {
        "above": None if starts["above"] is None else starts["above"] - stack.interfaces[-1],
        "below": None if starts["below"] is None else stack.interfaces[0] - starts["below"],
    }
    return {
        side: PMLSide(float(gap), float(spec.thickness), complex(spec.optical_strength))
        for side, gap in gaps.items()
        if gap is not None
    }


def reciprocal_vectors(lattice: Sequence[ArrayLike]) -> NDArray[np.floating]:
    """The in-plane reciprocal lattice of a cell periodic in x and y.

    Parameters
    ----------
    lattice : sequence of 2 array_like, shape (3,)
        The two lattice vectors, in µm, in the plane z = 0.

    Returns
    -------
    ndarray of float, shape (2, 2)
        The vectors b₁ and b₂ (rows), in µm⁻¹, with aᵢ·bⱼ = 2π δᵢⱼ (``model.symmetry.reciprocal_vectors``).

    Raises
    ------
    ValueError
        If there are not two lattice vectors in the xy plane, independent of each other.
    """
    vectors = [np.asarray(v, dtype=float) for v in lattice]
    if len(vectors) != 2 or any(abs(v[2]) > 1e-12 for v in vectors):
        raise ValueError(
            "A periodic cell lit by a plane wave is periodic along two vectors in the xy plane (a 1D grating as a "
            f"thin slice along its grooves); this one has {len(vectors)}: {[tuple(v) for v in vectors]}."
        )
    if len(independent_vectors(vectors)) != 2:
        raise ValueError("The two lattice vectors are parallel.")
    return np.array([b[:2] for b in lattice_reciprocal(vectors)])


def lattice_orders(
    k_parallel: ArrayLike, reciprocal: NDArray[np.floating], radius: float
) -> Iterator[tuple[int, int, NDArray[np.floating]]]:
    """Every order whose in-plane wavevector lies within a radius.

    For k = k∥ + m b₁ + n b₂, m = (k − k∥)·a₁ / 2π (a the direct lattice), so ``|m| ≤ (radius + |k∥|) |a₁| / 2π``,
    and the same for n: a bound that holds for a skewed lattice too.

    Parameters
    ----------
    k_parallel : array_like of float, shape (2,)
        The incident k∥, in µm⁻¹.
    reciprocal : ndarray of float, shape (2, 2)
        The reciprocal vectors b₁ and b₂, in µm⁻¹.
    radius : float
        In µm⁻¹.

    Yields
    ------
    (int, int, ndarray)
        (m, n, k∥ + m b₁ + n b₂) for each order with ``|k∥ + m b₁ + n b₂|`` < radius.
    """
    k_par = np.asarray(k_parallel, dtype=float)
    direct = 2 * np.pi * np.linalg.inv(reciprocal).T  # rows a₁ and a₂
    reach = radius + np.linalg.norm(k_par)
    limits = [int(np.ceil(reach * np.linalg.norm(a) / (2 * np.pi))) for a in direct]
    for m in range(-limits[0], limits[0] + 1):
        for n in range(-limits[1], limits[1] + 1):
            k_order = k_par + m * reciprocal[0] + n * reciprocal[1]
            if k_order @ k_order < radius**2:
                yield m, n, k_order


def travelling_orders(
    k_parallel: ArrayLike, reciprocal: NDArray[np.floating], refractive_index: float, k0: float
) -> list[tuple[int, int, NDArray[np.floating], float]]:
    """The orders that travel in a medium.

    Parameters
    ----------
    k_parallel : array_like of float, shape (2,)
        The incident k∥, in µm⁻¹.
    reciprocal : ndarray of float, shape (2, 2)
        The reciprocal vectors b₁ and b₂, in µm⁻¹.
    refractive_index : float
        The refractive index n of the medium.
    k0 : float
        The vacuum wavenumber, in µm⁻¹.

    Returns
    -------
    list of (int, int, ndarray, float)
        (m, n, k∥ of the order, k_z) for each order with ``|k∥ + m b₁ + n b₂|`` < n k₀, k_z > 0, (0, 0) first.
    """
    medium = refractive_index * k0
    found = [
        (m, n, k_order, float(np.sqrt(medium**2 - k_order @ k_order)))
        for m, n, k_order in lattice_orders(k_parallel, reciprocal, medium)
    ]
    return sorted(found, key=lambda o: (o[0] != 0 or o[1] != 0, abs(o[0]) + abs(o[1]), o[0], o[1]))


@dataclass(frozen=True)
class _Cell:
    """What a periodic solve takes from the model once: its stack, lattice and cell area."""

    stack: Stack
    reciprocal: NDArray[np.floating]
    area: float

    @classmethod
    def of(cls, model: Model) -> _Cell:
        stack = model.structure.stack
        if stack is None:
            raise ValueError(
                "A plane wave on a periodic cell needs the cell's planar layers (Structure.stack): build the cell "
                "with geom.metasurface, or give the Structure a Stack."
            )
        if model.mirrors:
            raise NotImplementedError(
                "A plane wave on a periodic cell with mirror planes is not supported yet: model the full cell."
            )
        lattice = list(model.structure.lattice.values())
        reciprocal = reciprocal_vectors(lattice)
        area = abs(np.linalg.det(np.array([v[:2] for v in lattice])))
        return cls(stack, reciprocal, float(area))


@dataclass
class _Assembled:
    """The problem of one k∥, kept while k∥ stays the same, and its solver."""

    k_parallel: NDArray[np.floating]
    problem: EigenProblem
    free: NDArray[np.integer]
    solver: linear.ShiftedSolver

    def close(self) -> None:
        self.solver.close()


@dataclass(frozen=True)
class _AtFrequency:
    """What one frequency of a periodic solve gives."""

    k_parallel: NDArray[np.floating]
    phases: list[complex]
    solution: NDArray[np.complexfloating]
    residual: float
    factor_gb: float | None
    orders: list[Order]
    absorption: float


def solve(
    model: Model,
    wave: Incidence,
    frequencies: ArrayLike,
    order: int | None = None,
    quiet: bool = False,
    backend: str = "auto",
    dispersive: bool = False,
) -> PeriodicResponse:
    """The response of a periodic cell to a plane wave at each of a list of frequencies.

    ``driven.solve(model, wave, frequencies)`` calls this when the source is an `Incidence`.

    Parameters
    ----------
    model : Model
        A meshed periodic cell with a `Stack` (``Structure.stack``), e.g. from ``geom.metasurface``.
    wave : Incidence
        The plane wave (`incidence`).
    frequencies : array_like of float
        The frequencies, in Hz (real).
    order : int, optional
        Element order. Default: the mesh settings'.
    quiet : bool, default False
        No progress line.
    backend : str, default "auto"
        The direct solver, ``"auto"`` or one of ``linalg.direct.BACKENDS``.
    dispersive : bool, default False
        Optics: ε of every material with optical data (``Material.optical_data``) at each frequency, instead of the one
        value it was made with (this package's docstring, "Materials whose ε follows the frequency").

    Returns
    -------
    PeriodicResponse
        The scattered field, the diffraction orders and the absorption at each frequency.

    Raises
    ------
    ValueError
        If the model has no stack or no two in-plane lattice vectors; if there is no frequency or one is not
        real; or if the wave does not travel in the medium it comes from at one of them (a fixed k∥ beyond n k₀).
        Every frequency is checked before the first is solved. With `dispersive` also if no material has optical data, if
        a frequency is outside the data of one, or if the outer media of the `Stack` do not follow those of the model.
    NotImplementedError
        If the model has mirror planes.

    Warns
    -----
    SimulationWarning
        If an order comes back from the PML with more than `PML_RETURN_WARNING` of the incident amplitude. Without
        `dispersive`, for a metal whose ε was taken far from one of the frequencies (`optics.dispersion`).
    """
    from .solve import models_at  # here: solve.py imports this module

    _Cell.of(model)  # raises for a model that is no periodic cell
    frequencies = np.atleast_1d(np.asarray(frequencies, dtype=complex))
    if not len(frequencies):
        raise ValueError("No frequencies given.")
    if np.any(frequencies.imag != 0):
        raise ValueError("A plane wave on a periodic cell is solved at real frequencies only.")
    frequencies = frequencies.real
    models = models_at(model, frequencies, "optics", dispersive)
    if dispersive:
        for at_frequency, f in zip(models, frequencies):
            _check_outer_media(at_frequency, f)
    cells = [_Cell.of(at_frequency) for at_frequency in models]
    backgrounds = [wave.background(cell.stack, f) for cell, f in zip(cells, frequencies)]  # raises before any solve
    element_order = order or model.settings.order
    started = time.perf_counter()
    found, assembled = [], None
    with Status(quiet, indent="driven optics, periodic: ") as status:
        try:
            for i, background in enumerate(backgrounds):
                prefix = step(i, len(frequencies))
                again = assembled is None or not np.array_equal(assembled.k_parallel, background.k_parallel)
                if dispersive and not again:  # A stays; a Hermitian problem may have become lossy
                    again = assembled.problem.symmetry == "hermitian"
                    if not again:
                        status(prefix + "assembling ε at this frequency")
                        assembled.problem = with_materials_of(models[i], assembled.problem)
                        assembled.solver.replace_m(assembled.problem.m.mat)
                if again:
                    if assembled is not None:
                        assembled.close()
                    status(prefix + "assembling")
                    assembled = _assemble(models[i], background.k_parallel, element_order, backend)
                found.append(_solve_at(models[i], cells[i], background, assembled, element_order, status, prefix))
        finally:
            if assembled is not None:
                assembled.close()
        seconds = time.perf_counter() - started
        residuals = [r.residual for r in found]
        status.done(done_line("driven optics, periodic", len(frequencies), len(assembled.free), residuals, seconds))
    response = PeriodicResponse(
        model,
        wave,
        element_order,
        frequencies,
        np.array([r.k_parallel for r in found]),
        [r.phases for r in found],
        np.column_stack([r.solution for r in found]),
        assembled.free,
        np.array(residuals),
        [r.orders for r in found],
        np.array([r.absorption for r in found]),
        dict(seconds=seconds, factor_gb=[r.factor_gb for r in found]),
        dispersive,
    )
    response.warn_if_pml_returns()
    return response


def _check_outer_media(model: Model, frequency: float) -> None:
    """Raise if the half-spaces or the PML of a cell at one frequency are not of the media of its Stack there."""
    stack = model.structure.stack
    wanted = dict.fromkeys(pml_regions(model), stack.permittivities)
    wanted.update({stack.below_region: stack.permittivities[:1], stack.above_region: stack.permittivities[-1:]})
    for region, media in wanted.items():
        eps = complex(model.materials[region].permittivity)
        if not any(abs(eps - value) <= 1e-9 * abs(value) for value in media):
            raise ValueError(
                f"With dispersive=True the region {region!r} has ε = {eps:.6g} at {frequency / 1e12:.6g} THz, and the "
                f"Stack {', '.join(f'{complex(value):.6g}' for value in media)}: give the Stack the optical data of its "
                "media (Stack(optical_data=...), from Material.optical_data), as geom.metasurface does."
            )


def _assemble(model: Model, k_parallel: NDArray[np.floating], element_order: int, backend: str) -> _Assembled:
    """The optical problem of the cell with the Bloch phases of one k∥, and a solver for its shifts."""
    problem = model_forms(model, "optics", None, element_order, model.bloch_condition(k_parallel))
    free = free_dof_indices(problem.space)
    solver = linear.ShiftedSolver(problem.a.mat, problem.m.mat, problem.symmetry, free, backend)
    return _Assembled(np.array(k_parallel), problem, free, solver)


def _solve_at(
    model: Model,
    cell: _Cell,
    background: StackField,
    assembled: _Assembled,
    element_order: int,
    status: Status,
    prefix: str,
) -> _AtFrequency:
    """E_s at one frequency, its orders and the absorption."""
    k0, free = background.k0, assembled.free
    rhs = _rhs(model, assembled.problem, background)[free]
    status(prefix + f"factorizing {len(free):,} unknowns")
    if np.any(rhs):
        solution, info = assembled.solver.solve(k0**2, rhs)
        residual, factor_gb = info["residual"], info.get("factor_gb")
    else:  # no pattern: the background is the whole field
        solution, residual, factor_gb = np.zeros(len(free), dtype=complex), 0.0, None
    status(prefix + "measuring the orders")
    scattered = grid_function(assembled.problem.space, solution, free)
    return _AtFrequency(
        k_parallel=background.k_parallel,
        phases=list(model.bloch_condition(background.k_parallel).phases),
        solution=solution,
        residual=residual,
        factor_gb=factor_gb,
        orders=_orders(model, cell, scattered, background, element_order),
        absorption=_absorption(model, cell, scattered, background, element_order),
    )


def _rhs(model: Model, problem: EigenProblem, background: StackField) -> np.ndarray:
    """∫ k₀² (ε − ε_b) E_b · v over the cell outside the PML, on every DOF of the space."""
    contrast = model_permittivity(model) - background.permittivity()
    return source_vector(model, problem.space, background.k0**2 * contrast * background.coefficient())


def _incident_power(background: StackField) -> float:
    """``|E_inc|²`` k_z,inc: the incident power through z per area, up to a constant factor."""
    return np.vdot(background.incident, background.incident).real * background.incident_kz


def _side_geometry(stack: Stack, side: str) -> tuple[str, float, float]:
    """The measuring region of a side, the z of its reference plane (the stack's outer interface) and the sign of z
    away from the stack."""
    if side == "above":
        return stack.above_region, stack.interfaces[-1], 1.0
    return stack.below_region, stack.interfaces[0], -1.0


def _scattered_amplitude(
    model: Model,
    scattered: GridFunction,
    side: str,
    k_order: NDArray[np.floating],
    kz: complex,
    intorder: int,
    volume: float | None = None,
) -> NDArray[np.complexfloating]:
    """The vector amplitude of one order in E_s at its side's reference plane, in V/m.

    E_s times exp(−i k_order·r) exp(∓i k_z (z − z_ref)), averaged over the measuring region outside the PML. An
    evanescent order (k_z = iκ) is undone its decay the same way, which multiplies the noise of a field that does
    not hold it by up to exp(κ gap).
    """
    region, reference, sign = _side_geometry(model.structure.stack, side)
    if volume is None:
        volume = integrate_outside_pml(CF(1.0), model, [region], 2)[0].real
    weight = exp(-1j * (float(k_order[0]) * x + float(k_order[1]) * y)) * exp(-1j * sign * kz * (z - reference))
    return integrate_outside_pml(scattered * weight, model, [region], intorder) / volume


def _orders(
    model: Model, cell: _Cell, scattered: GridFunction, background: StackField, element_order: int
) -> list[Order]:
    """The travelling orders above and below, from E_s projected over the measuring regions."""
    stack, k0 = cell.stack, background.k0
    incident_power = _incident_power(background)
    scale = np.sqrt(np.vdot(background.incident, background.incident).real)
    intorder = 2 * element_order + PROJECTION_BONUS_ORDER
    found = []
    for side in ("above", "below"):
        if not stack.transparent(side):
            continue  # an absorbing half-space takes no orders
        region, _, sign = _side_geometry(stack, side)
        index = stack.index_of(side)
        volume = integrate_outside_pml(CF(1.0), model, [region], 2)[0].real
        specular = background.up[-1] if side == "above" else background.down[0]
        for m, n, k_order, kz in travelling_orders(background.k_parallel, cell.reciprocal, index, k0):
            amplitude = _scattered_amplitude(model, scattered, side, k_order, kz, intorder, volume)
            if m == 0 and n == 0:
                amplitude = amplitude + specular
            k_vector = np.array([k_order[0], k_order[1], sign * kz])
            s_hat = s_direction(k_order, background.azimuth)
            p_hat = p_direction(k_vector, s_hat).real
            found.append(
                Order(
                    side=side,
                    m=m,
                    n=n,
                    efficiency=float(np.vdot(amplitude, amplitude).real * kz / incident_power),
                    amplitude=(complex(amplitude @ s_hat) / scale, complex(amplitude @ p_hat) / scale),
                    direction=tuple(float(c) for c in k_vector / np.linalg.norm(k_vector)),
                    grazing=float(kz / (index * k0)),
                )
            )
    return found


def _absorption(
    model: Model, cell: _Cell, scattered: GridFunction, background: StackField, element_order: int
) -> float:
    """½ ω ε₀ ∫ Im ε ``|E|²`` over the cell outside the PML, over the incident power on the cell."""
    lossy = [r for r in regions_outside_pml(model) if complex(model.materials[r].permittivity).imag != 0]
    if not lossy:
        return 0.0
    density = loss_density(model, scattered + background.coefficient())
    absorbed = integrate_outside_pml(density, model, lossy, 2 * element_order + POWER_BONUS_ORDER)[0].real
    return float(background.k0**2 * absorbed / (_incident_power(background) * cell.area))


@dataclass(frozen=True)
class PMLReturn:
    """An order that the PML sends back with more than `PML_RETURN_WARNING` of its amplitude.

    Parameters
    ----------
    frequency : float
        In Hz.
    side : {"above", "below"}
        The PML it comes back from.
    m, n : int
        The order's indices.
    kz : complex
        Its k_z, in µm⁻¹: real for a travelling order, imaginary for an evanescent one.
    returned : float
        The share of its amplitude that comes back (`PMLSide.returned`).
    amplitude : float
        Its amplitude in the scattered field at the reference plane, over the incident wave's ``|E|``: 0 for an
        order the pattern does not excite.
    """

    frequency: float
    side: str
    m: int
    n: int
    kz: complex
    returned: float
    amplitude: float

    @property
    def error(self) -> float:
        """What comes back to the pattern, over the incident wave's ``|E|``: `amplitude` times `returned`."""
        return self.amplitude * self.returned

    @property
    def kind(self) -> str:
        """What the order is, in words."""
        if self.kz.imag > 0:
            return f"evanescent, decaying over {1 / self.kz.imag:.3g} µm"
        return f"travelling at k_z = {self.kz.real:.3g} µm⁻¹"


class PeriodicResponse(SweepResponse):
    """The response of a periodic cell to a plane wave (``driven.solve`` with an `Incidence`), per frequency.

    Parameters
    ----------
    model : Model
        The cell.
    wave : Incidence
        The plane wave.
    order : int
        Element order.
    frequencies : ndarray of float
        The frequencies, in Hz.
    k_parallel : ndarray of float, shape (frequencies, 2)
        The in-plane wavevector at each frequency, in µm⁻¹.
    phases : list of list of complex
        The Bloch phases of the periodic faces at each frequency.
    solutions : ndarray of complex, shape (free DOF, frequencies)
        E_s on the free DOF, in V/m.
    free_dofs : ndarray of int
        The free DOF (the same at every frequency).
    residuals : ndarray of float
        ``|(A − k₀²M) x − b| / |b|`` of each solve.
    orders : list of list of Order
        The travelling orders at each frequency, above and below.
    absorption : ndarray of float
        The absorptance at each frequency.
    info : dict
        ``seconds`` and ``factor_gb`` of each frequency.
    dispersive : bool, default False
        Whether each frequency was solved with the ε of the materials, and of the stack, at that frequency.
    """

    physics = "optics"

    def __init__(
        self,
        model: Model,
        wave: Incidence,
        order: int,
        frequencies: NDArray[np.floating],
        k_parallel: NDArray[np.floating],
        phases: list[list[complex]],
        solutions: NDArray[np.complexfloating],
        free_dofs: NDArray[np.integer],
        residuals: NDArray[np.floating],
        orders: list[list[Order]],
        absorption: NDArray[np.floating],
        info: dict,
        dispersive: bool = False,
    ) -> None:
        self.dispersive = dispersive
        self.model, self.wave, self.order = model, wave, order
        self.source = wave
        self.frequencies, self.k_parallel, self.phases = frequencies, k_parallel, phases
        self.solutions, self.free_dofs, self.residuals = solutions, free_dofs, residuals
        self.orders, self.absorption, self.info = orders, absorption, info

    @property
    def wavelengths(self) -> NDArray[np.floating]:
        """The vacuum wavelengths, in µm."""
        return 2 * np.pi / np.array([wavenumber(f) for f in self.frequencies])

    def _sum(self, side: str) -> NDArray[np.floating]:
        sums = np.array([sum(o.efficiency for o in found if o.side == side) for found in self.orders], dtype=float)
        # an absorbing half-space: nothing is measured there
        return np.where([stack.transparent(side) for stack in self._stacks()], sums, np.nan)

    def _stacks(self) -> list[Stack]:
        """The stack at each frequency."""
        stack = self.model.structure.stack
        return [stack.at(f) for f in self.frequencies] if self.dispersive else [stack] * len(self)

    @property
    def reflectance(self) -> NDArray[np.floating]:
        """ΣR: the share of the incident power in all orders on the side the wave comes from, per frequency."""
        return self._sum(self.wave.side)

    @property
    def transmittance(self) -> NDArray[np.floating]:
        """ΣT: the share in all orders on the other side, per frequency; nan when that half-space absorbs."""
        return self._sum("below" if self.wave.side == "above" else "above")

    @property
    def closed(self) -> bool:
        """Whether both half-spaces are transparent at every frequency, so that ΣR + ΣT + A = 1 (`balance`)."""
        return all(stack.transparent("above") and stack.transparent("below") for stack in self._stacks())

    @property
    def balance(self) -> NDArray[np.floating]:
        """ΣR + ΣT + A: 1 for an exact solution; nan when a half-space absorbs (what enters it is not counted)."""
        return self.reflectance + self.transmittance + self.absorption

    def _order(self, i: int, side: str, m: int, n: int) -> Order | None:
        return next((o for o in self.orders[i] if o.side == side and o.m == m and o.n == n), None)

    def efficiency(self, side: str, m: int = 0, n: int = 0) -> NDArray[np.floating]:
        """The efficiency of one order at each frequency.

        Parameters
        ----------
        side : {"above", "below"}
            Where it leaves.
        m, n : int, default 0
            Its indices.

        Returns
        -------
        ndarray of float
            Its share of the incident power; nan where it does not travel.
        """
        found = [self._order(i, side, m, n) for i in range(len(self))]
        return np.array([np.nan if o is None else o.efficiency for o in found])

    def amplitude(
        self, side: str, m: int = 0, n: int = 0, polarization: str | None = None
    ) -> NDArray[np.complexfloating]:
        """The complex amplitude of one order at each frequency: its E along its ŝ or p̂ over the incident ``|E|``.

        The phase is at the stack's outer interface on that side: the top of the pattern above, its bottom below.
        For a metasurface, the transmission phase of each meta-atom.

        Parameters
        ----------
        side : {"above", "below"}
            Where it leaves.
        m, n : int, default 0
            Its indices.
        polarization : {"s", "p"}, optional
            Which component. Default: the polarization of the incident wave, when it is s or p.

        Returns
        -------
        ndarray of complex
            The amplitude; nan where the order does not travel.

        Raises
        ------
        ValueError
            If no `polarization` is given and the incident wave is neither s nor p.
        """
        if polarization is None:
            polarization = self.wave.polarization_name
            if polarization not in ("s", "p"):
                raise ValueError(
                    f"The incident wave is {polarization}: give the component of the order, polarization='s' or 'p'."
                )
        index = {"s": 0, "p": 1}[polarization]
        found = [self._order(i, side, m, n) for i in range(len(self))]
        return np.array([np.nan if o is None else o.amplitude[index] for o in found])

    def field(self, i: int, total: bool = True) -> CoefficientFunction:
        """E at ``frequencies[i]``, in V/m.

        Parameters
        ----------
        i : int
            The index of the frequency.
        total : bool, default True
            The total field E_b + E_s; False: the scattered field E_s alone (a GridFunction).

        Returns
        -------
        ngsolve.CoefficientFunction or GridFunction
            The field. In the PML only E_s is meaningful.
        """
        space = optical_model_space(self.model, self.order, self.model.bloch_condition(self.k_parallel[i]))
        scattered = grid_function(space, self.solutions[:, i], self.free_dofs)
        if not total:
            return scattered
        return scattered + self.wave.background(self._stacks()[i], self.frequencies[i]).coefficient()

    def pml_returns(self) -> list[PMLReturn]:
        """The orders, travelling or evanescent, that the PML sends back with more than `PML_RETURN_WARNING`.

        The PML's share is estimated from its thickness and strength (`PMLSide`), at each frequency and on each
        transparent side with a Cartesian PML along z. Each such order's amplitude is then measured in the scattered
        field (the PML sees no other): `PMLReturn.error`, their product, is what comes back to the pattern.

        Returns
        -------
        list of PMLReturn
            Every such order at every frequency, the largest `error` first. An order the pattern does not excite
            is among them with an amplitude near 0.
        """
        stacks = self._stacks()
        sides = pml_sides(self.model, self.model.structure.stack)
        reciprocal = reciprocal_vectors(list(self.model.structure.lattice.values()))
        intorder = 2 * self.order + PROJECTION_BONUS_ORDER
        found = []
        for i, (frequency, k_par) in enumerate(zip(self.frequencies, self.k_parallel)):
            k0, stack = float(wavenumber(frequency)), stacks[i]
            candidates = []
            for side, pml in sides.items():
                if not stack.transparent(side):
                    continue
                medium = stack.index_of(side) * k0
                radius = np.hypot(medium, pml.decay_reach(PML_RETURN_WARNING))
                for m, n, k_order in lattice_orders(k_par, reciprocal, radius):
                    kz = z_wavenumber(medium**2 - k_order @ k_order)
                    returned = pml.returned(kz)
                    if returned > PML_RETURN_WARNING:
                        candidates.append((side, m, n, k_order, complex(kz), returned))
            if not candidates:
                continue
            scattered = self.field(i, total=False)
            incident = self.wave.background(stack, frequency).incident
            scale = np.sqrt(np.vdot(incident, incident).real)
            for side, m, n, k_order, kz, returned in candidates:
                amplitude = _scattered_amplitude(self.model, scattered, side, k_order, kz, intorder)
                share = float(np.linalg.norm(amplitude) / scale)
                found.append(PMLReturn(float(frequency), side, m, n, kz, returned, share))
        return sorted(found, key=lambda r: -r.error)

    def warn_if_pml_returns(self) -> None:
        """Warn when an order comes back from the PML with more than `PML_RETURN_WARNING` of the incident amplitude
        (`pml_returns`, their `error`)."""
        returns = [r for r in self.pml_returns() if r.error > PML_RETURN_WARNING]
        if not returns:
            return
        worst = returns[0]
        pml = pml_sides(self.model, self.model.structure.stack)[worst.side]
        strength = f"{pml.strength.imag:g}i" if pml.strength.real == 0 else f"{pml.strength:g}"
        warn(
            f"At {len(returns)} frequency/order pair(s) an order comes back from the PML with more than "
            f"{PML_RETURN_WARNING:g} of the incident amplitude: the most, {worst.error:.1e}, for order ({worst.m}, "
            f"{worst.n}) {worst.side} ({worst.kind}) at {worst.frequency / 1e12:.4g} THz, which the pattern excites "
            f"with {worst.amplitude:.2g} of the incident amplitude and the PML returns {worst.returned:.1e} of. The "
            f"orders and the energy balance are off by about that much there. The PML ({pml.thickness:g} µm at α = "
            f"{strength}) damps a travelling order by exp(-2 Im α k_z d) and an evanescent one not at all: a thicker "
            "one (metasurface.cell(pml=...)) helps an order at a small angle to the cell, or one that decays "
            "slowly; one that grazes the cell (a Rayleigh anomaly) is not damped by any."
        )

    def table(self) -> str:
        """The response as text: the mesh status, then R, T, A, their sum and the residual per frequency.

        Returns
        -------
        str
            The table, one line per frequency; ``!`` marks an energy balance off by more than `BALANCE_WARNING`.
        """
        unit = frequency_unit(self.frequencies, "optics")
        scale = FREQUENCY_UNITS[unit]
        lines = self.table_header(f"driven optics, periodic, element order {self.order}: {self.wave.description}")
        lines.append(
            f"  {'f (' + unit + ')':>14} {'λ (µm)':>9} {'orders':>6} {'R':>9} {'T':>9} {'A':>9} {'R+T+A':>9} "
            f"{'residual':>9}"
        )
        if not self.closed:
            lines.append(
                "  (a half-space absorbs: A is what the cell absorbs above the PMLs, and R + T + A is no check)"
            )
        rows = zip(
            self.frequencies,
            self.wavelengths,
            self.orders,
            self.reflectance,
            self.transmittance,
            self.absorption,
            self.balance,
            self.residuals,
        )
        for f, wavelength, orders, r, t, a, balance, residual in rows:
            mark = " !" if abs(balance - 1) > BALANCE_WARNING else ""
            lines.append(
                f"  {f / scale:>14.8g} {wavelength:>9.5f} {len(orders):>6d} {r:>9.5f} {t:>9.5f} {a:>9.5f} "
                f"{balance:>9.5f} {residual:>9.1e}{mark}"
            )
        return "\n".join(lines)

    def orders_table(self, i: int) -> str:
        """The travelling orders at one frequency, as text.

        Parameters
        ----------
        i : int
            The index of the frequency.

        Returns
        -------
        str
            One line per order: side, (m, n), θ, φ, efficiency, and the s and p amplitudes.
        """
        unit = frequency_unit(self.frequencies, "optics")
        lines = self.table_header(
            f"orders at {self.frequencies[i] / FREQUENCY_UNITS[unit]:.8g} {unit} (λ = {self.wavelengths[i]:.5f} µm): "
            f"{self.wave.description}"
        )
        lines.append(
            f"  {'side':>5} {'(m, n)':>8} {'θ (°)':>7} {'φ (°)':>7} {'efficiency':>10} {'s amplitude':>22} "
            f"{'p amplitude':>22}"
        )
        for o in self.orders[i]:
            theta, phi = o.angles
            s, p = o.amplitude
            lines.append(
                f"  {o.side:>5} {f'({o.m}, {o.n})':>8} {theta:>7.2f} {phi:>7.1f} {o.efficiency:>10.6f} "
                f"{s.real:>10.5f}{s.imag:>+10.5f}i {p.real:>10.5f}{p.imag:>+10.5f}i"
            )
        return "\n".join(lines)
