"""Pieces that several benchmarks use: no case of its own.

The heat-in-time and nanoparticle benchmarks:

>>> shared.region_mean(model, response.temperature(0), "particle")    # the particle's mean rise, K/W
>>> with shared.StiffSolves("the isothermal rod") as stiff:           # solves of a material made extreme
...     reduced = thermal.reduce(model, source, ...)
>>> report.notes.update(stiff.note())

The piezoelectric wave cells (bulk_waves, surface_waves, plate_waves), the exact speeds as roots of a scan, the
octants of pzt_cube, pzt_disks and piezo_statics:

>>> cell = shared.wave_cell_frequencies(structure, 1.0, 12, 3, (f_low, f_high), piezoelectric=True)
>>> shared.bracketed_roots(determinant, trials, values, xtol=1e-10, count=1)

The sliced beams of Leijssen 2017 and La Gala 2022: the isotropic silicon of the 2017 paper's simulation, and the
rectangles of their supports:

>>> shared.isotropic_silicon(photoelastic=(-0.094, 0.017))
>>> shared.one_side(-1, 7.5, 8.3, -7.0, 7.0)      # from 7.5 to 8.3 µm left of the centre
"""

from __future__ import annotations

import time
import warnings
from typing import TYPE_CHECKING, NamedTuple

import numpy as np
from ngsolve import Integrate
from scipy.optimize import brentq

from ..materials import Constant, Isotropic
from ..messages import InaccurateSolveWarning

if TYPE_CHECKING:
    from collections.abc import Callable, Mapping
    from types import TracebackType
    from typing import Any

    from netgen.occ import TopoDS_Shape
    from ngsolve import CoefficientFunction
    from numpy.typing import ArrayLike, NDArray

    from ..materials import Material
    from ..model import Model, Structure
    from ..physics.piezo import Electrodes

STIFF_RESIDUAL = 1e-6  # the bound of StiffSolves: linalg.linear's FILM_RESIDUAL_LIMIT, for the same reason


class StiffSolves:
    """The linear solves of a model whose conductivity a benchmark makes extreme on purpose: a context manager.

    A sphere or rod made isothermal with 10³ to 10⁴ times its conductivity, or a piece that conducts 10⁷ times
    faster than it loses heat, has a matrix K whose round-off ``|K||x|`` is large against the load b. The residual
    ``|K x - b| / |b|`` of an accurate solve then grows in proportion to that conductivity (VALIDATION.md, "Review of
    the heat-in-time and nanoparticle code"), and passes ``linalg.linear.RESIDUAL_LIMIT`` (1e-8) at full level.
    Inside the block those warnings are held back and their residuals kept; every other warning is shown as usual,
    once. A residual above `bound` is an error: a matrix that is singular leaves 0.1 or more. One instance can
    hold several blocks, and keeps the residuals of all of them.

    Parameters
    ----------
    what : str
        The model, for the note and the error.
    bound : float, default STIFF_RESIDUAL
        The largest residual that is still the conductivity's doing.

    Attributes
    ----------
    residuals : list of float
        The residuals of the solves that warned, after the block.
    """

    def __init__(self, what: str, bound: float = STIFF_RESIDUAL) -> None:
        self.what, self.bound = what, bound
        self.residuals: list[float] = []

    def __enter__(self) -> StiffSolves:
        self._catch = warnings.catch_warnings(record=True)
        self._caught = self._catch.__enter__()
        warnings.simplefilter("always")
        return self

    def __exit__(
        self, kind: type[BaseException] | None, error: BaseException | None, trace: TracebackType | None
    ) -> None:
        self._catch.__exit__(kind, error, trace)
        shown = set()
        for caught in self._caught:
            if isinstance(caught.message, InaccurateSolveWarning):
                self.residuals.append(float(caught.message.residual))
                continue
            key = (caught.category, str(caught.message), caught.filename, caught.lineno)
            if key not in shown:
                shown.add(key)
                warnings.warn_explicit(caught.message, caught.category, caught.filename, caught.lineno)
        if kind is None and self.residuals and not max(self.residuals) <= self.bound:
            raise RuntimeError(
                f"{self.what}: a linear solve left |A x - b| / |b| = {max(self.residuals):.1e}, above the "
                f"{self.bound:.0e} that its conductivity explains. The matrix may be singular."
            )

    def note(self) -> dict[str, str]:
        """The note for a report: how many solves passed the solver's limit, and by how much.

        Returns
        -------
        dict of str to str
            One entry, to add to ``BenchmarkReport.notes``.
        """
        from ..linalg.linear import RESIDUAL_LIMIT

        found = f"{len(self.residuals)}, the largest {max(self.residuals):.1e}" if self.residuals else "none"
        return {
            f"{self.what}: solves with |A x - b| / |b| above {RESIDUAL_LIMIT:.0e} "
            f"(the conductivity's; an error above {self.bound:.0e})": found
        }


def region_mean(model: Model, field: CoefficientFunction, region: str = "particle") -> float:
    """The mean of the real part of a field over a region of the meshed part.

    Parameters
    ----------
    model : Model
        The meshed structure.
    field : ngsolve.CoefficientFunction
        The field, such as ``response.temperature(0)``.
    region : str, default "particle"
        The region.

    Returns
    -------
    float
        ∫ Re(field) dV / ∫ dV over the region.
    """
    where = model.mesh.Materials(region)
    return float(np.real(Integrate(field, model.mesh, definedon=where)) / Integrate(1.0, model.mesh, definedon=where))


def region_mean_complex(model: Model, field: CoefficientFunction, region: str = "particle") -> complex:
    """The mean of a complex field over a region of the meshed part (a response at a frequency).

    Parameters
    ----------
    model : Model
        The meshed structure.
    field : ngsolve.CoefficientFunction
        The field, such as ``response.temperature(i)`` at Ω ≠ 0.
    region : str, default "particle"
        The region.

    Returns
    -------
    complex
        ∫ field dV / ∫ dV over the region.
    """
    where = model.mesh.Materials(region)
    return complex(Integrate(field, model.mesh, definedon=where)) / Integrate(1.0, model.mesh, definedon=where)


# ------------------------------------------------------------------------------- the piezoelectric wave cells


class CellFrequencies(NamedTuple):
    """The modes of a wave cell at one wavevector: their frequencies (Hz, rising), the mesh's elements, and the
    seconds the solve took (meshing not included)."""

    frequencies: NDArray[np.floating]
    elements: int
    seconds: float


def wave_cell_frequencies(
    structure: Structure,
    wavelength: float,
    points_per_wavelength: float,
    order: int,
    window: tuple[float, float],
    symmetry: Mapping[str, str] | None = None,
    piezoelectric: bool | Electrodes = True,
    backend: str = "auto",
) -> CellFrequencies:
    """The modes of a periodic cell at the Bloch wavevector k = 2π/λ along x: the cells of bulk_waves, surface_waves
    and plate_waves.

    The cell is meshed at the "smoke" preset with `points_per_wavelength` of the slowest sound wave at its nominal
    frequency and no coarsening, then solved by ``bloch.solve`` with the coupled potential.

    Parameters
    ----------
    structure : Structure
        The cell, with its nominal mechanical frequency.
    wavelength : float
        λ, in µm.
    points_per_wavelength : float
        The mesh's points per acoustic wavelength.
    order : int
        The element order.
    window : (float, float)
        The frequencies to look between, in Hz.
    symmetry : dict, optional
        The class of the mirror planes, as for ``bloch.solve``; default none.
    piezoelectric : bool or Electrodes, default True
        As for ``bloch.solve``: True for a cell without electrodes.
    backend : str, default "auto"
        The direct solver.

    Returns
    -------
    CellFrequencies
        The frequencies in the window, rising, the elements and the seconds of the solve.
    """
    from ..solve.eigen import bloch

    model = structure.mesh(
        "smoke", quiet=True, points_per_wavelength={"mechanics": points_per_wavelength}, coarsening=False
    )
    started = time.perf_counter()
    bands = bloch.solve(
        model,
        k=[(2 * np.pi / wavelength, 0.0, 0.0)],
        physics="mechanics",
        symmetry=symmetry,
        window=window,
        order=order,
        quiet=True,
        piezoelectric=piezoelectric,
        backend=backend,
    )
    return CellFrequencies(np.sort(bands.all_frequencies()[0]), model.mesh.ne, time.perf_counter() - started)


def bracketed_roots(
    function: Callable[[float], float],
    trials: NDArray[np.floating],
    values: NDArray[np.floating],
    xtol: float,
    count: int | None = None,
    nearest: float | None = None,
) -> list[float]:
    """The roots of a real function where its sampled values change sign, each found by ``brentq``.

    The scan stops at the first NaN among `values` (where the function is not defined any more: above the slowest
    bulk wave for a surface wave's determinant).

    Parameters
    ----------
    function : callable
        The function of one real number.
    trials : ndarray of float
        The points it was sampled at, rising.
    values : ndarray of float
        Its values there.
    xtol : float
        The absolute tolerance of each root.
    count : int, optional
        Stop after this many roots, from the lowest; default all.
    nearest : float, optional
        Only the root of the sign change nearest this point.

    Returns
    -------
    list of float
        The roots, rising (one with `nearest`); empty if the values never change sign.
    """
    undefined = np.flatnonzero(np.isnan(values))
    end = undefined[0] if len(undefined) else len(values)
    changes = np.flatnonzero(np.diff(np.sign(values[:end])) != 0)
    if nearest is not None and len(changes):
        changes = changes[[np.argmin(np.abs(trials[changes] - nearest))]]
    roots = []
    for i in changes:
        roots.append(brentq(function, trials[i], trials[i + 1], xtol=xtol))
        if count is not None and len(roots) == count:
            break
    return roots


def velocity_k2(v_open: float, v_short: float) -> float:
    """The coupling of a wave from its speeds with the surface open and shorted: K² = 2 (v_open - v_short) / v_open."""
    return 2 * (v_open - v_short) / v_open


def set_constant(material: Material, attribute: str, value: object, constant: str, shown: object, source: str) -> None:
    """Change a value of a material that its constructor does not take, and its entry in ``material.constants``.

    A value set on its own (``material.density = ...``) is what the solvers use, but `Material.summary` and the run
    records would still show the constructor's value and source.

    Parameters
    ----------
    material : Material
        The material, changed in place.
    attribute : str
        The attribute, e.g. ``"density"``.
    value : object
        Its new value.
    constant : str
        The name of its entry in ``material.constants``, as `Material.summary` prints it.
    shown : object
        The value that entry shows.
    source : str
        Where the new value comes from.

    Raises
    ------
    ValueError
        If the material has no such entry.
    """
    if not any(c.name == constant for c in material.constants):
        raise ValueError(f"{material.name} has no constant {constant!r}.")
    setattr(material, attribute, value)
    material.constants = [
        Constant(c.name, shown, c.unit, source) if c.name == constant else c for c in material.constants
    ]


def name_octant_faces(shape: TopoDS_Shape) -> TopoDS_Shape:
    """Name the faces of an octant (a body in x, y, z ≥ 0 against its three mirror planes): ``sym_x``, ``sym_y`` and
    ``sym_z`` on the planes, ``free`` on every other face (the caller then names its electrodes or loads).

    Parameters
    ----------
    shape : netgen.occ shape
        The octant, changed in place.

    Returns
    -------
    netgen.occ shape
        The same shape.
    """
    from netgen.occ import X, Y, Z

    for face in shape.faces:
        face.name = "free"
    shape.faces.Min(X).name, shape.faces.Min(Y).name, shape.faces.Min(Z).name = "sym_x", "sym_y", "sym_z"
    return shape


# ------------------------------------------------------------------------------------- the piezo device benchmarks
# The missing band edges and the density of the moving solids.


def or_nan(value: float | None) -> float:
    """A value that may be missing (a band edge that is not there) as a number: nan for None."""
    return np.nan if value is None else value


def edges_or_nan(edges: tuple[float | None, float | None] | None) -> tuple[float, float]:
    """A gap's (low, high) edges, either of which (or the whole gap) may be missing, as numbers: nan for None."""
    low, high = (None, None) if edges is None else edges
    return or_nan(low), or_nan(high)


def moving_density(model: Model) -> CoefficientFunction:
    """ρ of the model's moving solids as a coefficient function, 0 elsewhere (kg/m³): the weight of ∫ ρ ``|u|²``."""
    return model.mesh.MaterialCF({r: model.materials[r].density for r in model.moving_regions()}, default=0)


# --- the sliced beams of Leijssen 2017 and La Gala 2022


def isotropic_silicon(
    photoelastic: tuple[float, float] | None = None, film_stress: ArrayLike | Callable[[Any], Any] | None = None
) -> Isotropic:
    """Silicon as in the simulation of Leijssen 2017: isotropic, E = 170 GPa, ν = 0.28, ρ = 2329 kg/m³.

    And ε = 11.7. The material there also holds n = 3.48, but the wave equation is set to take the relative
    permittivity, so 11.7 is what the optics used. For comparing with that simulation only: 11.7 is silicon's static
    permittivity, not that at 1.55 µm. For a device of your own take ``Silicon()``, whose constants are measured ones.

    Parameters
    ----------
    photoelastic : (float, float), optional
        The constants (p11, p12) for g0's photoelastic part (`Isotropic`); the simulation has none, so the default is
        none.
    film_stress : float, array_like of 6 float or callable, optional
        The device layer's stress before release (Pa, tensile positive; `Isotropic`), for ``mechanics.release``.

    Returns
    -------
    Isotropic
        The silicon of the simulation.
    """
    return Isotropic(
        "Si (isotropic)",
        permittivity=11.7,
        E=170e9,
        nu=0.28,
        rho=2329,
        source="the simulation of Leijssen 2017",
        photoelastic=photoelastic,
        film_stress=film_stress,
    )


def one_side(side: int, x_from: float, x_to: float, y_low: float, y_high: float) -> tuple[float, float, float, float]:
    """The rectangle (x_low, y_low, x_high, y_high) from x_from to x_to on one side (side = ±1) of the centre.

    Parameters
    ----------
    side : {-1, 1}
        The side of the centre: -1 for x < 0, 1 for x > 0.
    x_from : float
        Where the rectangle starts, as a distance from the centre along x.
    x_to : float
        Where it ends, as a distance from the centre along x.
    y_low : float
        Its lower edge in y.
    y_high : float
        Its upper edge in y.

    Returns
    -------
    tuple of 4 float
        The rectangle (x_low, y_low, x_high, y_high), in the unit of the arguments.
    """
    x0, x1 = sorted((side * x_from, side * x_to))
    return (x0, y_low, x1, y_high)
