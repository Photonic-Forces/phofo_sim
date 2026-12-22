r"""Benchmark: piezoelectrically stiffened bulk waves, in a periodic cell against the Christoffel equation.

A plane wave along n in an infinite piezoelectric crystal carries the potential that keeps D · n = 0 (no free
charge, its field along n). Eliminating it stiffens the Christoffel matrix (`materials.stiffened_christoffel_matrix`):

.. math::
    \Gamma_{ik} = c_{ijkl} n_j n_l + \frac{\gamma_i \gamma_k}{\varepsilon_0\, n \cdot \varepsilon_r n}, \qquad
    \gamma_i = e_{jil} n_j n_l,

and ρ v² are its eigenvalues: one quasi-longitudinal and two quasi-shear waves for each direction. The cell is
periodic in all three directions, λ/8 along the wave (x, the crystal turned so that n lies along x) at the Bloch
phase of k = 2π/λ, and λ/10 across it at phase 1, so that only plane waves along x fit below the folded ones (at 7k
and more). Its three lowest modes are compared with the three speeds.

The cases stiffen different waves: LiNbO3 along its z axis (the longitudinal wave, c33 + e33²/ε33), along y and x
(shear and longitudinal waves together, through e15, e22 and c14), GaAs along [111] (the longitudinal wave, by
e14), AlN at 45° from c (all three mixed). A crystal without coupling along n (GaAs along [100]) is in the tests.

What this tests: e, ε^S and their rotations, the Voigt bookkeeping of the coupling, and a potential with Bloch phases
and no electrode at all.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np

from ..materials import (
    AluminiumNitride,
    GaAs,
    LithiumNiobate,
    christoffel_matrix,
    stiffened_christoffel_matrix,
)
from . import BenchmarkReport, Comparison, references
from .shared import wave_cell_frequencies

if TYPE_CHECKING:
    from collections.abc import Callable, Sequence

    from numpy.typing import NDArray

    from ..materials import Material
    from ..model import Structure

WAVELENGTH = 1.0  # µm

LEVELS = {
    "smoke": dict(order=3, points_per_wavelength=12),
    "full": dict(order=3, points_per_wavelength=30),
}


def _along_x(direction: Sequence[float]) -> NDArray[np.floating]:
    """A rotation that takes the crystal direction `direction` to the simulation's x (rows: simulation axes)."""
    n = np.asarray(direction, dtype=float)
    n = n / np.linalg.norm(n)
    helper = np.array([0.0, 0.0, 1.0]) if abs(n[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
    y = np.cross(helper, n)
    y /= np.linalg.norm(y)
    return np.array([n, y, np.cross(n, y)])


@dataclass(frozen=True)
class Case:
    """A crystal turned so that the wave runs along x."""

    label: str
    material: Callable[[], Material]


CASES = {
    "linbo3_z": Case("LiNbO3 along z", lambda: LithiumNiobate(rotation=_along_x([0, 0, 1]))),
    "linbo3_y": Case("LiNbO3 along y", lambda: LithiumNiobate(rotation=_along_x([0, 1, 0]))),
    "linbo3_x": Case("LiNbO3 along x", lambda: LithiumNiobate(rotation=_along_x([1, 0, 0]))),
    "gaas_111": Case("GaAs along [111]", lambda: GaAs(stiffness="cubic", rotation=_along_x([1, 1, 1]))),
    "aln_45": Case("AlN at 45° from c", lambda: AluminiumNitride(rotation=_along_x([1, 0, 1]))),
}


def exact_speeds(material: Material) -> NDArray[np.floating]:
    """The three bulk-wave speeds along x, stiffened (m/s), rising."""
    return np.sqrt(np.linalg.eigvalsh(stiffened_christoffel_matrix(material, [1.0, 0.0, 0.0])) / material.density)


def cell(material: Material, top: float) -> Structure:
    """The periodic cell λ/8 × λ/10 × λ/10, region "crystal"; `top` the highest frequency compared (Hz)."""
    from netgen.occ import Box, Pnt

    from ..geom import primitives as P
    from ..model import Structure

    a, b = WAVELENGTH / 8, WAVELENGTH / 10
    shape = Box(Pnt(-a / 2, 0, 0), Pnt(a / 2, b, b)).mat("crystal")
    periodic = {"x": a, "y": b, "z": b}
    P.name_outside_faces(shape, periodic=periodic)
    return Structure(shape, {"crystal": material}, periodic=periodic, nominal={"mechanics": top}, name="bulk cell")


def cell_speeds(material: Material, level: str = "smoke", backend: str = "auto") -> tuple[NDArray[np.floating], dict]:
    """The modes of the cell at k = 2π/λ along x between half the slowest bulk wave and 1.2 times the fastest, as
    speeds (m/s): the three bulk waves, when the cell is right.

    Parameters
    ----------
    material : Material
        The crystal, turned so that the wave runs along x.
    level : {"smoke", "full"}, default "smoke"
        The mesh (`LEVELS`).
    backend : str, default "auto"
        The direct solver.

    Returns
    -------
    ndarray of float
        The speeds, rising.
    dict
        Elements and seconds.
    """
    settings = LEVELS[level]
    exact = exact_speeds(material)
    to_hz = 1 / (WAVELENGTH * 1e-6)
    window = (0.5 * exact[0] * to_hz, 1.2 * exact[-1] * to_hz)
    found = wave_cell_frequencies(
        cell(material, exact[-1] * to_hz), WAVELENGTH, settings["points_per_wavelength"], settings["order"], window,
        backend=backend,
    )  # fmt: skip
    speeds = found.frequencies / to_hz
    return speeds, {"elements": found.elements, "seconds": found.seconds}


def run(level: str = "smoke", cases: Sequence[str] | None = None, backend: str = "auto") -> BenchmarkReport:
    """The three bulk waves of each case in the cell against the stiffened Christoffel equation.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        The mesh and the tolerance.
    cases : sequence of str, optional
        Keys of `CASES`; default all.
    backend : str, default "auto"
        The direct solver.

    Returns
    -------
    BenchmarkReport
        Per case the number of waves in the window against three, and the three speeds; how much each is stiffened
        (a note).
    """
    tolerance = references("bulk_waves")[level]["speed_rel_tol"]
    report = BenchmarkReport("bulk_waves", level)
    for key in cases or CASES:
        case = CASES[key]
        material = case.material()
        exact = exact_speeds(material)
        plain = np.sqrt(np.linalg.eigvalsh(christoffel_matrix(material, [1.0, 0.0, 0.0])) / material.density)
        ours, info = cell_speeds(material, level, backend)
        report.comparisons.append(
            Comparison(f"{case.label}: waves in the window", len(ours), len(exact), 0.0, "Christoffel")
        )
        for i, (v, ref) in enumerate(zip(ours, exact)):  # a missing or extra wave fails as the count above
            report.comparisons.append(Comparison(f"{case.label}: wave {i} (m/s)", v, ref, tolerance, "Christoffel"))
        stiffening = ", ".join(f"{100 * (v / p - 1):+.3f}%" for v, p in zip(exact, plain))
        report.notes[case.label] = (
            f"each speed against the same rank without e: {stiffening}; {info['elements']} elements, "
            f"{info['seconds']:.1f} s"
        )
    return report
