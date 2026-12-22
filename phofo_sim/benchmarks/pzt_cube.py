r"""Benchmark: the modes of a fully electroded PZT-4 cube, shorted and open, against measurement.

A 20 mm cube of PZT-4, poled along z, with electrodes on its two faces normal to z (Boucher, Lagier & Maerfeld 1981;
Lerch 1990; the Abaqus and Ansys verification cases). With the electrodes shorted the modes are the resonances f_r,
with them open (floating, no net charge) the antiresonances f_a. Only the modes even about all three mid-planes
couple to the electrodes (the class "sss" here: the potential even in x and y and, e being odd under the z plane,
odd in z); the others are the same either way.

The model is an octant: mirror planes at x, y, z = 0, the top electrode on z = 10 mm, the bottom one the image of
it across the z plane (the potential odd there, so 0 V on the plane and -V on the image).

What is left against the measured frequencies is the constants. Those of the measured cube are not the handbook PZT-4's
(BENCHMARK_DATA.md, "PZT-4 cube"): the constants are Boucher's own (`boucher_pzt4`, as Ansys VM175 lists them). With
them the four frequencies are 2 % (the lower mode) and 0.2 % (the upper) from the measurement, and within 0.4 % of
Abaqus's converged quadratic elements (Benchmarks 1.8.1, C3D20E with 128 elements): 65.10, 88.14 / 79.81, 93.58 kHz here
against 65.1, 88.2 / 80.1, 93.7. Order 3 at 2.5 mm and order 4 at 1.5 mm agree to 2e-5.
"""

from __future__ import annotations

import time
from typing import TYPE_CHECKING

import numpy as np

from . import BenchmarkReport, Comparison, references
from .shared import name_octant_faces

if TYPE_CHECKING:
    from ..materials import Material
    from ..model import Model

HALF = 10000.0  # µm: half the 20 mm cube
COUPLED = {"x": "symmetric", "y": "symmetric", "z": "symmetric"}
WINDOW = (40e3, 110e3)  # Hz: the two breathing modes (65-94 kHz) and the coupled class's modes around them
SAME_MODE = 1e-6
"""Two frequencies, shorted and open, closer than this (relative) are one mode that does not move (`active_modes`):
the two solves differ by round-off there (1e-10 or less), while the breathing modes move by 5 % or more."""

LEVELS = {
    "smoke": dict(order=3, element_size=2500.0),
    "full": dict(order=4, element_size=1500.0),
}


def octant(material: Material, element_size: float) -> Model:
    """The octant of the cube, region "pzt": ``sym_x``, ``sym_y``, ``sym_z``, ``electrode_top`` and ``free``."""
    from netgen.occ import Box, OCCGeometry, Pnt, Z
    from ngsolve import Mesh

    from ..model import Model

    box = name_octant_faces(Box(Pnt(0, 0, 0), Pnt(HALF, HALF, HALF)).mat("pzt"))
    box.faces.Max(Z).name = "electrode_top"
    mesh = Mesh(OCCGeometry(box).GenerateMesh(maxh=element_size))
    return Model.from_mesh(mesh, {"pzt": material}, mirrors=("x", "y", "z"), nominal={"mechanics": 1e5}, name="cube")


def coupled_frequencies(
    model: Model, connection: str, window: tuple[float, float], order: int, backend: str = "auto"
) -> np.ndarray:
    """The frequencies (Hz) of the modes coupled to the electrodes in `window`, the top electrode `connection`."""
    from ..physics import mechanics, piezo

    electrodes = piezo.Electrodes({"top": ["electrode_top"]}, connection=connection, outer="insulating")
    modes = mechanics.solve(
        model, window=window, symmetry=COUPLED, order=order, quiet=True, piezoelectric=electrodes, backend=backend
    )
    return np.sort(modes.frequencies.real)


def boucher_pzt4() -> Material:
    """The PZT-4 of the measured cube (Boucher et al. Table 1, as Ansys VM175 lists it), poled along z.

    Its c66 (30 GPa) is measured on its own, not (c11 - c12) / 2 = 30.5 GPa.
    """
    from ..materials import Material
    from ..materials.tensors import hexagonal_piezoelectric, hexagonal_voigt_matrix

    return Material(
        "PZT-4 (Boucher)",
        6.0,
        density=7500.0,
        stiffness=hexagonal_voigt_matrix(13.2e10, 7.1e10, 7.3e10, 11.5e10, 2.6e10, c66=3.0e10),
        piezoelectric=hexagonal_piezoelectric(10.5, -4.1, 14.1),  # e15, e31, e33
        dielectric=np.diag([804.6, 804.6, 659.7]),  # ε^S relative
    )


def active_modes(shorted: np.ndarray, open_: np.ndarray, rel_tol: float = SAME_MODE) -> tuple[np.ndarray, np.ndarray]:
    """The modes that move when the electrodes are opened: those with no partner in the other list.

    Parameters
    ----------
    shorted, open_ : ndarray of float
        The frequencies of the coupled class with the electrodes shorted and open, in Hz.
    rel_tol : float, default SAME_MODE
        Two frequencies closer than this, relative, are one mode that stays put.

    Returns
    -------
    tuple of ndarray
        The shorted modes that move (the resonances) and the open ones (the antiresonances); every mode of a list
        when the other is empty.
    """

    def alone(these: np.ndarray, others: np.ndarray) -> np.ndarray:
        if not len(others):
            return np.asarray(these, dtype=float)
        return np.array([f for f in these if np.min(np.abs(others - f)) > rel_tol * f])

    return alone(shorted, open_), alone(open_, shorted)


def run(level: str = "smoke", material: Material | None = None, backend: str = "auto") -> BenchmarkReport:
    """The cube's two breathing modes, shorted (f_r) and open (f_a), against the measurement and Abaqus.

    The coupled class holds other modes that are the same either way (no net charge on the electrode); the breathing
    modes are those that move.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        The mesh.
    material : Material, optional
        Default `boucher_pzt4`.
    backend : str, default "auto"
        The direct solver.

    Returns
    -------
    BenchmarkReport
        f_r and f_a of the two modes against the measured values and Abaqus's (C3D20E, 128 elements).
    """
    reference = references("pzt_cube")
    settings = LEVELS[level]
    material = material or boucher_pzt4()
    model = octant(material, settings["element_size"])
    started = time.perf_counter()
    shorted = coupled_frequencies(model, "grounded", WINDOW, settings["order"], backend)
    open_ = coupled_frequencies(model, "floating", WINDOW, settings["order"], backend)
    resonances, antiresonances = active_modes(shorted, open_)
    report = BenchmarkReport("pzt_cube", level)
    for label, ours, measured, abaqus in (
        ("f_r", resonances, reference["resonance_kHz"], reference["abaqus_resonance_kHz"]),
        ("f_a", antiresonances, reference["antiresonance_kHz"], reference["abaqus_antiresonance_kHz"]),
    ):
        if len(ours) != len(measured):
            raise RuntimeError(f"{len(ours)} {label} modes moved between shorted and open, not {len(measured)}.")
        for k, (f, m, a) in enumerate(zip(ours / 1e3, measured, abaqus)):
            report.comparisons.append(
                Comparison(f"{label}, mode {k + 1}, measured (kHz)", f, m, reference["measured_rel_tol"], "measured")
            )
            report.comparisons.append(
                Comparison(f"{label}, mode {k + 1}, Abaqus (kHz)", f, a, reference["abaqus_rel_tol"], "Abaqus")
            )
    report.notes["coupled class, shorted"] = ", ".join(f"{f / 1e3:.3f}" for f in shorted) + " kHz"
    report.notes["coupled class, open"] = ", ".join(f"{f / 1e3:.3f}" for f in open_) + " kHz"
    report.notes["material"] = material.name
    report.notes["seconds"] = f"{time.perf_counter() - started:.1f}"
    return report
