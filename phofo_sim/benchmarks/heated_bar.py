r"""Benchmark: the temperature of a heated bar, against the exact solution.

A bar of length L and cross-section A, at T = 0 at both ends (x = ±L/2), insulated on its sides, heated uniformly
with q = P / (A L). Its temperature depends on x only, so the 1D solutions are exact in 3D::

    static:  T(x) = q (L²/4 - x²) / (2k),          peak q L² / (8k),   R_th = (1/V) ∫ T dV = L / (12 k A)
    driven:  -iΩ ρc_p T - k T'' = q  gives  T(x) = q / (-iΩ ρc_p) [1 - cosh(γx) / cosh(γL/2)],   γ² = -iΩ ρc_p / k
             and R_th(Ω), the mean of T, = q / (-iΩ ρc_p) [1 - tanh(γL/2) / (γL/2)]
    modes:   T_n = cos((2n + 1) π x / L), τ_n = ρ c_p L² / (k π² (2n + 1)²): the even ones (a source even in x
             drives only those; the model is the octant x, y, z > 0 with its three mirror planes, which are
             insulating for heat, the condition that keeps exactly the even modes)

The bar is 4 µm long and 0.5 x 0.44 µm in cross-section: the first 8 even modes are along x, before any mode varies
across. What this tests: the heat forms and their SI scaling on a µm mesh, T = 0 at "outer", insulating mirror
planes and free faces, the normalization of a source to 1 W over the mirror images (mass_factor 8), respond at
Ω = 0 and Ω > 0, and modes.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from ..materials import Silicon
from . import BenchmarkReport, Comparison, references

if TYPE_CHECKING:
    from numpy.typing import ArrayLike, NDArray

    from ..materials import Material
    from ..model import Model

LENGTH, WIDTH, THICKNESS = 4.0, 0.5, 0.44  # µm, the full bar
LEVELS = {
    "smoke": dict(order=3, element_size=0.25, n_modes=4),
    "full": dict(order=4, element_size=0.15, n_modes=6),
}
DRIVE_LENGTHS = 3.0  # Ω such that γ L / 2 has a magnitude of about 3: the field bends well inside the bar


def build_model(element_size: float, order: int, material: Material | None = None) -> Model:
    """The octant x, y, z > 0 of the bar, as a Model.

    Region "si", faces ``sym_x``, ``sym_y``, ``sym_z``, "outer" at x = L/2, "free" on its outer sides.

    Parameters
    ----------
    element_size : float
        The largest element size, in µm.
    order : int
        The order of the curved elements.
    material : Material, optional
        The material of the bar. Default: ``Silicon()``.

    Returns
    -------
    Model
        The model, with its three mirror planes.
    """
    from netgen.occ import OCCGeometry
    from ngsolve import Mesh

    from ..geom import primitives as P
    from ..mesh.meshing import preset
    from ..model import Model

    box = P.box((0, 0, 0), (LENGTH / 2, WIDTH / 2, THICKNESS / 2)).mat("si")
    P.name_outside_faces(box, mirrors=("x", "y", "z"), outer={"x": LENGTH / 2}, free="free")
    mesh = Mesh(OCCGeometry(box).GenerateMesh(maxh=element_size))
    mesh.Curve(order)
    material = material or Silicon()
    return Model.from_mesh(
        mesh, {"si": material}, mirrors=("x", "y", "z"), name="heated bar", settings=preset("medium", order=order)
    )


def exact(material: Material, omega: float = 0.0, x: ArrayLike | None = None) -> tuple[complex, np.ndarray]:
    """The exact thermal resistance and temperature of the full bar, for 1 W absorbed.

    Parameters
    ----------
    material : Material
        The material of the bar, with thermal constants.
    omega : float, default 0.0
        The angular frequency Ω of the heating, in rad/s; 0 for the static solution.
    x : array_like of float, optional
        The points along the bar, in µm. Default: the centre, x = 0.

    Returns
    -------
    r_th : float or complex
        R_th, the mean of T, in K/W: real for Ω = 0, complex otherwise.
    temperature : ndarray
        T(x) at the points `x`, in K/W.
    """
    k, rho_c = material.thermal.conductivity, material.volumetric_heat_capacity
    L, area = LENGTH * 1e-6, WIDTH * THICKNESS * 1e-12
    q = 1.0 / (area * L)
    x = np.zeros(1) if x is None else np.asarray(x) * 1e-6
    if omega == 0:
        return L / (12 * k * area), q * (L**2 / 4 - x**2) / (2 * k)
    gamma = np.sqrt(-1j * omega * rho_c / k)
    particular = q / (-1j * omega * rho_c)
    temperature = particular * (1 - np.cosh(gamma * x) / np.cosh(gamma * L / 2))
    return particular * (1 - np.tanh(gamma * L / 2) / (gamma * L / 2)), temperature  # R_th: the mean of T


def exact_taus(material: Material, n: int) -> NDArray[np.floating]:
    """The exact times τ_i = ρ c_p L² / (k π² (2i + 1)²) of the first `n` even thermal modes of the bar.

    Parameters
    ----------
    material : Material
        The material of the bar, with thermal constants.
    n : int
        How many modes.

    Returns
    -------
    ndarray of float
        The times in s, the longest first.
    """
    k, rho_c, L = material.thermal.conductivity, material.volumetric_heat_capacity, LENGTH * 1e-6
    return np.array([rho_c * L**2 / (k * np.pi**2 * (2 * i + 1) ** 2) for i in range(n)])


def drive_frequency(material: Material) -> float:
    """The drive frequency Ω at which ``|γ| L / 2 = DRIVE_LENGTHS``.

    Parameters
    ----------
    material : Material
        The material of the bar, with thermal constants.

    Returns
    -------
    float
        The angular frequency Ω, in rad/s.
    """
    k, rho_c = material.thermal.conductivity, material.volumetric_heat_capacity
    return (2 * DRIVE_LENGTHS / (LENGTH * 1e-6)) ** 2 * k / rho_c


def run(level: str = "smoke", material: Material | None = None, backend: str = "auto") -> BenchmarkReport:
    """The static and driven response and the thermal modes of the bar against the exact ones.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        Element order, element size and the number of thermal modes compared: 3, 0.25 µm and 4 at ``"smoke"``; 4,
        0.15 µm and 6 at ``"full"``. Also the tolerances.
    material : Material, optional
        The material of the bar. Default: ``Silicon()``.
    backend : str, default "auto"
        The direct solver of the response: ``"auto"`` or one of ``linalg.direct.BACKENDS``.

    Returns
    -------
    BenchmarkReport
        R_th and the temperature at three points, static and driven, and the times of the thermal modes, each against
        the exact one; the results under "response" and "modes".
    """
    from ..physics import thermal

    settings = LEVELS[level]
    tolerances = references("heated_bar")[level]
    model = build_model(settings["element_size"], settings["order"], material)
    material = model.materials["si"]
    source = thermal.uniform(model, ["si"])
    omega = drive_frequency(material)
    response = thermal.respond(model, source, omegas=[0.0, omega], order=settings["order"], quiet=True, backend=backend)
    tm = thermal.modes(model, n_modes=settings["n_modes"] + 2, source=source, order=settings["order"], quiet=True)

    report = BenchmarkReport("heated_bar", level)
    points = [0.0, 0.8, 1.6]  # µm along the axis
    for index, (label, w) in enumerate((("static", 0.0), ("driven", omega))):
        tol = tolerances["static_rel_tol" if w == 0 else "driven_rel_tol"]
        r_exact, t_exact = exact(material, w, points)
        r_ours = response.thermal_resistance(index)
        report.comparisons.append(Comparison(f"{label}: |R_th| (K/W)", abs(r_ours), abs(r_exact), tol, "exact"))
        if w:
            phase = np.angle(r_ours / r_exact)
            report.comparisons.append(Comparison("driven: phase of R_th against exact (rad)", phase, 0.0, tol))
        for x, t in zip(points, t_exact):
            ours = response.at((x, WIDTH / 4, THICKNESS / 4), index)
            report.comparisons.append(Comparison(f"{label}: |T| at x = {x} µm (K/W)", abs(ours), abs(t), tol, "exact"))
    taus = exact_taus(material, settings["n_modes"])
    for i, (ours, ref) in enumerate(zip(tm.taus[: settings["n_modes"]], taus)):
        report.comparisons.append(Comparison(f"τ_{i} (s)", float(ours), float(ref), tolerances["tau_rel_tol"], "exact"))
    modal = complex(model.mass_factor * (tm.load @ tm.temperature(0.0).vec.FV().NumPy()))
    source = "thermal.modes against thermal.respond: the even modes beyond the 1D ones carry no weight"
    ratio = abs(modal / response.thermal_resistance(0))
    report.comparisons.append(Comparison(f"static R_th from {len(tm)} modes / direct", ratio, 1.0, 0.02, source))
    report.notes = {
        "material": material.name,
        "unknowns": response.info["unknowns"],
        "Ω/2π (Hz)": f"{omega / 2 / np.pi:.4g}",
        "diffusion length at Ω (µm)": f"{material.thermal.diffusion_length(omega, material.density) * 1e6:.3g}",
        "residual of the static solve": f"{response.info['solves'][0]['residual']:.1e}",
        "largest mode residual": f"{tm.residuals.max():.1e}",
    }
    report.results = {"response": response, "modes": tm}
    return report
