r"""Benchmark: a gold nanodisk on 15 and 50 nm silicon nitride membranes, after
Panais, Rouxel, Lascoux, Marguet, Maioli, Banfi, Vallée, Del Fatti & Crut, Nanoscale 16, 12071 (2024).

Their model (§2.2 and Methods §4.4): the model of Panais et al. 2023 (`panais2023`) with a Si₃N₄ membrane h_m = 15 or
50 nm thick, D_m = 2 µm across, its rim at the bath and its faces insulated; a gold disk D = 100 nm, h = 10 nm; c =
2.49 and 2.13 MJ/(m³ K), k_Au = 317, and the fitted k_m = 1 W/(m K), G = 150 MW/(m² K) for both thicknesses
(``SiliconNitride(thermal="panais2023")``). Their Eq. 1: a point source on the surface of a slab with insulated faces,
by images at z = 2n h_m, the product of a 2D Gaussian and a 1D theta function; the 3D regime (t^{-3/2}) gives way to
2D spreading at κ_m t ≈ h_m², 0.5 ns for 15 nm and 5 ns for 50 nm.

What is compared (``run``):

* **The membrane alone, exact** (pass/fail): a flash of 1 J spread evenly over the disk's footprint (radius a) on the
  top face of the bare membrane; at its centre Eq. 1 integrated over the footprint is
  (1/(ρc)) (1 - e^{-a²/(4κt)})/(πa²) × (1/h_m) (1 + 2 Σ e^{-n²π²κt/h_m²}), exact while the rim (1 µm away) has not
  been reached (e^{-R²/(4κt)} < 1e-20 at 10 ns).
* **Two routes** (pass/fail): the disk on 15 nm, its mean after one pulse by the reduced model against the inverse
  Laplace transform (``thermal.invert``).
* **Their FEM** (read off; pass/fail): Fig. 3c's Q_max, the disk's ΔT/ΔT₀ after one pulse, printed at 0.1, 1 and 10
  ns for both thicknesses; Fig. 3a's dashed curve (one pulse, 15 nm); Fig. 3b's solid curves, ΔT' = (T - T(0⁻))/(T(0⁺)
  - T(0⁻)) under the 80 MHz train, for 15 and 50 nm. Notes: the level before each pulse (Fig. 3a's solid curve), Fig.
  3b's dashed curves, and how far through the membrane's depth the temperature is even at 1 ns.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from . import BenchmarkReport, Comparison, nanoparticle, references
from . import panais2023 as base

if TYPE_CHECKING:
    from ..materials import SiliconNitride
    from ..model import Model
    from ..physics.thermal import ReducedThermal

CONDUCTANCE = 150e6  # W/(m² K)
THICKNESSES = (0.015, 0.05)  # µm
EXACT_TIMES = (0.1e-9, 0.3e-9, 1e-9, 3e-9, 10e-9)  # s
# Fig. 3c: Q_max, the disk's ΔT/ΔT₀ printed on the maps, at t in ns. At 15 nm and 1 ns their 0.34 is not what their
# own Fig. 3a's dashed curve gives there (0.316): that one is a note.
FIG3C = {0.015: {0.1: 0.72, 10.0: 0.1}, 0.05: {0.1: 0.72, 1.0: 0.23, 10.0: 0.03}}
FIG3C_ROUNDING = 0.005  # printed to two decimals
FIG3C_15NM_1NS = 0.34
# Fig. 3a, b read off at 400 dpi from the article's PDF (axes from their tick marks: 242.7 px a ns; Fig. 3a 552 px a
# unit, Fig. 3b 461 px a decade), each curve by its colour, the dashed ones only where both of a colour show; 1 px is
# 0.002 in Fig. 3a and 0.5% in Fig. 3b. Before 1 ns their measured traces lie over the curves of Fig. 3b.
FIG3A_SINGLE = {0.25: 0.5403, 0.5: 0.4099, 1.0: 0.3161, 1.5: 0.2745, 2.0: 0.2491, 2.5: 0.2237, 2.9: 0.2083}
FIG3A_TRAIN = {-0.06: 0.4991, 0.5: 0.7074, 1.0: 0.6594, 2.0: 0.6187, 2.9: 0.5942}  # with the train: notes
FIG3B_PRIMED = {
    0.015: {1.5: 0.2784, 2.0: 0.2421, 2.5: 0.2137, 2.9: 0.1943},
    0.05: {1.0: 0.2338, 1.5: 0.1627, 2.0: 0.1221, 2.5: 0.0983, 2.9: 0.0827},
}
FIG3B_DASHED = {0.015: {1.0: 0.2603, 2.0: 0.1855, 2.9: 0.1411}, 0.05: {1.0: 0.2068, 2.0: 0.1033, 2.9: 0.0642}}
LEVELS = base.LEVELS


def nitride() -> SiliconNitride:
    """Silicon nitride with Panais et al.'s fitted k = 1 W/(m K) and c = 2.13 MJ/(m³ K).

    Returns
    -------
    SiliconNitride
        The material.
    """
    from ..materials import SiliconNitride

    return SiliconNitride(thermal="panais2023")


def build_membrane(level: str, thickness: float) -> Model:
    """A quarter of the bare membrane, its top face split at the disk's footprint, mirrors x and y.

    Parameters
    ----------
    level : {"smoke", "full"}
        The element sizes and order (`LEVELS`).
    thickness : float
        The membrane's thickness h_m, in µm.

    Returns
    -------
    Model
        Region "membrane"; faces "outer" (the rim), "free" (the footprint, finer, among them), ``sym_x``, ``sym_y``.
    """
    from netgen.occ import Box, Cylinder, Glue, Pnt, Z

    from ..geom import primitives as P

    settings = LEVELS[level]
    radius, rim = base.DISK_D / 2, base.MEMBRANE_D / 2
    quarter = Box(Pnt(0, 0, -1), Pnt(1, 1, 1))
    column = Cylinder(Pnt(0, 0, -thickness), Z, radius, thickness) * quarter
    rest = (Cylinder(Pnt(0, 0, -thickness), Z, rim, thickness) - column) * quarter
    column.mat("membrane")
    column.maxh = settings["at_interface"] * base.DISK_D / 2  # √(κt) is 7 nm at 0.1 ns
    rest.mat("membrane")

    def distances(face) -> list[float]:
        return [np.hypot(v.p.x, v.p.y) for v in face.vertices]

    def footprint(face) -> bool:
        return abs(face.center.z) < 1e-12 and max(distances(face)) < radius * (1 + 1e-9)

    def on_the_rim(face) -> bool:
        return face.name == "free" and all(abs(r - rim) < 1e-9 for r in distances(face))

    shape = P.name_outside_faces(Glue([column, rest]), mirrors=("x", "y"), free="free")
    nanoparticle.mark_faces(
        shape, [(footprint, None, settings["at_interface"] * base.DISK_D), (on_the_rim, "outer", None)]
    )
    name = f"Panais 2024: a bare {thickness * 1e3:g} nm Si3N4 membrane"
    return nanoparticle.quarter_model(shape, {"membrane": nitride()}, settings["order"], rim / 4, name)


def patch_centre(thickness: float, times) -> np.ndarray:
    """The exact rise at the centre of the footprint after 1 J spread over it at t = 0, on an endless slab.

    Parameters
    ----------
    thickness : float
        The membrane's thickness h_m, in µm.
    times : array_like of float
        The times, in s.

    Returns
    -------
    ndarray of float
        T in K: (1/(ρc)) (1 - e^{-a²/(4κt)})/(πa²) × (1/h_m)(1 + 2 Σ_{n≥1} e^{-n²π²κt/h_m²}).
    """
    material = nitride()
    rho_c = material.volumetric_heat_capacity
    kappa = material.thermal.conductivity / rho_c
    a, h = base.DISK_D / 2 * 1e-6, thickness * 1e-6
    out = []
    for t in np.atleast_1d(np.asarray(times, dtype=float)):
        plane = -np.expm1(-(a**2) / (4 * kappa * t)) / (np.pi * a**2)
        n = np.arange(1, 400)
        depth = (1 + 2 * np.sum(np.exp(-(n**2) * np.pi**2 * kappa * t / h**2))) / h
        out.append(plane * depth / rho_c)
    return np.array(out)


def reduced_disk(level: str, thickness: float, backend: str = "auto") -> ReducedThermal:
    """The reduced model of the disk on a membrane of that thickness, heated evenly.

    Parameters
    ----------
    level : {"smoke", "full"}
        The mesh.
    thickness : float
        The membrane's thickness h_m, in µm.
    backend : str, default "auto"
        The direct solver.

    Returns
    -------
    ReducedThermal
        Its reduced model, over 1 kHz to 100 GHz.
    """
    model = base.build(level, thickness=thickness, membrane=nitride())
    return base.reduced(model, CONDUCTANCE, LEVELS[level]["order"], backend)


def _compare_bare_membrane(report: BenchmarkReport, level: str, order: int, backend: str, tolerance: float) -> None:
    """The bare membranes: the centre of the footprint after a flash spread over it, against Eq. 1 over it."""
    from ngsolve import IfPos, x, y, z

    from ..physics import thermal

    centre = (1e-6, 1e-6, -1e-6)  # µm: the footprint's centre is the quarter's corner; just inside it
    radius = base.DISK_D / 2
    on_footprint = IfPos(z + 1e-9, IfPos(radius**2 * (1 + 1e-9) - x**2 - y**2, 1.0, 0.0), 0.0)  # the top face only
    for thickness in THICKNESSES:
        bare = build_membrane(level, thickness)
        source = thermal.HeatSource(bare, surface={"free": on_footprint}, label="the footprint")
        reduced = thermal.reduce(
            bare, source, times=base.WINDOW, fixed=["outer"], order=order, quiet=True, backend=backend
        )
        times = np.array(EXACT_TIMES)
        ours = reduced.at(centre, nanoparticle.flash(), times)
        exact = patch_centre(thickness, times - nanoparticle.FLASH / 2)
        for t, a, b in zip(times, ours, exact):
            report.comparisons.append(
                Comparison(
                    f"bare {thickness * 1e3:g} nm: the footprint's centre at {t * 1e9:g} ns (K/J)",
                    a,
                    b,
                    tolerance,
                    "Eq. 1 over the footprint",
                )
            )
        report.notes[f"bare {thickness * 1e3:g} nm: unknowns; reduced model"] = (
            f"{reduced.info['unknowns']:,}; {len(reduced.rates)} vectors, error {reduced.error:.1e}"
        )


def _compare_routes(report: BenchmarkReport, thin: ReducedThermal, order: int, backend: str, tolerance: float) -> None:
    """The disk on the thin membrane: its mean after one pulse, reduced against the inverse Laplace transform."""
    nanoparticle.compare_with_laplace(
        report,
        thin,
        np.array([0.1e-9, 1e-9, 10e-9]),
        tolerance,
        f"{THICKNESSES[0] * 1e3:g} nm: the disk's mean at {{:g}} ns, reduced (K/J)",
        order,
        backend,
        fixed=["outer"],
        interfaces={"interface": CONDUCTANCE},
    )


def _compare_figure_3(report: BenchmarkReport, models: dict[float, ReducedThermal], tolerances: dict) -> None:
    """Fig. 3c's printed Q_max, Fig. 3a's curve after one pulse (thin), Fig. 3b's ΔT' under the train."""
    for thickness, values in FIG3C.items():
        paper = dict(sorted(values.items()))
        _, ours = base.train_curves(models[thickness], np.array(list(paper)) * 1e-9)
        nanoparticle.compare_figure(
            report,
            f"Fig. 3c: {thickness * 1e3:g} nm, Q_max at {{:g}} ns",
            ours,
            paper,
            [tolerances["figure_tol"] + FIG3C_ROUNDING / value for value in paper.values()],
            "Panais FEM (printed)",
        )
    thin = THICKNESSES[0]
    paper = dict(sorted(FIG3A_SINGLE.items()))
    _, ours = base.train_curves(models[thin], np.array(list(paper)) * 1e-9)
    nanoparticle.compare_figure(
        report,
        f"Fig. 3a: {thin * 1e3:g} nm, one pulse, ΔT/ΔT₀ at {{:g}} ns",
        ours,
        paper,
        tolerances["figure_tol"],
        "Panais FEM (read off)",
    )
    for thickness, values in FIG3B_PRIMED.items():
        paper = dict(sorted(values.items()))
        nanoparticle.compare_figure(
            report,
            f"Fig. 3b: {thickness * 1e3:g} nm, ΔT' under the train at {{:g}} ns",
            base.primed(models[thickness], np.array(list(paper)) * 1e-9),
            paper,
            tolerances["primed_tol"],
            "Panais FEM (read off)",
        )


def _note_figure_3(report: BenchmarkReport, models: dict[float, ReducedThermal]) -> None:
    """What of Fig. 3 is not compared: Q_max at 15 nm and 1 ns, the level under the train, the dashed curves; and
    how even the temperature is through the membrane's depth at 1 ns."""
    flash = nanoparticle.flash()
    thin = THICKNESSES[0]
    _, at1 = base.train_curves(models[thin], [1e-9])
    report.notes[f"Fig. 3c: {thin * 1e3:g} nm, Q_max at 1 ns: ours; theirs printed; their Fig. 3a's dashed curve"] = (
        f"{at1[0]:.3f}; {FIG3C_15NM_1NS}; {FIG3A_SINGLE[1.0]}"
    )
    for thickness, m in models.items():
        train, _ = base.train_curves(m, np.array([base.before_the_pulse(), 1e-9, 2.9e-9]))
        text = f"before {train[0]:.3f}, at 1 ns {train[1]:.3f}, at 2.9 ns {train[2]:.3f}"
        if thickness == thin:
            text += f" (theirs {FIG3A_TRAIN[-0.06]}, {FIG3A_TRAIN[1.0]}, {FIG3A_TRAIN[2.9]})"
        report.notes[f"{thickness * 1e3:g} nm under the train: ΔT/ΔT(0⁺)"] = text
        doubled = base.doubled_dc(m, np.array([base.before_the_pulse(), 1e-9, 2.9e-9]))
        report.notes[f"{thickness * 1e3:g} nm under the train, the zero-frequency term twice (`doubled_dc`)"] = (
            f"before {doubled[0]:.3f}, at 1 ns {doubled[1]:.3f}, at 2.9 ns {doubled[2]:.3f}"
        )
        dashed = dict(sorted(FIG3B_DASHED[thickness].items()))
        _, single = base.train_curves(m, np.array(list(dashed)) * 1e-9)
        report.notes[f"Fig. 3b's dashed curve, {thickness * 1e3:g} nm: theirs; ours after one pulse"] = ", ".join(
            f"{theirs} / {s:.3f} at {t:g} ns" for (t, theirs), s in zip(dashed.items(), single)
        )
        # through the depth at 1 ns, 0.1 µm beyond the disk's edge
        r = base.DISK_D / 2 + 0.1
        top = m.at((r, 1e-6, -1e-6), flash, [1e-9])[0]
        bottom = m.at((r, 1e-6, -thickness + 1e-6), flash, [1e-9])[0]
        report.notes[f"{thickness * 1e3:g} nm at 1 ns, 0.1 µm beyond the disk: the bottom face over the top"] = (
            f"{bottom / top:.3f}"
        )


def run(level: str = "smoke", backend: str = "auto") -> BenchmarkReport:
    """Panais 2024: the bare membrane against Eq. 1 over the footprint, two routes, Panais 2024's Fig. 3.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        Mesh, order and tolerances (LEVELS, references.toml).
    backend : str, default "auto"
        The direct solver.

    Returns
    -------
    BenchmarkReport
        The comparisons and notes listed in the module docstring.
    """
    settings, tolerances = LEVELS[level], references("panais2024")[level]
    order = settings["order"]
    report = BenchmarkReport("panais2024", level)
    _compare_bare_membrane(report, level, order, backend, tolerances["exact_rel_tol"])
    models = {thickness: reduced_disk(level, thickness, backend) for thickness in THICKNESSES}
    thin, thick = (models[thickness] for thickness in THICKNESSES)
    report.notes[f"unknowns ({', '.join(f'{thickness * 1e3:g}' for thickness in THICKNESSES)} nm)"] = (
        f"{thin.info['unknowns']:,}, {thick.info['unknowns']:,}"
    )
    _compare_routes(report, thin, order, backend, tolerances["routes_rel_tol"])
    _compare_figure_3(report, models, tolerances)
    _note_figure_3(report, models)
    return report
