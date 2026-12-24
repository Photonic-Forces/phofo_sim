r"""Benchmark: the photothermal force on the breathing mode of the GaAs microdisk of Primo et al., APL Photonics 6,
086101 (2021), recomputed from their data, Zenodo 5076558 (BENCHMARK_DATA.md).

A GaAs disk (R = 6 µm, t = 250 nm) on an Al0.7Ga0.3As pedestal (R_ped = 0.75 µm, 2 µm tall), as a wedge of 180°/m
(geom.disk.pedestal_wedge): the exact 3D equivalent of their axisymmetric model of order m. The heat of the
whispering-gallery mode, its temperature, and the force on the 230 MHz breathing mode, total and split into the
volume and the surface parts (Fig. 2a), with their κ_abs/2π = 965 MHz and ω_l/2π = 193 THz.

``run_thermal("smoke")``
    τ₁ of the slowest thermal mode (2.676 µs): no optics, seconds.
``run("smoke")``
    The force on the breathing mode against Fig. 2a: about a minute.

What is compared: f_pt · x_zpf, with Primo's 33.25i fN x 5.778e-16 m. The force per photon depends on how the mode
is normalized; this product does not (both scale inversely with the amplitude of the point the normalization
picks). It is taken for the mode whose rim moves outwards (u_r > 0: a mode's sign is arbitrary). g0 on the oblique
wedge planes is not available (physics/optomechanics/g0.py), so f_pt/ħG_x is not compared directly.

Not as in the paper (and so the tolerances):

* the pedestal is a cylinder; Primo's is the arc of an isotropic undercut (rUnder = 9.25 µm), wider at its foot;
* no substrate: the pedestal's foot is at the bath temperature and clamped (the substrate adds about 4% to the
  thermal resistance, and its mechanical PML is not modelled);
* n = 3.37 for GaAs (Primo's value is in the model file, not read): it picks m, not the force.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from ..materials import Material, algaas_primo2021, isotropic_stiffness, lame_to_young
from ..materials.base import Constant
from ..materials.gallium_arsenide import GAAS_THERMAL_SETS, PRIMO
from . import BenchmarkReport, Comparison, references

if TYPE_CHECKING:
    from ..model import Model, Structure
    from ..results import Mode, ModeSet

RADIUS, THICKNESS, PEDESTAL_RADIUS, PEDESTAL_HEIGHT = 6.0, 0.25, 0.75, 2.0
OMEGA_L = 2 * np.pi * 193e12
KAPPA_ABS = 0.673698 * 9e9  # 1/s, the notebook's
X_ZPF = 5.778293775184172e-16  # m, RP_1st.txt
M_CANDIDATES = (60, 61, 62)  # the azimuthal orders near 193 THz with n = 3.37 (m = 63: 199.5 THz)
BREATHING_NEAR = 230e6
WHISPERING = {"a": "pmc", "b": "pmc"}  # the optical class of the whispering-gallery mode
AXISYMMETRIC = {"a": "symmetric", "b": "symmetric"}  # the mechanical class of the breathing mode
LEVELS = {"smoke": dict(preset="smoke"), "full": dict(preset="medium")}


def gaas() -> Material:
    """GaAs as Primo et al. simulate it: isotropic, Lamé 53.5 and 32.25 GPa, ρ = 5317.6 kg/m³, their thermal set.

    Returns
    -------
    Material
        The GaAs of the disk, with n = 3.37.
    """
    E, nu = lame_to_young(53.5e9, 32.25e9)
    return Material(
        "GaAs (Primo 2021, isotropic)",
        permittivity=3.37**2,
        density=5317.6,
        stiffness=isotropic_stiffness(E, nu),
        constants=[
            Constant("refractive index n", 3.37, "", "GaAs() at 1.55 µm (Primo's is in the model file, not read)"),
            Constant("density", 5317.6, "kg/m³", PRIMO),
            Constant("E, nu (from Lamé 53.5, 32.25 GPa)", (E, nu), "Pa, -", PRIMO),
        ],
        thermal=GAAS_THERMAL_SETS["primo2021"],
    )


def structure(m: int) -> Structure:
    """The disk on its pedestal as a wedge of 180°/m, as a Structure.

    Parameters
    ----------
    m : int
        The azimuthal order that sets the wedge's angle, 180°/m.

    Returns
    -------
    Structure
        The wedge of ``disk.pedestal_wedge``: the GaAs of `gaas` on the pedestal of ``algaas_primo2021()``.
    """
    from ..geom import disk

    design = disk.PedestalDisk(RADIUS, THICKNESS, PEDESTAL_RADIUS, PEDESTAL_HEIGHT, name="Primo 2021 disk")
    return disk.pedestal_wedge(design, m=m, material=gaas(), pedestal_material=algaas_primo2021())


def run_thermal(level: str = "smoke", m: int = 2) -> BenchmarkReport:
    """The time τ₁ of the slowest thermal mode (axisymmetric: any wedge holds it), against Primo's 2.676 µs.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        The mesh preset and the tolerances: ``"smoke"``, or ``"full"``, the "medium" mesh.
    m : int, default 2
        The wedge is 180°/m wide.

    Returns
    -------
    BenchmarkReport
        The one comparison, of τ₁, with τ₂ and τ₃ as a note.
    """
    from ..physics import thermal

    ref = references("primo2021_disk")
    model = structure(m).mesh(LEVELS[level]["preset"], quiet=True)
    tm = thermal.modes(model, n_modes=3, quiet=True)
    report = BenchmarkReport("primo2021_disk (thermal)", level)
    tau_1, tolerance = ref["tau_thermal_us"][0], ref[level]["tau_rel_tol"]
    report.comparisons.append(
        Comparison("τ_1 (µs)", tm.taus[0] * 1e6, tau_1, tolerance, "Thermal_mode_analysis_1st.txt")
    )
    report.notes = {
        "thermal unknowns": tm.info["unknowns"],
        "τ_2, τ_3 (ns)": f"{tm.taus[1] * 1e9:.1f}, {tm.taus[2] * 1e9:.1f}",
    }
    return report


def whispering_gallery(model: Model, quiet: bool = True) -> ModeSet:
    """The highest-Q optical mode near 193 THz (the cos(mφ) standing wave: PMC on both planes).

    Parameters
    ----------
    model : Model
        The meshed wedge (`structure`).
    quiet : bool, default True
        No progress lines.

    Returns
    -------
    ModeSet
        That one mode: the one of the highest Q between 170 and 230 THz.
    """
    from ..physics import optics

    modes = optics.solve(model, window=(170e12, 230e12), n_modes=30, symmetry=WHISPERING, q_min=0, quiet=quiet)
    return modes.highest_q()


def rim_point(model: Model) -> tuple[float, tuple[float, float, float]]:
    """The point near the rim where the radial motion is read: in the middle of the wedge, at 0.98 of the radius.

    Parameters
    ----------
    model : Model
        The meshed wedge (`structure`).

    Returns
    -------
    angle : float
        The azimuth of the point, half the wedge's angle, in rad.
    point : tuple of 3 float
        The point (x, y, z), in µm.
    """
    angle = np.pi / model.structure.recipe["m"] / 2
    return angle, (0.98 * RADIUS * np.cos(angle), 0.98 * RADIUS * np.sin(angle), THICKNESS / 2)


def radial_at_rim(model: Model, mode: Mode) -> complex:
    """The radial displacement u_r at the rim (complex: the mode's phase is arbitrary).

    Parameters
    ----------
    model : Model
        The meshed wedge (`structure`).
    mode : Mode
        A mechanical mode.

    Returns
    -------
    complex
        The value u_r of the mode's field at `rim_point`.
    """
    angle, rim = rim_point(model)
    u = np.asarray(mode.vector()(model.mesh(*rim)))
    return complex(u[0] * np.cos(angle) + u[1] * np.sin(angle))


def breathing(model: Model, quiet: bool = True) -> ModeSet:
    """The mode near 230 MHz that moves the rim most radially (both planes symmetric: axisymmetric modes).

    Parameters
    ----------
    model : Model
        The meshed wedge (`structure`).
    quiet : bool, default True
        No progress lines.

    Returns
    -------
    ModeSet
        That one mode: the one with the largest ``|u_r|`` at the rim for its largest displacement.
    """
    from ..physics import mechanics
    from ..physics.optomechanics.g0 import largest_displacement

    modes = mechanics.solve(model, near=BREATHING_NEAR, n_modes=8, symmetry=AXISYMMETRIC, q_min=0, quiet=quiet)
    best = max(
        range(len(modes)),
        key=lambda i: abs(radial_at_rim(model, modes[i])) / largest_displacement(model.mesh, modes[i].field),
    )
    return modes[best : best + 1]


def run(level: str = "smoke", quiet: bool = True) -> BenchmarkReport:
    """The force per photon on the breathing mode (total, volume, surface) against Fig. 2a, as f_pt x_zpf.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        The mesh preset and the tolerances: ``"smoke"``, or ``"full"``, the "medium" mesh.
    quiet : bool, default True
        No progress lines.

    Returns
    -------
    BenchmarkReport
        The imaginary part of the total force, of its volume part and of its surface part against the figure's; the
        results under "model", "optical", "mechanical" and "table".
    """
    from ..physics import optomechanics, thermal
    from ..physics.optomechanics.g0 import effective_mass
    from ..units import HBAR

    ref, tol = references("primo2021_disk"), references("primo2021_disk")[level]
    candidates = []
    for m in M_CANDIDATES:
        model = structure(m).mesh(LEVELS[level]["preset"], quiet=True)
        light = whispering_gallery(model, quiet)
        candidates.append((abs(light[0].frequency.real - 193e12), m, model, light))
    _, m, model, light = min(candidates, key=lambda c: c[0])
    motion = breathing(model, quiet)
    source = thermal.absorption(model, light[0])
    table = optomechanics.photothermal(model, source, motion, optical=light[0], quiet=quiet)
    row = table[0]
    mass, zpf = effective_mass(model, motion[0])
    per_photon = HBAR * OMEGA_L * KAPPA_ABS  # W per photon
    # The sign of a mode is arbitrary; Primo's breathing mode moves the rim outwards. The force is of u*: turning u
    # by its phase at the rim (u_r > 0 there) turns the force by the conjugate.
    phase = radial_at_rim(model, motion[0])
    phase /= abs(phase)
    scale = per_photon * zpf / X_ZPF * 1e15 * phase  # N/W per m -> fN, in Primo's normalization and sign
    total, volume = row.force_per_watt * scale, row.volume_per_watt * scale
    report = BenchmarkReport("primo2021_disk", level)
    surface, split_tol = total - volume, tol["split_rel_tol"]
    report.comparisons += [
        Comparison(
            "Im f_pt, total (fN, Primo's x_zpf)", total.imag, ref["f_pt_fN"][1], tol["f_pt_im_rel_tol"], "Fig. 2a"
        ),
        Comparison("Im f_pt, volume (fN)", volume.imag, ref["f_pt_volume_fN"][1], split_tol, "Fig. 2a"),
        Comparison("Im f_pt, surface (fN)", surface.imag, ref["f_pt_surface_fN"][1], split_tol, "Fig. 2a"),
    ]
    report.notes = {
        "m": m,
        "optical mode": f"{light[0].frequency.real / 1e12:.3f} THz, Q {light[0].Q:.3g}",
        "breathing mode": f"{motion[0].frequency.real / 1e6:.3f} MHz (Primo 230.23), m_eff {mass:.4g} kg, x_zpf {zpf:.4g} m",
        "f_pt (fN, Primo's x_zpf)": f"total {total:.4g}, volume {volume:.4g}, surface {total - volume:.4g}",
        "R_th (K/W)": f"{row.thermal_resistance:.4g} (Primo's mode 1: 5.76e4)",
        "Ωτ_eff": f"{row.omega_tau_eff:.3g}",
        "optical unknowns": model.degrees_of_freedom()["optics"],
    }
    report.results = {"model": model, "optical": light, "mechanical": motion, "table": table}
    return report
