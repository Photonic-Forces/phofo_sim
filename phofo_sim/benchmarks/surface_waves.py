r"""Benchmark: surface acoustic waves on piezoelectric crystals, free and metallized, against the half-space.

A surface wave runs along x on the surface z = 0 of a crystal filling z < 0. Its speed is v_open with vacuum above
the surface, and v_short with the surface grounded (a thin metal film); their difference measures the coupling,
K² = 2 (v_open - v_short) / v_open. The cases::

    GaAs (001)[110]      the group's crystal and cut: K² ≈ 0.06%
    GaAs (001)[100]      the null: e14 couples nothing to the Rayleigh wave along a cube axis, K² = 0 exactly
    LiNbO3 YZ            Y-cut, Z propagating, in Warner's constants: K² ≈ 4.8%
    LiNbO3 128° Y-X      the usual cut for surface-wave filters, no mirror plane along the wave: K² ≈ 5.3%
    ST-X quartz          the temperature-stable cut of quartz, no mirror plane along the wave: K² ≈ 0.12%

**The reference** is the half-space itself, solved by partial waves (`half_space_speed`), in the same constants as
the material. For a speed v, fields ∝ exp(ik(x + p z - v t)) solve the equations of motion and of Gauss's law for
eight values of p, the eigenvalues of the Stroh matrix of the generalized displacement (u, φ) and traction (σ_3j,
D_3). The four with Im p < 0 decay into the crystal; on them the surface traction is b = Z a, with Z the surface
impedance. The surface wave is where det(-iZ) vanishes on the mechanical part (shorted, φ = 0), or with the
vacuum's D_3 = ε0 k φ added (open). Below the slowest bulk wave -iZ is Hermitian and its determinant real, so the
speed is a sign change, found by bisection to 1e-10. Where the plane y = 0 is a mirror of the crystal the
Rayleigh-type wave keeps (u_x, u_z, φ) or (u_x, u_z) by the parity of e (`piezoelectric_mirror_parity`) and the
other components drop out; along GaAs [110] that removes the shear-horizontal bulk wave, which is slower than the
surface wave but not coupled to it. Without that mirror (128° Y-X) all four components stay. A Rayleigh wave on an
isotropic solid comes out at Viktorov's approximation to 2e-4.

**The model** is a Bloch cell of the half-space: a quarter wavelength along x at the Bloch phase of k = 2π/λ, thin
along y (mirror planes, or periodic with phase 1), 5λ of crystal clamped at the bottom, and 2λ of vacuum above it
for the open surface (grounded at the top). The shorted surface is an electrode face, grounded. Smoke agrees with the
half-space within 4e-5 (GaAs 5e-6); full, a deeper cell (6λ, 2.5λ of vacuum) and a finer mesh, within 3e-8 for GaAs
and 128° Y-X, and within 7e-6 for YZ and ST-X quartz. The surface wave is the
lowest mode at that k (every other mode of the cell is a guided wave of the clamped layer, faster than the slowest
bulk wave).

**The published values** (BENCHMARK_DATA.md, "Surface acoustic waves"): Aref et al., arXiv:1506.01631, Table I (after
Datta 1986 and Morgan 2007), and Royer & Valier-Brasier, Elastic Waves in Solids 1 (2022), Table 3.1 (after
Slobodnik et al. 1973). LiNbO3 is solved here in Warner's constants, the set those tables were computed in, so its
speed and K² are compared (0.1% and 2%). GaAs (Ioffe's constants) and ST-X quartz (Bechmann's) are compared in
speed at 0.5%; their published K² scatter more than the constants explain (GaAs 0.07% against our 0.062%; quartz
0.11, 0.14 and 0.16% in three books, ours 0.116%) and are notes. Aref's table heads its GaAs column {110}-<100>,
but its 2864 m/s and 0.07% are (001)[110]'s: in the same constants (110)[001] has 2817 m/s and K² 0.017%.

What this tests: the coupled forms of u and φ (physics/piezo/coupled.py) on rotated crystals, the open and grounded
surfaces, the potential in vacuum, Bloch phases on φ (``bloch.solve(..., piezoelectric=...)``) and the mirror parity
of φ.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np

from ..materials import EPSILON_0, GaAs, LithiumNiobate, Quartz, cut, rotated_y_cut
from ..materials.tensors import (
    is_mirror_symmetric,
    piezoelectric_mirror_parity,
    piezoelectric_to_tensor,
    voigt_to_tensor,
)
from . import BenchmarkReport, Comparison, references
from .shared import bracketed_roots, velocity_k2, wave_cell_frequencies

if TYPE_CHECKING:
    from collections.abc import Callable, Sequence

    from numpy.typing import NDArray

    from ..materials import Material
    from ..model import Structure

WAVELENGTH = 1.0  # µm; the speeds do not depend on it
SURFACES = ("open", "shorted")

LEVELS = {
    #         element order, points per acoustic wavelength, crystal depth and vacuum height in wavelengths
    "smoke": dict(order=3, points_per_wavelength=12, depth=5.0, vacuum=2.0),  # about 1 s per solve
    "full": dict(order=3, points_per_wavelength=30, depth=6.0, vacuum=2.5),
}


@dataclass(frozen=True)
class Case:
    """A crystal and cut: the material (its x along the wave, z the surface's normal) and what the papers give.

    Parameters
    ----------
    label : str
        The case's name in the report.
    material : callable
        Makes the material.
    published_speed : float, optional
        The published v_open in m/s; None: none compared.
    published_k2 : float, optional
        The published K², compared only when the material is in the published constants (LiNbO3 in Warner's).
    source : str, default ""
        Where the published values are.
    k2_note : str, default ""
        Published K² that are notes only.
    """

    label: str
    material: Callable[[], Material]
    published_speed: float | None = None
    published_k2: float | None = None
    source: str = ""
    k2_note: str = ""

    @property
    def mirror(self) -> bool:
        """Whether y = 0 is a mirror plane of the coupled problem (`sagittal_components`): the cell then has mirror
        faces along y, else periodic ones."""
        return len(sagittal_components(self.material())) < 4


CASES = {
    "gaas_110": Case(
        "GaAs (001)[110]",
        lambda: GaAs(stiffness="cubic", orientation=45),
        published_speed=2864.0,
        source="Aref et al. Table I",
        k2_note="0.07% (Aref)",
    ),
    "gaas_100": Case("GaAs (001)[100]", lambda: GaAs(stiffness="cubic", orientation=0), k2_note="0"),
    "linbo3_yz": Case(
        "LiNbO3 YZ (Warner)",
        lambda: LithiumNiobate(rotation=cut("y"), constants="warner"),
        published_speed=3488.0,
        published_k2=0.048,
        source="Aref et al. Table I; Royer Table 3.1",
    ),
    "linbo3_128yx": Case(
        "LiNbO3 128° Y-X (Warner)",
        lambda: LithiumNiobate(rotation=rotated_y_cut(128.0), constants="warner"),
        published_speed=3992.0,
        published_k2=0.053,
        source="Royer Table 3.1",
    ),
    "quartz_st": Case(
        "ST-X quartz",
        lambda: Quartz(rotation=rotated_y_cut(42.75)),
        published_speed=3158.0,
        source="Aref et al. Table I; Royer Table 3.1",
        k2_note="0.14% (Aref), 0.16% (Royer), 0.11% (Laude 2020, Table 5.6)",
    ),
}


# --------------------------------------------------------------------------------------------- the half-space


def _generalized_stiffness(material: Material, scale: float) -> NDArray[np.floating]:
    """C_iJKl of the generalized displacement (u, φ / λ), in units of `scale`, with λ = sqrt(scale/ε0).

    σ_ij = c_ijkl u_k,l + e_kij φ,k and D_i = e_ikl u_k,l - ε_ik φ,k, so C_iJ3l = e_liJ, C_i3Kl = e_iKl and
    C_i33l = -ε_il. The potential is scaled by λ so that all four blocks are of the order of `scale`. A material
    without e gets -δ_il, a potential of its own that never couples.
    """
    C = np.zeros((3, 4, 4, 3))
    C[:, :3, :3, :] = voigt_to_tensor(material.stiffness)
    if material.piezoelectric is None:
        C[:, 3, 3, :] = -np.eye(3) * scale
    else:
        e = piezoelectric_to_tensor(material.piezoelectric)  # e[k, i, j]
        lam = np.sqrt(scale / EPSILON_0)
        C[:, :3, 3, :] = lam * np.einsum("lij->ijl", e)
        C[:, 3, :3, :] = lam * e
        C[:, 3, 3, :] = -(lam**2) * EPSILON_0 * np.asarray(material.dielectric)
    return C / scale


def sagittal_components(material: Material) -> list[int]:
    """The components of (u_x, u_y, u_z, φ) that a surface wave along x on a z face has.

    All four, unless the plane y = 0 is a mirror of both c and e: then (u_x, u_z, φ) if e is even under it, and
    (u_x, u_z) if odd (the potential then goes with u_y, and the Rayleigh wave has none).

    Parameters
    ----------
    material : Material
        The crystal, x along the wave and z normal to the surface.

    Returns
    -------
    list of int
        The indices kept, of (u_x, u_y, u_z, φ).
    """
    if not is_mirror_symmetric(material.stiffness, "y"):
        return [0, 1, 2, 3]
    if material.piezoelectric is None:
        return [0, 2]
    parity = piezoelectric_mirror_parity(material.piezoelectric, "y")
    if parity is None:
        return [0, 1, 2, 3]
    return [0, 2, 3] if parity == 1 else [0, 2]


def stroh_matrix(material: Material, speed: float, components: Sequence[int]) -> NDArray[np.floating]:
    """The Stroh matrix N of a wave along x at the speed `speed`: dξ/dz = i k N ξ for fields ∝ exp(ik(x - v t)).

    ξ = (a, b) holds the generalized displacement a = (u, φ / λ) and traction b = (σ_3j, D_3) of the components kept,
    in the scaled units of `_generalized_stiffness`: N = [[-T⁻¹Rᵀ, T⁻¹], [R T⁻¹Rᵀ - Q + ρv², -R T⁻¹]] with Q, R, T
    the blocks C_i..1, C_1..3, C_3..3 (ρv² on the mechanical components only). Its eigenvalues p are the partial
    waves exp(ik(x + p z)).

    Parameters
    ----------
    material : Material
        The crystal, x along the wave, z normal to the surface or faces.
    speed : float
        The speed in m/s.
    components : sequence of int
        The components kept, of (u_x, u_y, u_z, φ) (`sagittal_components`).

    Returns
    -------
    ndarray of float, shape (2n, 2n)
        N, for n components.
    """
    scale = float(np.abs(material.stiffness).max())
    C = _generalized_stiffness(material, scale)[:, components][:, :, components]
    Q, R, T = C[0, :, :, 0], C[0, :, :, 2], C[2, :, :, 2]
    inertia = np.diag([1.0 if k < 3 else 0.0 for k in components]) * material.density * speed**2 / scale
    T_inv = np.linalg.inv(T)
    return np.block([[-T_inv @ R.T, T_inv], [R @ T_inv @ R.T - Q + inertia, -R @ T_inv]])


def speed_scale(material: Material) -> float:
    """The top of the scans for the exact speeds (m/s): √(λ_max / ρ), λ_max the largest eigenvalue of the stiffness's
    normal block c_IJ (I, J ≤ 3). A speed of the order of the crystal's fastest bulk wave, not a wave's speed itself."""
    return float(np.sqrt(np.linalg.eigvalsh(material.stiffness[:3, :3]).max() / material.density))


def surface_determinant(material: Material, speed: float, surface: str, components: Sequence[int]) -> float:
    """det(-iZ) of the boundary conditions at the speed `speed` (m/s): zero at a surface wave.

    Parameters
    ----------
    material : Material
        The crystal, x along the wave and z normal to the surface; it fills z < 0.
    speed : float
        The trial speed in m/s.
    surface : {"open", "shorted"}
        Vacuum above the surface, or the surface grounded.
    components : sequence of int
        The components kept (`sagittal_components`).

    Returns
    -------
    float
        The determinant (real below the slowest bulk wave of these components), or NaN where a partial wave stops
        decaying (above that bulk wave).
    """
    n = len(components)
    p, vectors = np.linalg.eig(stroh_matrix(material, speed, components))
    decaying = np.argsort(p.imag)[:n]
    if np.any(p.imag[decaying] >= -1e-9):
        return np.nan
    impedance = vectors[n:, decaying] @ np.linalg.inv(vectors[:n, decaying])  # b = Z a
    if 3 not in components:
        return float(np.linalg.det(-1j * impedance).real)
    if surface == "shorted":
        mechanical = [i for i, k in enumerate(components) if k < 3]
        return float(np.linalg.det(-1j * impedance[np.ix_(mechanical, mechanical)]).real)
    vacuum = np.zeros((n, n), complex)
    vacuum[-1, -1] = 1j  # D_3 = ε0 k φ of the vacuum above, in the scaled units: b_φ = -i a_φ
    return float(np.linalg.det(-1j * (impedance + vacuum)).real)


def half_space_speed(material: Material, surface: str = "open", samples: int = 800) -> float:
    """The speed of the slowest surface wave along x on the z surface of a crystal filling z < 0.

    Parameters
    ----------
    material : Material
        The crystal, turned so that the wave runs along x and the surface is normal to z.
    surface : {"open", "shorted"}, default "open"
        Vacuum above the surface, or the surface grounded.
    samples : int, default 800
        Trial speeds between 0.2 and 1 times `speed_scale`, before the bisection; the scan stops at the
        slowest bulk wave of the components (where a partial wave stops decaying).

    Returns
    -------
    float
        The speed in m/s, to 1e-10.

    Raises
    ------
    ValueError
        For another `surface`.
    RuntimeError
        If no surface wave lies below the slowest bulk wave.
    """
    if surface not in SURFACES:
        raise ValueError(f"surface must be one of {SURFACES}, not {surface!r}.")
    components = sagittal_components(material)

    def determinant(v: float) -> float:
        return surface_determinant(material, v, surface, components)

    top = speed_scale(material)
    speeds = np.linspace(0.2 * top, top, samples)
    roots = bracketed_roots(determinant, speeds, np.array([determinant(v) for v in speeds]), xtol=1e-10, count=1)
    if not roots:
        raise RuntimeError(f"No surface wave below the bulk waves of {material.name}.")
    return roots[0]


# --------------------------------------------------------------------------------------------- the Bloch cell


def cell(
    material: Material,
    surface: str,
    mirror: bool,
    depth: float = 5.0,
    vacuum: float = 2.0,
    speed: float | None = None,
) -> Structure:
    """The Bloch cell of the half-space: λ/4 along x, λ/10 along y, `depth` λ of crystal, `vacuum` λ above it.

    Faces: ``periodic_x``; ``sym_y`` on both y faces (`mirror`) or ``periodic_y``; ``outer`` at the bottom (clamped,
    grounded) and at the top of the vacuum; ``electrode_top`` on the crystal's surface when `surface` is
    ``"shorted"`` (no vacuum then).

    Parameters
    ----------
    material : Material
        The crystal, region "crystal".
    surface : {"open", "shorted"}
        Vacuum above the surface (region "vacuum"), or a grounded electrode on it.
    mirror : bool
        Mirror faces along y (y = 0 a mirror of the crystal), else periodic ones.
    depth, vacuum : float, default 5.0, 2.0
        In wavelengths.
    speed : float, optional
        The surface wave's speed in m/s, for the nominal frequency the mesh is sized at; default the half-space's.

    Returns
    -------
    Structure
        Not meshed.
    """
    from ..geom import layered

    a, b, is_open = WAVELENGTH / 4, WAVELENGTH / 10, surface == "open"
    return layered.cell(
        (a, b),
        [("crystal", depth * WAVELENGTH, material)],
        {"mechanics": (speed or half_space_speed(material, surface)) / (WAVELENGTH * 1e-6)},
        origin=(-a / 2, 0.0, -depth * WAVELENGTH),
        vacuum=(0.0, vacuum * WAVELENGTH if is_open else 0.0),
        top=None if is_open else "electrode_top",
        mirror_y=mirror,
        vacuum_maxh=WAVELENGTH / 8,  # φ decays as exp(-k z) there
        features=False,
        name=f"surface-wave cell ({surface})",
    )


def cell_speed(
    material: Material,
    surface: str,
    mirror: bool,
    level: str = "smoke",
    backend: str = "auto",
    speed: float | None = None,
) -> tuple[float, dict]:
    """The speed of the lowest mode of the cell at k = 2π/λ: the surface wave.

    Parameters
    ----------
    material : Material
        The crystal.
    surface : {"open", "shorted"}
        As for `cell`.
    mirror : bool
        As for `cell`; the modes even about the mirror then (u_y = 0 on its faces).
    level : {"smoke", "full"}, default "smoke"
        The mesh and the cell's size (`LEVELS`).
    backend : str, default "auto"
        The direct solver.
    speed : float, optional
        As for `cell`.

    Returns
    -------
    float
        The speed in m/s.
    dict
        Elements and seconds.
    """
    from ..physics import piezo

    settings = LEVELS[level]
    structure = cell(material, surface, mirror, settings["depth"], settings["vacuum"], speed)
    nominal = structure.nominal["mechanics"]
    electrodes = piezo.Electrodes({"top": ["electrode_top"]}) if surface == "shorted" else piezo.Electrodes()
    found = wave_cell_frequencies(
        structure, WAVELENGTH, settings["points_per_wavelength"], settings["order"], (0.5 * nominal, 1.1 * nominal),
        symmetry={"y": "symmetric"} if mirror else None, piezoelectric=electrodes, backend=backend,
    )  # fmt: skip
    info = {"elements": found.elements, "seconds": found.seconds}
    return float(found.frequencies[0]) * WAVELENGTH * 1e-6, info


def run(level: str = "smoke", cases: Sequence[str] | None = None, backend: str = "auto") -> BenchmarkReport:
    """The surface waves of each case in the Bloch cell against the half-space, and against the papers.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        The mesh and the tolerances.
    cases : sequence of str, optional
        Keys of `CASES`; default all.
    backend : str, default "auto"
        The direct solver.

    Returns
    -------
    BenchmarkReport
        Per case: v_open and v_short against the half-space, K² against the half-space's (or against 0 for the
        null), and the half-space's v_open against the paper.
    """
    reference = references("surface_waves")
    tolerances = reference[level]
    report = BenchmarkReport("surface_waves", level)
    for key in cases or CASES:
        case = CASES[key]
        material = case.material()
        exact = {s: half_space_speed(material, s) for s in SURFACES}
        ours, seconds = {}, 0.0
        for s in SURFACES:
            ours[s], info = cell_speed(material, s, case.mirror, level, backend, speed=exact[s])
            seconds += info["seconds"]
        for s in SURFACES:
            report.comparisons.append(
                Comparison(f"{case.label}: v {s} (m/s)", ours[s], exact[s], tolerances["speed_rel_tol"], "half-space")
            )
        k2 = velocity_k2(ours["open"], ours["shorted"])
        k2_exact = velocity_k2(exact["open"], exact["shorted"])
        if k2_exact < 1e-12:  # the null: compared absolutely
            report.comparisons.append(Comparison(f"{case.label}: K²", k2, 0.0, tolerances["null_k2_abs_tol"], "exact"))
        else:
            report.comparisons.append(
                Comparison(f"{case.label}: K²", k2, k2_exact, tolerances["k2_rel_tol"], "half-space")
            )
        in_published_constants = case.published_k2 is not None
        if case.published_speed is not None:
            own = "published_own_speed_rel_tol" if in_published_constants else "published_speed_rel_tol"
            tolerance = reference[own]
            report.comparisons.append(
                Comparison(
                    f"{case.label}: v open, half-space (m/s)",
                    exact["open"],
                    case.published_speed,
                    tolerance,
                    case.source,
                )
            )
        if in_published_constants:
            report.comparisons.append(
                Comparison(
                    f"{case.label}: K², half-space",
                    k2_exact,
                    case.published_k2,
                    reference["published_k2_rel_tol"],
                    case.source,
                )
            )
        note = f"; published {case.k2_note}" if case.k2_note else ""
        report.notes[case.label] = f"K² {100 * k2_exact:.4f}%{note}; {material.name}; {seconds:.1f} s"
    return report
