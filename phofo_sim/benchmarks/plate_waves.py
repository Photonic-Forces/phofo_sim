r"""Benchmark: guided waves of piezoelectric plates (Lamb and SH waves), free and metallized, against the exact plate.

A plate of thickness h, its faces normal to z, carries guided waves along x. At a wavevector k each has a speed
v = ω/k: the flexural A0 (slow, v → 0 as kh → 0), the shear-horizontal SH0 and the extensional S0, then the higher
orders. Free faces with vacuum on both sides give v_open; both faces grounded (metallized) give v_short. The cases
are the group's kinds of slab::

    GaAs (001) along [110]      the group's GaAs slabs: weak coupling, Lamb waves only (the y mirror)
    X-cut LiNbO3 along y        the thin-film LiNbO3 of piezo-optomechanics: no mirror along the wave, so Lamb and SH
                                waves mix, strong coupling

**The reference** is the plate solved exactly (`plate_speeds`), in the material's own constants. The generalized
displacement and traction ξ = (u, φ; σ_3j, D_3) at the top face z = 0 give it at the bottom face as ξ(-h) = exp(-i kh N)
ξ(0), with N the Stroh matrix at the speed v (`surface_waves.stroh_matrix`). Four conditions on each face (traction
free, and φ grounded or the vacuum's D_3 = ∓ε0 k φ) make an 8 × 8 system, whose determinant is real for real v
(imaginary for an odd number of components): the modes are its sign changes, found by bisection to 1e-10. The
exponential takes the place of the partial waves, so repeated roots of the Stroh matrix (an isotropic plate) cause no
trouble. On an isotropic plate the speeds are the roots of the Rayleigh-Lamb equations to 1e-10 (tests/test_piezo.py).
Where y = 0 is a mirror of the crystal the Lamb waves keep (u_x, u_z, φ) or (u_x, u_z), as for the surface waves
(`sagittal_components`).

**The model** is a Bloch cell of the plate: λ/8 along x at k = 2π/λ, thin along y (mirror faces, or periodic with
phase 1), the plate between two vacuum layers of 2λ for the open faces (grounded at their far ends), or with both
faces electrodes, grounded. Every mode of the cell in the window is compared, in order, with the exact plate's. The
cell also carries the folded wavevectors (1 - 8n) k, whose modes appear at 7 times their own speed and more: above
the window (a λ/4 cell put the A0 wave at 3k into GaAs's window, at 3 × 2700 m/s).

What this tests, beyond surface_waves: two electrical faces, the potential on both sides of a thin solid, the
mixing of Lamb and shear waves on a cut without a mirror, and dispersion: the speeds of several branches at one k.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np

from ..materials import GaAs, LithiumNiobate, cut, rotated_y_cut
from . import BenchmarkReport, Comparison, references
from .shared import bracketed_roots, set_constant, velocity_k2, wave_cell_frequencies
from .surface_waves import CASES as SURFACE_CASES
from .surface_waves import SURFACES, half_space_speed, sagittal_components, speed_scale, stroh_matrix

if TYPE_CHECKING:
    from collections.abc import Callable, Sequence

    from numpy.typing import NDArray

    from ..materials import Material
    from ..model import Structure

WAVELENGTH = 1.0  # µm

LEVELS = {
    #         element order, points per acoustic wavelength, vacuum on each side in wavelengths
    "smoke": dict(order=3, points_per_wavelength=12, vacuum=2.0),
    "full": dict(order=3, points_per_wavelength=30, vacuum=2.5),
}


@dataclass(frozen=True)
class Case:
    """A plate: material (x along the wave, z normal to the faces), kh, and how many of its lowest modes to compare.

    Parameters
    ----------
    label : str
        The case's name in the report.
    material : callable
        Makes the material.
    kh : float
        The wavevector times the thickness.
    n_modes : int
        How many of the lowest modes are compared.
    """

    label: str
    material: Callable[[], Material]
    kh: float
    n_modes: int

    @property
    def mirror(self) -> bool:
        """Whether y = 0 is a mirror plane of the coupled problem (`surface_waves.sagittal_components`): the cell then
        has mirror faces along y, else periodic ones."""
        return len(sagittal_components(self.material())) < 4


CASES = {
    "gaas_110": Case(
        "GaAs (001) plate along [110]", lambda: GaAs(stiffness="cubic", orientation=45), kh=1.5, n_modes=3
    ),
    "linbo3_x_cut": Case("X-cut LiNbO3 plate along y", lambda: LithiumNiobate(rotation=cut("x")), kh=1.5, n_modes=4),
}


# --------------------------------------------------------------------------------------------- the exact plate


def plate_determinant(
    material: Material, speed: float, kh: float, surface: str | tuple[str, str], components: Sequence[int]
) -> complex:
    """The determinant of the plate's boundary conditions at the speed `speed` (m/s): zero at a guided wave.

    Parameters
    ----------
    material : Material
        The plate's crystal, x along the wave, z normal to the faces.
    speed : float
        The trial speed in m/s.
    kh : float
        The wavevector times the thickness.
    surface : {"open", "shorted"} or (str, str)
        Vacuum on both sides, both faces grounded, or ``(top, bottom)`` for each face (the top face the one at
        larger z: here at z = 0, the bottom one at z = -h).
    components : sequence of int
        The components kept (`surface_waves.sagittal_components`).

    Returns
    -------
    complex
        The determinant. For real `speed` its phase is fixed (a multiple of π/2, by the number of components), so
        one of its parts carries it all (`carrying_part`).
    """
    n = len(components)
    # ξ(z) = Σ c_k v_k exp(i k p_k z), z from 0 (top) to -h. exp(-i kh N), which carries ξ(0) to ξ(-h), grows as
    # exp(kh Im p) and drowns the determinant in round-off past kh ≈ 10; so each partial wave is measured from the face
    # it decays away from (c_k = c'_k exp(i k p_k h) where Im p_k > 0), and the determinant in c' is turned back into
    # the one in ξ(0) by dividing by det V and the factors.
    p, V = np.linalg.eig(stroh_matrix(material, speed, components))
    growing = p.imag > 0
    at_top = np.where(growing, np.exp(1j * kh * p), 1.0)  # |.| ≤ 1
    at_bottom = np.where(growing, 1.0, np.exp(-1j * kh * p))
    eye = np.eye(2 * n)
    top = [eye[n + i] for i, k in enumerate(components) if k < 3]  # traction free
    bottom = list(top)
    if 3 in components:
        j = components.index(3)
        upper, lower = (surface, surface) if isinstance(surface, str) else surface
        # grounded: φ = 0; open: the vacuum's D_3 = ε0 k φ above the top face, -ε0 k φ below the bottom one (scaled)
        top.append(eye[j] if upper == "shorted" else eye[n + j] + 1j * eye[j])
        bottom.append(eye[j] if lower == "shorted" else eye[n + j] - 1j * eye[j])
    matrix = np.vstack([np.array(top) @ V * at_top, np.array(bottom) @ V * at_bottom])
    return complex(np.linalg.det(matrix) / (np.linalg.det(V) * np.prod(at_top)))


def carrying_part(values: NDArray[np.complexfloating]) -> Callable[[complex], float]:
    """The part of `plate_determinant`, real or imaginary, that carries it: the larger of the two over its values
    along a scan of real speeds.

    Parameters
    ----------
    values : ndarray of complex
        The determinant along the scan.

    Returns
    -------
    callable
        Takes the determinant (a number or an array) to that part.
    """
    if np.abs(values.imag).sum() > np.abs(values.real).sum():
        return lambda d: d.imag
    return lambda d: d.real


def plate_speeds(
    material: Material,
    kh: float,
    surface: str | tuple[str, str] = "open",
    n_modes: int = 4,
    samples: int = 3000,
    highest: float = 4.0,
) -> NDArray[np.floating]:
    """The speeds of the `n_modes` slowest guided waves of a plate at kh, in m/s.

    Parameters
    ----------
    material : Material
        The crystal, x along the wave, z normal to the faces.
    kh : float
        Wavevector times thickness.
    surface : {"open", "shorted"} or (str, str), default "open"
        Vacuum on both sides, both faces grounded, or ``(top, bottom)`` for each face.
    n_modes : int, default 4
        How many.
    samples : int, default 3000
        Trial speeds from 0.02 to `highest` times `surface_waves.speed_scale`, before the bisection: two modes
        closer than that spacing would be missed.
    highest : float, default 4.0
        The top of the scan, in `surface_waves.speed_scale` (about the fastest bulk wave; higher orders of a thin
        plate run far above it).

    Returns
    -------
    ndarray of float
        The speeds, rising.

    Raises
    ------
    ValueError
        For another `surface`.
    RuntimeError
        If fewer than `n_modes` are found.
    """
    if not set((surface,) if isinstance(surface, str) else surface) <= set(SURFACES):
        raise ValueError(f"surface must be one of {SURFACES} or a pair of them, not {surface!r}.")
    components = sagittal_components(material)
    top = speed_scale(material)
    speeds = np.linspace(0.02 * top, highest * top, samples)
    raw = np.array([plate_determinant(material, v, kh, surface, components) for v in speeds])
    part = carrying_part(raw)
    found = bracketed_roots(
        lambda v: part(plate_determinant(material, v, kh, surface, components)), speeds, part(raw),
        xtol=1e-10 * top, count=n_modes,
    )  # fmt: skip
    if len(found) < n_modes:
        raise RuntimeError(f"Found {len(found)} guided waves of {material.name} below {highest:g} v_L, not {n_modes}.")
    return np.array(found)


def speed_at_hf(
    material: Material, hf: float, surface: str | tuple[str, str], near: float, span: float = 0.02, samples: int = 41
) -> float:
    """The speed (m/s) of the guided wave nearest `near` on a plate of thickness h at frequency f, hf in m/s.

    A root of the plate's determinant at kh = 2π hf / v, bracketed within `span` (relative) of `near`.

    Parameters
    ----------
    material : Material
        The crystal, x along the wave, z normal to the faces.
    hf : float
        The thickness times the frequency, in m/s.
    surface : {"open", "shorted"} or (str, str)
        As for `plate_speeds`.
    near : float
        About where the wave is, in m/s.
    span : float, default 0.02
        How far from `near` to look, relative.
    samples : int, default 41
        Trial speeds across the span.

    Returns
    -------
    float
        The speed in m/s.

    Raises
    ------
    RuntimeError
        If no wave lies in that span.
    """
    components = sagittal_components(material)

    def determinant(v: float) -> complex:
        return plate_determinant(material, v, 2 * np.pi * hf / v, surface, components)

    speeds = near * np.linspace(1 - span, 1 + span, samples)
    raw = np.array([determinant(v) for v in speeds])
    part = carrying_part(raw)
    found = bracketed_roots(lambda v: part(determinant(v)), speeds, part(raw), xtol=1e-10 * near, nearest=near)
    if not found:
        raise RuntimeError(f"No guided wave within {span:.0%} of {near} m/s at hf = {hf} m/s.")
    return float(found[0])


# --------------------------------------------------------------------------------------------- the Bloch cell


def cell(material: Material, surface: str, mirror: bool, kh: float, vacuum: float = 2.0, top: float = 1e9) -> Structure:
    """The Bloch cell of the plate: λ/8 along x, λ/10 along y, the plate z ∈ [-h/2, h/2], h = kh λ/2π.

    Faces: ``periodic_x``; ``sym_y`` on both y faces (`mirror`) or ``periodic_y``; for ``"open"`` vacuum layers of
    `vacuum` λ above and below, ``outer`` (grounded) at their far ends; for ``"shorted"``, ``electrode_top`` and
    ``electrode_bottom`` on the plate's faces.

    Parameters
    ----------
    material : Material
        The crystal, region "plate".
    surface : {"open", "shorted"}
        As for `plate_speeds`.
    mirror : bool
        Mirror faces along y, else periodic ones.
    kh : float
        Wavevector times thickness.
    vacuum : float, default 2.0
        Each vacuum layer, in wavelengths.
    top : float, default 1e9
        The highest frequency compared, in Hz: the mesh's nominal frequency.

    Returns
    -------
    Structure
        Not meshed.
    """
    from ..geom import layered

    a, b, is_open = WAVELENGTH / 8, WAVELENGTH / 10, surface == "open"
    half = kh * WAVELENGTH / (2 * np.pi) / 2
    return layered.cell(
        (a, b),
        [("plate", 2 * half, material)],
        {"mechanics": top},
        origin=(-a / 2, 0.0, -half),
        vacuum=(vacuum * WAVELENGTH,) * 2 if is_open else (0.0, 0.0),
        bottom=None if is_open else "electrode_bottom",
        top=None if is_open else "electrode_top",
        mirror_y=mirror,
        vacuum_maxh=WAVELENGTH / 8,  # φ decays as exp(-k |z|) there
        features=False,
        name=f"plate cell ({surface})",
    )


def cell_speeds(
    material: Material,
    surface: str,
    mirror: bool,
    kh: float,
    window: tuple[float, float],
    level: str = "smoke",
    backend: str = "auto",
) -> tuple[NDArray[np.floating], dict]:
    """The speeds of the cell's modes at k = 2π/λ whose speeds lie in `window` (m/s), rising.

    Parameters
    ----------
    material, surface, mirror, kh
        As for `cell`.
    window : (float, float)
        Speeds in m/s.
    level : {"smoke", "full"}, default "smoke"
        The mesh (`LEVELS`).
    backend : str, default "auto"
        The direct solver.

    Returns
    -------
    ndarray of float
        The speeds in m/s.
    dict
        Elements and seconds.
    """
    from ..physics import piezo

    settings = LEVELS[level]
    to_hz = 1 / (WAVELENGTH * 1e-6)
    structure = cell(material, surface, mirror, kh, settings["vacuum"], top=window[1] * to_hz)
    electrodes = (
        piezo.Electrodes({"top": ["electrode_top"], "bottom": ["electrode_bottom"]})
        if surface == "shorted"
        else piezo.Electrodes()
    )
    found = wave_cell_frequencies(
        structure, WAVELENGTH, settings["points_per_wavelength"], settings["order"],
        (window[0] * to_hz, window[1] * to_hz), symmetry={"y": "symmetric"} if mirror else None,
        piezoelectric=electrodes, backend=backend,
    )  # fmt: skip
    return found.frequencies / to_hz, {"elements": found.elements, "seconds": found.seconds}


# --------------------------------------------------------------------------------------------- the published plates

OSTROVSKII_THICKNESS, OSTROVSKII_WAVELENGTH = 0.493e-3, 10e-3  # m; k there is 1/λ
JOSHI_JIN_PLATES = (  # the plates of Joshi & Jin: label, h/λ, the faces, the key of their speeds in references.toml
    ("both faces open, h/λ 4.76", 250 / 52.5, "open", "both_open_plate"),
    ("top shorted, h/λ 5", 5.0, ("shorted", "open"), "top_shorted_plate"),
)
KUZNETSOVA_DENSITY = 4628.0  # kg/m³ [derived]: what their speeds need with Kovacs's constants


def ostrovskii(rel_tol: float | None = None) -> list[Comparison]:
    """The exact plate against the published ZX-cut LiNbO3 plate (Ostrovskii, Nadtochiy & Klymko, arXiv 0712.1566).

    A Z-cut wafer of 0.493 mm, waves along x, free surfaces with vacuum outside, Auld's constants (Warner's,
    ``LithiumNiobate(constants="warner")``). Their Table 1 lists the eight lowest modes at k = 1/λ = 0.10 mm⁻¹; the
    five above the zero-order ones (near their cutoffs, insensitive to k) are compared. The zero-order A0, SS0 and S0
    are 1.4-2.8 % above ours, all three as if k were 0.1015 mm⁻¹ rather than 0.10: the table's k is rounded.

    Parameters
    ----------
    rel_tol : float, optional
        The tolerance; default references.toml's ``ostrovskii_rel_tol``.

    Returns
    -------
    list of Comparison
        The five modes, in MHz.
    """
    reference = references("plate_waves")
    rel_tol = reference["ostrovskii_rel_tol"] if rel_tol is None else rel_tol
    kh = 2 * np.pi * OSTROVSKII_THICKNESS / OSTROVSKII_WAVELENGTH
    speeds = plate_speeds(LithiumNiobate(constants="warner"), kh, "open", n_modes=8, samples=8000, highest=11.0)
    found = speeds[3:] / OSTROVSKII_WAVELENGTH / 1e6  # MHz, above A0, SS0, S0
    return [
        Comparison(f"ZX LiNbO3 plate, {name} at k = 0.1/mm (MHz)", f, published, rel_tol, "Ostrovskii Table 1")
        for f, (name, published) in zip(found, reference["ostrovskii_MHz"].items(), strict=True)
    ]


def joshi_jin(rel_tol: float | None = None) -> list[Comparison]:
    """The exact half-space and plate against Joshi & Jin's Y-Z LiNbO3 (J. Appl. Phys. 70, 4113 (1991)).

    Y-cut, waves along z, in Warner's constants (their surface-wave speeds are ours to 1.3e-5): the surface wave open
    (3487.8 m/s) and shorted (3403.7); the A0 and S0 Lamb waves of a plate with both faces open at h/λ = 250/52.5
    (3482.36 and 3494.68 m/s, their Sec. III) and of one with the top face shorted and the bottom open at h/λ = 5
    (3403.7 and 3488.3 m/s, Sec. II B). They print four to five digits, and ours agree to all of them (5e-6). At
    kh = 30 the partial waves of `plate_determinant` are needed: the plain transfer matrix moved these roots by up to
    0.5 m/s.

    Parameters
    ----------
    rel_tol : float, optional
        The tolerance; default references.toml's ``joshi_jin_rel_tol``.

    Returns
    -------
    list of Comparison
        The two surface waves and the four plate waves, in m/s.
    """
    reference = references("plate_waves")
    published = reference["joshi_jin_m_per_s"]
    rel_tol = reference["joshi_jin_rel_tol"] if rel_tol is None else rel_tol
    material = SURFACE_CASES["linbo3_yz"].material()
    source = "Joshi & Jin 1991"
    comparisons = [
        Comparison(f"Y-Z LiNbO3 surface wave, {surface} (m/s)", half_space_speed(material, surface),
                   published[f"surface_{surface}"], rel_tol, source)
        for surface in ("open", "shorted")
    ]  # fmt: skip
    for label, ratio, surface, key in JOSHI_JIN_PLATES:
        speeds = plate_speeds(material, 2 * np.pi * ratio, surface, n_modes=2, samples=4000, highest=1.0)
        for name, ours, theirs in zip(("A0", "S0"), speeds, published[key], strict=True):
            comparisons.append(Comparison(f"Y-Z LiNbO3 plate, {label}: {name} (m/s)", ours, theirs, rel_tol, source))
    return comparisons


def kuznetsova_material() -> Material:
    """Y-X LiNbO3 (Y-cut, x along the wave) in Kovacs's constants with Kuznetsova's density, `KUZNETSOVA_DENSITY`."""
    material = LithiumNiobate(rotation=rotated_y_cut(0.0))
    set_constant(material, "density", KUZNETSOVA_DENSITY, "density", KUZNETSOVA_DENSITY,
                 "derived: what Kuznetsova et al. 2001's speeds need with Kovacs's constants")  # fmt: skip
    return material


def kuznetsova(tolerances: dict[str, float] | None = None) -> list[Comparison]:
    """The exact plate against Kuznetsova et al.'s Y-X LiNbO3 plates (IEEE TUFFC 48, 322 (2001), Tables III, IV).

    Y-cut, waves along x, in Kovacs's constants (their ref. 13) with ρ = 4628 kg/m³: our default density, Ogi's
    4636, puts every speed 0.09 % lower and leaves K² as it is. Their SH0 wave at nine hf, open and with one face
    shorted (a conducting plane brought onto the plate: K² = 2 (v_open - v_short) / v_open matches theirs only so,
    not with both faces shorted), and K² against that of their own two speeds (two printed K² are off from it by 0.2
    and 0.4 points); their A0 wave, open, at three hf. Four entries of Table III are unreadable in the scan and left
    out.

    Parameters
    ----------
    tolerances : dict, optional
        ``open``, ``shorted``, ``k2_abs`` and ``a0``; default references.toml's ``kuznetsova_tolerances``.

    Returns
    -------
    list of Comparison
        Per SH0 point the two speeds and K², per A0 point the speed.
    """
    reference = references("plate_waves")
    tolerances = reference["kuznetsova_tolerances"] | (tolerances or {})
    material = kuznetsova_material()
    source = "Kuznetsova 2001"
    comparisons = []
    for hf, v_open, v_short in reference["kuznetsova_sh0"]:
        ours_open = speed_at_hf(material, hf, "open", v_open)
        ours_short = speed_at_hf(material, hf, ("shorted", "open"), v_short)
        k2, k2_theirs = velocity_k2(ours_open, ours_short), velocity_k2(v_open, v_short)
        comparisons += [
            Comparison(f"Y-X LiNbO3 SH0, hf {hf} m/s, open (m/s)", ours_open, v_open, tolerances["open"], source),
            Comparison(f"Y-X LiNbO3 SH0, hf {hf} m/s, one face shorted (m/s)", ours_short, v_short,
                       tolerances["shorted"], source),
            Comparison(f"Y-X LiNbO3 SH0, hf {hf} m/s, K² (abs.)", k2 - k2_theirs, 0.0, tolerances["k2_abs"], source),
        ]  # fmt: skip
    for hf, v in reference["kuznetsova_a0"]:
        ours = speed_at_hf(material, hf, "open", v)
        comparisons.append(Comparison(f"Y-X LiNbO3 A0, hf {hf} m/s, open (m/s)", ours, v, tolerances["a0"], source))
    return comparisons


# --------------------------------------------------------------------------------------------- the benchmark


def run(level: str = "smoke", cases: Sequence[str] | None = None, backend: str = "auto") -> BenchmarkReport:
    """The plate's lowest modes in the Bloch cell against the exact plate, open and shorted, and their K².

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
        Per case and mode: v_open and v_short against the exact plate, and K² = 2 (v_open - v_short) / v_open
        against the exact one (the difference, absolutely); a missing or extra mode in the window fails as a count.
        With all cases, also the exact plate against the published LiNbO3 plates (`ostrovskii`, `joshi_jin`,
        `kuznetsova`).
    """
    tolerances = references("plate_waves")[level]
    report = BenchmarkReport("plate_waves", level)
    for key in cases or CASES:
        case = CASES[key]
        material = case.material()
        mirror = case.mirror
        # one mode more than compared: the window's top lies halfway to the first mode above them
        exact_and_next = {s: plate_speeds(material, case.kh, s, case.n_modes + 1) for s in SURFACES}
        exact = {s: speeds[: case.n_modes] for s, speeds in exact_and_next.items()}
        low = 0.8 * min(exact["open"][0], exact["shorted"][0])
        high = 0.5 * (max(exact["open"][-1], exact["shorted"][-1]) + min(v[-1] for v in exact_and_next.values()))
        ours, seconds = {}, 0.0
        for s in SURFACES:
            ours[s], info = cell_speeds(material, s, mirror, case.kh, (low, high), level, backend)
            seconds += info["seconds"]
            report.comparisons.append(
                Comparison(f"{case.label}: modes {s} in the window", len(ours[s]), case.n_modes, 0.0, "exact plate")
            )
        n = min(case.n_modes, len(ours["open"]), len(ours["shorted"]))
        for i in range(n):
            for s in SURFACES:
                report.comparisons.append(
                    Comparison(f"{case.label}: mode {i} v {s} (m/s)", ours[s][i], exact[s][i],
                               tolerances["speed_rel_tol"], "exact plate")
                )  # fmt: skip
            k2 = velocity_k2(ours["open"][i], ours["shorted"][i])
            k2_exact = velocity_k2(exact["open"][i], exact["shorted"][i])
            report.comparisons.append(
                Comparison(f"{case.label}: mode {i} K² (abs.)", k2 - k2_exact, 0.0, tolerances["k2_abs_tol"],
                           "exact plate")
            )  # fmt: skip
        report.notes[case.label] = (
            f"kh {case.kh}; exact K² "
            + ", ".join(f"{100 * velocity_k2(o, sh):.3f}%" for o, sh in zip(exact["open"], exact["shorted"]))
            + f"; {seconds:.1f} s"
        )
    if cases is None:
        report.comparisons += ostrovskii() + joshi_jin() + kuznetsova()
    return report
