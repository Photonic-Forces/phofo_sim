r"""Benchmark: the LiNbO3 acousto-optic cross-section of Shao et al. 2019, against their Table S1.

A suspended X-cut LiNbO3 film, 0.8 µm thick, with a rib waveguide etched 0.4 µm deep (0.95 µm top width, 70°
sidewalls) 2.49 µm from one free edge of a 10 µm wide span, and a four-finger IDT (0.6 µm pitch, 0.3 µm fingers,
75 nm Au on 8 nm Cr) on the slab beside it (Optica 6, 1498 (2019), p. 1499, Fig. 2; Supplement 1, Fig. S1). Crystal
Z lies across the waveguide, crystal X along the film's normal, crystal Y along the waveguide. Their model is a 2D
finite-element cross-section: piezoelectric eigenmodes with no wavevector along the waveguide, the TE and TM optical
modes at 1550 nm, and the index change per phonon, Δn0, split into moving-boundary (MB, Eq. S2), photoelastic (PE, Eqs.
S3, S4) and electro-optic (EO, Eq. S5) parts, then VπL (Eq. S10) and the racetrack g0 (Eq. S11).

**The model** is a thin Bloch cell of the cross-section along the waveguide (y here; x across, z the film's
normal): the mechanics with the potential at k = 0 (periodic, phase 1), the optics at the propagation constant
β of 1550 nm (two solves, β scaled by the frequency found), on one mesh: LiNbO3, the Au fingers as solids (their
mass; every face of a finger is an electrode, fingers 1 and 3 one terminal, 2 and 4 the other, both grounded:
a 50 Ω source is a short against the IDT's capacitance), and vacuum 1.5 µm around it, grounded at its walls.
The optics is isotropic: n_e for TE (E along crystal Z), n_o for TM, as their scalar n⁵ in Eq. S3 is.

**The index change** of each part is their Δn = n · dω/ω, n the mode's effective (phase) index, dω/ω by
first-order perturbation (Johnson's surface formula for MB on the LiNbO3 faces; ∫ E*·Δε·E / ∫ ε|E|² for PE and
EO, Δε = -ε² p S and -ε² r E_m), so that n⁵ in Eq. S3 is n · n_mat⁴ (``prefactor="material"``, the default).
Read as printed, their n is the same in Eqs. S2 and S3, "the optical mode index", so their n⁵ is n_eff⁵: PE and EO
(n_eff / n_mat)⁴ times ours, 1 / 1.48 for TE and 1 / 1.66 for TM (``prefactor="mode"``, "their definition";
`index_changes`). Both are reported; the comparisons take the one asked for. Their phonon amplitude α is the largest
displacement for ħΩ = ½ m_eff Ω² α², m_eff = L_a ∫ ρ|u|² / max|u|² with L_a = 100 µm: α = 2 x_zpf, twice the
zero-point amplitude, and that is what Δn here is per. The g0 of Table S1 (ω0 η_cav Δn / n, η_cav = 0.15) is
therefore twice the g0 of x_zpf; phofo_sim's convention gives half.

**Which mode.** Their spectrum of a 10 µm free plate is dense (a mode every 30-50 MHz near 3.2 GHz), and the
frequency of one mode moves by more than that with the constants and the slab/rib split, so the mode is not
picked by its frequency: of the modes within ±5% of 3.24 GHz, the one with the largest ``|Δn_tot|`` (theirs is
the one the main text shows, with the strain and the field under the rib each of one sign).

Not stated, guessed or read off: the elastic, piezoelectric and dielectric constants
(Kovacs's here); the photoelastic p is Weis & Gaylord's as it is usually quoted (their ref. 25; p14 and p41 with
the printed signs, they do not enter TE's n_ZZ), the clamped r at 633 nm (``LithiumNiobate``); the waveguide's
position (2.49 µm) and the finger positions are read off Fig. 2(c); the electrodes' electrical condition and
whether the metal has mass; the air's extent. The slab/rib split is the nominal 0.4/0.4 µm (the figure suggests
0.37/0.43).

What is found: the mode the rule picks near 3.24 GHz has MB and PE near theirs but EO about twice theirs; with
their definition (n_eff⁵) PE comes out 0.75-1.05 of theirs and EO 1.33-1.62 on the modes their rows identify (the
moving-boundary term, which carries neither the n⁵ question nor r, tells the modes apart). The factor about 1.45 on
EO is open: not the electrodes, the outer boundary, the clamped ε or r, and common to r33 and r13, so more likely the
piezoelectric field (their e or ε) than r, a guess. The coupled potential agrees with an electrostatic solve of the
same strain, and phofo_sim's EO and PE terms keep their exact ratio on the open plate (tests/test_piezo.py). The
runs: VALIDATION.md.

Compared (references.toml, [shao2019]): the TE 3.24 GHz row of Table S1: the mode's frequency (it passes by
construction: the mode is picked within its tolerance, and the comparison is marked so), ``|Δn_MB|``,
``|Δn_PE|``, ``|Δn_EO|``, ``|Δn_tot|``, VπL and g0, and the signs of MB and EO against PE. Both levels mesh with
the "smoke" preset, the LiNbO3's element size set by the level (`LEVELS`: 0.25 µm at smoke, 0.06 µm at full).

References
----------
Shao, Yu, Maity, Sinclair, Zheng, Chen, Lončar, "Microwave-to-optical conversion using lithium niobate thin-film
acoustic resonators", Optica 6, 1498 (2019), doi 10.1364/OPTICA.6.001498, and its Supplement 1.

Examples
--------
>>> from phofo_sim.benchmarks import shao2019
>>> print(shao2019.run("smoke").table())
"""

from __future__ import annotations

import time
from typing import TYPE_CHECKING

import numpy as np

from . import BenchmarkReport, Comparison, references

if TYPE_CHECKING:
    from collections.abc import Sequence

    from ngsolve import GridFunction

    from ..materials import Material
    from ..model import Model, Structure

SPEED_OF_LIGHT = 299_792_458.0
SPAN = 10.0  # µm, the suspended film between the two slots (p. 1499)
SLAB = 0.4  # µm, the film left beside the rib
RIB = 0.4  # µm, the etch depth
TOP_WIDTH = 0.95  # µm, the rib's top (the MZI's, and Fig. 2's)
SIDEWALL = 70.0  # degrees from the film's plane
WAVEGUIDE_CENTRE = 2.49  # µm from the left free edge, read off Fig. 2(c)
FINGERS = (5.63, 6.23, 6.83, 7.43)  # µm, finger centres from the left edge, read off Fig. 2(c) (pitch 0.6 µm)
FINGER_WIDTH = 0.30  # µm
FINGER_HEIGHT = 0.083  # µm, 75 nm Au on 8 nm Cr, all Au here
RESONATOR_LENGTH = 100.0  # µm, L_a of m_eff and VπL (S p. 3)
WAVELENGTH = 1.55  # µm
QUALITY_FACTOR = 2000.0  # Q_m of Eq. S10
EXTERNAL_SHARE = 0.15  # γ_e / γ of Eq. S10
SOURCE_RESISTANCE = 50.0  # Ω, R_in of Eq. S10
CAVITY_SHARE = 0.15  # η_cav of Eq. S11
OPTICAL_FREQUENCY = SPEED_OF_LIGHT / (WAVELENGTH * 1e-6)  # Hz, ω0/2π of Eq. S11
# Weis & Gaylord, Appl. Phys. A 37, 191 (1985), as usually quoted (633 nm, at constant field)
WEIS_GAYLORD = dict(p11=-0.026, p12=0.090, p13=0.133, p14=-0.075, p31=0.179, p33=0.071, p41=-0.151, p44=0.146)
WINDOW = 0.05  # the mechanical modes compared: within this share of the reference frequency

PHOTOELASTIC = ("weis_gaylord", "krupych")
LEVELS = {
    #          element order, LiNbO3 element size (µm), vacuum around the film (µm), cell along the waveguide (µm).
    #          Both mesh with the "smoke" preset (`run`), the sizes here setting the mesh.
    "smoke": dict(order=3, ln_maxh=0.25, air=1.5, cell=0.1),
    "full": dict(order=3, ln_maxh=0.06, air=2.5, cell=0.1),
}


def material(polarization: str = "TE", photoelastic: str = "weis_gaylord") -> Material:
    """X-cut LiNbO3 with crystal Z along x (across the waveguide) and crystal X along z (the film's normal).

    Parameters
    ----------
    polarization : {"TE", "TM"}, default "TE"
        The optical index: n_e for TE (E along crystal Z), n_o for TM.
    photoelastic : {"weis_gaylord", "krupych"}, default "weis_gaylord"
        Their p (`WEIS_GAYLORD`) or phofo_sim's default.

    Raises
    ------
    ValueError
        For another `photoelastic`.
    """
    from ..materials import LithiumNiobate, cut
    from ..materials.lithium_niobate import trigonal_photoelastic

    if photoelastic not in PHOTOELASTIC:
        raise ValueError(f"photoelastic must be one of {PHOTOELASTIC}, not {photoelastic!r}.")
    p = trigonal_photoelastic(WEIS_GAYLORD) if photoelastic == "weis_gaylord" else True
    n = "extraordinary" if polarization == "TE" else "ordinary"
    return LithiumNiobate(cut("x", -90.0), n=n, photoelastic=p)


def prism(points: Sequence[tuple[float, float]], name: str, length: float):
    """A polygon in the xz-plane extruded along the waveguide, y from -`length` to 0, as region `name`."""
    from netgen.occ import Axes, WorkPlane, X, Y

    plane = WorkPlane(Axes((0, 0, 0), n=-Y, h=X))  # local (u, v) = (x, z)
    plane.MoveTo(*points[0])
    for point in points[1:]:
        plane.LineTo(*point)
    plane.Close()
    return plane.Face().Extrude(length).mat(name)


def cross_section(
    polarization: str = "TE",
    metal: bool = True,
    air: float = 1.5,
    cell: float = 0.1,
    ln_maxh: float = 0.08,
    lithium_niobate: Material | None = None,
) -> Structure:
    """The cross-section as a thin cell along the waveguide (y), periodic along y.

    Regions ``ln``, ``au0`` to ``au3`` (with `metal`; else the fingers are holes in the vacuum, their faces
    electrodes without mass) and ``air``; faces ``electrode_a`` (fingers 1, 3), ``electrode_b`` (2, 4),
    ``periodic_y`` and ``outer`` `air` µm beyond the film.
    """
    from netgen.occ import Box, Glue, Pnt

    from ..geom import primitives as P
    from ..materials import Vacuum, electrode_metal
    from ..model import Structure

    run = RIB / np.tan(np.radians(SIDEWALL))
    half, c, top = TOP_WIDTH / 2, WAVEGUIDE_CENTRE, SLAB + RIB
    outline = [
        (0, 0), (SPAN, 0), (SPAN, SLAB), (c + half + run, SLAB), (c + half, top), (c - half, top),
        (c - half - run, SLAB), (0, SLAB),
    ]  # fmt: skip
    ln = prism(outline, "ln", cell)
    fingers = []
    for i, centre in enumerate(FINGERS):
        a, b = centre - FINGER_WIDTH / 2, centre + FINGER_WIDTH / 2
        finger = prism([(a, SLAB), (b, SLAB), (b, SLAB + FINGER_HEIGHT), (a, SLAB + FINGER_HEIGHT)], f"au{i}", cell)
        fingers.append(P.name_electrodes(finger, "electrode_a" if i % 2 == 0 else "electrode_b"))
    box = Box(Pnt(-air, -cell, -air), Pnt(SPAN + air, 0.0, top + air)) - ln
    for finger in fingers:
        box = box - finger
    box = box.mat("air")
    shape = Glue([ln, box, *fingers]) if metal else Glue([ln, box])
    P.name_outside_faces(shape, periodic={"y": cell}, outer={"x": (-air, SPAN + air), "z": (-air, top + air)})
    if not metal:  # the LiNbO3 under each finger is outside the model now: name it after the finger
        for face in shape.faces:
            centre = face.center
            near = [i for i, x in enumerate(FINGERS) if abs(centre.x - x) < FINGER_WIDTH / 2 + 1e-6]
            if near and abs(centre.z - SLAB) < 1e-6 and face.name not in ("periodic_y",):
                face.name = "electrode_a" if near[0] % 2 == 0 else "electrode_b"
    materials = {"ln": lithium_niobate or material(polarization), "air": Vacuum()}
    if metal:
        materials.update({f"au{i}": electrode_metal("Au") for i in range(len(FINGERS))})
    return Structure(
        shape,
        materials,
        periodic={"y": cell},
        nominal={"optics": OPTICAL_FREQUENCY, "mechanics": 3.24e9},
        zones={"ln": ln_maxh, "air": 0.4, **{f"au{i}": ln_maxh for i in range(len(FINGERS)) if metal}},
        name=f"Shao 2019 cross-section ({polarization})",
    )


def optical_mode(
    model: Model, polarization: str = "TE", order: int = 2, backend: str = "auto"
) -> tuple[float, GridFunction, float]:
    """The fundamental TE- or TM-like mode of the rib at 1550 nm: frequency (Hz), E and the effective index.

    β starts at 1.9 k0 and is scaled once by the frequency found (the second solve is within 0.2% of 1550 nm).
    TE-like: most of ∫|E|² in E_x (across); TM-like: in E_z (the film's normal).
    """
    from ngsolve import Conj, Integrate

    from ..solve.eigen import bloch

    k0 = 2 * np.pi / WAVELENGTH
    beta, axis = 1.9 * k0, 0 if polarization == "TE" else 2
    for _ in range(2):
        modes = bloch.modes_at(model, (0.0, beta, 0.0), "optics", near=OPTICAL_FREQUENCY, n_modes=6, order=order,
                               backend=backend)  # fmt: skip
        for frequency, E, _ in modes:
            share = Integrate(E[axis] * Conj(E[axis]), model.mesh).real / Integrate(E * Conj(E), model.mesh).real
            if share > 0.5:
                break
        else:
            raise RuntimeError(f"No {polarization}-like mode among {len(modes)} optical modes.")
        found, last_beta = frequency.real, beta
        beta *= OPTICAL_FREQUENCY / found
    return found, E, SPEED_OF_LIGHT * last_beta * 1e6 / (2 * np.pi * found)


def index_changes(
    model: Model,
    optical: tuple[float, GridFunction, float],
    mechanical: Sequence[tuple[complex, GridFunction, GridFunction | None]],
    region: str = "ln",
    prefactor: str = "material",
) -> list[dict[str, float]]:
    """Δn per phonon (their normalisation, the module) of the optical mode for each mechanical mode.

    Parameters
    ----------
    prefactor : {"material", "mode"}, default "material"
        The n⁵ of their Eq. S3 (and S5) as n_eff · n_mat⁴, Δε = -ε² p S with the material's ε (ours), or as n_eff⁵,
        the optical mode index throughout, as printed ("their definition"): PE and EO times (n_eff / n_mat)⁴. MB is
        the same in both.

    Returns
    -------
    list of dict
        Per mechanical mode: ``frequency`` (Hz), ``m_eff`` (kg), ``alpha`` (m, = 2 x_zpf), ``mb``, ``pe``, ``eo``,
        ``tot`` (dimensionless, with `prefactor`), ``n_eff``, ``n_material`` and ``mode_factor`` = (n_eff / n_mat)⁴,
        which turns ``prefactor="material"``'s PE and EO into ``"mode"``'s.
    """
    from ngsolve import CF, Conj, Integrate, dx

    from ..physics.mechanics.forms import displacement_gradient
    from ..physics.optomechanics.g0 import electro_optic_change, largest_displacement, permittivity_change
    from ..units import HBAR

    if prefactor not in ("material", "mode"):
        raise ValueError(f'prefactor must be "material" or "mode", not {prefactor!r}.')
    mesh, materials = model.mesh, model.materials
    _, E, n_eff = optical
    if np.ndim(materials[region].permittivity):
        raise ValueError(f"{materials[region].name}: index_changes needs a scalar (isotropic) optical permittivity.")
    n_material = float(np.sqrt(np.real(materials[region].permittivity)))
    mode_factor = (n_eff / n_material) ** 4
    lattice = list(model.structure.lattice.values())
    cell = float(np.linalg.norm(lattice[0]))
    eps = mesh.MaterialCF({r: materials[r].permittivity for r in materials}, default=1.0)
    norm = Integrate(eps * (E * Conj(E)), mesh).real
    bracket, normal = _surface_bracket(model, region, eps, E)
    solids = [r for r in materials if materials[r].density]
    rho = mesh.MaterialCF({r: materials[r].density for r in solids}, default=0.0)
    where = mesh.Materials("|".join(solids))
    rows = []
    for frequency, displacement, potential in mechanical:
        u = CF(tuple(displacement.components))
        square = Integrate(rho * (u * u), mesh, definedon=where)
        mass = Integrate(rho * (u * Conj(u)), mesh, definedon=where).real
        phase = np.exp(-0.5j * np.angle(square))  # u real
        largest = largest_displacement(mesh, displacement)
        m_eff = RESONATOR_LENGTH / cell * mass * 1e-18 / largest**2  # L_a ∫_D ρ|u|² / max|u|², µm³ → m³
        omega = 2 * np.pi * frequency.real
        alpha = np.sqrt(2 * HBAR / (m_eff * omega))  # ħΩ = ½ m_eff Ω² α²
        scale = phase * alpha * 1e6 / largest  # u in µm, largest displacement α
        pe = Integrate(Conj(E) * (permittivity_change(materials[region], displacement_gradient(u)) * E), mesh,
                       definedon=mesh.Materials(region))  # fmt: skip
        eo = 0.0
        if potential is not None and materials[region].electro_optic is not None:
            eo = Integrate(Conj(E) * (electro_optic_change(materials[region], potential) * E), mesh,
                           definedon=mesh.Materials(region))  # fmt: skip
        mb = Integrate(bracket * (u * normal) * dx(element_boundary=True, definedon=mesh.Materials(region)), mesh)
        row = {"frequency": frequency.real, "m_eff": m_eff, "alpha": alpha, "n_eff": n_eff, "n_material": n_material,
               "mode_factor": mode_factor}  # fmt: skip
        for name, value in (("mb", mb), ("pe", pe), ("eo", eo)):
            row[name] = float(np.real(-0.5 * value * scale / norm)) * n_eff  # Δn = n dω/ω
            if prefactor == "mode" and name != "mb":
                row[name] *= mode_factor
        row["tot"] = row["mb"] + row["pe"] + row["eo"]
        rows.append(row)
    return rows


def _surface_bracket(model: Model, region: str, eps, E):
    """Johnson's surface formula's bracket on the faces of the `region` elements, from their side, and the normal.

    n outward, Δε = ε_region - ε of the neighbour: 0 on faces between `region` elements and on outside faces. `eps`
    is the permittivity as a coefficient function, `E` the optical field.
    """
    from ngsolve import L2, Conj, GridFunction, IfPos, specialcf

    mesh = model.mesh
    cells = L2(mesh, order=0)
    eps_cells, one = GridFunction(cells), GridFunction(cells)
    eps_cells.Set(eps)
    one.Set(1)
    normal = specialcf.normal(3)
    inside, other = one.Other(), eps_cells.Other()
    E_n = E * normal
    E_t = E - E_n * normal
    eps_ln = model.materials[region].permittivity
    bracket = inside * (eps_ln - other) * (E_t * Conj(E_t)) - inside * (
        1 / eps_ln - 1 / IfPos(other, other, 1)
    ) * eps_ln**2 * (E_n * Conj(E_n))
    return bracket, normal


def vpi_length(index_change: float, frequency: float) -> float:
    """VπL of Eq. S10 in V·cm: (λ / 2Δn0) √(γ² ħ Ω R_in / (2 γ_e)), γ = Ω / Q_m, γ_e = 0.15 γ."""
    from ..units import HBAR

    omega = 2 * np.pi * frequency
    gamma = omega / QUALITY_FACTOR
    return WAVELENGTH * 1e-6 / (2 * abs(index_change)) * np.sqrt(
        gamma**2 * HBAR * omega * SOURCE_RESISTANCE / (2 * EXTERNAL_SHARE * gamma)
    ) * 100  # fmt: skip


def racetrack_g0(index_change: float, n_eff: float) -> float:
    """g0/2π of Eq. S11 in Hz: ω0 η_cav Δn0 / n (their α = 2 x_zpf: twice phofo_sim's g0)."""
    return OPTICAL_FREQUENCY * CAVITY_SHARE * abs(index_change) / n_eff


def run(
    level: str = "smoke",
    polarization: str = "TE",
    frequency_ghz: float = 3.24,
    metal: bool = True,
    connection: str = "grounded",
    photoelastic: str = "weis_gaylord",
    prefactor: str = "material",
    backend: str = "auto",
) -> BenchmarkReport:
    """One row of Table S1: the cross-section's modes and Δn of the strongest-coupled one near the row's frequency.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        `LEVELS`, and the tolerances.
    polarization : {"TE", "TM"}, default "TE"
        The optical mode.
    frequency_ghz : float, default 3.24
        The row: 1.55, 2.17, 2.40, 3.16 or 3.24.
    metal : bool, default True
        The fingers as Au solids (their mass), else massless electrode faces.
    connection : {"grounded", "floating"}, default "grounded"
        Both IDT terminals shorted to ground, or both open.
    photoelastic : {"weis_gaylord", "krupych"}, default "weis_gaylord"
        `material`.
    prefactor : {"material", "mode"}, default "material"
        The definition compared and the one the mode is picked by (`index_changes`): ours, n_eff · n_mat⁴, or theirs
        as printed, n_eff⁵. The picked mode's Δn in the other is among the notes.
    backend : str, default "auto"
        The direct solver.

    Returns
    -------
    BenchmarkReport
        The comparisons; every mode in the window under ``notes``, the rows (of `prefactor`) under
        ``results["rows"]``.

    Raises
    ------
    ValueError
        If Table S1 has no row for `polarization` at `frequency_ghz`.
    """
    from ..physics import piezo
    from ..solve.eigen import bloch

    settings = LEVELS[level]
    reference = references("shao2019")
    tolerance = reference[level]
    row = next((r for r in reference["table_s1"] if r[0] == polarization and abs(r[1] - frequency_ghz) < 1e-6), None)
    if row is None:
        rows = ", ".join(f"{r[0]} {r[1]:g}" for r in reference["table_s1"])
        raise ValueError(f"Table S1 has no row {polarization} {frequency_ghz:g} GHz; its rows: {rows}.")
    _, f_ref, mb_ref, pe_ref, eo_ref, tot_ref, vpil_ref, _, g0_ref = row
    structure = cross_section(
        polarization, metal, settings["air"], settings["cell"], settings["ln_maxh"],
        material(polarization, photoelastic),
    )  # fmt: skip
    started = time.perf_counter()
    model = structure.mesh("smoke", quiet=True, coarsening=False)
    meshed = time.perf_counter() - started
    optical = optical_mode(model, polarization, settings["order"], backend)
    electrodes = piezo.Electrodes({"a": ["electrode_a"], "b": ["electrode_b"]}, connection=connection)
    window = (f_ref * 1e9 * (1 - WINDOW), f_ref * 1e9 * (1 + WINDOW))
    mechanical = bloch.modes_at(model, (0.0, 0.0, 0.0), "mechanics", window=window, n_modes=16,
                                electrodes=electrodes, order=settings["order"], backend=backend)  # fmt: skip
    rows = index_changes(model, optical, mechanical, prefactor=prefactor)
    seconds = time.perf_counter() - started
    best = max(rows, key=lambda r: abs(r["tot"]))
    other, alternative = _other_definition(best, prefactor)
    names = {"material": "ours, n_eff · n_mat⁴", "mode": "their definition, n_eff⁵"}
    nearest = min(rows, key=lambda r: abs(r["frequency"] - f_ref * 1e9))
    sign = np.sign(best["pe"]) if best["pe"] else 1.0  # their PE is positive in the TE rows
    source = "Shao 2019, Table S1"
    report = BenchmarkReport(f"shao2019_{polarization}_{f_ref:g}GHz", level)
    report.comparisons = [
        Comparison("mode frequency (Hz)", best["frequency"], f_ref * 1e9, tolerance["f_rel_tol"],
                   f"{source}; the mode is picked within ±{WINDOW:.0%} of the row's frequency", by_construction=True),
        Comparison("|Δn0 MB| (1e-12)", abs(best["mb"]) * 1e12, abs(mb_ref), tolerance["mb_rel_tol"], source),
        Comparison("|Δn0 PE| (1e-12)", abs(best["pe"]) * 1e12, abs(pe_ref), tolerance["dn_rel_tol"], source),
        Comparison("|Δn0 EO| (1e-12)", abs(best["eo"]) * 1e12, abs(eo_ref), tolerance["dn_rel_tol"], source),
        Comparison("|Δn0 tot| (1e-12)", abs(best["tot"]) * 1e12, abs(tot_ref), tolerance["dn_rel_tol"], source),
        Comparison("sign of MB / PE", np.sign(best["mb"]) * sign, np.sign(mb_ref * pe_ref), 0.0, source),
        Comparison("sign of EO / PE", np.sign(best["eo"]) * sign, np.sign(eo_ref * pe_ref), 0.0, source),
        Comparison("VπL (V cm)", vpi_length(best["tot"], best["frequency"]), vpil_ref, tolerance["dn_rel_tol"],
                   f"{source}, Eq. S10"),
        Comparison("g0/2π, their α = 2 x_zpf (Hz)", racetrack_g0(best["tot"], best["n_eff"]), g0_ref * 1e3,
                   tolerance["g0_rel_tol"], f"{source}, Eq. S11"),
    ]  # fmt: skip
    report.notes = {
        "mesh": f"{model.mesh.ne} elements, order {settings['order']}; {model.report.status_line()}",
        "optical mode": f"{optical[0] / 1e12:.3f} THz, n_eff {optical[2]:.4f}, n_mat {best['n_material']:.4f}",
        "prefactor compared": f"{names[prefactor]} (PE, EO; (n_eff / n_mat)⁴ = {best['mode_factor']:.4f})",
        f"picked mode, {names[other]} (×1e-12)": ", ".join(
            f"{k.upper()} {1e12 * alternative[k]:.2f}" for k in ("mb", "pe", "eo", "tot")
        )
        + f"; VπL {vpi_length(alternative['tot'], alternative['frequency']):.4f} V cm, g0/2π "
        f"{racetrack_g0(alternative['tot'], alternative['n_eff']):.0f} Hz (their α)",
        "modes in the window (GHz: MB, PE, EO, tot ×1e-12, m_eff pg)": "; ".join(
            f"{r['frequency'] / 1e9:.4f}: {r['mb'] * 1e12:.2f}, {r['pe'] * 1e12:.2f}, {r['eo'] * 1e12:.2f}, "
            f"{r['tot'] * 1e12:.2f}, {r['m_eff'] * 1e15:.1f}"
            for r in rows
        ),
        "picked": f"{best['frequency'] / 1e9:.4f} GHz (largest |Δn_tot| within ±{WINDOW:.0%})",
        "the mode nearest in frequency (not compared)": f"{nearest['frequency'] / 1e9:.4f} GHz: "
        + ", ".join(f"{k.upper()} {1e12 * nearest[k]:.2f}" for k in ("mb", "pe", "eo", "tot")),
        "g0/2π of x_zpf (phofo_sim's convention)": f"{racetrack_g0(best['tot'], best['n_eff']) / 2:.0f} Hz",
        "electrodes": f"{'Au solids' if metal else 'massless'}, {connection}; p: {photoelastic}",
        "seconds": f"{seconds:.1f} (meshing {meshed:.1f})",
    }
    report.results = {"rows": rows, "model": model}
    return report


def _other_definition(best: dict, prefactor: str) -> tuple[str, dict]:
    """The picked mode's row in the other definition of the prefactor: PE and EO times (n_eff / n_mat)⁴ one way or
    the other. Returns the other definition's name and the row."""
    other = "mode" if prefactor == "material" else "material"
    factor = best["mode_factor"] if other == "mode" else 1 / best["mode_factor"]
    alternative = dict(best, pe=best["pe"] * factor, eo=best["eo"] * factor)
    alternative["tot"] = alternative["mb"] + alternative["pe"] + alternative["eo"]
    return other, alternative
