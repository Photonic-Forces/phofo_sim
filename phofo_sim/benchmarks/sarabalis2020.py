r"""Benchmark: the IDT of Sarabalis et al. 2020 on X-cut LiNbO3 on sapphire, its k²_eff against the in-plane angle.

An Al IDT of period Λ = 8 µm (one finger pair per period, 200 nm Al) on the 225 nm slab left by a 300 nm etch of a
525 nm X-cut LiNbO3 film bonded to c-plane sapphire, the LiNbO3 Z axis along the sapphire a axis (APL Photonics 5,
086104 (2020), pp. 2-4). The IDT launches waves along ŷ (theirs), turned by θx in the film's plane from crystal Y
towards crystal -Z (crystal Y lies at θx from ŷ towards ẑ, Fig. 1(a); their p_yyyy and p_yyyz extrema at -45°,
-18° and +32°, p.3, fix the sense); their Fig. 2(a) plots k²_eff of the unit cell's X-point solutions,
k²_eff = (π²/8)(Ωp²/Ωs² - 1) (Eq. 1), Ωs with the electrodes shorted and Ωp open, for the Rayleigh-like and the
shear-horizontal (SH) waves.

**The model** is the unit cell of one finger: Λ/2 along the wave (x here), anti-periodic (the Bloch phase -1 of
k = 2π/Λ: the neighbouring finger at the opposite voltage, as in the IDT), thin along the fingers (y, periodic,
k = 0: their continuity along ẑ), z the film's normal (crystal X). 225 nm LiNbO3 on 3Λ of sapphire clamped at
the bottom, a 2 µm Al finger (Λ/4, metallization ½, not stated) as a solid whose faces are the electrode, vacuum Λ
above it, grounded at the top. Shorted: the finger grounded; open: floating (no net charge). The LiNbO3 is
``cut("x", θx)`` (crystal Y = cos θx x̂ + sin θx ŷ); the sapphire's c axis along z and its a axis along the
LiNbO3 Z, turned with it.

**Which modes.** Below the sapphire's sound cone the cell has two Rayleigh-like standing waves at the X point
(guided: more than half the mass-weighted ``|u|²`` within Λ/2 of the top), 1-3 MHz apart (the grating's stop
band). Opening the finger adds a rank-one stiffness (its charge held at zero), so it raises the sum of the two
waves' Ω² by exactly the coupled wave's Ω_p² - Ω_s², however the two mix; Eq. 1 is taken on that sum (`k2_eff`).
The SH wave at Λ = 8 µm is leaky into the sapphire (it lies above the cone, their Fig. 2(c)): a clamped substrate
makes it a set of plate modes, so it is not compared.

The sum rule replaced pairing each shorted wave with the open one it overlaps most: where the open coupled wave
crosses the uncoupled one (-35° to -15°) the open waves are mixtures, and the pairing took the uncoupled wave's
frequency for the coupled one's. The pairing's k² is still reported beside the sum's.

**The zero.** Near +15° to +30° one wave moves, by k² about 0.08 % against their 0.004-0.05. Both Rayleigh waves
carry 7-14 % of their ρ``|u|²`` in u_y (along the fingers: SH) at every angle but 0° and ±60°, and that part
carries the k². With the sapphire's c14 = 0 there is no u_y and k² nearly vanishes at their zero, but -45° to -20°
come out 9-14 % high. So the c14 of c-plane sapphire, its only in-plane anisotropy, mixes SH into the Rayleigh wave;
their sapphire (constants not named) is likely isotropic in the c plane, or the zero is of a different
wave. Not decided here: Wachtman's c14 is kept, and the zero and +15° to +35° fail.

Not stated, guessed or read off: their elastic, piezoelectric and dielectric constants
(only d_YZY = 69 pC/N is given; Andrushchak's LiNbO3 here, the set they cite, ref. 39); sapphire's (Wachtman et al.
1960, ``materials.sapphire_crystal``); the finger width (Λ/4: Mayor et al. 2021's "duty cycle of 50%"); the
electrodes' mass (Al as a solid here); the substrate's depth and bottom condition; the air above the cell. The
reference values are read off Fig. 2(a) (±0.01 %-points). How k² moves with the sapphire's and the LiNbO3's
constants, and the full sweep: VALIDATION.md.

Compared (references.toml, [sarabalis2020]): the Rayleigh k²_eff at the angles of `LEVELS` against Fig. 2(a)'s
curve (where theirs is below 0.05%, the difference, absolutely: the table's "ours" column is then ours - theirs);
with the "full" level's sweep, the angle and height of its peak (0.587 % at θx ≈ -31°) and the zero near +24°.

References
----------
Sarabalis, McKenna, Patel, Van Laer, Safavi-Naeini, "Acousto-optic modulation in lithium niobate on sapphire",
APL Photonics 5, 086104 (2020), doi 10.1063/5.0012288.

Examples
--------
>>> from phofo_sim.benchmarks import sarabalis2020
>>> print(sarabalis2020.run("smoke").table())
"""

from __future__ import annotations

import time
from typing import TYPE_CHECKING, Any, NamedTuple

import numpy as np

from . import BenchmarkReport, Comparison, references

if TYPE_CHECKING:
    from collections.abc import Sequence

    from ..materials import Material
    from ..model import Model, Structure
    from ..physics.piezo import ShortedAndOpen

PERIOD = 8.0  # µm, Λ: one finger pair
SLAB = 0.225  # µm, LiNbO3 under the fingers (525 nm film, 300 nm etch)
FINGER_WIDTH = 2.0  # µm, Λ/4 (not stated)
FINGER_HEIGHT = 0.2  # µm, Al
NEAR = 0.55e9  # Hz: the Rayleigh-like standing waves at the X point, Λ = 8 µm (their Fig. 2(c))
GUIDED = 0.5  # a guided wave has more than this share of its ρ|u|² within Λ/2 of the top of the sapphire

LEVELS = {
    #          element order, angles (degrees), substrate depth (Λ), sizes in LiNbO3/Al, sapphire, vacuum (µm). Both
    #          levels mesh with the "smoke" preset (`angle_k2`); these sizes set the mesh.
    "smoke": dict(order=2, angles=(-60.0, -30.0, 0.0, 24.0, 50.0), depth=3.0, fine=0.1, substrate=0.8, vacuum=1.6),
    "full": dict(order=3, angles=tuple(np.arange(-90.0, 91.0, 5.0)), depth=4.0, fine=0.06, substrate=0.5,
                 vacuum=1.0),
}  # fmt: skip


def sapphire(angle: float = 0.0) -> Material:
    """c-plane sapphire (c along z) with its a axis along (-sin θ, cos θ, 0): the LiNbO3 Z of `lithium_niobate`."""
    from ..materials import sapphire_crystal
    from ..materials.tensors import rotation_about

    return sapphire_crystal(rotation_about("z", angle + 90.0))


def lithium_niobate(angle: float = 0.0) -> Material:
    """X-cut LiNbO3, crystal X along z, crystal Y turned by θx from x towards y (their Fig. 1(a))."""
    from ..materials import LithiumNiobate, cut

    return LithiumNiobate(cut("x", angle), photoelastic=False, electro_optic=False, constants="andrushchak")


def unit_cell(
    angle: float = 0.0,
    depth: float = 3.0,
    fine: float = 0.1,
    substrate: float = 0.8,
    vacuum: float = 1.6,
    cell: float = 0.2,
) -> Structure:
    """One finger of the IDT: x ∈ [0, Λ/2] (periodic, anti-periodic in the solve), y ∈ [0, `cell`] (periodic).

    Regions ``ln``, ``al``, ``sapphire`` (`depth` Λ, clamped at its bottom: ``outer``) and ``vacuum`` (Λ above the
    slab, ``outer`` at its top, grounded); the finger's faces ``electrode``. Element sizes in µm: `fine` in the
    LiNbO3 and the finger, `substrate` in the sapphire, `vacuum` in the vacuum.
    """
    from ..geom import layered
    from ..materials import electrode_metal

    half, bottom = PERIOD / 2, -depth * PERIOD
    return layered.cell(
        (half, cell),
        [("sapphire", depth * PERIOD, sapphire(angle)), ("ln", SLAB, lithium_niobate(angle))],
        {"mechanics": 0.7e9},
        origin=(0.0, 0.0, bottom),
        fingers=[((half - FINGER_WIDTH) / 2, (half + FINGER_WIDTH) / 2, FINGER_HEIGHT, "electrode")],
        finger_material=electrode_metal("Al"),
        vacuum=(0.0, PERIOD),
        zones={"ln": fine, "al": fine, "sapphire": substrate, "vacuum": vacuum},
        features=False,
        name=f"Sarabalis 2020 IDT cell, θx = {angle:g}°",
    )


class Wave(NamedTuple):
    """One standing wave of the cell at the X point.

    Parameters
    ----------
    frequency : float
        Hz.
    share : float
        The share of its ρ ``|u|²`` within Λ/2 of the top of the sapphire.
    displacement : ngsolve.GridFunction
        u.
    """

    frequency: float
    share: float
    displacement: Any


class K2(NamedTuple):
    """Eq. 1 on the standing wave the finger couples to (`k2_eff`).

    Parameters
    ----------
    k2 : float
        k²_eff by the sum rule.
    shorted : float
        Ω_s/2π of the coupled wave, Hz.
    opened : float
        √(Ω_s² + Σ (Ω_p,i² - Ω_s,i²)) / 2π, Hz: its open frequency by the sum rule.
    paired : float
        k²_eff of the pair whose frequency moves most (by the overlap of the displacements).
    """

    k2: float
    shorted: float
    opened: float
    paired: float


def standing_waves(model: Model, order: int, n_modes: int = 6, backend: str = "auto") -> dict[str, list[Wave]]:
    """The cell's modes at the X point, the finger shorted (``"grounded"``) and open (``"floating"``), rising.

    Each with the share of its ρ ``|u|²`` within Λ/2 of the top of the sapphire (guided: above `GUIDED`).
    """
    from ngsolve import CF, z

    from ..physics import piezo
    from ..solve.eigen.modes import energy_share

    found: ShortedAndOpen = piezo.shorted_and_open(
        model, piezo.Electrodes({"finger": ["electrode"]}), "floating", k=(2 * np.pi / PERIOD, 0.0, 0.0),
        convention="idt", near=NEAR, n_modes=n_modes, order=order, backend=backend,
    )  # fmt: skip

    def waves(modes) -> list[Wave]:
        return [
            Wave(f.real, energy_share(model, "mechanics", CF(tuple(u.components)), z + PERIOD / 2), u) for f, u in modes
        ]

    return {"grounded": waves(found.shorted), "floating": waves(found.opened)}


def k2_eff(model: Model, shorted: Sequence[Wave], opened: Sequence[Wave]) -> K2:
    """Eq. 1 on the standing wave the finger couples to, from the two lowest guided waves of each case.

    Opening the finger adds one rank-one term to the stiffness (its charge, constrained to zero), so it raises the
    sum of the two waves' Ω² by the coupled wave's Ω_p² - Ω_s² however the two mix: k² = (π²/8) Σ (Ω_p,i² -
    Ω_s,i²) / Ω_s², Ω_s the shorted wave that moves most. Which wave that is: the shorted and the open waves are
    paired by the overlap of their displacements (``piezo.pair_modes``), and the pair whose frequency moves more is
    the coupled wave. The pair's own k² is returned beside it. Pairing alone fails where the open coupled wave
    crosses the uncoupled one: the two open waves are then mixtures, and the pair can take the uncoupled wave's
    frequency for the coupled one's.

    Raises
    ------
    RuntimeError
        If either case has fewer than two guided waves.
    """
    from ..physics.piezo import coupling_coefficient
    from ..physics.piezo.open_short import pair_modes

    s, p = list(shorted)[:2], list(opened)[:2]
    if len(s) < 2 or len(p) < 2:
        raise RuntimeError(f"Expected two guided standing waves in each case, found {len(s)} and {len(p)}.")
    pairs = [
        (s[i].frequency, p[j].frequency)
        for i, j, _ in pair_modes(model, [w.displacement for w in s], [w.displacement for w in p])
    ]
    fs, fp = max(pairs, key=lambda pair: abs(pair[1] - pair[0]))
    shift = sum(w.frequency**2 for w in p) - sum(w.frequency**2 for w in s)
    f_open = float(np.sqrt(fs**2 + shift))
    return K2(coupling_coefficient(fs, f_open, "idt"), fs, f_open, coupling_coefficient(fs, fp, "idt"))


def angle_k2(angle: float, level: str = "smoke", backend: str = "auto") -> dict:
    """k²_eff of the Rayleigh-like wave at one θx (degrees), with the frequencies and the mesh.

    The mesh is the "smoke" preset at every level, its sizes set by the level's zones (`LEVELS`).
    """
    settings = LEVELS[level]
    structure = unit_cell(angle, settings["depth"], settings["fine"], settings["substrate"], settings["vacuum"])
    model = structure.mesh("smoke", quiet=True, coarsening=False)
    waves = standing_waves(model, settings["order"], backend=backend)
    guided = {connection: [w for w in found if w.share > GUIDED] for connection, found in waves.items()}
    result = k2_eff(model, guided["grounded"], guided["floating"])
    frequencies = {connection: [w.frequency for w in found] for connection, found in guided.items()}
    return dict(angle=angle, k2=result.k2, k2_paired=result.paired, shorted=result.shorted, open=result.opened,
                guided=frequencies, elements=model.mesh.ne)  # fmt: skip


def peak(angles: Sequence[float], values: Sequence[float]) -> tuple[float, float]:
    """The largest value of a sampled curve and its angle, by a parabola through the largest sample and its
    neighbours."""
    i = int(np.argmax(values))
    i = min(max(i, 1), len(values) - 2)
    a, b, c = np.polyfit(angles[i - 1 : i + 2], values[i - 1 : i + 2], 2)
    at = -b / (2 * a)
    return float(at), float(np.polyval((a, b, c), at))


def zero_crossing(angles: Sequence[float], values: Sequence[float], low: float, high: float) -> float:
    """The angle of the smallest value of a sampled curve in [low, high], by a parabola there (k² ≥ 0 touches 0)."""
    angles, values = np.asarray(angles), np.asarray(values)
    inside = np.flatnonzero((angles >= low) & (angles <= high))
    i = inside[np.argmin(values[inside])]
    i = min(max(i, 1), len(values) - 2)
    a, b, _ = np.polyfit(angles[i - 1 : i + 2], values[i - 1 : i + 2], 2)
    return float(-b / (2 * a))


def run(level: str = "smoke", angles: Sequence[float] | None = None, backend: str = "auto") -> BenchmarkReport:
    """The Rayleigh-like wave's k²_eff of the IDT cell against Fig. 2(a).

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        `LEVELS`; also the tolerances.
    angles : sequence of float, optional
        θx in degrees; default the level's.
    backend : str, default "auto"
        The direct solver.

    Returns
    -------
    BenchmarkReport
        k²_eff (%) at each angle against the digitized curve (where it is digitized); with a sweep that brackets
        them, the peak and the zero.
    """
    settings = LEVELS[level]
    reference = references("sarabalis2020")
    tolerance = reference[level]
    curve_angles, curve = np.array(reference["rayleigh_angles"]), np.array(reference["rayleigh_k2_percent"])
    started = time.perf_counter()
    results = [angle_k2(a, level, backend) for a in (angles if angles is not None else settings["angles"])]
    seconds = time.perf_counter() - started
    source = "Sarabalis 2020, Fig. 2(a), read off"
    report = BenchmarkReport("sarabalis2020_k2", level)
    for r in results:
        ours = 100 * r["k2"]
        theirs = float(np.interp(r["angle"], curve_angles, curve))
        if theirs < tolerance["k2_abs_tol"]:  # near the zero: absolute, their value in the source
            report.comparisons.append(
                Comparison(f"Rayleigh k²_eff at θx = {r['angle']:g}°, ours - theirs (%, abs.)", ours - theirs, 0.0,
                           tolerance["k2_abs_tol"], f"{source}; theirs {theirs:.3f} %")
            )  # fmt: skip
        else:
            report.comparisons.append(
                Comparison(f"Rayleigh k²_eff at θx = {r['angle']:g}° (%)", ours, theirs, tolerance["k2_rel_tol"],
                           source)
            )  # fmt: skip
    angles_done = np.array([r["angle"] for r in results])
    values = np.array([100 * r["k2"] for r in results])
    if np.sum((angles_done >= -45) & (angles_done <= -15)) >= 3:
        at, height = peak(angles_done, values)
        report.comparisons += [
            Comparison("Rayleigh peak k²_eff (%)", height, reference["peak_k2_percent"], tolerance["k2_rel_tol"],
                       source),
            Comparison("Rayleigh peak angle (°, abs.)", at - reference["peak_angle"], 0.0, tolerance["angle_abs_tol"],
                       source),
        ]  # fmt: skip
    if np.sum((angles_done >= 10) & (angles_done <= 40)) >= 3:
        zero = zero_crossing(angles_done, values, 10.0, 40.0)
        report.comparisons.append(
            Comparison("Rayleigh zero angle (°, abs.)", zero - reference["zero_angle"], 0.0,
                       tolerance["angle_abs_tol"], source)
        )  # fmt: skip
    report.notes = {
        "per angle (θx: k² %, f shorted, open MHz, k² % by pairing alone)": "; ".join(
            f"{r['angle']:g}: {100 * r['k2']:.3f}, {r['shorted'] / 1e6:.2f}, {r['open'] / 1e6:.2f}, "
            f"{100 * r['k2_paired']:.3f}"
            for r in results
        ),
        "guided frequencies shorted / open (MHz)": "; ".join(
            f"{r['angle']:g}: {[round(f / 1e6, 2) for f in r['guided']['grounded']]} / "
            f"{[round(f / 1e6, 2) for f in r['guided']['floating']]}"
            for r in results
        ),
        "elements": results[0]["elements"] if results else 0,
        "seconds": round(seconds, 1),
    }
    report.results = {"angles": results}
    return report
