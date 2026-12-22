r"""Benchmark: the LiNbO3-on-Si transducer of Weaver et al. 2024, its block and its whole beam.

A suspended Si nanobeam (220 nm, 530 nm wide) carries an X-cut LiNbO3 block (320 nm thick, 580 × 1200 nm at its
base) at one end, contacted on its two long sides by 45 nm MoRe: the two ends of a λ/2 nanowire resonator, whose
tracks run along the Si beam's edges to the shield. A phononic waveguide (a = 490 nm, holes 320 × 187 nm) joins the
block to the optomechanical cavity (defect a = 372 nm, holes 188 × 181 nm) through Chan 2012's taper (`taper`), and
the cavity's mechanical mode leaks into the block: one hybrid mode, measured at 5.043 GHz (SI Table S2). Their
finite-element model of the whole beam gives g_om,0/2π = 530 kHz (p. 167; measured 561 ± 51 kHz). Design values: SI
Table S1.

Compared (references.toml, [weaver2024]):

- **The block** (`run_block`, a desktop check: the paper reports no number for it): the block on a short Si stub
  with its MoRe films and tracks and the waveguide holes that fit on it, both stub ends clamped; the mode in 3-6 GHz
  (`BLOCK_WINDOW`) with the largest k² across the two electrodes, its frequency against the hybrid mode's 5.043
  GHz, within the 6 % the authors give for the block width (30 nm of 580 nm keeps both couplings high). Also
  reported: C_block (the two films as one port) and k² from the open and shorted eigenfrequencies and from the
  motional branch, for both signs of the 30°.
- **The whole beam** (`run_beam`, for the simulation computer): the beam from the shield on the resonator side to
  the shield beyond the cavity, the light (air and an optical PML) around the cavity only (`beam`); the cavity's
  optical mode, the confined fundamental one in 170-205 THz as `geom.nanobeam.cavity`'s selectors pick it (an
  error if there is none), every mechanical mode in 3.6-5.9 GHz with the electrodes shorted (`MECHANICAL_WINDOW`:
  the block's and the OMC's modes both), g0 (moving boundary and photoelastic) of each; the mode with the largest
  ``|g0|`` against 530 kHz and its frequency against 5.043 GHz, and the block's mode (the largest k²) in the notes.
  `mesh_beam` meshes it alone (the check that the geometry meshes). Table S1's holes put the cavity's mode at
  179 THz, not their 193.1 THz: it sits just below the defect cell's lower optical band edge at X, which barely
  follows the holes; a shorter period or a narrower beam would come near, but Table S1 gives 372 and 530 nm. So
  Table S1's defect cell in a 220 x 530 nm Si beam does not reach 193 THz, whatever the transition; the Si model
  gives Chan 2012's cavity and Chiappina's cells within 2 % (VALIDATION.md).

Read off figures: the sidewalls 75° from horizontal, on all
four sides of the block (Fig. 1e, 1i); the tracks 2.3 µm long on the resonator side (Fig. 1h), 160 nm wide (the
main text's nanowire; 150-190 nm in Fig. 1i; Table S1's track width is 130 nm); the first hole's centre 0.13 µm
past the block's base on either side (Fig. 1e, their model: 0.131 and 0.135; Fig. 1i: 0.13 on the cavity side,
0.17 on the resonator side); 4 waveguide holes on the resonator side, between the tracks (van Thiel 2025 Fig. 1a;
Fig. 1i shows 3 in its frame, 319-322 × 174-175 nm); the cavity centre 6.8 µm from the far shield (Fig. 1h; van
Thiel, 7.0).

The taper (`taper`): the SI adapts the nanobeam from Chan 2012, whose taper a smoothstep reconstructs
(`geom.nanobeam_designs.chan_holes`, BENCHMARK_DATA.md, "Defect tapers"). Fitted to the hole spacings of Weaver's
own Fig. 1d and of van Thiel's SEM of the sister device (rms 2.7 and 2.5 nm): 7 tapering holes, η = 1.0, the
centre cell 368 nm, so that the first spacing is 371 nm (Table S1's defect lattice constant, 372), then 7 waveguide
holes: 14 a side as in van Thiel's SEM. The cavity's centre is then 6.56 µm from the block's base (van Thiel:
6.5-6.6, as his block's orange is its top face or its base). The holes' sizes follow Chan's rule (area linear in
the period, log aspect linear in log period) from Table S1's defect hole to its waveguide hole: not checked against
the figures beyond Fig. 1d's 18 nm pixels.

Guessed: the 30° is from crystal +Z toward the beam axis (x) with either sign (`ANGLE`, −30 by default, the sense
that couples the field across the block about 7 times more strongly, VALIDATION.md: Weaver chose the 30° for the
coupling); the MoRe covers the two long sidewalls in full, 15 nm thick (`WALL_METAL`: fitted, so that the block
alone's most strongly coupled mode at −30° is at 5.04 GHz; `run_block`'s comparison therefore passes by
construction), and the tracks are 45 nm MoRe on the Si edges, ending at the block; the Si under the block is solid
and 530 nm wide; the resonator-side holes are the waveguide's (490 nm, 320 × 187); Si with [100] along the beam
(``Silicon(orientation=0)``; not stated: Chan 2012's assumption, whose OMC Weaver's SI follows), Hall's constants
and Chan 2012's photoelastic set; LiNbO3 Kovacs's constants (``LithiumNiobate``), bulk photoelastic; MoRe as
``electrode_metal("MoRe")``. The electrostatic outside is insulating (D·n = 0).

References
----------
Weaver, Duivestein, Bernasconi, Scharmer, Lemang, van Thiel, Hijazi, Hensen, Gröblacher and Stockill, "An integrated
microwave-to-optics interface for scalable quantum computing", Nat. Nanotechnol. 19, 166-172 (2024),
doi 10.1038/s41565-023-01515-y, and its Supplementary Information.

Examples
--------
>>> from phofo_sim.benchmarks import weaver2024
>>> print(weaver2024.run_block("smoke").table())
>>> model = weaver2024.mesh_beam("smoke")          # the whole beam meshes
>>> print(weaver2024.run_beam("full").table())     # on the simulation computer
"""

from __future__ import annotations

import time
from typing import TYPE_CHECKING

import numpy as np

from . import BenchmarkReport, Comparison, references

if TYPE_CHECKING:
    from ..geom.nanobeam_designs import ChanDesign
    from ..materials import Material
    from ..model import Model, Structure

LN_THICKNESS = 0.320  # µm
SI_THICKNESS = 0.220
METAL = 0.045  # µm, MoRe on the flat (the tracks)
WALL_METAL = 0.015  # µm, MoRe on the block's sloped walls: fitted (module docstring)
BLOCK = (1.20, 0.58)  # µm, the block's base: length along the beam (x), width (y)
SI_WIDTH = 0.53
SIDEWALL = 75.0  # degrees from horizontal
TRACK = (0.160, 2.3)  # µm, width (on each edge of the Si) and length from the block to the shield
WAVEGUIDE = (0.490, 0.320, 0.187)  # µm: period, hole length along the beam, hole width
DEFECT = (0.372, 0.188, 0.181)  # Table S1: the first spacing of the taper; the centre hole
TAPER = dict(cavity_period=0.368, tapering_holes=7, holes=14, eta=1.0)
"""Chan 2012's taper fitted to Fig. 1d and van Thiel's SEM (module docstring): the centre cell's period (µm), the
holes per side in the taper and in all (the centre one not counted), the smoothstep's shape."""
FIRST_HOLE = 0.13  # µm from the block's base to the centre of the first hole, on either side
RESONATOR_HOLES = 4  # waveguide holes on the resonator side, between the tracks
STUB = (1.0, 0.5)  # µm of Si before and after the block in the block-alone model
AIR = 0.75  # µm of air around the structure
PML = 0.5  # µm, the optical PML of the whole beam
ANGLE = -30.0
"""Degrees from the beam axis x to crystal Z, in the film's plane: the sense that couples the field across the block
about 7 times more strongly than +30°, and the one `WALL_METAL` is fitted at (module docstring)."""
ELECTRODES = {"left": ["electrode_left"], "right": ["electrode_right"]}
METAL_FACES = {"more_left": "electrode_left", "more_right": "electrode_right"}
"""The MoRe regions (with their ``_far`` parts in the whole beam) and the electrode their faces are."""
MECHANICAL_WINDOW = (3.6e9, 5.9e9)
"""Hz: the block's strongly coupled modes and the OMC's breathing mode (5.48-5.49 GHz alone with [100] along the
beam; `geom.nanobeam.cavity`, smoke) both inside, whether or not they hybridize. The block's modes moved with the
geometry and `WALL_METAL` (VALIDATION.md, Weaver 2024); the window reaches down to where they were with 45 nm films."""
BLOCK_WINDOW = (3.0e9, 6.0e9)
"""Hz: the block alone's modes searched for the one with the largest k² (`run_block`): its strongly coupled modes
lie well below the hybrid mode's 5.043 GHz with the films on its walls 45 nm thick, so the window reaches down."""

LEVELS = {
    #          mesh preset, element order, the mechanical window (Hz) and the modes of its first try, the optical
    #          window (Hz) and modes per solve in it, the waveguide holes in the light past the taper (light_holes; the
    #          PML must end before the block: 5 at most)
    "smoke": dict(
        preset="smoke",
        order=2,
        mechanical_window=MECHANICAL_WINDOW,
        n_modes=48,
        optical_window=(170e12, 205e12),
        optical_modes=16,
        light_holes=4,
    ),
    "full": dict(
        preset="medium",
        order=2,
        mechanical_window=MECHANICAL_WINDOW,
        n_modes=64,
        optical_window=(170e12, 205e12),
        optical_modes=24,
        light_holes=5,
    ),
}


def lithium_niobate(angle: float = ANGLE) -> Material:
    """X-cut LiNbO3 with crystal Z at `angle` degrees from the beam axis x, in the film's plane."""
    from ..materials import LithiumNiobate, crystal_z_at

    return LithiumNiobate(crystal_z_at(angle), electro_optic=False)


def silicon() -> Material:
    """Si with [100] along the beam, as Chan 2012 (whose OMC and g0 method Weaver's SI follows) assumes; its static
    permittivity 11.7 for the electrostatics."""
    from ..materials import Silicon

    material = Silicon(orientation=0.0)
    material.dielectric = 11.7 * np.eye(3)  # as Material makes it from a number
    return material


def frustum(x0: float, x1: float, half_width: float, z0: float, z1: float, inset: float):
    """A block with sloped sides: the rectangle [x0, x1] × [-half_width, half_width] at z0, each side `inset`
    further in at z1.

    The loft by hand that `block_parts` drew until ``geom.primitives.extrude(..., sidewall=)`` did the same; not
    used here, kept for tests/test_sidewall.py, which checks that the two are one solid."""
    from netgen.occ import MakePolygon, Pnt, ThruSections, Vertex

    def rectangle(a, b, h, z):
        corners = [(a, -h, z), (b, -h, z), (b, h, z), (a, h, z), (a, -h, z)]
        return MakePolygon([Vertex(Pnt(*c)) for c in corners])

    return ThruSections(
        [rectangle(x0, x1, half_width, z0), rectangle(x0 + inset, x1 - inset, half_width - inset, z1)], True
    )


def block_parts(track_length: float):
    """The LiNbO3 block (x from 0 to its length), its two sidewall films and the two tracks on the Si, which run
    from x = -`track_length` to the block. Returns ``(block, {"left": [...], "right": [...]})``."""
    from ..geom import primitives as P

    z0, z1 = SI_THICKNESS, SI_THICKNESS + LN_THICKNESS
    shift = WALL_METAL / np.sin(np.radians(SIDEWALL))  # a sloped plane moved this along its normal moves this far in y

    def sloped(width: float):  # the base BLOCK[0] x width, from x = 0, its four sides at SIDEWALL
        base = P.rectangle(BLOCK[0], width, centre=(BLOCK[0] / 2, 0.0)).face()
        return P.extrude(base, z0, z1, sidewall=SIDEWALL)

    ln = sloped(BLOCK[1])
    shell = sloped(BLOCK[1] + 2 * shift) - ln
    reach = BLOCK[1] / 2 + 1.0
    films = {
        "left": shell * P.box((-1.0, -reach, z0), (BLOCK[0] + 1.0, 0.0, z1)),
        "right": shell * P.box((-1.0, 0.0, z0), (BLOCK[0] + 1.0, reach, z1)),
    }
    edge, width = SI_WIDTH / 2, TRACK[0]
    tracks = {
        "left": P.box((-track_length, -edge, z0), (0.0, -edge + width, z0 + METAL)),
        "right": P.box((-track_length, edge - width, z0), (0.0, edge, z0 + METAL)),
    }
    return ln, {side: [films[side], tracks[side]] for side in ("left", "right")}


def block_materials(angle: float) -> dict:
    """The materials of the block and the beam: Si, the LiNbO3 at `angle`, MoRe on each side, vacuum."""
    from ..materials import Vacuum, electrode_metal

    metal = electrode_metal("MoRe")
    return {"si": silicon(), "ln": lithium_niobate(angle), "more_left": metal, "more_right": metal, "vacuum": Vacuum()}


def block_features(x_probe: float) -> list:
    """The mesh features of the block alone: the Si's thickness at `x_probe` (µm), the LiNbO3's and a MoRe track's."""
    from ..model import features as F

    top = SI_THICKNESS + LN_THICKNESS
    return [
        F.across("Si thickness", [((x_probe, 0.0, 0.0), (x_probe, 0.0, SI_THICKNESS))], "thickness", "si",
                 whole_region=True),
        F.across("LiNbO3 thickness", [((0.6, 0.0, SI_THICKNESS), (0.6, 0.0, top))], "thickness", "ln",
                 whole_region=True),
        F.across("MoRe track", [((-0.3, SI_WIDTH / 2 - 0.05, SI_THICKNESS), (-0.3, SI_WIDTH / 2 - 0.05,
                 SI_THICKNESS + METAL))], "metal", "more_right"),
    ]  # fmt: skip


def stub_holes(x0: float, x1: float) -> np.ndarray:
    """The waveguide holes' centres on a stub of the beam from x0 to x1 (the block from 0 to its length): from
    `FIRST_HOLE` past the block's base outward at the waveguide's period, those that fit 50 nm inside the stub."""
    half, gap = WAVEGUIDE[1] / 2, 0.05
    before = [-FIRST_HOLE - k * WAVEGUIDE[0] for k in range(RESONATOR_HOLES)]
    after = [BLOCK[0] + FIRST_HOLE + k * WAVEGUIDE[0] for k in range(20)]
    return np.array(sorted(x for x in before + after if x0 + gap <= x - half and x + half <= x1 - gap))


def block(angle: float = ANGLE) -> Structure:
    """The block on a Si stub (1 µm on the resonator side with the tracks, 0.5 µm on the other) with the waveguide
    holes that fit on it (`stub_holes`: 2 on the resonator side, 1 on the other), both ends clamped on the box's
    walls, in air; no mirror plane (the crystal has none here). The MoRe's faces are ``electrode_left`` and
    ``electrode_right`` (`METAL_FACES`), but where a track meets the clamped wall."""
    from netgen.occ import Glue

    from ..geom import nanobeam
    from ..geom import primitives as P
    from ..model import Structure

    x0, x1 = -STUB[0], BLOCK[0] + STUB[1]
    ln, metal = block_parts(STUB[0])
    x = stub_holes(x0, x1)
    si = nanobeam.drilled_beam(x, [WAVEGUIDE[1] / 2] * len(x), [WAVEGUIDE[2] / 2] * len(x), (x0, x1),
                               (-SI_WIDTH / 2, SI_WIDTH / 2), (0.0, SI_THICKNESS))  # fmt: skip
    side, low, high = BLOCK[1] / 2 + AIR, -AIR, SI_THICKNESS + LN_THICKNESS + AIR
    box = P.box((x0, -side, low), (x1, side, high))
    solids = [si.mat("si"), ln.mat("ln")]
    for name, pieces in metal.items():
        solids += [piece.mat(f"more_{name}") for piece in pieces]
    air = box
    for solid in solids:
        air = air - solid
    air = air.mat("vacuum")
    air.maxh = 0.4
    shape = Glue([*solids, air])
    P.name_outside_faces(shape, outer={"x": (x0, x1), "y": (-side, side), "z": (low, high)})
    P.name_electrodes(shape, METAL_FACES)
    return Structure(
        shape, block_materials(angle), features=block_features(-FIRST_HOLE - WAVEGUIDE[0] / 2),
        nominal={"mechanics": 5.0e9},
        name=f"Weaver 2024 block, crystal Z at {angle:g}° from the beam",
    )  # fmt: skip


def electrodes(left: str = "grounded"):
    """The two films with their tracks: ``left`` grounded or floating, ``right`` grounded; outside insulating."""
    from ..physics import piezo

    return piezo.Electrodes(ELECTRODES, connection={"left": left, "right": "grounded"}, outer="insulating")


def run_block(
    level: str = "smoke", backend: str = "auto", angles: tuple[float, ...] = (ANGLE, -ANGLE)
) -> BenchmarkReport:
    """The block alone: its mode in `BLOCK_WINDOW` with the largest k², C_block, k² two ways, for each sign of the 30°.

    The mode's frequency is held to the hybrid mode's 5.043 GHz (the paper has no number for the block alone), and
    `WALL_METAL` is fitted so that it is there at −30°: at the first of `angles` the comparison passes by
    construction (``Comparison.by_construction``), a check that nothing has moved.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        `LEVELS`; also the tolerance.
    backend : str, default "auto"
        The direct solver.
    angles : tuple of float, default (-30, 30)
        Crystal Z from the beam axis, degrees; the first is compared, the others reported.

    Returns
    -------
    BenchmarkReport
        The mode's frequency against 5.043 GHz; C_block and k² in the notes; per angle under
        ``results["found"]``.
    """
    settings = LEVELS[level]
    reference = references("weaver2024")
    started = time.perf_counter()
    found, model = {}, None
    for angle in angles:
        model = block(angle).mesh(settings["preset"], quiet=True)
        found[angle] = _strongest_block_mode(model, settings, backend, angle)
    seconds = time.perf_counter() - started
    first = found[angles[0]]
    fitted = angles[0] == ANGLE  # WALL_METAL is fitted to this comparison at ANGLE
    comparison = Comparison(
        "block mode with the largest k² (Hz)", first["f_sc"], reference["f_hybrid_GHz"] * 1e9,
        reference[level]["block_f_rel_tol"],
        f"hybrid mode, SI Table S2 (measured); Z at {angles[0]:+g}°" + ("; WALL_METAL fitted to it" if fitted else ""),
        by_construction=fitted,
    )  # fmt: skip
    report = BenchmarkReport("weaver2024_block", level)
    report.comparisons = [comparison]
    report.notes = {"mesh": model.report.status_line(), "elements": model.mesh.ne}
    for angle, values in found.items():
        report.notes[f"Z at {angle:+g}°: f (GHz), C_block (fF), k² (f_oc, f_sc), k² (C_m / (C0 + C_m)), overlap"] = (
            round(values["f_sc"] / 1e9, 4), round(values["c0"] * 1e15, 4), float(f"{values['k2_eigen']:.4g}"),
            float(f"{values['k2']:.4g}"), round(values["likeness"], 3),
        )  # fmt: skip
        report.notes[f"Z at {angle:+g}°: modes shorted (GHz, k²)"] = values["modes"]
    report.notes["k² from f_oc and f_sc"] = (
        "per mode only where k² f / 2 is well below the spacing of the modes: the stub's modes lie 10-40 MHz apart, "
        "and a k² of 1e-3 moves a mode by 2.5 MHz; with more the open modes are mixtures of the shorted ones. The "
        "open partner is the open mode its displacement overlaps most (piezo.shorted_and_open)"
    )
    report.notes["seconds"] = round(seconds, 1)
    report.results = {"found": found}
    return report


def _strongest_block_mode(model: Model, settings: dict, backend: str, angle: float) -> dict:
    """The block's shorted mode in `BLOCK_WINDOW` with the largest k² across the left film, and its open partner.

    Returns a dict: ``f_sc`` (Hz), ``k2_eigen`` (from f_sc and its partner's f_oc), ``k2`` (C_m / (C0 + C_m)),
    ``c0`` (F), ``likeness`` (the overlap of the two displacements), ``modes`` (every shorted mode's f and k², text).
    """
    from ..physics import piezo

    pairs = piezo.shorted_and_open(
        model, electrodes(), {"left": "floating"}, window=BLOCK_WINDOW, n_modes=settings["n_modes"],
        order=settings["order"], backend=backend,
    )  # fmt: skip
    terminals = piezo.capacitance(model, electrodes(), order=settings["order"], backend=backend)
    rows = [r for r in piezo.transduction(pairs.shorted_modes, terminals) if r["terminal"] == "left"]
    inside = [i for i, r in enumerate(rows) if BLOCK_WINDOW[0] < r["frequency"].real < BLOCK_WINDOW[1]]
    if not inside:
        raise RuntimeError(
            f"No shorted mode of the block in {BLOCK_WINDOW[0] / 1e9:g}-{BLOCK_WINDOW[1] / 1e9:g} GHz "
            f"(Z at {angle:+g}°): " + ", ".join(f"{r['frequency'].real / 1e9:.4f}" for r in rows) + " GHz."
        )
    best = max(inside, key=lambda i: rows[i]["k2"])
    # its open partner (the spectrum is dense: k² f / 2 is several MHz)
    pair = next((p for p in pairs.pairs if p.shorted_index == best), None)
    return dict(
        f_sc=rows[best]["frequency"].real, k2_eigen=np.nan if pair is None else pair.k2, k2=rows[best]["k2"],
        c0=rows[best]["capacitance"], likeness=np.nan if pair is None else pair.overlap,
        modes="; ".join(f"{r['frequency'].real / 1e9:.4f} {r['k2']:.3g}" for r in rows),
    )  # fmt: skip


def taper() -> ChanDesign:
    """The cavity's holes as a Chan taper (`TAPER`) from Table S1's defect hole to its waveguide cell."""
    from ..geom.nanobeam_designs import ChanDesign

    return ChanDesign(
        period=WAVEGUIDE[0],
        cavity_period=TAPER["cavity_period"],
        hole_halfwidth=WAVEGUIDE[1] / 2,
        hole_transhalfwidth=WAVEGUIDE[2] / 2,
        cavity_hole_halfwidth=DEFECT[1] / 2,
        cavity_hole_transhalfwidth=DEFECT[2] / 2,
        tapering_holes=TAPER["tapering_holes"],
        total_holes=TAPER["holes"],
        eta=TAPER["eta"],
        width=SI_WIDTH,
        thickness=SI_THICKNESS,
        name="weaver2024",
        source="Weaver 2024 SI Table S1; Chan 2012's taper fitted to Fig. 1d and van Thiel 2025 Fig. 1a",
    )


def hole_list() -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Every hole of the beam about the cavity's centre at x = 0: centres, semi-axes along and across, and each
    hole's cell length (`ChanDesign.holes`)."""
    found = taper().holes()
    return np.asarray(found.x), np.asarray(found.semi_x), np.asarray(found.semi_y), np.asarray(found.period)


def beam(angle: float = ANGLE, cavity_to_shield: float = 6.8, light_holes: int = 4) -> Structure:
    """The whole beam, from the shield on the resonator side to the far shield (both ends clamped), the cavity's
    centre at x = 0 and the Si's mid-plane at z = 0; no mirror plane (the crystal has none here).

    The light needs only the cavity: air and an optical PML (a cylinder about the beam, 0.75 µm of air and 0.5 µm of
    PML as `geom.nanobeam.cavity` has them, `geom.surroundings.light_in_the_centre`) around the holes out to
    `light_holes` waveguide holes on each side of the taper. Beyond, the device carries only the mechanics and
    the potential: its regions ``*_far`` (``mechanics_only``) in a box of vacuum ("vacuum_far") for the potential,
    insulating on its walls. The beam runs on through the PML's ends; the PML is the optics' only (as in
    `tethered_zipper`): to the mechanics the Si in it is plain Si.

    The block runs from x = -c to -c + 1.2 µm, c = ``recipe["block_to_cavity"]``; the first hole on either side is
    `FIRST_HOLE` past its base, `RESONATOR_HOLES` of them on the resonator side. Regions: si, si_pml, si_far,
    ln_far, more_left_far, more_right_far, air, pml, vacuum_far.

    Raises
    ------
    ValueError
        If the resonator-side holes do not fit on the track, or if `light_holes` puts the optical PML's end past
        the last hole or within 0.1 µm of the block or the far shield.
    """
    from netgen.occ import Vec

    from ..geom import nanobeam
    from ..geom import primitives as P
    from ..geom import surroundings as S
    from ..model import Structure

    x_holes, sx, sy, period = hole_list()
    centre = BLOCK[0] + FIRST_HOLE + float(x_holes[-1])  # in the block's frame: the block from 0 to 1.2 µm
    shift = Vec(-centre, 0.0, -SI_THICKNESS / 2)
    x0, x1 = -TRACK[1] - centre, cavity_to_shield
    # the resonator side's waveguide holes, between the tracks, from FIRST_HOLE before the block's base
    x_res = -centre - FIRST_HOLE - WAVEGUIDE[0] * np.arange(RESONATOR_HOLES)[::-1]
    if x_res[0] - WAVEGUIDE[1] / 2 < x0 + 0.05:
        raise ValueError(f"{RESONATOR_HOLES} resonator-side holes do not fit on the {TRACK[1]} µm of track.")
    si = nanobeam.drilled_beam(np.concatenate([x_res, x_holes]),
                               np.concatenate([np.full(RESONATOR_HOLES, WAVEGUIDE[1] / 2), sx]),
                               np.concatenate([np.full(RESONATOR_HOLES, WAVEGUIDE[2] / 2), sy]),
                               (x0, x1), (-SI_WIDTH / 2, SI_WIDTH / 2), (-SI_THICKNESS / 2, SI_THICKNESS / 2))  # fmt: skip
    ln, metal = block_parts(TRACK[1])
    parts = {"si": si, "ln": ln.Move(shift)}
    for side, pieces in metal.items():
        joined = pieces[0]
        for piece in pieces[1:]:
            joined = joined + piece
        parts[f"more_{side}"] = joined.Move(shift)
    # the light: out to `light_holes` waveguide holes past the taper, on each side
    n_centre = len(x_holes) // 2
    last = n_centre + TAPER["tapering_holes"] + light_holes
    if last >= len(x_holes):
        raise ValueError(
            f"light_holes = {light_holes}: the beam has {len(x_holes) - 1 - n_centre - TAPER['tapering_holes']} "
            "waveguide holes past the taper on each side."
        )
    x_pml = float(x_holes[last] + period[last] / 2)
    room = min(centre - BLOCK[0], cavity_to_shield) - (x_pml + PML)
    if room < 0.1:
        raise ValueError(
            f"light_holes = {light_holes}: the optical PML (to {x_pml + PML:.3f} µm) must end at least "
            f"0.1 µm before the block ({centre - BLOCK[0]:.3f}) and the far shield ({cavity_to_shield})."
        )
    around = S.air_and_pml("cylinder", x_pml, SI_WIDTH / 2, SI_THICKNESS, AIR, PML, mirrors=())
    far_y, far_z = around.outer[1], max(around.outer[2], SI_THICKNESS / 2 + LN_THICKNESS + AIR)
    walls = {"x": (x0, x1), "y": (-far_y, far_y), "z": (-far_z, far_z)}
    # the device's far ends at x0 and x1 (the tracks' too) are clamped ("outer"), and keep it as electrodes
    shape = S.light_in_the_centre(parts, around, (), (x0, x1), walls=walls,
                                  far_vacuum=P.box((x0, -far_y, -far_z), (x1, far_y, far_z)))  # fmt: skip
    P.name_electrodes(shape, METAL_FACES)
    inside = np.abs(x_holes) < x_pml
    return Structure(
        shape,
        S.device_materials(shape, block_materials(angle)),
        pml=S.pml_spec("cylinder", x_pml, around, PML, 2j, regions=("pml", "si_pml"), mirrors=(),
                       mechanical_strength=0),  # fmt: skip
        mechanics_only=S.far_regions(shape),
        features=nanobeam.beam_features(x_holes[inside], sx[inside], sy[inside], SI_THICKNESS,
                                        (-SI_WIDTH / 2, SI_WIDTH / 2), x_pml, around,
                                        y_in_pml=(float(np.max(sy)) + SI_WIDTH / 2) / 2)  # beside the holes in the PML
        + far_features(-centre),
        selectors=nanobeam.cavity_selectors(x_holes[inside], period[inside], SI_THICKNESS,
                                            (-SI_WIDTH / 2, SI_WIDTH / 2)),
        nominal={"optics": 193.1e12, "mechanics": 5.04e9},
        recipe={"builder": "weaver2024.beam", "angle": angle, "cavity_x": 0.0, "block_to_cavity": centre,
                "ends": (x0, x1), "light_holes": light_holes, "x_pml": x_pml},
        name=f"Weaver 2024 beam, crystal Z at {angle:g}° from the beam",
    )  # fmt: skip


def far_features(x_block: float) -> list:
    """The thicknesses of the LiNbO3 and a MoRe track, in the beam's frame (the block from `x_block`, the Si's
    mid-plane at z = 0)."""
    from ..model import features as F

    z0 = SI_THICKNESS / 2
    return [
        F.across("LiNbO3 thickness", [((x_block + 0.6, 0.0, z0), (x_block + 0.6, 0.0, z0 + LN_THICKNESS))],
                 "thickness", "ln_far", whole_region=True),
        F.across("MoRe track", [((x_block - 0.3, SI_WIDTH / 2 - 0.05, z0), (x_block - 0.3, SI_WIDTH / 2 - 0.05,
                 z0 + METAL))], "metal", "more_right_far"),
    ]  # fmt: skip


def mesh_beam(level: str = "smoke", angle: float = ANGLE) -> Model:
    """The whole beam meshed at a level of `LEVELS` (no solve): the check that its geometry meshes."""
    return beam(angle, light_holes=LEVELS[level]["light_holes"]).mesh(LEVELS[level]["preset"], quiet=True)


def run_beam(level: str = "full", backend: str = "auto", angle: float = ANGLE) -> BenchmarkReport:
    """The whole beam: the optical mode, the hybrid mechanical modes, g0. For the simulation computer.

    Parameters
    ----------
    level : {"smoke", "full"}, default "full"
        `LEVELS`; also the tolerance. Even "smoke" is too big for a desktop shared with other runs.
    backend : str, default "auto"
        The direct solver.
    angle : float, default -30
        Crystal Z from the beam axis, degrees (`ANGLE`).

    Returns
    -------
    BenchmarkReport
        The mechanical mode with the largest ``|g0|`` in `MECHANICAL_WINDOW`: g0/2π against 530 kHz, its frequency
        against 5.043 GHz; the block's mode (largest k²), each mode's g0 and k² in the notes.

    Raises
    ------
    RuntimeError
        If no optical mode in the level's window is the cavity's fundamental one
        (``geom.nanobeam.fundamental_optical_mode``).

    Notes
    -----
    The optical mode is looked for in a window (`LEVELS`), not near Weaver's 193.1 THz: with Table S1's
    defect cell the cavity's mode is at 179 THz (the OMC alone, ``geom.nanobeam.cavity``, smoke; module docstring).
    """
    from ..geom import nanobeam
    from ..physics import mechanics, optics, piezo
    from ..physics.optomechanics import g0
    from ..results.coupling import CouplingTable, khz

    settings = LEVELS[level]
    reference = references("weaver2024")
    started = time.perf_counter()
    structure = beam(angle, light_holes=settings["light_holes"])
    model = structure.mesh(settings["preset"], quiet=True)
    meshed = time.perf_counter() - started
    optical = optics.solve(model, window=settings["optical_window"], n_modes=settings["optical_modes"],
                           order=settings["order"], backend=backend, quiet=True)  # fmt: skip
    optical_mode = nanobeam.fundamental_optical_mode(optical)
    shares = [structure.selectors["defect_fraction"](model, m) for m in optical]
    mechanical = mechanics.solve(model, window=settings["mechanical_window"], n_modes=settings["n_modes"],
                                 order=settings["order"], piezoelectric=electrodes("grounded"), backend=backend,
                                 quiet=True)  # fmt: skip
    # the light is in the Si only (the LiNbO3 and the MoRe lie beyond it: mechanics_only)
    table = g0(optical_mode, mechanical, quiet=True, backend=backend, photoelastic_regions=["si"])
    terminals = piezo.capacitance(model, electrodes(), order=settings["order"], backend=backend)
    coupled = {r["mechanical"]: r for r in table.rows}  # by the mechanical mode's number
    branch = {r["mode"]: r for r in piezo.transduction(mechanical, terminals) if r["terminal"] == "left"}
    totals = [CouplingTable.g0(coupled[m.number]) for m in mechanical]
    k2 = [branch[m.number]["k2"] for m in mechanical]
    strongest = int(np.argmax(totals))
    in_defect = [structure.selectors["defect_fraction"](model, m) for m in mechanical]
    block_mode = int(np.argmax(k2))  # the block's mode: the largest k² across the electrodes
    seconds = time.perf_counter() - started
    tolerance = reference[level]
    report = BenchmarkReport("weaver2024_beam", level)
    report.comparisons = [
        Comparison("g0/2π of the strongest mode (Hz)", totals[strongest], reference["g_om_kHz"] * 1e3,
                   tolerance["g_rel_tol"], "p. 167 (simulated)"),
        Comparison("its frequency (Hz)", mechanical[strongest].frequency.real, reference["f_hybrid_GHz"] * 1e9,
                   tolerance["f_rel_tol"], "SI Table S2 (measured)"),
    ]  # fmt: skip
    report.notes = {
        "mesh": model.report.status_line(),
        "elements": model.mesh.ne,
        "optical mode used (THz, Q)": (
            round(optical_mode[0].frequency.real / 1e12, 3),
            float(f"{abs(optical_mode[0].Q):.3g}"),
        ),
        "theirs, measured (THz; SI Table S2)": reference["f_optical_THz"],
        "optical modes in the window (THz, Q, share in the defect)": "; ".join(
            f"{m.frequency.real / 1e12:.3f} {abs(m.Q):.3g} {s:.2f}" for m, s in zip(optical, shares)
        ),  # fmt: skip
        "mechanical modes (GHz, |g0|/2π kHz, g_mb, g_pe kHz, k²)": "; ".join(
            f"{m.frequency.real / 1e9:.4f} {t / 1e3:.0f} {khz(coupled[m.number]['g_mb']):.0f} "
            f"{khz(coupled[m.number]['g_pe']):.0f} {k:.3g}"
            for m, t, k in zip(mechanical, totals, k2)
        ),
        "the strongest mode's share in the defect": round(in_defect[strongest], 3),
        "the block's mode, largest k² (GHz, k², |g0|/2π kHz, share in the defect)": (
            round(mechanical[block_mode].frequency.real / 1e9, 4),
            float(f"{k2[block_mode]:.3g}"),
            round(totals[block_mode] / 1e3, 1),
            round(in_defect[block_mode], 3),
        ),
        "modes in the window": len(mechanical),
        "C_block (fF)": round(terminals.matrix[0, 0] * 1e15, 4),
        "seconds (mesh, total)": (round(meshed, 1), round(seconds, 1)),
    }
    report.results = {"optical": optical, "mechanical": mechanical, "g0": table, "transduction": list(branch.values())}
    return report
