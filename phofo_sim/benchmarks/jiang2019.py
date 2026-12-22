r"""Benchmark: the lithium-niobate piezo-optomechanical crystal of Jiang et al. 2019, against their simulations.

A nanobeam of 300 nm thin-film LiNbO3, released, with elliptical holes and a sinusoidal outer edge (one period per
cell); a cos² taper of 25 cells from the mirror cell to the defect cell holds a ~195 THz TE-like optical mode and a
~2 GHz breathing mode. Phononic shields (blocks on 50 nm connectors, 100 nm Al on top) anchor the beam.

Geometry (p. 2, Fig. 1(a, b, f)): mirror (a, w1, w2, h_x, h_y) = (558, 1247, 919, 330, 859) nm, defect (450, 1247,
1092, 334, 811) nm, h_x and h_y the full axes of the hole, w1 the outer width over the hole (the cell's centre), w2
at the cell's ends; sidewalls 22° (holes) and 11° (outer edge) from the vertical. Shield: period 1 µm along the
shield, block 650 nm along it and 600 nm across, connector 50 nm wide, Al 100 nm on top of block and connector.

Read off figures or guessed:

- **Which face the widths belong to**: the top face. Fig. 1(a, b) draw the dimension lines on the top face, the
  holes narrowing and the outer walls widening downwards. Here the walls are sloped (netgen.occ ThruSections between
  the bottom and top outlines): the outer edge is offset along its normal by t tan 11° = 58 nm at the bottom face,
  each hole's semi-axes shrink by t tan 22° = 121 nm (an ellipse again, exact at the ends of its axes; the true
  offset curve of an ellipse is not one). Taken as mid-plane widths with straight walls instead (holes 121 nm
  larger and the beam 58 nm narrower at mid-height than the drawn cell), the mirror cell's bands came out 15-25 %
  below Fig. 1(d)'s (without the coupling; 5-10 % of that is the coupling).
- **The edge**: w(x) = w1 - (w1 - w_b)(1 - cos 2πx/a)/2 in each cell, x from its centre, w_b = w2 at the ends; in
  the taper w_b runs linearly from the mean of a cell's and its left neighbour's w2 to the mean with its right
  neighbour's, so the edge is continuous (a sinusoid is implied by "sinusoid-shaped", not written).
- **The taper** (Fig. 1(f)): p(i) = p_mirror + (p_defect - p_mirror) cos²(π i / 24), i = -12 ... 12, for all four
  parameters (a fit to the read-off values, within 3 nm).
- **Crystal orientation**: φ is the angle from crystal Z to the beam (x) in the film's plane (S-p.1, Eqs. S1-S2):
  X-cut ``cut("x", φ - 90)``, Y-cut ``cut("y", φ)`` (`rotation`). Fig. 1(c-e) do not say which; their y-symmetry
  classes need a crystal with the mirror y → -y, which on these cuts only Y-cut φ = 0 (crystal X across the beam)
  has, the orientation the design was optimized for (S-p.2). The shield's bands (Fig. 1(e)) are taken in the same
  crystal, its period along the beam's y (crystal X).
- **Constants**: not given. Ours are Kovacs's (``LithiumNiobate``); photoelastic Andrushchak et
  al. 2009, as Jiang cite (ref. S2), the values from Sarabalis et al. 2020, Table I (`ANDRUSHCHAK`): its p'_22 at
  X-cut 135° is 0.304, their "~0.3" (the module's default set, Krupych's, has p14 and p41 of the other sign and
  gives 0.18 there). The optics: isotropic n = 2.2, as their moving-boundary term (S-p.2).
- **Piezoelectric coupling**: their bands include it. With it, our mirror cell's bands at Γ and X lie within 3 % of
  Fig. 1(d)'s, without it 5-10 % lower. The potential here lives in vacuum around the cell, grounded 0.6 µm away;
  the Al of the shield is a grounded conductor (its faces are electrodes).
- **The shield**: its walls sloped at 11° as the beam's (the drawing's trapezoids; the angle is not stated), so the
  50 nm connector is 166 nm wide at the bottom face.

Compared (references.toml, [jiang2019]):

- **The mirror cell's mechanical bands** (`run_unit_cell`, Fig. 1(d), Y-cut φ = 0): the y-symmetric partial gap,
  1.48-2.17 GHz (text, p. 2), and the mean deviation of our bands at Γ and X, per class, from the read-off values,
  each with the number of bands, which must agree exactly (`band_count`); with and without the coupling (the second
  fails: it shows what the coupling does).
- **The mirror cell's optical bands at X** (`run_optical_bands`, Fig. 1(c)): the TE gap, 179.1-208.7 THz, of the
  y-symmetric class (E_y even across y = 0: PEC on y = 0).
- **The shield cell** (`run_shield`, Fig. 1(e)): its complete gap, 1.65-2.33 GHz (text, p. 3), Al included, taken
  as the widest complete gap between 1 and 3 GHz. It fails: the lowest bands agree, but the two bands that bound the
  gap come out about 10 % above theirs. The lower edge is a flat band, the block's own flexure, and the 100 nm Al
  plate on the block stiffens it; without the Al the gap lies within about 4 % of theirs. They write that the
  metallization is included (p. 3) without saying how. `run_shield(aluminium=False)` computes the shield without it;
  the reference stays the Al'd one. What else was tried (the block's axes, the walls, the crystal, LN's constants,
  the mesh): VALIDATION.md.
- **g0 against φ** (`run_g0`, Fig. S3): the defect cavity, its optical and breathing modes in the design's crystal
  (Y-cut φ = 0), and g0 = g_PE + g_MB with the photoelastic tensor turned to each cut and angle on these fixed mode
  profiles, as the paper does (S-p.2). Compared: X-cut 135°, 222 kHz in all, ~210 kHz photoelastic, ~10.5 kHz
  moving boundary; g0 at X- and Y-cut 90°; the breathing mode's frequency (~2.1 GHz, p. 2; their Fig. 1(d, e) draw
  a line at 1.90 GHz) and effective mass (645 fg). p'_22 at X-cut 135°, ~0.30 (S-p.2), checks the orientation
  convention: tensor algebra, it passes by construction and is marked so. The smoke level is too small to pass (the
  taper alone, the optics at order 1, the optical Q about 3e3); the full level (six mirror cells a side, the optics
  at order 2) is for a simulation computer.

References
----------
Jiang, Patel, Mayor, McKenna, Arrangoiz-Arriola, Sarabalis, Witmer, Van Laer and Safavi-Naeini, "Lithium niobate
piezo-optomechanical crystals", Optica 6, 845 (2019), doi 10.1364/OPTICA.6.000845, and its Supplement 1.
Andrushchak et al., J. Appl. Phys. 106, 073510 (2009), as Sarabalis et al., APL Photonics 5, 086104 (2020), Table I.

Examples
--------
>>> from phofo_sim.benchmarks import jiang2019
>>> print(jiang2019.run_unit_cell("smoke").table())
"""

from __future__ import annotations

import time
from math import radians, tan
from typing import TYPE_CHECKING, NamedTuple

import numpy as np

from . import BenchmarkReport, Comparison, references
from .shared import or_nan

if TYPE_CHECKING:
    from collections.abc import Sequence

    from numpy.typing import NDArray

    from ..materials import Material
    from ..model import Structure
    from ..results import Bands

THICKNESS = 0.300  # µm
MIRROR = dict(a=0.558, w1=1.247, w2=0.919, hx=0.330, hy=0.859)  # µm, top face (p. 2)
DEFECT = dict(a=0.450, w1=1.247, w2=1.092, hx=0.334, hy=0.811)  # µm, top face (p. 2)
TAPER = 12  # cells -12 ... 12 of Fig. 1(f); ±12 is the mirror cell
HOLE_WALL, EDGE_WALL = 22.0, 11.0  # degrees from the vertical (p. 2)
SHIELD = dict(period=1.0, along=0.650, across=0.600, connector=0.050, aluminium=0.100)  # µm (p. 2)
INDEX = 2.2  # the optics, isotropic (S-p.2)
ANDRUSHCHAK = dict(p11=-0.021, p12=0.060, p13=0.172, p14=-0.052, p31=0.141, p33=0.118, p41=-0.109, p44=0.121)
ANDRUSHCHAK_SOURCE = (
    "Andrushchak et al., J. Appl. Phys. 106, 073510 (2009), as Sarabalis et al., APL Photonics 5, 086104 (2020), "
    "Table I; Jiang 2019's ref. S2"
)

LEVELS = {
    #          mesh preset, element order, steps from Γ to X, vacuum around the cell (µm). Each level meshes with the
    #          preset of its name.
    "smoke": dict(preset="smoke", order=2, steps=10, vacuum=0.6),
    "full": dict(preset="fine", order=3, steps=24, vacuum=1.0),
}
OPTICAL_LEVELS = {
    #          mesh preset, element order, air around the cell (µm)
    "smoke": dict(preset="smoke", order=2, air=1.0),
    "full": dict(preset="medium", order=3, air=1.5),
}
MECHANICAL_WINDOW = (0.3e9, 5.2e9)
SHIELD_WINDOW = (0.1e9, 3.3e9)  # Hz: the shield cell's bands, Fig. 1(e)'s 0-3 GHz and the gap's upper band above it
OPTICAL_WINDOW = (120e12, 260e12)
OPTICAL_CLASS = {"y": "pec"}  # E_y even across y = 0: their y-symmetric TE-like bands
INSIDE_GAP = 1.8e9  # the mirror cell's y-symmetric gap contains this
SHIELD_GAP_RANGE = (1.0e9, 3.0e9)  # the shield's gap: the widest complete one in this range, as Fig. 1(e)'s is
INSIDE_OPTICAL_GAP = 194e12


# ------------------------------------------------------------------------------------------------- materials


def rotation(cut: str, phi: float) -> NDArray[np.floating]:
    """The rotation of their crystal frame: crystal Z at `phi` degrees from the beam (x), in the film's plane.

    Their R_LNX(φ) and R_LNY(φ) (S-p.1, Eqs. S1-S2): X-cut, crystal X along z and crystal Z = (cos φ, sin φ, 0);
    Y-cut, crystal Y along z and the same Z. ``materials.crystal_z_at(phi, cut)``, under the paper's name.

    Parameters
    ----------
    cut : {"x", "y"}
        The crystal axis normal to the film.
    phi : float
        φ in degrees.

    Returns
    -------
    ndarray of float, shape (3, 3)
        As ``materials.piezoelectric.cut``: column j is crystal axis j in the simulation frame.

    Raises
    ------
    ValueError
        For another `cut`.
    """
    from ..materials import crystal_z_at

    return crystal_z_at(phi, cut)


def photoelastic(cut: str = "y", phi: float = 0.0) -> NDArray[np.floating]:
    """Andrushchak's photoelastic matrix turned to a cut and angle (Voigt, simulation axes).

    Parameters
    ----------
    cut : {"x", "y"}, default "y"
        The crystal axis normal to the film.
    phi : float, default 0.0
        The angle of crystal Z from the beam, in degrees.

    Returns
    -------
    ndarray of float, shape (6, 6)
        p in the simulation's axes.
    """
    from ..materials.piezoelectric import trigonal_photoelastic
    from ..materials.tensors import rotate_voigt

    return rotate_voigt(trigonal_photoelastic(ANDRUSHCHAK), rotation(cut, phi))


def material(cut: str = "y", phi: float = 0.0) -> Material:
    """LiNbO3 (Kovacs's constants) turned as Jiang's devices, with Andrushchak's p and n = 2.2.

    Parameters
    ----------
    cut : {"x", "y"}, default "y"
        The crystal axis normal to the film.
    phi : float, default 0.0
        The angle of crystal Z from the beam, in degrees.

    Returns
    -------
    Material
        The crystal, without electro-optic constants (their g0 has no electro-optic term).
    """
    from ..materials import LithiumNiobate
    from ..materials.piezoelectric import trigonal_photoelastic

    crystal = LithiumNiobate(
        rotation(cut, phi), n=INDEX, electro_optic=False, photoelastic=trigonal_photoelastic(ANDRUSHCHAK)
    )
    crystal.name = f"LiNbO3, {cut.upper()}-cut, Z at {phi:g}° from the beam"
    return crystal.cite("refractive index n", "isotropic, as Jiang 2019, S-p.2").cite(
        "photoelastic p", ANDRUSHCHAK_SOURCE
    )


def y_mirror_allowed(crystal: Material) -> bool:
    """Whether y → -y is a symmetry of the crystal (of its piezoelectric matrix, and so of c and p as well).

    Parameters
    ----------
    crystal : Material
        A piezoelectric crystal.

    Returns
    -------
    bool
        True for Y-cut φ = 0 or 180 (crystal X across the beam), False for the other cuts and angles here.
    """
    from ..materials.tensors import piezoelectric_mirror_parity

    return piezoelectric_mirror_parity(crystal.piezoelectric, (0.0, 1.0, 0.0)) is not None


# ------------------------------------------------------------------------------------------------- geometry


def taper(i: int) -> dict[str, float]:
    """Cell `i` of the taper, -12 ... 12 (0 the defect, ±12 the mirror): p_m + (p_d - p_m) cos²(π i / 24).

    Parameters
    ----------
    i : int
        The cell, counted from the defect; beyond ±12 the mirror cell.

    Returns
    -------
    dict of str to float
        a, w1, w2, hx, hy in µm (top face).
    """
    weight = np.cos(np.pi * i / (2 * TAPER)) ** 2 if abs(i) <= TAPER else 0.0
    return {key: MIRROR[key] + (DEFECT[key] - MIRROR[key]) * weight for key in MIRROR}


def cell_list(mirror_cells: int) -> list[dict[str, float]]:
    """The cells of the cavity from left to right, each with its centre ``x``: `mirror_cells` mirror cells on each
    side of the 25 taper cells, the defect cell centred at x = 0.

    Parameters
    ----------
    mirror_cells : int
        Mirror cells beyond each end of the taper.

    Returns
    -------
    list of dict
        a, w1, w2, hx, hy and x (µm).
    """
    n = TAPER + mirror_cells
    cells = [taper(i) for i in range(-n, n + 1)]
    x = 0.0
    for i in range(n, len(cells)):  # the right half, from the defect out
        cells[i]["x"] = x
        if i + 1 < len(cells):
            x += (cells[i]["a"] + cells[i + 1]["a"]) / 2
    for i in range(n - 1, -1, -1):
        cells[i]["x"] = -cells[2 * n - i]["x"]
    return cells


def edge(cells: Sequence[dict[str, float]], samples: int = 16) -> list[NDArray[np.floating]]:
    """The +y edge of the beam's top face, per cell, as points from left to right, and its outward normals.

    In each cell w(x) = w1 - (w1 - w_b)(1 - cos 2πs)/2 with s = (x - x_c)/a in [-1/2, 1/2], and w_b running linearly
    from the cell's left end to its right end: the mean of its w2 and its neighbour's there (its own w2 at an end of
    the beam).

    Parameters
    ----------
    cells : sequence of dict
        The cells (a, w1, w2 and x).
    samples : int, default 16
        Points per cell.

    Returns
    -------
    list of ndarray of float, shape (samples + 1, 4)
        Per cell: x, y (the half width), and the outward unit normal (n_x, n_y).
    """
    out = []
    for j, c in enumerate(cells):
        left = (c["w2"] + cells[j - 1]["w2"]) / 2 if j > 0 else c["w2"]
        right = (c["w2"] + cells[j + 1]["w2"]) / 2 if j + 1 < len(cells) else c["w2"]
        s = np.linspace(-0.5, 0.5, samples + 1)
        wb = left + (right - left) * (s + 0.5)
        h, dh = (1 - np.cos(2 * np.pi * s)) / 2, np.pi * np.sin(2 * np.pi * s)
        y = (c["w1"] - (c["w1"] - wb) * h) / 2
        slope = ((right - left) * h - (c["w1"] - wb) * dh) / (2 * c["a"])
        norm = np.sqrt(1 + slope**2)
        out.append(np.column_stack([c["x"] + c["a"] * s, y, -slope / norm, 1 / norm]))
    return out


def _outline_wire(pieces: Sequence[NDArray[np.floating]], offset: float, z: float):
    """A closed wire of the beam's outline at height z, the edge moved out along its normal by `offset` (µm; at the
    cells' ends along y, where the edge is all but parallel to x): one spline per cell on each side, straight ends."""
    from netgen.occ import Pnt, Segment, SplineInterpolation, Wire

    shifted = []
    for p in pieces:
        moved = np.column_stack([p[:, 0] + offset * p[:, 2], p[:, 1] + offset * p[:, 3]])
        moved[[0, -1], 0] = p[[0, -1], 0]  # the cell's ends stay in their planes, so that neighbours meet there
        moved[[0, -1], 1] = p[[0, -1], 1] + offset
        shifted.append(moved)
    edges = [SplineInterpolation([Pnt(float(x), float(-y), z) for x, y in p]) for p in shifted]  # -y, left to right
    first, last = shifted[0][0], shifted[-1][-1]
    edges.append(Segment(Pnt(float(last[0]), float(-last[1]), z), Pnt(float(last[0]), float(last[1]), z)))
    edges += [SplineInterpolation([Pnt(float(x), float(y), z) for x, y in p[::-1]]) for p in shifted[::-1]]
    edges.append(Segment(Pnt(float(first[0]), float(first[1]), z), Pnt(float(first[0]), float(-first[1]), z)))
    return Wire(edges)


def _hole(x: float, hx: float, hy: float, t: float):
    """An elliptical hole through the film, full axes hx, hy on the top face (z = t/2), narrowing downwards."""
    from netgen.occ import ThruSections

    from ..geom import primitives as P

    inset = t * tan(radians(HOLE_WALL))
    bottom = P.ellipse_face(x, 0.0, hx / 2 - inset, hy / 2 - inset, -t / 2)
    top = P.ellipse_face(x, 0.0, hx / 2, hy / 2, t / 2)
    return ThruSections([bottom.wires[0], top.wires[0]])


def beam(cells: Sequence[dict[str, float]], t: float = THICKNESS, samples: int = 16):
    """The LiNbO3 of a beam of cells, -t/2 < z < t/2, its walls sloped (module docstring).

    Parameters
    ----------
    cells : sequence of dict
        The cells (a, w1, w2, hx, hy and x), left to right.
    t : float, default THICKNESS
        The film's thickness, in µm.
    samples : int, default 16
        Points per cell along each edge's spline.

    Returns
    -------
    netgen.occ.TopoDS_Shape
        The solid.
    """
    from netgen.occ import ThruSections

    pieces = edge(cells, samples)
    outward = t * tan(radians(EDGE_WALL))
    # One loft per cell, fused: a loft between outlines of many splines each came out twisted (netgen 6.2.2608)
    body = None
    for piece in pieces:
        solid = ThruSections([_outline_wire([piece], outward, -t / 2), _outline_wire([piece], 0.0, t / 2)])
        body = solid if body is None else body + solid
    holes = _hole(cells[0]["x"], cells[0]["hx"], cells[0]["hy"], t)
    for c in cells[1:]:
        holes = holes + _hole(c["x"], c["hx"], c["hy"], t)
    return body - holes


def unit_cell(
    cut: str = "y",
    phi: float = 0.0,
    cell: dict[str, float] | None = None,
    vacuum: float = 0.6,
    mirror: bool | None = None,
    nominal: dict[str, float] | None = None,
) -> Structure:
    """One cell of the beam in vacuum, periodic along x, the hole at its centre.

    Parameters
    ----------
    cut : {"x", "y"}, default "y"
        The crystal axis normal to the film.
    phi : float, default 0.0
        The angle of crystal Z from the beam, in degrees.
    cell : dict, optional
        a, w1, w2, hx, hy (µm, top face). Default `MIRROR`.
    vacuum : float, default 0.6
        Vacuum beyond the beam's widest point and its faces, to the grounded "outer" walls (µm).
    mirror : bool, optional
        Model y > 0 only, with the mirror plane sym_y. Default: where the crystal allows it (`y_mirror_allowed`).
    nominal : dict, optional
        Nominal frequencies for the mesh. Default ``{"mechanics": 2e9, "optics": 194e12}``.

    Returns
    -------
    Structure
        Regions ``ln`` and ``vacuum``.
    """
    from netgen.occ import Glue

    from ..geom import primitives as P
    from ..materials import Vacuum
    from ..model import Structure

    c = dict(cell or MIRROR, x=0.0)
    a, t = c["a"], THICKNESS
    crystal = material(cut, phi)
    mirror = y_mirror_allowed(crystal) if mirror is None else mirror
    side = c["w1"] / 2 + t * tan(radians(EDGE_WALL)) + vacuum
    top = t / 2 + vacuum
    slab = beam([c], t)
    low = 0.0 if mirror else -side
    if mirror:
        slab = slab * P.box((-a, 0.0, -t), (a, side, t))
    slab = slab.mat("ln")
    air = (P.box((-a / 2, low, -top), (a / 2, side, top)) - slab).mat("vacuum")
    shape = Glue([slab, air])
    mirrors = ("y",) if mirror else ()
    P.name_outside_faces(
        shape, mirrors=mirrors, periodic={"x": a}, outer={"y": side if mirror else (-side, side), "z": (-top, top)}
    )
    return Structure(
        shape,
        {"ln": crystal, "vacuum": Vacuum()},
        mirrors=mirrors,
        periodic={"x": a},
        nominal=nominal or {"mechanics": 2e9, "optics": 194e12},
        name=f"Jiang 2019 cell (a = {a * 1e3:.0f} nm), {crystal.name}",
    )


def shield_cell(cut: str = "y", phi: float = 0.0, vacuum: float = 0.6, aluminium: bool = True) -> Structure:
    """One cell of the phononic shield with its Al, periodic along x here (along the beam's y on the chip).

    The shield runs across the beam: the beam's (x, y) are this cell's (-y, x). The LiNbO3 block (650 nm along the
    shield, 600 nm across) and connector (50 nm) widen downwards at 11° (the drawing's trapezoids, Fig. 1(b)); the
    Al (100 nm) covers the top face. Its faces are named ``electrode_al``. Features: the film's thickness
    throughout (group "thickness") and the connector's width at mid-height (group "width"), which the mesh presets
    size by their default number of elements across (`geom.chain.unit_cell`).

    Parameters
    ----------
    cut : {"x", "y"}, default "y"
        The crystal axis normal to the film, of the beam's crystal frame.
    phi : float, default 0.0
        The angle of crystal Z from the beam, in degrees.
    vacuum : float, default 0.6
        Vacuum around the cell, to the grounded "outer" walls (µm).
    aluminium : bool, default True
        With the Al on top; False: the LiNbO3 alone (no electrode).

    Returns
    -------
    Structure
        Regions ``ln``, ``al`` (with the Al) and ``vacuum``.
    """
    from ..geom import chain
    from ..materials import LithiumNiobate, electrode_metal
    from ..materials.tensors import rotation_about

    s, t = SHIELD, THICKNESS
    crystal = LithiumNiobate(rotation_about("z", -90.0) @ rotation(cut, phi), electro_optic=False, photoelastic=False)
    crystal.name = f"LiNbO3, {cut.upper()}-cut, Z at {phi:g}° from the beam (the shield along the beam's y)"
    layers = [("ln", -t / 2, t / 2, 90.0 - EDGE_WALL)]
    materials = {"ln": crystal}
    if aluminium:
        layers.append(("al", t / 2, t / 2 + s["aluminium"]))
        materials["al"] = electrode_metal("Al")
    return chain.unit_cell(
        chain.ChainCell(s["period"], (s["along"], s["across"]), s["connector"]),
        layers,
        materials,
        {"mechanics": 2e9},
        vacuum=vacuum,
        drawn="top",
        electrodes={"al": "electrode_al"} if aluminium else None,
        features=("ln thickness", "tether width"),
        name=f"Jiang 2019 shield cell, {crystal.name}" + ("" if aluminium else ", no Al"),
    )


# ------------------------------------------------------------------------------------------------- comparisons


BAND_REACH = 1.04
"""Our modes up to this times their highest read-off frequency count as the bands they show: a band 4 % above the
top of their figure is taken as theirs, one further up as beyond it."""


class BandDeviation(NamedTuple):
    """Our modes at one wavevector against a list of read-off frequencies (`band_deviation`).

    Parameters
    ----------
    mean : float
        The mean relative deviation ``|ours/theirs - 1|``.
    text : str
        Ours against theirs, GHz, and how they were matched.
    in_order : bool
        True if we have as many modes up to `BAND_REACH` times their highest as they show, and they were matched in
        order; False if each of theirs was matched to our nearest (two of theirs may then share one of ours, and a
        missing band costs nothing: `mean` flatters, and `band_count` fails).
    found : int
        How many modes we have up to `BAND_REACH` times their highest.
    """

    mean: float
    text: str
    in_order: bool
    found: int


def band_deviation(ours: NDArray[np.floating], theirs: Sequence[float]) -> BandDeviation:
    """The mean ``|ours/theirs - 1|`` of a list of read-off frequencies against our modes at one wavevector.

    In order when we have as many modes up to `BAND_REACH` times their highest as they show; else each of theirs
    against our nearest, which `BandDeviation.in_order` and the text say. The counts themselves are compared by
    `band_count`.

    Parameters
    ----------
    ours : ndarray of float
        Our frequencies there, Hz.
    theirs : sequence of float
        Theirs, GHz.

    Returns
    -------
    BandDeviation
        The mean relative deviation, the text, and whether the counts matched.
    """
    ours = np.sort(ours[np.isfinite(ours)]) / 1e9
    theirs = np.sort(np.asarray(theirs, float))
    kept = ours[ours < theirs[-1] * BAND_REACH]
    in_order = len(kept) == len(theirs)
    if in_order:
        matched, how = kept, "in order"
    else:
        matched = np.array([ours[np.argmin(np.abs(ours - f))] for f in theirs])
        how = f"nearest ({len(kept)} of ours, {len(theirs)} of theirs)"
    text = f"{np.round(matched, 3).tolist()} against {theirs.tolist()} ({how})"
    return BandDeviation(float(np.mean(np.abs(matched / theirs - 1))), text, in_order, len(kept))


def band_count(deviation: BandDeviation, theirs: Sequence[float], bands: str, source: str) -> Comparison:
    """Our number of modes at one wavevector against the number of read-off frequencies there: exact.

    The companion of `band_deviation`, whose mean ignores a missing or an extra band: this row fails on one.

    Parameters
    ----------
    deviation : BandDeviation
        `band_deviation` of our modes there against `theirs`.
    theirs : sequence of float
        Their read-off frequencies, GHz.
    bands : str
        Which bands, for the label, e.g. ``"y-symmetric bands at X"``.
    source : str
        Where `theirs` come from.

    Returns
    -------
    Comparison
        Our count up to `BAND_REACH` times their highest against theirs, tolerance 0.
    """
    reach = max(theirs) * BAND_REACH
    return Comparison(f"{bands} below {reach:.2f} GHz (count)", deviation.found, len(theirs), 0.0, source)


def _label(bands: Bands, kind: str) -> str:
    return next(label for label in bands.labels if label.endswith(kind) and not label.endswith("anti" + kind))


# ------------------------------------------------------------------------------------------------- runs


def run_unit_cell(level: str = "smoke", coupled: bool = True, backend: str = "auto") -> BenchmarkReport:
    """The mirror cell's mechanical bands from Γ to X in Y-cut φ = 0, against Fig. 1(d).

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        `LEVELS`; also the tolerance.
    coupled : bool, default True
        With the piezoelectric coupling (u and φ, vacuum grounded 0.6 µm away), as their bands; else the mechanics
        alone (their bands are then not met: it shows what the coupling does).
    backend : str, default "auto"
        The direct solver.

    Returns
    -------
    BenchmarkReport
        The y-symmetric gap's edges, and the mean deviation and the number of the bands at Γ and X per class; the
        `Bands` under ``results["bands"]``.
    """
    from ..physics import piezo
    from ..solve.eigen import bloch

    settings = LEVELS[level]
    reference = references("jiang2019")
    tol = reference[level]
    model = unit_cell("y", 0.0, vacuum=settings["vacuum"]).mesh(settings["preset"], quiet=True)
    started = time.perf_counter()
    bands = bloch.solve(
        model,
        k=bloch.path("Γ", "X", n=settings["steps"]),
        physics="mechanics",
        window=MECHANICAL_WINDOW,
        order=settings["order"],
        piezoelectric=piezo.Electrodes() if coupled else False,
        backend=backend,
        quiet=True,
    )
    seconds = time.perf_counter() - started
    even, odd = _label(bands, "symmetric"), _label(bands, "antisymmetric")
    gap = bands.gap_containing(INSIDE_GAP, even) or (np.nan, np.nan)
    low, high = reference["mirror_gap_GHz"]
    source = "Jiang 2019, Fig. 1(d), read off"
    report = BenchmarkReport("jiang2019_unit_cell", level)
    report.comparisons = [
        Comparison("y-symmetric gap, lower edge (Hz)", gap[0], low * 1e9, tol["gap_rel_tol"], "Jiang 2019, p. 2"),
        Comparison("y-symmetric gap, upper edge (Hz)", gap[1], high * 1e9, tol["gap_rel_tol"], "Jiang 2019, p. 2"),
    ]
    notes = {}
    for label, kind in ((even, "symmetric"), (odd, "antisymmetric")):
        for point in ("Γ", "X"):
            ours = bands.frequencies(label)[bands.nearest_k(point)]
            theirs = reference[f"mirror_{kind}_{'gamma' if point == 'Γ' else 'x'}_GHz"]
            deviation = band_deviation(ours, theirs)
            report.comparisons.append(
                Comparison(f"y-{kind} bands at {point}: mean |rel. dev.|", deviation.mean, 0.0,
                           tol["bands_mean_tol"], source)
            )  # fmt: skip
            report.comparisons.append(band_count(deviation, theirs, f"y-{kind} bands at {point}", source))
            notes[f"y-{kind} at {point} (GHz)"] = deviation.text
    report.notes = {
        "mesh": model.report.status_line(),
        "coupled": coupled,
        "unknowns per class": bands.classes[even]["unknowns"],
        **notes,
        "seconds": round(seconds, 1),
    }
    report.results = {"bands": bands}
    return report


def run_optical_bands(level: str = "smoke", backend: str = "auto") -> BenchmarkReport:
    """The mirror cell's TE-like optical gap at X, y-symmetric class, against Fig. 1(c).

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        `OPTICAL_LEVELS`; also the tolerance.
    backend : str, default "auto"
        The direct solver.

    Returns
    -------
    BenchmarkReport
        The gap's edges at X; the `Bands` under ``results["bands"]``.
    """
    from ..solve.eigen import bloch

    settings = OPTICAL_LEVELS[level]
    reference = references("jiang2019")
    tol = reference[level]["optical_rel_tol"]
    model = unit_cell("y", 0.0, vacuum=settings["air"]).mesh(settings["preset"], quiet=True)
    started = time.perf_counter()
    bands = bloch.solve(
        model,
        k="X",
        physics="optics",
        symmetry=OPTICAL_CLASS,
        window=OPTICAL_WINDOW,
        order=settings["order"],
        backend=backend,
        quiet=True,
    )
    seconds = time.perf_counter() - started
    below, above = bands.gap_at("X", around=INSIDE_OPTICAL_GAP)
    low, high = reference["optical_gap_at_X_THz"]
    source = "Jiang 2019, Fig. 1(c), read off"
    report = BenchmarkReport("jiang2019_optical_bands", level)
    report.comparisons = [
        Comparison("TE gap at X, lower edge (Hz)", or_nan(below), low * 1e12, tol, source),
        Comparison("TE gap at X, upper edge (Hz)", or_nan(above), high * 1e12, tol, source),
    ]
    at_x = np.sort(bands.frequencies()[0])
    report.notes = {
        "mesh": model.report.status_line(),
        "unknowns": bands.classes[bands.labels[0]]["unknowns"],
        "y-symmetric modes at X (THz)": str(np.round(at_x[np.isfinite(at_x)] / 1e12, 1).tolist()),
        "n": INDEX,
        "seconds": round(seconds, 1),
    }
    report.results = {"bands": bands}
    return report


def run_shield(
    level: str = "smoke", coupled: bool = True, backend: str = "auto", aluminium: bool = True
) -> BenchmarkReport:
    """The shield cell's complete gap, Al included (or left out: `aluminium`), against Fig. 1(e).

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        `LEVELS`; also the tolerance.
    coupled : bool, default True
        With the piezoelectric coupling, the Al grounded; else the mechanics alone.
    backend : str, default "auto"
        The direct solver.
    aluminium : bool, default True
        With the Al; False: the LiNbO3 alone, coupled with no electrode (the potential grounded at the outer walls).

    Returns
    -------
    BenchmarkReport
        The edges of the widest complete gap between 1 and 3 GHz (theirs is the widest in Fig. 1(e)); the bands at Γ
        and X among the notes; the `Bands` under ``results["bands"]``.
    """
    from ..physics import piezo
    from ..solve.eigen import bloch

    settings = LEVELS[level]
    reference = references("jiang2019")
    tol = reference[level]["shield_rel_tol"]
    model = shield_cell(vacuum=settings["vacuum"], aluminium=aluminium).mesh(settings["preset"], quiet=True)
    electrodes = (piezo.Electrodes({"al": ["electrode_al"]}) if aluminium else True) if coupled else False
    started = time.perf_counter()
    bands = bloch.solve(
        model,
        k=bloch.path("Γ", "X", n=settings["steps"]),
        physics="mechanics",
        window=SHIELD_WINDOW,
        order=settings["order"],
        piezoelectric=electrodes,
        backend=backend,
        quiet=True,
    )
    seconds = time.perf_counter() - started
    gap = bands.widest_gap(SHIELD_GAP_RANGE)
    low, high = reference["shield_gap_GHz"]
    source = "Jiang 2019, p. 3"
    report = BenchmarkReport("jiang2019_shield" + ("" if aluminium else "_no_al"), level)
    report.comparisons = [
        Comparison("shield's complete gap, lower edge (Hz)", gap[0], low * 1e9, tol, source),
        Comparison("shield's complete gap, upper edge (Hz)", gap[1], high * 1e9, tol, source),
    ]
    notes = {}
    for point, key in (("Γ", "shield_gamma_GHz"), ("X", "shield_x_GHz")):
        ours = bands.frequencies()[bands.nearest_k(point)]
        deviation = band_deviation(ours, reference[key])
        notes[f"bands at {point} (GHz), mean |rel. dev.| {deviation.mean:.3f}"] = deviation.text
    report.notes = {
        "mesh": model.report.status_line(),
        "coupled": coupled,
        "aluminium": aluminium,
        "unknowns": bands.classes[bands.labels[0]]["unknowns"],
        **notes,
        "seconds": round(seconds, 1),
    }
    report.results = {"bands": bands}
    return report


# ------------------------------------------------------------------------------------------------- cavity and g0

CAVITY_LEVELS = {
    # mesh preset and its overrides, element orders of the optics and the mechanics, mirror cells beyond each end of
    # the taper, air and PML (µm), the piezoelectric coupling in the mechanics. Both levels have the air and PML of
    # geom.surroundings, 0.75 and 0.5 µm (VALIDATION.md, "Meshing and PML").
    # smoke: the taper alone, the PML in 2 element layers, the optics at order 1 (about 0.22M unknowns; at order 2
    # about 1M, beyond the office desktop): a first look at g0, its sweep and the breathing mode. The holes' bottom
    # ellipses (semi-axes 44 x 309 nm, radius of curvature 6 nm at their tips) make netgen refine them;
    # curvature_safety 0.5 relaxes it. With 0.4 µm of air and PML the mesh had 16% fewer elements, and the PML
    # ranked the optical modes wrongly: Q 834 at 191.8 THz above Q 677 at 199.8 THz (now 382 and 2920).
    "smoke": dict(
        preset="smoke", mesh=dict(curvature_safety=0.5, pml_layers=2), optical_order=1, order=2, mirror_cells=0,
        air=0.75, pml=0.5, coupled=True,
    ),
    # full: six mirror cells a side, the optics at order 2 (2.7M unknowns with 0.6 µm of air: a simulation computer).
    # It meshes with the "smoke" preset too (curvature_safety 1): "full" is the longer beam and the order, not the
    # mesh preset of that name.
    "full": dict(
        preset="smoke", mesh=dict(curvature_safety=1.0), optical_order=2, order=2, mirror_cells=6, air=0.75,
        pml=0.5, coupled=True,
    ),
}  # fmt: skip
SWEEP = np.arange(0.0, 180.0, 15.0)  # φ in degrees, both cuts
TAPER_END = cell_list(0)[-1]["x"]  # µm: the centre of cell 12, the first mirror cell (the taper is |x| below this)
DEFECT_SHARE = (0.5, 1.0)  # the share of a mode's energy in the taper (`cavity`'s defect_fraction), as nanobeam's


def cavity(mirror_cells: int = 10, air: float = 1.0, pml: float = 0.75, cut: str = "y", phi: float = 0.0) -> Structure:
    """The defect cavity: the 25 taper cells and `mirror_cells` mirror cells beyond each end, free ends, in air with a
    box PML; y > 0 only (sym_y), so the crystal must have the mirror y → -y (Y-cut φ = 0, the default).

    Parameters
    ----------
    mirror_cells : int, default 10
        Mirror cells beyond each end of the taper.
    air : float, default 1.0
        Air beyond the beam's ends, side and faces, before the PML (µm).
    pml : float, default 0.75
        The PML's thickness (µm).
    cut : {"x", "y"}, default "y"
        The crystal axis normal to the film.
    phi : float, default 0.0
        The angle of crystal Z from the beam, in degrees.

    Returns
    -------
    Structure
        Regions ``ln``, ``air`` and ``pml``, with the mode selector ``defect_fraction``: the share of a mode's
        energy (ε|E|² or ρ|u|², outside the PML) in the taper, ``|x|`` < `TAPER_END`, as the builders of geom.nanobeam
        measure it.

    Raises
    ------
    ValueError
        If the crystal has no mirror y → -y.

    Notes
    -----
    The air and the PML are the box of ``geom.surroundings.air_and_pml`` on both sides of x = 0 and z = 0. The beam
    ends in the air (free ends), so there is no si_pml region and the PMLSpec is made here, with a start on the low
    side of x and z, rather than by ``surroundings.pml_spec``.
    """
    from netgen.occ import Glue

    from ..geom import primitives as P
    from ..geom import surroundings as S
    from ..materials import Vacuum
    from ..model import PMLSpec, Structure
    from ..solve.eigen import modes

    crystal = material(cut, phi)
    if not y_mirror_allowed(crystal):
        raise ValueError(f"{crystal.name} has no mirror y -> -y: the half cavity cannot be modelled.")
    cells = cell_list(mirror_cells)
    t = THICKNESS
    end = cells[-1]["x"] + cells[-1]["a"] / 2
    x_air = end + air
    around = S.air_and_pml("box", x_air, MIRROR["w1"] / 2 + t * tan(radians(EDGE_WALL)), t, air, pml, mirrors=("y",))
    (ya, za), outer = around.air_edge, around.outer
    slab = (beam(cells, t) * P.box((-2 * x_air, 0.0, -t), (2 * x_air, 2 * ya, t))).mat("ln")
    air_region = (around.inner - slab).mat("air")
    shell = (around.everything - around.inner).mat("pml")
    shape = Glue([slab, air_region, shell])
    P.name_outside_faces(
        shape, mirrors=("y",), outer={"x": (-outer[0], outer[0]), "y": outer[1], "z": (-outer[2], outer[2])}
    )

    def defect_fraction(model, mode):
        """Share of the mode's energy in the taper: near 1 for a mode confined there, small for one in the mirror
        cells or at the free ends."""
        return modes.box_share(model, mode, (-TAPER_END, None, None), (TAPER_END, None, None))

    return Structure(
        shape,
        {"ln": crystal, "air": Vacuum(), "pml": Vacuum()},
        mirrors=("y",),
        pml=PMLSpec(regions=("pml",), thickness=pml, start=(x_air, ya, za), start_low=(-x_air, None, -za)),
        nominal={"mechanics": 2e9, "optics": 195e12},
        selectors={"defect_fraction": defect_fraction},
        name=f"Jiang 2019 cavity, {mirror_cells} mirror cells beyond the taper, {crystal.name}",
    )


def y_symmetric_part(p: NDArray[np.floating]) -> NDArray[np.floating]:
    """The part of a Voigt matrix that the mirror y → -y leaves as it is: p_IJ with I or J (not both) in {yz, xy}
    set to 0.

    Over a structure with that mirror, between an optical and a mechanical mode both symmetric about it, the other
    part integrates to zero; a model of y > 0 alone (sym_y) needs it removed before it doubles the integral.

    Parameters
    ----------
    p : ndarray of float, shape (6, 6)
        The matrix in the simulation's axes.

    Returns
    -------
    ndarray of float, shape (6, 6)
        Its even part.
    """
    odd = np.isin(np.arange(6), (3, 5))
    return np.where(odd[:, None] ^ odd[None, :], 0.0, p)


def run_g0(level: str = "smoke", backend: str = "auto", quiet: bool = True) -> BenchmarkReport:
    """g0 against the in-plane angle on X- and Y-cut, on the mode profiles of the design crystal, against Fig. S3.

    The cavity (`cavity`) in Y-cut φ = 0: of its TE-like optical modes (PEC on y = 0) in 180-210 THz with at least
    half their energy in the taper (``defect_fraction``), the one of highest Q; of its y-symmetric mechanical modes
    in 1.7-2.5 GHz (with the piezoelectric coupling at both levels) with at least half their energy in the taper,
    the one with the largest g0 there. Then, as Jiang do (S-p.2), the same two mode profiles with the photoelastic
    matrix turned to each cut and angle (its y-even part, `y_symmetric_part`); g_MB does not change.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        `CAVITY_LEVELS`; also the tolerances. Both levels have 0.75 µm of air and a 0.5 µm PML. ``"smoke"``: the
        taper alone (no mirror cells), the optics at order 1: the optical Q is low, the frequencies and g0 a first
        look, and the taper is nearly the whole beam, so its share passes almost any mode. ``"full"``: six mirror
        cells beyond each end of the taper, the optics at order 2 (a simulation computer).
    backend : str, default "auto"
        The direct solver.
    quiet : bool, default True
        No progress lines.

    Returns
    -------
    BenchmarkReport
        At X-cut 135°: g0, g_PE and g_MB; g0 at X- and Y-cut 90°; p'_22 at X-cut 135°; the breathing mode's frequency
        and effective mass. The whole sweep among the notes; the modes and the coupling tables under ``results``.

    Raises
    ------
    RuntimeError
        If no optical or no mechanical mode is confined in the taper, with the table of the modes found.
    """
    from ..physics import mechanics, optics, piezo
    from ..results.coupling import CouplingTable

    settings = CAVITY_LEVELS[level]
    reference = references("jiang2019")
    tol = reference[level]
    structure = cavity(settings["mirror_cells"], settings["air"], settings["pml"])
    started = time.perf_counter()
    model = structure.mesh(settings["preset"], quiet=quiet, **settings["mesh"])
    meshed = time.perf_counter()
    optical = optics.solve(
        model,
        near=195e12,
        n_modes=6,
        symmetry=OPTICAL_CLASS,
        order=settings["optical_order"],
        quiet=quiet,
        backend=backend,
    )
    inside = optical.select(window=(180e12, 210e12), defect_fraction=DEFECT_SHARE)
    if not len(inside):
        raise RuntimeError("No optical mode in 180-210 THz confined in the taper:\n" + optical.table())
    optical_mode = inside.highest_q()
    electrodes = piezo.Electrodes() if settings["coupled"] else False
    mechanical = mechanics.solve(
        model,
        window=(1.7e9, 2.5e9),
        n_modes=12,
        symmetry={"y": "symmetric"},
        order=settings["order"],
        piezoelectric=electrodes,
        quiet=quiet,
        backend=backend,
    )
    solved = time.perf_counter()
    # The confined modes by their place in `mechanical` (the rows of g0's table). converged=False: the selection
    # leaves out no mode the solver returned, as `g0` below takes every one of them.
    kept = {id(mode) for mode in mechanical.select(converged=False, defect_fraction=DEFECT_SHARE)}
    confined = [j for j, mode in enumerate(mechanical) if id(mode) in kept]
    if not confined:
        raise RuntimeError("No mechanical mode in 1.7-2.5 GHz confined in the taper:\n" + mechanical.table())
    first, breathing, sweep, every = _g0_sweep(model, optical_mode, mechanical, confined, backend, quiet)
    seconds = time.perf_counter() - solved

    def terms(row):  # g_MB, signed g_PE (positive when it adds to g_MB), g0: kHz
        mb = abs(row["g_mb"]) / (2 * np.pi) / 1e3
        pe = abs(row["g_pe"]) / (2 * np.pi) / 1e3 * (1 if CouplingTable.same_sign(row) else -1)
        return mb, pe, CouplingTable.g0(row) / 1e3

    mb, pe, total = terms(sweep["x", 135.0])
    row = sweep["x", 135.0]
    p22 = photoelastic("x", 135.0)[1, 1]
    s3 = "Jiang 2019, Fig. S3(a), read off"
    report = BenchmarkReport("jiang2019_g0", level)
    report.comparisons = [
        Comparison("p'_22 at X-cut 135°", p22, reference["p22_x135"], tol["p22_rel_tol"],
                   "Jiang 2019, S-p.2; tensor algebra on Andrushchak's constants, no FE: the orientation convention",
                   by_construction=True),
        Comparison("g0/2π at X-cut 135° (kHz)", total, reference["g0_x135_kHz"], tol["g0_rel_tol"], s3),
        Comparison("g_PE/2π at X-cut 135° (kHz)", pe, reference["g_pe_x135_kHz"], tol["g0_rel_tol"], s3),
        Comparison("g_MB/2π (kHz)", mb, reference["g_mb_kHz"], tol["g_mb_rel_tol"], s3),
        Comparison("g0/2π at X-cut 90° (kHz)", terms(sweep["x", 90.0])[2], reference["g0_x90_kHz"],
                   tol["g0_rel_tol"], s3),
        Comparison("g0/2π at Y-cut 90° (kHz)", terms(sweep["y", 90.0])[2], reference["g0_y90_kHz"],
                   tol["g0_rel_tol"], "Jiang 2019, Fig. S3(b), read off"),
        Comparison("breathing mode (Hz)", row["mechanical_frequency"].real, reference["breathing_GHz"] * 1e9,
                   tol["breathing_rel_tol"], "Jiang 2019, p. 2 (~2.1 GHz; 1.90 GHz dashed in Fig. 1(d, e))"),
        Comparison("effective mass (fg)", row["effective_mass"] * 1e18, reference["effective_mass_fg"],
                   tol["mass_rel_tol"], "Jiang 2019, p. 2"),
    ]  # fmt: skip
    report.notes = {
        "mesh": model.report.status_line(),
        "optical mode": f"{optical_mode[0].frequency.real / 1e12:.2f} THz, Q {abs(optical_mode[0].Q):.3g} (theirs "
        "~200 THz, Q_rad ~4e6 with ~20 mirror cells a side)",
        "share in the taper: optical mode, breathing mode": f"{optical_mode[0].diagnostics['defect_fraction']:.3f}, "
        f"{mechanical[breathing].diagnostics['defect_fraction']:.3f}",
        "mechanical modes (GHz), g0/2π (kHz) in Y-cut 0°": "; ".join(
            f"{r['mechanical_frequency'].real / 1e9:.4f} {CouplingTable.g0(r) / 1e3:.1f}" for r in first
        ),
        "every mode at X-cut 135°: largest g0, its frequency; all in quadrature (kHz)": (
            f"{max(CouplingTable.g0(r) for r in every) / 1e3:.1f} at "
            f"{max(every, key=CouplingTable.g0)['mechanical_frequency'].real / 1e9:.4f} GHz; "
            f"{np.sqrt(sum(CouplingTable.g0(r) ** 2 for r in every)) / 1e3:.1f}"
        ),
        "X-cut sweep φ: (g_PE, g0) kHz": "; ".join(
            f"{phi:.0f}: ({terms(sweep['x', phi])[1]:.0f}, {terms(sweep['x', phi])[2]:.0f})" for phi in SWEEP
        ),
        "Y-cut sweep φ: (g_PE, g0) kHz": "; ".join(
            f"{phi:.0f}: ({terms(sweep['y', phi])[1]:.0f}, {terms(sweep['y', phi])[2]:.0f})" for phi in SWEEP
        ),
        "theirs (Fig. S3, ±3 kHz)": reference["g0_sweep_fig_s3"],
        "unknowns": f"optics {optical.runs[0]['unknowns']:,}, mechanics {mechanical.runs[0]['unknowns']:,}",
        "seconds": f"mesh {meshed - started:.0f}, modes {solved - meshed:.0f}, g0 sweep {seconds:.0f}",
    }
    report.results = {"optics": optical, "mechanics": mechanical, "coupling": first, "x135": every, "sweep": sweep}
    return report


def _g0_sweep(model, optical_mode, mechanical, confined: list[int], backend: str, quiet: bool):
    """g0 of every mechanical mode in the design crystal, the breathing mode (of the `confined`, the largest g0),
    and its g0 with the photoelastic matrix turned to each cut and angle of `SWEEP`; the matrix is put back after.

    Returns (first, breathing, sweep, every): the coupling table in the design crystal, the breathing mode's index
    in `mechanical`, ``{(cut, φ): its row}``, and the table of every mode at X-cut 135°.
    """
    from ..physics.optomechanics import Coupling, g0
    from ..results.coupling import CouplingTable

    ln = model.materials["ln"]
    design_p = ln.photoelastic
    coupling = Coupling.for_modes(optical_mode, mechanical, backend=backend)
    try:
        first = g0(optical_mode, mechanical, coupling=coupling, quiet=quiet)
        breathing = max(confined, key=lambda j: CouplingTable.g0(first[j]))
        mode = mechanical[breathing : breathing + 1]
        sweep = {}
        for cut in ("x", "y"):
            for phi in SWEEP:
                ln.photoelastic = y_symmetric_part(photoelastic(cut, phi))
                sweep[cut, float(phi)] = g0(optical_mode, mode, coupling=coupling, quiet=quiet)[0]
        ln.photoelastic = y_symmetric_part(photoelastic("x", 135.0))
        every = g0(optical_mode, mechanical, coupling=coupling, quiet=quiet)  # every mode, at X-cut 135°
        sweep["x", 135.0] = every[breathing]
    finally:
        ln.photoelastic = design_p
        coupling.close()
    return first, breathing, sweep, every
