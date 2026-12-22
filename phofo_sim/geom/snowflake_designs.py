"""Snowflake designs as data: the crystal, the C-hole cavities and the published ones.

What a snowflake crystal and a C-hole cavity are, in numbers (numpy only, no netgen): geom.snowflake draws them,
and has every name of this file, so a design is made and changed through it:

>>> crystal = snowflake.published("SafaviNaeini2014")      # a SnowflakeCrystal: (a, r, w, t) = (500, 210, 75, 220) nm
>>> design = snowflake.published("Chen2026")               # a CHoleCavity: the crystal, the C-hole line and its taper
>>> design = design.replace(right_cells=10)

.. For readers of the code; the site lists these itself.

    SnowflakeCrystal
        Lattice constant, arm length and width, thickness, corner radii.
    CHole, CHoleCavity
        One C-shaped hole; the line of C-hole pairs along x with its taper (taper_factor), the snowflake rows beside
        it, and where each C-hole and snowflake sits.
    PUBLISHED, published
        Safavi-Naeini 2010 and 2014 (crystals); Ren 2020, Kersul 2023, Chen 2026 (cavities).
    corners, snowflake_outline, snowflake_points, chole_corners, chole_outline
        The outlines of the holes: their corners and corner radii, and as primitives.Polygon.

Notes
-----
Where the geometry comes from is in geom.snowflake. Lengths in µm.
"""

from __future__ import annotations

from dataclasses import astuple, dataclass, replace
from typing import TYPE_CHECKING

import numpy as np

from . import primitives as P
from . import registry
from .primitives import PERIMETER_INSET

if TYPE_CHECKING:
    from collections.abc import Mapping, Sequence
    from typing import Any

    from numpy.typing import ArrayLike, NDArray

MIN_FLAT = 0.002  # µm: a shorter flat between the two tip fillets is rounded away (SnowflakeCrystal.tip_radius)
SQRT3 = np.sqrt(3.0)


# --------------------------------------------------------------------------------------------------- designs


@registry.design()
@dataclass(frozen=True)
class SnowflakeCrystal:
    """The crystal: lattice constant, the snowflake's arm length and width, the slab thickness (µm).

    Parameters
    ----------
    lattice : float
        The lattice constant a: the distance between neighbouring holes, in µm.
    radius : float
        The arm length r: from the centre of a hole to the middle of an arm tip, in µm.
    width : float
        The width w of an arm, in µm.
    thickness : float
        The thickness t of the slab, in µm.
    tip_fillet : float, default 0.0
        Corner radius at the arm tips (µm); 0 for sharp. A tip fillet that leaves a flat shorter than ``MIN_FLAT``
        across the tip makes it a semicircle instead (`tip_radius`): Chen 2026's 40 nm on an 80.4 nm arm leaves
        0.4 nm, and netgen meshes such an edge with tiny elements (2.8 times as many in the cell, VALIDATION.md).
    notch_fillet : float, default 0.0
        Corner radius in the notches between arms (µm); 0 for sharp.
    name : str, default "snowflake"
        The name of the design, for error messages and the names of its structures.
    source : str, default ""
        Where the numbers come from (for a published design, the paper).
    """

    lattice: float
    radius: float
    width: float
    thickness: float
    tip_fillet: float = 0.0
    notch_fillet: float = 0.0
    name: str = "snowflake"
    source: str = ""

    def replace(self, **changes: Any) -> SnowflakeCrystal:
        """A copy with some parameters changed, e.g. ``crystal.replace(radius=0.200)``.

        Parameters
        ----------
        **changes
            The parameters to change, by name, with their new values.

        Returns
        -------
        SnowflakeCrystal
            The changed copy.
        """
        return replace(self, **changes)

    @property
    def tip_radius(self) -> float:
        """The fillet radius used at the arm tips (µm).

        The tip fillet, or w/2 when the flat between the fillets would be shorter than ``MIN_FLAT``.
        """
        if self.tip_fillet and self.width - 2 * self.tip_fillet < MIN_FLAT:
            return self.width / 2
        return self.tip_fillet

    def lattice_vectors(self) -> tuple[tuple[float, float, float], tuple[float, float, float]]:
        """The lattice vectors a1 and a2.

        Returns
        -------
        a1 : tuple of float
            The vector a (1, 0, 0), in µm.
        a2 : tuple of float
            The vector a (1/2, √3/2, 0), in µm.
        """
        a = self.lattice
        return (a, 0.0, 0.0), (a / 2, a * SQRT3 / 2, 0.0)

    def check(self) -> None:
        """Raise if the snowflake does not fit the cell or its corners cannot be rounded.

        Raises
        ------
        ValueError
            If the lattice, radius, width or thickness is not positive; if a fillet radius is negative; if the arms
            are too short to stick out of the centre; if they reach the neighbouring holes; if the tip fillet does
            not fit the arm's width; or if the fillets do not fit the arm sides.
        """
        a, r, w = self.lattice, self.radius, self.width
        if min(a, r, w, self.thickness) <= 0:
            raise ValueError(f"{self.name}: lattice, radius, width and thickness must be positive.")
        if min(self.tip_fillet, self.notch_fillet) < 0:
            raise ValueError(f"{self.name}: fillet radii cannot be negative.")
        if r <= w * SQRT3 / 2:
            raise ValueError(
                f"{self.name}: arms of width {w} µm need r > {w * SQRT3 / 2:.4g} µm to stick out of the "
                f"centre, not r = {r}."
            )
        # The rhombic cell's sides pass the arm-tip corners at (a/2 - r) sin 60° - w/4 (see geom.snowflake).
        clearance = (a / 2 - r) * SQRT3 / 2 - w / 4
        if clearance <= 0:
            raise ValueError(
                f"{self.name}: the arms (r = {r}, w = {w} µm) reach the neighbouring holes (a = {a} µm); "
                f"the webs between them would vanish."
            )
        if 2 * self.tip_fillet > w + MIN_FLAT:
            raise ValueError(f"{self.name}: a tip fillet of {self.tip_fillet} µm does not fit an arm {w} µm wide.")
        side = r - w * SQRT3 / 2  # from a notch to the next tip corner
        if self.tip_radius + self.notch_fillet / SQRT3 > side:
            raise ValueError(f"{self.name}: the fillets do not fit the arm sides ({side:.4g} µm long).")


PUBLISHED = {
    "SafaviNaeini2014": SnowflakeCrystal(
        0.500,
        0.210,
        0.075,
        0.220,
        name="SafaviNaeini2014",
        source="Safavi-Naeini et al., PRL 112, 153603 (2014), p. 1 (text); 'slightly rounded', no radius given",
    ),
    "SafaviNaeini2014_fig1": SnowflakeCrystal(
        0.500,
        0.200,
        0.075,
        0.220,
        name="SafaviNaeini2014_fig1",
        source="Safavi-Naeini et al., PRL 112, 153603 (2014): the bands of Fig. 1(b, c) are for r = 200 nm",
    ),
    "SafaviNaeini2010": SnowflakeCrystal(
        0.500,
        0.210,
        0.075,
        0.220,
        name="SafaviNaeini2010",
        source="Safavi-Naeini & Painter, Opt. Express 18, 14926 (2010), Sec. 2; sharp corners (Fig. 10)",
    ),
}


def published(name: str) -> SnowflakeCrystal | CHoleCavity:
    """A published crystal or C-hole cavity by name.

    Parameters
    ----------
    name : str
        One of the names in ``PUBLISHED``, e.g. ``"SafaviNaeini2014"`` or ``"Chen2026"``.

    Returns
    -------
    SnowflakeCrystal or CHoleCavity
        The design: a SnowflakeCrystal for a crystal, a CHoleCavity for a C-hole cavity.

    Raises
    ------
    ValueError
        If no published design has this name.
    """
    if name not in PUBLISHED:
        raise ValueError(f"No published snowflake design {name!r}. Known: {sorted(PUBLISHED)}.")
    return PUBLISHED[name]


# ------------------------------------------------------------------------------------------------- outline


def corners(crystal: SnowflakeCrystal, centre: ArrayLike = (0.0, 0.0)) -> tuple[NDArray[np.floating], list[float]]:
    """The 18 corners of a snowflake outline, anticlockwise from the notch below the arm along x.

    For each of the six arms: the notch before it and its two tip corners.

    Parameters
    ----------
    crystal : SnowflakeCrystal
        The crystal, for the arm length and width and the corner radii.
    centre : array_like of float, shape (2,), default (0.0, 0.0)
        The (x, y) of the centre of the hole, in µm.

    Returns
    -------
    corners : ndarray of float, shape (18, 2)
        The corners (x, y), in µm.
    radii : list of float
        The fillet radius of each corner, in µm.
    """
    r, w = crystal.radius, crystal.width
    points, radii = [], []
    for k in range(6):
        angle = np.radians(60 * k)
        along, across = np.array([np.cos(angle), np.sin(angle)]), np.array([-np.sin(angle), np.cos(angle)])
        notch = np.radians(60 * k - 30)
        points += [w * np.array([np.cos(notch), np.sin(notch)]), r * along - w / 2 * across, r * along + w / 2 * across]
        radii += [crystal.notch_fillet, crystal.tip_radius, crystal.tip_radius]
    return np.array(points) + np.asarray(centre, float), radii


def snowflake_outline(crystal: SnowflakeCrystal, centre: ArrayLike = (0.0, 0.0)) -> P.Polygon:
    """The outline of a snowflake hole as a ``primitives.Polygon`` with rounded corners.

    Parameters
    ----------
    crystal : SnowflakeCrystal
        The crystal, for the arm length and width and the corner radii.
    centre : array_like of float, shape (2,), default (0.0, 0.0)
        The (x, y) of the centre of the hole, in µm.

    Returns
    -------
    Polygon
        The outline: ``.face()`` is the hole as an OCC face, ``.segments()`` its lines and arcs,
        ``.points(z, spacing, inset)`` points along it.
    """
    points, radii = corners(crystal, centre)
    return P.polygon(points, radii)


def snowflake_points(
    crystal: SnowflakeCrystal,
    centre: Sequence[float],
    stretch: float = 1.0,
    z: float = 0.0,
    spacing: float = 0.004,
    inset: float = PERIMETER_INSET,
    below: bool = False,
) -> NDArray[np.floating]:
    """Points along a (possibly stretched) snowflake outline, just off the wall in the silicon.

    The stretch maps the points below the centre (above it, with `below`) as it maps the hole, so they stay
    outside it.

    Parameters
    ----------
    crystal : SnowflakeCrystal
        The crystal, for the arm length and width and the corner radii.
    centre : sequence of float
        The (x, y) of the centre of the hole, in µm.
    stretch : float, default 1.0
        The factor by which the half below the centre is stretched along y, about the centre.
    z : float, default 0.0
        The z of the points, in µm.
    spacing : float, default 0.004
        The points are at most this far apart, in µm.
    inset : float, default PERIMETER_INSET
        How far off the wall the points lie, in the silicon, in µm.
    below : bool, default False
        The half above the centre is the stretched one, as for a snowflake on the -y side of the line.

    Returns
    -------
    ndarray of float, shape (n, 3)
        The points (x, y, z), in µm.
    """
    points = snowflake_outline(crystal, centre).points(z, spacing, inset)
    if stretch != 1:
        stretched = (points[:, 1] > centre[1]) if below else (points[:, 1] < centre[1])
        points[stretched, 1] = centre[1] + stretch * (points[stretched, 1] - centre[1])
    return points


# ------------------------------------------------------------------------------------------- C-hole designs

TAPERS = ("gaussian", "quadratic")
CENTRES = ("between", "on")


@dataclass(frozen=True)
class CHole:
    """One C-shaped hole of the line defect (µm), named as in Kersul 2023 SI Table I.

    A C-hole opens towards the waveguide axis y = 0: its arms end on the edge of the central strip (y = gap/2),
    and the pad joins the strip there. Its partner across the line is its mirror image in y = 0. With arms of
    different lengths, the back of the C lies at their mean length from the strip edge (`back`), so the mean
    arm end is on the strip edge and each arm ends half the difference above or below it.

    Parameters
    ----------
    pad_width : float
        [wPad] The width along x of the silicon pad inside the C, in µm.
    pad_length : float
        [lPad] How far the pad reaches into the C, from the edge of the central strip, in µm.
    arm_width : float
        [wArm, wArmL] The width of each of the C's two arms, in µm; of the arm at -x if `arm_width_right` is given.
    arm_length : float
        [lArm, lArmL] From the arm ends, on the edge of the central strip, to the back of the C, in µm; of the arm
        at -x if `arm_length_right` is given.
    arm_width_right : float, optional
        [wArmR] The width of the arm at +x (µm), for a C-hole measured on a device. Default:
        as the arm at -x.
    arm_length_right : float, optional
        [lArmR] The length of the arm at +x (µm), for a C-hole measured on a device. Default:
        as the arm at -x.
    """

    pad_width: float
    pad_length: float
    arm_width: float
    arm_length: float
    arm_width_right: float | None = None
    arm_length_right: float | None = None

    def __post_init__(self) -> None:
        if self.arm_width_right is None:
            object.__setattr__(self, "arm_width_right", self.arm_width)
        if self.arm_length_right is None:
            object.__setattr__(self, "arm_length_right", self.arm_length)

    @property
    def back(self) -> float:
        """From the edge of the central strip to the back of the C (µm): the arms' mean length."""
        return (self.arm_length + self.arm_length_right) / 2

    @property
    def reach(self) -> tuple[float, float]:
        """How far the C reaches from its centre on each side, as (to -x, to +x), in µm.

        Written as (wPad + 2 wArm) / 2, so that an even C-hole's outline is the same to the last bit as before the
        arms were apart.
        """
        return (self.pad_width + 2 * self.arm_width) / 2, (self.pad_width + 2 * self.arm_width_right) / 2

    def mirrored(self) -> CHole:
        """Its mirror image in x: the arms swapped.

        Returns
        -------
        CHole
            The C-hole with the arm at -x and the arm at +x exchanged.
        """
        right, left = (self.arm_width_right, self.arm_length_right), (self.arm_width, self.arm_length)
        return CHole(self.pad_width, self.pad_length, *right, *left)

    def towards(self, other: CHole, fraction: float) -> CHole:
        """The C-hole a fraction of the way from this one to another, each dimension linearly.

        Parameters
        ----------
        other : CHole
            The C-hole at the far end.
        fraction : float
            How far to go: 0 gives this C-hole, 1 gives `other`.

        Returns
        -------
        CHole
            The C-hole in between.
        """
        return CHole(*(a + (b - a) * fraction for a, b in zip(astuple(self), astuple(other))))


def taper_factor(n: int, defect_cells: int, taper: str = "gaussian") -> float:
    """How far C-hole n has moved from the defect parameters (0) to the end of the taper (1).

    As BENCHMARK_DATA.md ("Defect tapers").

    Parameters
    ----------
    n : int
        The number of the C-hole, counted from the centre, either side.
    defect_cells : int
        The C-holes on each side that the taper runs over (nd below).
    taper : {"gaussian", "quadratic"}, default "gaussian"
        The shape of the taper:

        - ``"gaussian"``: exp(-(n - nd)^2 / (2 (nd/3)^2)) for n < nd, 1 beyond (Kersul 2023 SI Eq. S1, Chen 2026).
          It is 0.0367 at n = 1 for nd = 7: the C-holes next to the centre are not the defect parameters.
        - ``"quadratic"``: n (n - 1) / (nd (nd - 1)), at most 1 (Ren 2020): quadratic in the distance (n - 1/2) a
          from the centre, and 0 for the centre pair.

    Returns
    -------
    float
        The factor: 0 at the defect parameters, 1 at the end of the taper.

    Raises
    ------
    ValueError
        If `taper` is not one of ``TAPERS``.
    """
    n, nd = abs(n), defect_cells
    if taper == "gaussian":
        return 1.0 if n >= nd else float(np.exp(-((n - nd) ** 2) / (2 * (nd / 3) ** 2)))
    if taper == "quadratic":
        return min(n * (n - 1) / (nd * (nd - 1)), 1.0)
    raise ValueError(f"taper must be one of {TAPERS}, not {taper!r}.")


@registry.design()
@dataclass(frozen=True)
class CHoleCavity:
    """A snowflake crystal with a line of C-hole pairs along x, tapered into a cavity.

    As Ren 2020, Kersul 2023 and Chen 2026, with its own C-holes on each side of the defect if wanted. Lengths in µm; the names of the group's models in
    brackets.

    Snowflake row k (0 nearest the C-holes) is centred at y = strip/2 + (k + 1/2) a √3/2, one arm of each
    snowflake along x. The two ends of the line hang free, half a period past the last C-hole; the sides run
    into the unpatterned slab at y = ±side.

    Parameters
    ----------
    crystal : SnowflakeCrystal
        The snowflakes: [aSnow] lattice, [lSnow] radius, [wSnow] width, [tSi] thickness, [rFilletObtuse]
        tip_fillet, [rFilletAcute] notch_fillet.
    period : float
        [wCell] The period of the C-hole line along x, in µm. Kersul 2023 make it 2.5% larger than the snowflake
        lattice.
    strip : float
        [hCell] The height of the strip between the snowflake rows that holds the C-holes, in µm.
    gap : float
        [lWav] The silicon between the two C-holes of a pair, across the line, in µm.
    defect : CHole
        ``[*_min]`` The C-hole at the defect end of the taper: the taper's parameter, which no C-hole has exactly
        unless an override gives it (`taper_factor`).
    right : CHole
        ``[*_max, *_max_wg]`` The C-hole the taper reaches at +x, and that of the `right_cells` beyond it.
    right_cells : int, default 8
        [nMirror, nWGright] C-holes at `right` beyond the taper at +x.
    left : CHole, optional
        ``[*_max_mirror]`` The C-hole the taper reaches at -x, and that of the `left_cells` beyond it. Not given:
        as at +x, a symmetric cavity.
    left_cells : int, optional
        [nMirrorLeft] C-holes at `left` beyond the taper at -x. Not given: as at +x.
    taper : {"gaussian", "quadratic"}, default "gaussian"
        The shape of the taper (`taper_factor`).
    defect_cells : int, default 7
        [ndefects] The C-holes on each side that the taper runs over, to the one that reaches its end.
    centre : {"between", "on"}, default "between"
        ``"between"``: the centre lies between two C-holes, numbered ±1 at x = ±period/2 (the published designs);
        ``"on"``: C-hole 0 sits on it, and takes the left side's taper. Either way a
        snowflake of the nearest row sits midway between each two neighbouring C-holes.
    overrides : tuple of (int, CHole), default ()
        ``((n, CHole), ...)``: C-holes that are given instead of tapered, e.g. ``((0, defect),)`` for a centre
        cell drawn at exactly the defect parameters, measured C-holes, or the retract cells of a device.
    below : tuple of (int, CHole), default ()
        ``((n, CHole), ...)``: C-holes on the -y side of the line that are not the mirror image of their partner
        at +y, as measured on a device; n as in `overrides`. The C-hole is given as its own mirror
        image in y = 0, opening towards +y like those above. A line with any is not mirror-symmetric in y
        (`is_symmetric_y`), and its cavity models both sides.
    rows : int, default 8
        [nSnowY] Snowflake rows on each side of the strip.
    stretch : float, default 1.0
        [snowStretchNear] The half of each snowflake of the nearest row that faces the C-holes is stretched by
        this factor along y, about the snowflake's centre (Chen 2026: 1.2).
    convex_fillet : float, default 0.0
        [rCFilletObtuse] Corner radius of the C-holes at the six corners where the hole is convex (arm ends and
        back), in µm. Limited for each C-hole by its arms (`radii`).
    concave_fillet : float, default 0.0
        [rCFilletAcute] Corner radius of the C-holes at the two corners by the pad's tip, in µm. Limited for each
        C-hole by its arms (`radii`).
    name : str, default "chole_cavity"
        The name of the design, for error messages and the names of its structures.
    source : str, default ""
        Where the numbers come from (for a published design, the paper and what was assumed).
    """

    crystal: SnowflakeCrystal
    period: float
    strip: float
    gap: float
    defect: CHole
    right: CHole
    right_cells: int = 8
    left: CHole | None = None
    left_cells: int | None = None
    taper: str = "gaussian"
    defect_cells: int = 7
    centre: str = "between"
    overrides: tuple[tuple[int, CHole], ...] = ()
    below: tuple[tuple[int, CHole], ...] = ()
    rows: int = 8
    stretch: float = 1.0
    convex_fillet: float = 0.0
    concave_fillet: float = 0.0
    name: str = "chole_cavity"
    source: str = ""

    def replace(self, **changes: Any) -> CHoleCavity:
        """A copy with some parameters changed, e.g. ``design.replace(left_cells=3)``.

        Parameters
        ----------
        **changes
            The parameters to change, by name, with their new values.

        Returns
        -------
        CHoleCavity
            The changed copy.
        """
        return replace(self, **changes)

    @classmethod
    def from_dict(cls, values: Mapping[str, Any]) -> CHoleCavity:
        """The design from its ``asdict()`` form (a run recipe).

        Parameters
        ----------
        values : dict
            The design's fields, with nested dicts for the crystal and the C-holes. ``"type"`` entries are left
            out.

        Returns
        -------
        CHoleCavity
            The design.
        """
        values = {k: v for k, v in values.items() if k != "type"}
        crystal = {k: v for k, v in values.pop("crystal").items() if k != "type"}
        chole = lambda v: None if v is None else CHole(**v)  # noqa: E731
        return cls(
            crystal=SnowflakeCrystal(**crystal),
            defect=chole(values.pop("defect")),
            right=chole(values.pop("right")),
            left=chole(values.pop("left", None)),
            overrides=tuple((int(n), chole(c)) for n, c in values.pop("overrides", ())),
            below=tuple((int(n), chole(c)) for n, c in values.pop("below", ())),
            **values,
        )

    # ------------------------------------------------------------------------------------- the line
    @property
    def thickness(self) -> float:
        """The thickness of the slab (µm): the crystal's."""
        return self.crystal.thickness

    @property
    def left_end(self) -> CHole:
        """The C-hole the taper reaches at -x."""
        return self.right if self.left is None else self.left

    @property
    def left_count(self) -> int:
        """C-holes at left_end beyond the taper at -x."""
        return self.right_cells if self.left_cells is None else self.left_cells

    @property
    def row_pitch(self) -> float:
        """The distance between snowflake rows, a √3/2."""
        return self.crystal.lattice * SQRT3 / 2

    @property
    def side(self) -> float:
        """Where the patterned slab ends across the line: strip/2 + rows × a √3/2 [tAir]."""
        return self.strip / 2 + self.rows * self.row_pitch

    def numbers(self) -> list[int]:
        """The C-holes' numbers along the line, from -x to +x.

        Returns
        -------
        list of int
            The numbers, from -(defect_cells + left_count) to defect_cells + right_cells; no 0 for centre
            ``"between"``.
        """
        low, high = -(self.defect_cells + self.left_count), self.defect_cells + self.right_cells
        return [n for n in range(low, high + 1) if n != 0 or self.centre == "on"]

    def position(self, n: int) -> float:
        """The x of C-hole n.

        Parameters
        ----------
        n : int
            The number of the C-hole.

        Returns
        -------
        float
            Its x in µm: (n ∓ 1/2) period for centre ``"between"``, n period for ``"on"``.
        """
        if self.centre == "on":
            return n * self.period
        return float(np.sign(n)) * (abs(n) - 0.5) * self.period

    def chole(self, n: int, below: bool = False) -> CHole:
        """C-hole n: an override, or on the taper towards its side's end (C-hole 0 towards the left's).

        Parameters
        ----------
        n : int
            The number of the C-hole.
        below : bool, default False
            The one on the -y side (as its mirror image in y = 0): its entry in the design's ``below``, else the
            same as above.

        Returns
        -------
        CHole
            The C-hole.

        Raises
        ------
        ValueError
            If the line has no C-hole `n`.
        """
        if n not in self.numbers():
            raise ValueError(f"{self.name} has no C-hole {n}; they are {self.numbers()[0]} to {self.numbers()[-1]}.")
        for m, given in (self.below if below else ()) + self.overrides:
            if m == n:
                return given
        end = self.right if n > 0 else self.left_end
        return self.defect.towards(end, taper_factor(n, self.defect_cells, self.taper))

    def line(self, below: bool = False) -> list[tuple[int, float, CHole]]:
        """Every C-hole from -x to +x.

        Parameters
        ----------
        below : bool, default False
            Those on the -y side of the line.

        Returns
        -------
        list of (int, float, CHole)
            ``[(n, x, CHole), ...]``: the number, the x (µm) and the C-hole of each.
        """
        return [(n, self.position(n), self.chole(n, below)) for n in self.numbers()]

    def extent(self) -> tuple[float, float]:
        """Where the slab ends, half a period past the outermost C-holes [xMin, xMax].

        Returns
        -------
        tuple of float
            (x_low, x_high), in µm.
        """
        numbers = self.numbers()
        return self.position(numbers[0]) - self.period / 2, self.position(numbers[-1]) + self.period / 2

    def defect_region(self) -> tuple[float, float]:
        """The cells of the C-holes on the taper, ±defect_cells and those between.

        Returns
        -------
        tuple of float
            (x_low, x_high), in µm.
        """
        nd = self.defect_cells
        return self.position(-nd) - self.period / 2, self.position(nd) + self.period / 2

    def lattice_shift(self) -> float:
        """The x of a nearest-row snowflake: midway between the two C-holes nearest the centre.

        Returns
        -------
        float
            The x in µm: 0 for centre ``"between"``, half a period for ``"on"``.
        """
        return 0.0 if self.centre == "between" else self.period / 2

    def is_symmetric(self, tolerance: float = 1e-12) -> bool:
        """Whether the line is its own mirror image in x = 0, so that a model may be cut there.

        Parameters
        ----------
        tolerance : float, default 1e-12
            How closely the dimensions of a C-hole and of its mirror image must agree, in µm.

        Returns
        -------
        bool
            True if each C-hole is the mirror image of the one at -x (on both sides of the line).
        """
        for below in (False, True):
            holes = {round(x, 9): c for _, x, c in self.line(below)}
            for x, c in holes.items():
                other = holes.get(-x)
                if other is None or not np.allclose(astuple(other), astuple(c.mirrored()), rtol=0, atol=tolerance):
                    return False
        return True

    def is_symmetric_y(self, tolerance: float = 1e-12) -> bool:
        """Whether the line is its own mirror image in y = 0, so that a model may be cut there.

        Parameters
        ----------
        tolerance : float, default 1e-12
            How closely the dimensions of a C-hole and of its partner must agree, in µm.

        Returns
        -------
        bool
            True if no C-hole in the design's ``below`` differs from its partner.
        """
        return all(
            np.allclose(astuple(self.chole(n, below=True)), astuple(self.chole(n)), rtol=0, atol=tolerance)
            for n, _ in self.below
        )

    def cell_chole(self, which: str | int) -> CHole:
        """The C-hole of a unit cell.

        Parameters
        ----------
        which : str or int
            ``"right"``, ``"left"`` (the taper's ends), ``"mirror"`` (the same on both sides), ``"defect"`` (the
            taper's parameters) or a C-hole number.

        Returns
        -------
        CHole
            The C-hole.

        Raises
        ------
        ValueError
            If `which` is ``"mirror"`` and the line ends on different C-holes at -x and +x; or if `which` is none
            of these.
        """
        if which == "right":
            return self.right
        if which == "left":
            return self.left_end
        if which == "mirror":
            if self.left_end != self.right:
                raise ValueError(f'{self.name} ends on different C-holes at -x and +x: say "left" or "right".')
            return self.right
        if which == "defect":
            return self.defect
        if isinstance(which, (int, np.integer)) and not isinstance(which, bool):
            return self.chole(int(which))
        raise ValueError(f'which must be "right", "left", "mirror", "defect" or a C-hole number, not {which!r}.')

    def radii(self, chole: CHole) -> tuple[float, float]:
        """The corner radii of one C-hole, limited to what fits on its arms.

        Each at most 0.49 of the smallest of wArm, lArm and lPad (and at least 0.1 nm; of the narrower and the
        shorter arm), and the convex one halved when the concave one is 5 nm or less. Where
        that leaves a flat shorter than ``MIN_FLAT`` across an arm's end, the arm end becomes a semicircle
        (`chole_corners`), as at the snowflake tips.

        Parameters
        ----------
        chole : CHole
            The C-hole.

        Returns
        -------
        convex : float
            The radius at the corners where the hole is convex, in µm.
        concave : float
            The radius at the two corners by the pad's tip, in µm.
        """
        arms = min(chole.arm_width, chole.arm_width_right, chole.arm_length, chole.arm_length_right)
        limit = max(1e-4, 0.49 * min(arms, chole.pad_length))
        concave = min(self.concave_fillet, limit)
        convex = min(self.convex_fillet, limit)
        if convex and concave <= 0.005:
            convex /= 2
        return convex, concave

    def snowflakes(self, x_low: float, x_high: float, shift: float | None = None) -> list[tuple[float, float, int]]:
        """The snowflakes that reach into x_low < x < x_high, on the +y side of the line.

        Parameters
        ----------
        x_low : float
            The low end of the range, in µm.
        x_high : float
            The high end of the range, in µm.
        shift : float, optional
            The lattice has a nearest-row snowflake at x = `shift` (µm). Default: ``lattice_shift()``.

        Returns
        -------
        list of (float, float, int)
            ``[(x, y, row), ...]``: the centre (µm) and the row of each, row 0 the nearest to the C-holes.
        """
        a = self.crystal.lattice
        shift = self.lattice_shift() if shift is None else shift
        reach = self.crystal.radius + self.crystal.width  # more than any part of the outline reaches
        found = []
        for row in range(self.rows):
            y = self.strip / 2 + (row + 0.5) * self.row_pitch
            offset = shift + (row % 2) * a / 2
            first = int(np.floor((x_low - reach - offset) / a))
            for m in range(first, int(np.ceil((x_high + reach - offset) / a)) + 1):
                x = m * a + offset
                if x_low - reach < x < x_high + reach:
                    found.append((float(x), float(y), row))
        return found

    def check(self) -> None:
        """Raise if the design cannot be built.

        Raises
        ------
        ValueError
            If the crystal cannot be built (``SnowflakeCrystal.check``); if the period, strip or gap is not
            positive; if the taper or the centre is not a known one; if there is no defect cell or no snowflake
            row, or a negative number of cells beyond the taper; if the stretch is below 1; if ``overrides`` or
            ``below`` names a C-hole the line does not have; if a C-hole has a dimension that is not positive, a
            pad that reaches the back of the C, or corner radii that do not fit; or if C-holes overlap each other
            or the snowflakes.
        """
        self.crystal.check()
        if min(self.period, self.strip, self.gap) <= 0:
            raise ValueError(f"{self.name}: period, strip and gap must be positive.")
        if self.taper not in TAPERS:
            raise ValueError(f"{self.name}: taper must be one of {TAPERS}, not {self.taper!r}.")
        if self.centre not in CENTRES:
            raise ValueError(f"{self.name}: centre must be one of {CENTRES}, not {self.centre!r}.")
        if self.defect_cells < 1 or min(self.right_cells, self.left_count) < 0 or self.rows < 1:
            raise ValueError(f"{self.name}: needs at least one defect cell and one snowflake row.")
        if self.stretch < 1:
            raise ValueError(f"{self.name}: the stretch of the nearest snowflakes must be at least 1.")
        for field in ("overrides", "below"):
            unknown = [n for n, _ in getattr(self, field) if n not in self.numbers()]
            if unknown:
                raise ValueError(f"{self.name}: {field} for C-holes {unknown}, which the line does not have.")
        lines = {"": self.line(), " (below the line)": self.line(below=True)}
        for where, line in lines.items():
            for n, _, chole in line:
                label = f"C-hole {n}{where}"
                if min(astuple(chole)) <= 0:
                    raise ValueError(f"{self.name}: {label} has a dimension that is not positive: {chole}.")
                if chole.pad_length >= chole.back:
                    raise ValueError(
                        f"{self.name}: the pad of {label} ({chole.pad_length} µm) reaches the back of the C "
                        f"(arms {chole.back} µm long)."
                    )
                _, radii = chole_corners(chole, 0.0, self.gap, *self.radii(chole))
                ends, convex, concave = (radii[0], radii[4]), radii[6], radii[2]
                arms = (chole.arm_length, chole.arm_length_right)
                sides = [chole.pad_length - chole.back + length for length in arms]  # the pad's walls, -x and +x
                if (
                    any(end + convex > length for end, length in zip(ends, arms))
                    or any(end + concave > side for end, side in zip(ends, sides))
                    or 2 * concave > chole.pad_width
                ):
                    raise ValueError(f"{self.name}: the corner radii do not fit {label} ({chole}).")
            x = np.array([x for _, x, _ in line])
            reach = np.array([c.reach for _, _, c in line])
            if np.any(np.diff(x) <= reach[:-1, 1] + reach[1:, 0]):
                raise ValueError(f"{self.name}: neighbouring C-holes overlap (period {self.period} µm).")
        top = self.gap / 2 + max(c.back for line in lines.values() for _, _, c in line)
        lowest = self.strip / 2 + self.row_pitch / 2 - self.stretch * _reach_down(self.crystal)
        if top >= lowest:
            raise ValueError(
                f"{self.name}: the C-holes reach y = {top:.4g} µm, into the nearest snowflakes (from "
                f"y = {lowest:.4g} µm). Make the strip taller."
            )


def _reach_down(crystal: SnowflakeCrystal) -> float:
    """How far below its centre a snowflake reaches (its arms at 240° and 300°)."""
    return float(-snowflake_outline(crystal).points(spacing=0.0005)[:, 1].min())


_CAVITIES = {
    "Ren2020": CHoleCavity(
        SnowflakeCrystal(0.500, 0.205, 0.075, 0.220, tip_fillet=0.0375, notch_fillet=0.025, name="Ren2020"),
        period=0.500,
        strip=0.709,
        gap=0.175,
        defect=CHole(0.176, 0.108, 0.0722, 0.1742),
        right=CHole(0.176, 0.114, 0.110, 0.205),
        taper="quadratic",
        convex_fillet=0.0361,
        concave_fillet=0.025,
        name="Ren2020",
        source=(
            "Ren et al., Nat. Commun. 11, 3373 (2020): snowflake (a, r, w, t) in the text (rescaled afterwards, "
            "values not given); C-holes digitized from the Fig. 2c design curves; strip and gap measured on "
            "Fig. 1d (±10 nm); fillets not published (25 nm, round snowflake tips, wArm_min/2); quadratic taper "
            "to C-hole 7; mirror cells not given (8). As the group's earlier models"
        ),
    ),
    "Kersul2023": CHoleCavity(
        SnowflakeCrystal(0.500, 0.205, 0.082, 0.220, tip_fillet=0.041, notch_fillet=0.025, name="Kersul2023"),
        period=0.5125,
        strip=0.736,
        gap=0.175,
        defect=CHole(0.182, 0.1105, 0.0835, 0.1955),
        right=CHole(0.192, 0.1145, 0.106, 0.2075),
        convex_fillet=0.04175,
        concave_fillet=0.025,
        name="Kersul2023",
        source=(
            "Kersul et al., APL Photonics 8, 056112 (2023), SI Table I (SEM-based); snowflake lattice 2.5% "
            "smaller than the C-hole period on purpose; Gaussian taper, SI Eq. S1, nd = 7; eight mirror cells, "
            "here on both sides (the paper has its coupler on one); fillets not given (25 nm, round snowflake "
            "tips, wArm_min/2). As the group's earlier models"
        ),
    ),
    "Chen2026": CHoleCavity(
        SnowflakeCrystal(0.502, 0.201, 0.0804, 0.250, tip_fillet=0.040, notch_fillet=0.025, name="Chen2026"),
        period=0.502,
        strip=0.721,
        gap=0.1715,
        defect=CHole(0.168, 0.108, 0.082, 0.1916),
        right=CHole(0.188, 0.112, 0.104, 0.203),
        stretch=1.2,
        convex_fillet=0.0325,
        concave_fillet=0.025,
        name="Chen2026",
        source=(
            "Chen et al., Nat. Commun. 17, 1187 (2026), SI Table I and Fig. S1 caption; snowflake row pitch "
            "435 nm, so a = wCell; r1 = 40 and r2 = 25 nm; the C-hole-facing half of the nearest snowflakes "
            "stretched by 1.2 along y; Gaussian taper over 14 defect cells; mirror cells not given (8, both "
            "sides). C-hole convex fillet 32.5 nm, not r1 = 40 nm as the group's earlier models: fitted to the "
            "paper's f_o and f_m on the defect cell (Fig. S1a does not give the C-hole corners); the cavity then "
            "matches the paper's 1537.24 nm, 10.18 GHz and 997 kHz to +0.41 nm, -2.8 MHz and +0.35% "
            "(VALIDATION.md, 13 November 2026); with 40 nm, on the same mesh, +8.1 nm, +35 MHz and -1.2%"
        ),
    ),
}
PUBLISHED.update(_CAVITIES)


# ------------------------------------------------------------------------------------------- C-hole outline


def chole_corners(
    chole: CHole, centre_x: float, gap: float, convex: float = 0.0, concave: float = 0.0, below: bool = False
) -> tuple[NDArray[np.floating], list[float]]:
    """The 8 corners of a C-hole outline on the +y side of the line, and the fillet radius of each.

    Anticlockwise from the outer corner of the arm end at -x. The arm ends get `convex`, or wArm/2 (a semicircle)
    when two fillets would leave a flat across the arm shorter than ``MIN_FLAT``; the back of the C gets `convex`,
    the two corners by the pad's tip `concave`.

    Parameters
    ----------
    chole : CHole
        The C-hole.
    centre_x : float
        The x of the C-hole's centre, in µm.
    gap : float
        The silicon between the two C-holes of a pair, across the line (µm): the arms end at y = gap/2.
    convex : float, default 0.0
        The fillet radius at the corners where the hole is convex, in µm.
    concave : float, default 0.0
        The fillet radius at the two corners by the pad's tip, in µm.
    below : bool, default False
        On the -y side: the mirror image in y = 0 (still anticlockwise).

    Returns
    -------
    corners : ndarray of float, shape (8, 2)
        The corners (x, y), in µm.
    radii : list of float
        The fillet radius of each corner, in µm.
    """
    p = chole.pad_width / 2
    left, right = -chole.reach[0], chole.reach[1]
    y0, pad, back = gap / 2, gap / 2 + chole.pad_length, gap / 2 + chole.back
    end_left, end_right = y0 + (chole.back - chole.arm_length), y0 + (chole.back - chole.arm_length_right)
    points = [(left, end_left), (-p, end_left), (-p, pad), (p, pad), (p, end_right), (right, end_right)]
    points += [(right, back), (left, back)]
    ends = []
    for width in (chole.arm_width, chole.arm_width_right):
        ends.append(width / 2 if convex and width - 2 * convex < MIN_FLAT else convex)
    radii = [ends[0], ends[0], concave, concave, ends[1], ends[1], convex, convex]
    points = np.array(points) + np.array([centre_x, 0.0])
    if below:  # mirrored in y = 0: the order reversed, to stay anticlockwise
        points, radii = points[::-1] * np.array([1.0, -1.0]), radii[::-1]
    return points, radii


def chole_outline(design: CHoleCavity, chole: CHole, centre_x: float, below: bool = False) -> P.Polygon:
    """The outline of a C-hole of a design as a ``primitives.Polygon`` with rounded corners.

    Parameters
    ----------
    design : CHoleCavity
        The design, for the gap and the corner radii.
    chole : CHole
        The C-hole.
    centre_x : float
        The x of the C-hole's centre, in µm.
    below : bool, default False
        On the -y side of the line.

    Returns
    -------
    Polygon
        The outline, with ``.face()``, ``.segments()`` and ``.points(z, spacing, inset)``, as
        `snowflake_outline`.
    """
    corners, radii = chole_corners(chole, centre_x, design.gap, *design.radii(chole), below=below)
    return P.polygon(corners, radii)


__all__ = [
    "CENTRES",
    "CHole",
    "CHoleCavity",
    "PUBLISHED",
    "SnowflakeCrystal",
    "TAPERS",
    "chole_corners",
    "chole_outline",
    "corners",
    "published",
    "snowflake_outline",
    "snowflake_points",
    "taper_factor",
]
