r"""Sliced nanobeams: a silicon nanobeam cut in two along its length. DRAFT: the published sliced beams of
Leijssen et al. 2017 and La Gala et al. 2022 are its benchmarks (benchmarks.leijssen2017, benchmarks.lagala2022,
VALIDATION.md).

A slit (width `gap`) along the centre line y = 0 divides the beam (width w, thickness t) into two strands, joined
only at the beam's two ends. A row of holes straddles the slit. Each hole is a trapezoid on either side of the
slit: 2 x hole_halfwidth long where it meets the slit, 2 x hole_edgehalfwidth long at its floor, hole_width/2 from
the centre line. What is left of each strand is a rail along the beam's side, (w - hole_width)/2 wide, with a
tooth between each pair of holes that reaches up to the slit::

      y = w/2 ___________________________________________________
                rail    ____       ____       ____       ____        upper strand (y > 0)
      gap/2    ________/    \_____/    \_____/    \_____/    \____
     -gap/2    ________      _____      _____      _____      ____   slit; the holes open into it
                       \____/     \____/     \____/     \____/       lower strand
     y = -w/2  ___________________________________________________
                        hole  tooth

The cavity is at x = 0, on a tooth: the holes next to it are shorter and closer together and grow into the
periodic mirror holes within a few holes. The light sits in the slit between facing teeth.

Two kinds of design:

symmetric
    The same holes at -x and +x, two equal strands (`SlicedDesign.mirrored`): mirror planes x = 0, y = 0 and
    z = 0, so one octant is modelled. The published beams are of this kind.
asymmetric
    More holes on one side, or the last ``teeth_cut`` teeth of the upper strand at the +x end removed, which leaves
    a plain rail there (its inner edge ``cut_beam_width`` from the centre line). The strands then differ in mass
    and stiffness, so their flexural modes differ in frequency. Only the plane z = 0 is left: the whole length and
    both strands are modelled.

A design, with lengths in µm::

    position                             hole centres along x
    hole_halfwidth, hole_edgehalfwidth   half the length of each hole at the slit, and at its floor
    width, gap, hole_width               of the beam, the slit, and a hole across the beam (both strands)
    termination                          solid beam beyond the last hole's edge at each end (joins the strands)
    teeth_cut, cut_beam_width            teeth of the upper strand removed at +x, and the rail they leave

>>> from phofo_sim.benchmarks import lagala2022
>>> design = lagala2022.design()                         # the beam of La Gala et al. 2022, 65 nm slit
>>> cut = design.replace(teeth_cut=10)                   # its last 10 teeth of the upper strand removed
>>> design = design.scaled(1.12)                         # in-plane lengths times 1.12
>>> beam = sliced_nanobeam.cavity(design, notch_length=0.5)   # a Structure

Lengths in µm, frequencies in Hz.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from itertools import product
from typing import TYPE_CHECKING

import numpy as np

from ..materials import Silicon, Vacuum
from ..model import Structure
from ..model import features as ft
from . import primitives as P
from . import registry
from . import surroundings as S

if TYPE_CHECKING:
    from collections.abc import Callable, Mapping, Sequence
    from typing import Any, Literal

    from netgen.occ import TopoDS_Shape
    from numpy.typing import ArrayLike

    from ..materials import Material
    from ..model import Model
    from ..model.features import Feature
    from ..results import Mode
    from .surroundings import Surroundings

_HOLE_LISTS = ("position", "hole_halfwidth", "hole_edgehalfwidth")

# For the mesh sizes, and where the solvers look by default. Optics: a cavity mode near 198 THz. Mechanics: the
# flexural modes of the strands, a few MHz; their wavelength asks nothing of the mesh.
NOMINAL = dict(optics=198e12, mechanics=2e6)


@registry.design(tuples=True)
@dataclass(frozen=True)
class SlicedDesign:
    """A sliced nanobeam, by its holes (sorted by x). Lengths in µm; see the module docstring.

    Parameters
    ----------
    position : tuple of float
        Hole centres along x, sorted, with none at x = 0 (µm).
    hole_halfwidth : tuple of float
        Half the length of each hole at the slit (µm).
    hole_edgehalfwidth : tuple of float
        Half the length of each hole at its floor (µm).
    width : float
        Width of the beam (µm).
    gap : float
        Width of the slit (µm).
    hole_width : float
        Width of a hole across the beam, both strands together (µm).
    termination : float, default 0.2
        Solid beam beyond the last hole's edge at each end, which joins the strands (µm).
    teeth_cut : int, default 0
        The number of teeth of the upper strand removed at the +x end.
    cut_beam_width : float, default 0.150
        Distance (µm) from the centre line to the inner edge of the rail that the cut teeth leave.
    thickness : float, default 0.220
        Thickness of the beam (µm).
    name : str, default "sliced beam"
        Name of the design, used in the names of the structures built from it.
    source : str, default ""
        Where the design comes from.

    Raises
    ------
    ValueError
        If the three hole lists differ in length; if the holes are not sorted by x or one lies at x = 0; unless
        0 < `gap` < `hole_width` < `width`; if `teeth_cut` is not from 0 to one less than the number of holes at
        x > 0; or, with teeth cut, unless `cut_beam_width` lies between half the gap and half the width.
    """

    position: tuple[float, ...]
    hole_halfwidth: tuple[float, ...]
    hole_edgehalfwidth: tuple[float, ...]
    width: float
    gap: float
    hole_width: float
    termination: float = 0.2
    teeth_cut: int = 0
    cut_beam_width: float = 0.150
    thickness: float = 0.220
    name: str = "sliced beam"
    source: str = ""

    def __post_init__(self) -> None:
        x = np.asarray(self.position)
        if not len(x) == len(self.hole_halfwidth) == len(self.hole_edgehalfwidth):
            raise ValueError("position, hole_halfwidth and hole_edgehalfwidth must have one entry per hole.")
        if np.any(np.diff(x) <= 0) or np.any(np.abs(x) < 1e-9):
            raise ValueError("The holes must be sorted by x, with none at x = 0: the cavity is centred on a tooth.")
        if not 0 < self.gap < self.hole_width < self.width:
            raise ValueError("The design needs 0 < gap < hole_width < width.")
        if not 0 <= self.teeth_cut < np.sum(x > 0):
            raise ValueError(f"teeth_cut must be from 0 to {np.sum(x > 0) - 1}: the teeth between the holes at x > 0.")
        if self.teeth_cut and not self.gap / 2 < self.cut_beam_width < self.width / 2:
            raise ValueError("cut_beam_width (the cut rail's inner edge) must lie between gap/2 and width/2.")

    def replace(self, **changes: Any) -> SlicedDesign:
        """A copy with some parameters changed.

        Parameters
        ----------
        **changes
            The parameters to change and their new values, e.g. ``design.replace(gap=0.056)``.

        Returns
        -------
        SlicedDesign
            The changed copy.
        """
        return replace(self, **changes)

    def scaled(self, factor: float) -> SlicedDesign:
        """A copy with every in-plane length times `factor` (the thickness stays), as the group's models scale.

        Parameters
        ----------
        factor : float
            The scale of the in-plane lengths.

        Returns
        -------
        SlicedDesign
            The scaled copy, with the factor in its name.
        """
        lists = {k: tuple(factor * np.asarray(getattr(self, k))) for k in _HOLE_LISTS}
        lengths = {
            k: factor * getattr(self, k) for k in ("width", "gap", "hole_width", "termination", "cut_beam_width")
        }
        return replace(self, **lists, **lengths, name=f"{self.name}, scale {factor:g}")

    @classmethod
    def mirrored(
        cls,
        position: ArrayLike,
        hole_halfwidth: ArrayLike,
        hole_edgehalfwidth: ArrayLike,
        half_length: float,
        **others: Any,
    ) -> SlicedDesign:
        """A beam that is the same at -x and +x, from the holes at x > 0 and the beam's half length.

        Parameters
        ----------
        position : array_like of float
            Centres of the holes at x > 0, counted from the centre (µm).
        hole_halfwidth : array_like of float
            Half the length of each of those holes at the slit (µm).
        hole_edgehalfwidth : array_like of float
            Half the length of each of those holes at its floor (µm).
        half_length : float
            The distance from the centre to each end of the beam (µm).
        **others
            The other parameters of a SlicedDesign, except ``termination``, which follows from `half_length`.

        Returns
        -------
        SlicedDesign
            The whole beam: the holes given and their mirror images at x < 0.
        """
        x, long, short = (np.asarray(v) for v in (position, hole_halfwidth, hole_edgehalfwidth))
        return cls(
            position=tuple(np.concatenate([-x[::-1], x])),
            hole_halfwidth=tuple(np.concatenate([long[::-1], long])),
            hole_edgehalfwidth=tuple(np.concatenate([short[::-1], short])),
            termination=half_length - (x[-1] + long[-1]),
            **others,
        )

    def is_symmetric(self, tolerance: float = 1e-9) -> bool:
        """Whether the beam is the same at -x and +x, with two equal strands: then one octant is the model.

        Parameters
        ----------
        tolerance : float, default 1e-9
            How far (µm) the holes at -x and +x may differ.

        Returns
        -------
        bool
            True if no teeth are cut and the holes are the same at -x and +x.
        """
        if self.teeth_cut or len(self.position) % 2:
            return False
        return all(
            np.allclose(v, sign * v[::-1], atol=tolerance)
            for v, sign in zip((np.asarray(getattr(self, k)) for k in _HOLE_LISTS), (-1, 1, 1))
        )

    def mirrors(self) -> tuple[str, ...]:
        """The mirror planes of the beam: all three if symmetric; y and z for equal strands; else z only.

        Returns
        -------
        tuple of str
            The axes of the planes: ``("x", "y", "z")``, ``("y", "z")`` or ``("z",)``.
        """
        if self.is_symmetric():
            return ("x", "y", "z")
        return ("z",) if self.teeth_cut else ("y", "z")

    def ends(self) -> tuple[float, float]:
        """Where the beam ends: `termination` beyond the outer edge of its first and last hole.

        Returns
        -------
        x_low : float
            The beam's end at the first hole's side, as x in µm.
        x_high : float
            The beam's end at the last hole's side, as x in µm.
        """
        x, long = np.asarray(self.position), np.asarray(self.hole_halfwidth)
        return float(x[0] - long[0] - self.termination), float(x[-1] + long[-1] + self.termination)

    def defect_end(self) -> float:
        """Where the defect ends at +x: the first hole at x > 0 whose spacing to the next is (within 0.5%) the
        mirror's (that of the last two holes).

        Returns
        -------
        float
            x of that hole, µm.
        """
        x = np.asarray(self.position)
        right = x[x > 0]
        period = float(right[-1] - right[-2])
        return float(right[int(np.argmax(np.diff(right) >= 0.995 * period))])

    def first_cut_hole(self) -> int:
        """The index of the first hole of the cut zone, where the holes are merged in the upper strand.

        Returns
        -------
        int
            The index, or the number of holes if no teeth are cut.
        """
        return len(self.position) - 1 - self.teeth_cut if self.teeth_cut else len(self.position)

    def strand_edge(self, strand: Literal["upper", "lower"]) -> np.ndarray:
        """The inner edge of a strand, from its first hole to its last.

        Parameters
        ----------
        strand : {"upper", "lower"}
            The strand: ``"upper"`` at y > 0, or ``"lower"``.

        Returns
        -------
        ndarray of float, shape (n, 2)
            Points along +x, y as the distance from the centre line (µm). Four per hole: down the tooth's flank,
            along the hole's floor, up the next flank. The upper strand's cut zone is one long hole with its floor
            at `cut_beam_width`.
        """
        x, long, short = (np.asarray(getattr(self, k)) for k in _HOLE_LISTS)
        tip, floor = self.gap / 2, self.hole_width / 2
        corners = [(x - long, tip), (x - short, floor), (x + short, floor), (x + long, tip)]
        points = np.stack([np.stack(np.broadcast_arrays(cx, cy), axis=1) for cx, cy in corners], axis=1).reshape(-1, 2)
        if strand == "upper" and self.teeth_cut:
            points = np.concatenate([points[: -4 * self.teeth_cut - 2], points[-2:]])
            points[-3:-1, 1] = self.cut_beam_width
        return points

    def void(self) -> np.ndarray:
        """The outline of what is cut out of the beam: the slit with all its holes.

        Returns
        -------
        ndarray of float, shape (n, 2)
            The corners of a closed polygon, counter-clockwise (µm).
        """
        return np.concatenate([self.strand_edge("lower") * (1, -1), self.strand_edge("upper")[::-1]])


# ------------------------------------------------------------------------------------------------- cavity


@registry.builder("sliced_nanobeam.cavity")
def cavity(
    design: SlicedDesign,
    optical_holes: int | None = None,
    notch_length: float = 0.0,
    notch_width: float | None = None,
    air: float = 0.75,
    pml: float = 0.5,
    material: Material | None = None,
    nominal: Mapping[str, float] | None = None,
    pml_strength: complex = 2j,
    supports: Sequence[tuple[float, float, float, float]] = (),
    support_holes: Sequence[tuple[float, float, float, float]] = (),
    anchors: Sequence[tuple[float, float, float, float]] = (),
) -> Structure:
    """A sliced nanobeam over its whole length, clamped at its ends, as a Structure.

    For the light in the cavity and for the modes of the strands (the MHz flexural modes), which the whole length
    sets.

    The part modelled follows from the design's mirror planes (`SlicedDesign.mirrors`): one octant of a symmetric
    beam, the upper half (z > 0) of all of an asymmetric one. The symmetry class of the plane y = 0, where there is
    one, picks the family: for the mechanics "symmetric" is the strands moving in opposite directions (the slit
    opens and closes), "antisymmetric" their moving together.

    The light needs only the centre: the air and the optical PML (a cylinder around the beam) end `optical_holes`
    holes from the centre on each side, in the middle of a tooth (default: up to 12, as many as leave a period of
    toothed beam beyond the PML). Beyond, the silicon (region si_far) has no air around it and no optical field,
    and its surface is free. The beam inside the optical PML is ordinary silicon for the mechanics.

    The mesh features: slab thickness, each strand's rail and teeth, the slit between the teeth, and the PML. The
    holes have straight sides, so no outline needs resolving.

    Parameters
    ----------
    design : SlicedDesign
        The beam.
    optical_holes : int, optional
        The air and the optical PML end this many holes from the centre on each side, in the middle of a tooth.
        Default: up to 12, as many as leave a period of toothed beam beyond the PML.
    notch_length : float, default 0.0
        Length (µm) of a plain beam at each end, along the centre line, to where the device is clamped (a notch;
        l_notch in the group's models). Default: none, clamped at the beam's ends.
    notch_width : float, optional
        Width (µm) of that plain beam (w_notch in the group's models). Default: the beam's width.
    air : float, default 0.75
        Air around the beam (µm), as for ``nanobeam.cavity``.
    pml : float, default 0.5
        PML thickness (µm), as for ``nanobeam.cavity``.
    material : Material, optional
        The beam's material, as for ``nanobeam.cavity``. Default: ``Silicon()``.
    nominal : dict of str to float, optional
        ``{"optics": Hz, "mechanics": Hz}`` for the mesh sizes. Default: ``NOMINAL``.
    pml_strength : complex, default 2j
        The optical PML's stretching α, as for ``nanobeam.cavity``.
    supports : sequence of (float, float, float, float), default ()
        Rectangles (x_low, y_low, x_high, y_high) in µm in the plane of the whole device, through the slab: silicon
        added (pads, arms, the bars beside the beam). Each drawn whole, symmetric as the beam is: the model keeps
        the part its mirror planes leave.
    support_holes : sequence of (float, float, float, float), default ()
        Rectangles, as `supports`: silicon removed from the device.
    anchors : sequence of (float, float, float, float), default ()
        Rectangles, as `supports`: where the device is anchored. An anchor is the part of a pad that the release
        leaves on the oxide: its silicon is not modelled, and the device is clamped where it meets it, on the
        anchor's edges (as an underetched film is clamped on its undercut line). With anchors the beam's ends are
        not clamped; they end in the supports.

    Returns
    -------
    Structure
        The part of the beam its mirror planes leave, with air and an optical PML around the centre only, and the
        mode selectors ``defect_fraction`` and ``upper_fraction``.

    Raises
    ------
    ValueError
        If `optical_holes` does not fit (the optical PML must end a period before the toothed part of the beam
        does, on both sides); or if the beam is too short for an optical PML before its end.
    """
    d = design
    mirrors = d.mirrors()
    w, t = d.width, d.thickness
    material = material or Silicon()
    x, long, short = (np.asarray(getattr(d, k)) for k in _HOLE_LISTS)
    right, left = x[x > 0], -x[x < 0][::-1]  # from the centre outwards
    beam_low, beam_high = d.ends()
    clamp_low, clamp_high = beam_low - notch_length, beam_high + notch_length
    notch_width = w if notch_width is None else notch_width
    cut = d.first_cut_hole()
    period = float(right[-1] - right[-2])

    # how far from the centre both strands have their teeth, on either side
    toothed = min(-(x[0] - long[0]), x[cut] - long[cut] if d.teeth_cut else x[-1] + long[-1])
    same = min(len(left), len(right))
    same = next((n for n in range(same) if abs(left[n] - right[n]) > 1e-9), same)  # holes alike on both sides
    fits = [n for n in range(1, same) if (right[n - 1] + right[n]) / 2 + pml <= toothed - period]
    if optical_holes is None:
        optical_holes = min(12, fits[-1]) if fits else 0
    if optical_holes not in fits:
        raise ValueError(
            f"optical_holes={optical_holes} does not fit: the optical PML must end a period before the toothed part "
            f"of the beam does, on both sides. Possible: {fits[0]} to {fits[-1]}."
            if fits
            else "The beam is too short for an optical PML before its end; lower pml or add holes."
        )
    x_pml = float(right[optical_holes - 1] + right[optical_holes]) / 2  # in the middle of a tooth

    void = d.void()
    outline = [("line", p, q) for p, q in zip(void, np.roll(void, -1, axis=0))]
    silicon = P.box((beam_low, -w / 2, 0), (beam_high, w / 2, t / 2))
    silicon = silicon - P.extrude(P.face_from_segments(outline), -t / 2, t)
    if notch_length:
        for start, end in ((clamp_low, beam_low), (beam_high, clamp_high)):
            silicon = silicon + P.box((start, -notch_width / 2, 0), (end, notch_width / 2, t / 2))
    rectangles = [*supports, *support_holes, *anchors]
    for x0, y0, x1, y1 in supports:
        silicon = silicon + P.box((x0, y0, 0), (x1, y1, t / 2))
    for x0, y0, x1, y1 in (*support_holes, *anchors):
        silicon = silicon - P.box((x0, y0, -t), (x1, y1, t))
    reach_x = max([clamp_high, -clamp_low] + [max(abs(r[0]), abs(r[2])) for r in rectangles])
    reach_y = max([w] + [max(abs(r[1]), abs(r[3])) for r in rectangles])
    if len(mirrors) > 1:  # keep the part the mirror planes leave
        low = (0 if "x" in mirrors else -reach_x, 0 if "y" in mirrors else -reach_y, 0)
        silicon = silicon * P.box(low, (reach_x, reach_y, t / 2))

    around = S.air_and_pml("cylinder", x_pml, w / 2, t, air, pml, mirrors=mirrors)
    both_ends = "x" not in mirrors
    clamps = [] if anchors else [clamp_high] + ([clamp_low] if both_ends else [])
    shape = S.light_in_the_centre(silicon, around, mirrors, clamps)
    if anchors:
        _clamp_on_anchors(shape, anchors)

    return Structure(
        geometry=shape,
        materials={"si": material, "si_pml": material, "si_far": material, "air": Vacuum(), "pml": Vacuum()},
        mirrors=mirrors,
        # mechanical_strength 0: the beam in the optical PML is real silicon for the mechanics
        pml=S.pml_spec(
            "cylinder",
            x_pml,
            around,
            pml,
            pml_strength,
            mechanical_strength=0,
            **({"start_low": (-x_pml, None, None)} if both_ends else {}),
        ),
        features=_features(d, mirrors, x_pml, around),
        nominal=nominal or dict(NOMINAL),
        selectors=_selectors(d.defect_end()),
        views=[("z", 0.0), ("x", float(right[0] + right[1]) / 2)],
        recipe={
            "builder": "sliced_nanobeam.cavity",
            "design": P.recipe_of(d),
            "optical_holes": optical_holes,  # the number used, also when it was left to the default
            "notch_length": notch_length,
            "notch_width": notch_width,
            "air": air,
            "pml": pml,
            "pml_strength": pml_strength,
            **({"supports": supports, "support_holes": support_holes, "anchors": anchors} if rectangles else {}),
        },
        mechanics_only=("si_far",),
        name=f"sliced_nanobeam.cavity({d.name})",
    )


def _clamp_on_anchors(
    shape: TopoDS_Shape, anchors: Sequence[tuple[float, float, float, float]], tolerance: float = 1e-6
) -> None:
    """Name "outer" (clamped) every face of the silicon beyond the light that lies on an edge of an anchor."""
    for solid in shape.solids:
        if solid.name != "si_far":
            continue
        for face in solid.faces:
            points = [P._xyz(face.center)] + [P._xyz(vertex.p) for vertex in face.vertices]
            if any(_on_edge(points, anchor, tolerance) for anchor in anchors):
                face.name = "outer"


def _on_edge(points: Sequence[np.ndarray], rectangle: tuple[float, float, float, float], tolerance: float) -> bool:
    """Whether the points all lie on one side of a rectangle (x_low, y_low, x_high, y_high): in the plane of that
    side and within its extent."""
    x0, y0, x1, y1 = rectangle
    for axis, value, (low, high) in ((0, x0, (y0, y1)), (0, x1, (y0, y1)), (1, y0, (x0, x1)), (1, y1, (x0, x1))):
        on_side = all(abs(p[axis] - value) < tolerance for p in points)
        within = all(low - tolerance <= p[1 - axis] <= high + tolerance for p in points)
        if on_side and within:
            return True
    return False


def _features(design: SlicedDesign, mirrors: Sequence[str], x_pml: float, around: Surroundings) -> list[Feature]:
    """The critical dimensions of a sliced beam: slab thickness, each strand's rail and teeth, the slit between
    facing teeth where the light is, and the optical PML. One feature per strand and region, with a probe line at
    every hole or tooth: the beam has too many of them for a feature each.

    x_pml: where the light's domain ends (on both sides without the mirror plane x = 0); around: the air and the PML
    (S.air_and_pml)."""
    d = design
    w, t = d.width, d.thickness
    x, long, short = (np.asarray(getattr(d, k)) for k in _HOLE_LISTS)
    tip, floor, z = d.gap / 2, d.hole_width / 2, t / 4
    y_rail, y_tooth = (floor + w / 2) / 2, (tip + floor) / 2
    cut = d.first_cut_hole()
    x_first = float(x[x > 0][0])  # the first hole beside the centre: in the light's domain
    outer = around.outer
    modelled = [i for i in range(len(x)) if x[i] > 0 or "x" not in mirrors]
    strands = {"upper": 1} if "y" in mirrors else {"upper": 1, "lower": -1}

    def region(position):
        return "si" if abs(position) < x_pml else "si_pml" if abs(position) < outer[0] else "si_far"

    rails, teeth, slit = {}, {}, []
    for i, (strand, side) in product(modelled, strands.items()):
        inner_edge = d.cut_beam_width if strand == "upper" and i >= cut else floor
        rails.setdefault((strand, region(x[i])), []).append(((x[i], side * inner_edge, z), (x[i], side * w / 2, z)))
        if i + 1 in modelled and not (strand == "upper" and i >= cut):  # the tooth between holes i and i + 1
            start, end = x[i] + (long[i] + short[i]) / 2, x[i + 1] - (long[i + 1] + short[i + 1]) / 2
            if region(start) != region(end):
                continue  # the light's domain or its PML ends in this tooth
            teeth.setdefault((strand, region(start)), []).append(((start, side * y_tooth, z), (end, side * y_tooth, z)))
            if strand == "upper" and region(start) == "si":
                slit.append((start + end) / 2)
    if "x" in mirrors:
        slit.append(0.02)  # the tooth at the centre, just off the mirror plane
    y_slit = 0.0 if "y" in mirrors else -tip
    features = [
        ft.thickness("slab thickness", x_first, y_rail, t, "si"),
        ft.thickness("slab thickness, beyond the light", x[-1], y_rail, t, "si_far"),
        ft.across(
            "slit between the teeth",
            [((xt, y_slit, z), (xt, tip, z)) for xt in slit],
            group="gap",
            region="air",
            mirrored="y" in mirrors,
        ),
    ]
    where = {"si": "", "si_far": ", beyond the light"}
    for kind, group, lines in (("rail", "width", rails), ("teeth", "web", teeth)):
        for (strand, part), segments in lines.items():
            if part in where:  # not in the PML, whose elements the PML sets
                name = f"{kind}, {strand} strand{where[part]}"
                features.append(ft.across(name, segments, group=group, region=part))
    features += S.pml_features(x_pml, w / 2, t, around, "cylinder", y_rail)
    return features


def _selectors(defect_end: float) -> dict[str, Callable[[Model, Mode], float]]:
    """The mode selectors of a sliced beam (ModeSet.select). defect_end: x where the mirror starts."""

    def defect_fraction(model, mode):
        """Share of the mode's energy (ε|E|² or ρ|u|², outside the PML) at |x| < defect_end: near 1 for a mode
        confined in the defect, small for a mirror, waveguide or air mode, and for a flexural mode of the strands."""
        from ..solve.eigen import modes

        return modes.box_share(model, mode, low=(-defect_end, None, None), high=(defect_end, None, None))

    def upper_fraction(model, mode):
        """Share of the energy at y > 0, the upper strand's side (the one with the cut teeth): which strand a
        flexural mode of an asymmetric beam belongs to. 0.5 by symmetry in a model cut by the plane y = 0."""
        from ..solve.eigen import modes

        return modes.box_share(model, mode, low=(None, 0.0, None)) if "y" not in model.structure.mirrors else 0.5

    return {"defect_fraction": defect_fraction, "upper_fraction": upper_fraction}


__all__ = ["NOMINAL", "SlicedDesign", "cavity"]
