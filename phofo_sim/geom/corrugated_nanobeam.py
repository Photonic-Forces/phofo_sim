r"""Corrugated nanobeams: the silicon optomechanical crystals of A. Martínez's group (Valencia), a beam with a round
hole in each cell and a rectangular corrugation (a "stub" or "spike") on both sides of it. DRAFT (25 November 2026):
the cavity is the Ortiz 2024 crystal of benchmarks.ortiz2024, the unit cell the cell of Pennec 2011
and Oudich 2014 (benchmarks.pennec2011: the full phononic gap and the optical gap's lower edge; VALIDATION.md).

Each cell is a block of the beam (width w, thickness t) with a round hole (radius r) in its middle, and on both sides
of the beam a corrugation centred on the hole: hx long along x, reaching hy beyond the beam's edge. The cell's
spacing is the distance from its hole to the previous one, towards the centre::

      y = w/2 + hy     ___        ___        ___
                       |   |      |   |      |   |           corrugation: hx along x, hy beyond the edge
      y = w/2   _______|   |______|   |______|   |_______
                         O          O          O             holes, radius r
      y = -w/2  _______     ______     ______     _______
                       |   |      |   |      |   |
                       |___|      |___|      |___|
                         <---------->
                           spacing

The cavity is at x = 0, between two holes (or on one): the cells grow from the defect cell at the centre into the
periodic mirror cells on both sides. The beam is the same at -x and +x, so one octant is modelled. The parameters
are the papers' (a, w, t, r, hx, hy), cell by cell, in µm:

position
    Hole centres at x >= 0, from the centre outwards (the first at 0 for a cavity centred on a hole).
radius, hx, hy
    Of each hole and its corrugation; hy is the height beyond the beam's edge, as in the papers (Ortiz 2024's
    Heat_Transfer.m uses the full width w + 2 hy).
width, thickness, length
    Of the beam; length between its clamped ends (default: one mirror period of plain beam beyond the last hole,
    then the PML).

>>> design = corrugated_nanobeam.published("Ortiz2024")          # Ortiz et al. 2024, the Mercadé 2020 crystal
>>> design = corrugated_nanobeam.CorrugatedDesign.from_cells(    # by the spacing of each cell
...     spacing=..., radius=..., hx=..., hy=..., width=0.570)
>>> design.plot()
>>> cell = corrugated_nanobeam.unit_cell(design, "mirror")       # a Structure, periodic along x: Bloch bands
>>> beam = corrugated_nanobeam.cavity(design)                    # a Structure: one octant, air, PML, clamped ends

The cavity is drawn as a geom.slab design (``design.slab_design``) and built by ``slab.planar``, which finds the
features the mesh must resolve from the drawing. The beam runs on through the PML at its ends and is clamped where the
PML ends, at ±length/2.

Lengths in µm, frequencies in Hz.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from typing import TYPE_CHECKING

import numpy as np

from ..materials import Silicon, Vacuum
from ..model import Structure
from ..model import features as ft
from . import primitives as P
from . import registry, slab
from .slab_features import _features

if TYPE_CHECKING:
    from collections.abc import Callable, Mapping
    from typing import Any, Literal

    from matplotlib.axes import Axes
    from numpy.typing import ArrayLike

    from ..materials import Material
    from ..model import Model
    from ..results import Mode

_LISTS = ("position", "radius", "hx", "hy")

# Nominal frequencies scale as 1 / size. Reference: Ortiz et al. 2024 (182.8 THz optical, the 4.01 GHz breathing
# mode; mirror spacing 500 nm).
_REFERENCE = dict(period=0.5, optics=182.8e12, mechanics=4.01e9)


def _nominal(period: float) -> dict[str, float]:
    scale = _REFERENCE["period"] / period
    return {"optics": _REFERENCE["optics"] * scale, "mechanics": _REFERENCE["mechanics"] * scale}


@registry.design(tuples=True)
@dataclass(frozen=True)
class CorrugatedDesign:
    """A corrugated nanobeam, the same at -x and +x, by its holes at x >= 0 from the centre outwards.

    Lengths in µm; see the module docstring.

    Parameters
    ----------
    position : tuple of float
        Hole centres at x >= 0, from the centre outwards (the first at 0 for a cavity centred on a hole), in µm.
    radius : tuple of float
        Radius of each hole (µm).
    hx : tuple of float
        Length along x of the corrugation at each hole (µm).
    hy : tuple of float
        Height of each corrugation beyond the beam's edge, as in the papers (µm).
    width : float
        Width of the beam (µm).
    thickness : float, default 0.220
        Thickness of the beam (µm).
    length : float, optional
        Length of the beam between its clamped ends (µm). Default: one mirror period of plain beam beyond the last
        hole, then the PML.
    name : str, default "corrugated beam"
        Name of the design, used in the names of the structures built from it.
    source : str, default ""
        Where the design comes from.

    Raises
    ------
    ValueError
        If `position`, `radius`, `hx` and `hy` differ in length or hold fewer than two holes; if the holes are not
        at x >= 0 and sorted from the centre outwards; if a radius, hx, hy, the width or the thickness is not
        positive; or if a beam of the given `length` does not reach beyond its last hole.
    """

    position: tuple[float, ...]
    radius: tuple[float, ...]
    hx: tuple[float, ...]
    hy: tuple[float, ...]
    width: float
    thickness: float = 0.220
    length: float | None = None
    name: str = "corrugated beam"
    source: str = ""

    def __post_init__(self) -> None:
        for key in _LISTS:
            object.__setattr__(self, key, tuple(float(v) for v in np.atleast_1d(getattr(self, key))))
        x = np.asarray(self.position)
        if not len(x) == len(self.radius) == len(self.hx) == len(self.hy) >= 2:
            raise ValueError("position, radius, hx and hy must have one entry per hole, and at least two holes.")
        if x[0] < 0 or np.any(np.diff(x) <= 0):
            raise ValueError("The holes are those at x >= 0, sorted from the centre outwards.")
        if min(*self.radius, *self.hx, *self.hy, self.width, self.thickness) <= 0:
            raise ValueError("The radii, hx, hy, width and thickness must be positive.")
        if self.length is not None and self.length / 2 <= x[-1] + max(self.radius[-1], self.hx[-1] / 2):
            raise ValueError(f"The beam (length {self.length} µm) must reach beyond its last hole, at x = {x[-1]}.")

    @classmethod
    def from_cells(
        cls,
        spacing: ArrayLike,
        radius: ArrayLike,
        hx: ArrayLike,
        hy: ArrayLike,
        width: float,
        centre: Literal["between", "hole"] = "between",
        **others: Any,
    ) -> CorrugatedDesign:
        """A beam from the spacing of each cell, from the centre outwards.

        Parameters
        ----------
        spacing : array_like of float
            The spacing of each cell: the distance from each hole to the one before it (µm).
        radius : float or array_like of float
            Radius of the holes (µm): one per cell, or one number for all.
        hx : float or array_like of float
            Length along x of the corrugations (µm): one per cell, or one number for all.
        hy : float or array_like of float
            Height of the corrugations beyond the beam's edge (µm): one per cell, or one number for all.
        width : float
            Width of the beam (µm).
        centre : {"between", "hole"}, default "between"
            ``"between"``: the cavity's centre is between two holes, ``spacing[0]`` apart (the first hole at
            ``spacing[0] / 2``). ``"hole"``: on a hole at x = 0, and ``spacing[0]`` is not used.
        **others
            The other parameters of a CorrugatedDesign: ``thickness``, ``length``, ``name``, ``source``.

        Returns
        -------
        CorrugatedDesign
            The beam.

        Raises
        ------
        ValueError
            If `centre` is not ``"between"`` or ``"hole"``.
        """
        spacing = np.asarray(spacing, float)
        if centre not in ("between", "hole"):
            raise ValueError(f'centre must be "between" or "hole", not {centre!r}.')
        position = [spacing[0] / 2 if centre == "between" else 0.0]
        for step in spacing[1:]:
            position.append(position[-1] + step)
        cells = {k: tuple(np.broadcast_to(v, spacing.shape)) for k, v in dict(radius=radius, hx=hx, hy=hy).items()}
        return cls(position=tuple(position), width=width, **cells, **others)

    def replace(self, **changes: Any) -> CorrugatedDesign:
        """A copy with some parameters changed.

        Parameters
        ----------
        **changes
            The parameters to change and their new values, e.g. ``design.replace(width=0.600)``.

        Returns
        -------
        CorrugatedDesign
            The changed copy.
        """
        return replace(self, **changes)

    def scaled(self, factor: float) -> CorrugatedDesign:
        """A copy with every in-plane length times `factor` (the thickness stays).

        Parameters
        ----------
        factor : float
            The scale of the in-plane lengths.

        Returns
        -------
        CorrugatedDesign
            The scaled copy, with the factor in its name.
        """
        lists = {k: tuple(factor * np.asarray(getattr(self, k))) for k in _LISTS}
        length = None if self.length is None else factor * self.length
        return replace(self, **lists, width=factor * self.width, length=length, name=f"{self.name}, scale {factor:g}")

    def spacing(self) -> np.ndarray:
        """The spacing of each cell: from its hole to the one before it, towards the centre.

        Returns
        -------
        ndarray of float
            The spacings (µm), from the centre outwards. For the first hole: the distance to its mirror image, or
            to the next hole if it is at x = 0.
        """
        x = np.asarray(self.position)
        before = -x[0] if x[0] > 0 else x[0] - (x[1] - x[0])
        return np.diff(np.concatenate([[before], x]))

    def cell(self, which: Literal["mirror", "defect"] | int) -> tuple[float, float, float, float]:
        """The spacing, hole and corrugation of one cell.

        Parameters
        ----------
        which : {"mirror", "defect"} or int
            The cell: ``"mirror"`` (the last), ``"defect"`` (the first), or a hole's number from the centre.

        Returns
        -------
        spacing : float
            The spacing of the cell (µm).
        radius : float
            The radius of its hole (µm).
        hx : float
            The length along x of its corrugation (µm).
        hy : float
            The height of its corrugation beyond the beam's edge (µm).

        Raises
        ------
        ValueError
            If `which` is not ``"mirror"``, ``"defect"`` or the number of a hole of the beam.
        """
        index = {"mirror": len(self.position) - 1, "defect": 0}.get(which, which)
        if not isinstance(index, (int, np.integer)) or not 0 <= index < len(self.position):
            raise ValueError(
                f'which must be "mirror", "defect" or a hole number from 0 to {len(self.position) - 1}, not {which!r}.'
            )
        return float(self.spacing()[index]), self.radius[index], self.hx[index], self.hy[index]

    def defect_end(self) -> float:
        """Where the defect ends: x of the first hole whose spacing is the mirror's (to 0.5%).

        Returns
        -------
        float
            The centre of that hole, as x in µm.
        """
        spacing = self.spacing()
        return self.position[int(np.argmax(spacing >= 0.995 * spacing[-1]))]

    def slab_design(self, pml: float = 0.5) -> slab.SlabDesign:
        """The whole beam as a geom.slab SlabDesign.

        Parameters
        ----------
        pml : float, default 0.5
            PML thickness (µm): the beam is drawn to `pml` short of its clamped ends, where it runs on through the
            PML.

        Returns
        -------
        SlabDesign
            The beam, a corrugation on each side of each hole, and the holes.

        Raises
        ------
        ValueError
            If the beam enters the PML before its last hole and corrugation end.
        """
        x_end = self.length / 2 if self.length is not None else self.position[-1] + self.spacing()[-1] + pml
        last = self.position[-1] + max(self.radius[-1], self.hx[-1] / 2)
        if x_end - pml <= last + slab.MIN_WEB:
            raise ValueError(
                f"{self.name}: the beam enters the PML at x = {x_end - pml:g} µm, before its last hole and corrugation "
                f"end (x = {last:g}). Lengthen the beam or thin the PML."
            )
        outline, holes = [P.rectangle(2 * (x_end - pml), self.width)], []
        for x, r, hx, hy in zip(*(getattr(self, k) for k in _LISTS)):
            for sign in (-1, 1) if x > 0 else (1,):
                outline.append(P.rectangle(hx, self.width + 2 * hy, centre=(sign * x, 0.0)))
                holes.append(P.circle(sign * x, 0.0, r))
        return slab.SlabDesign(outline=outline, holes=holes, thickness=self.thickness, name=self.name)

    def plot(self, ax: Axes | None = None, numbers: bool = False) -> Axes:
        """Draw the whole beam (``SlabDesign.plot``).

        Parameters
        ----------
        ax : matplotlib.axes.Axes, optional
            The axes to draw in. Default: new ones.
        numbers : bool, default False
            Number the holes, as the features name them.

        Returns
        -------
        matplotlib.axes.Axes
            The axes.
        """
        return self.slab_design().plot(ax, numbers=numbers)


PUBLISHED = {
    # Ortiz et al., PRA 109, 023504 (2024), Heat_Transfer.m (Zenodo 10477620); the crystal of Mercadé et al. 2020.
    # 7 graded cells and 9 mirror cells per side, the centre between two holes; clamped at ±length/2.
    "Ortiz2024": CorrugatedDesign.from_cells(
        spacing=(0.325, 0.33125, 0.34375, 0.3625, 0.3875, 0.41875, 0.45625) + (0.5,) * 9,
        radius=(0.0845, 0.086125, 0.089375, 0.09425, 0.10075, 0.10888, 0.11863) + (0.150,) * 9,
        hx=(0.130, 0.1325, 0.1375, 0.145, 0.155, 0.1675, 0.1825) + (0.200,) * 9,
        # Heat_Transfer.m's full widths (1000, 1017.9, ..., 1375; mirror 1500 nm), less the beam, halved
        hy=tuple((v - 0.570) / 2 for v in (1.000, 1.0179, 1.0536, 1.1071, 1.1786, 1.2679, 1.375) + (1.500,) * 9),
        width=0.570,
        thickness=0.220,
        length=2 * (0.325 + 0.33125 + 0.34375 + 0.3625 + 0.3875 + 0.41875 + 10 * 0.5) + 6 * 0.5,  # 17.3375 µm
        name="Ortiz2024",
        source="Ortiz et al., Phys. Rev. A 109, 023504 (2024), Heat_Transfer.m (Zenodo 10477620)",
    ),
}


def published(name: str) -> CorrugatedDesign:
    """A published corrugated beam by name: see ``PUBLISHED``.

    Parameters
    ----------
    name : str
        A key of ``PUBLISHED``, e.g. ``"Ortiz2024"``.

    Returns
    -------
    CorrugatedDesign
        The design.

    Raises
    ------
    ValueError
        If no published corrugated nanobeam has this name.
    """
    if name not in PUBLISHED:
        raise ValueError(f"No corrugated nanobeam {name!r}. Known: {sorted(PUBLISHED)}.")
    return PUBLISHED[name]


# ------------------------------------------------------------------------------------------------- unit cell


@registry.builder("corrugated_nanobeam.unit_cell")
def unit_cell(
    design: CorrugatedDesign,
    which: Literal["mirror", "defect"] | int = "mirror",
    air: float = 1.0,
    material: Material | None = None,
    nominal: Mapping[str, float] | None = None,
) -> Structure:
    """One period of the beam, repeated along x: a Structure for Bloch bands.

    The cell spans -a/2 < x < a/2 and is centred on its hole and corrugation: the periodic faces cut the plain beam
    between two corrugations. Only y > 0 and z > 0 are modelled, with the mirror planes sym_y and sym_z: each band
    calculation chooses a symmetry class for them.

    Parameters
    ----------
    design : CorrugatedDesign
        The beam whose cell is drawn.
    which : {"mirror", "defect"} or int, default "mirror"
        The cell: ``"mirror"``, ``"defect"``, or the number of a hole counted from the centre (0 = the first).
    air : float, default 1.0
        Air beside the corrugation (y) and above the beam (z), up to a metal lid ("outer"), in µm.
    material : Material, optional
        The beam's material. Default: ``Silicon()``.
    nominal : dict of str to float, optional
        ``{"optics": Hz, "mechanics": Hz}`` for the mesh sizes. Default: scaled from Ortiz 2024 by the spacing.

    Returns
    -------
    Structure
        The cell, periodic along x.

    Raises
    ------
    ValueError
        If `which` is not ``"mirror"``, ``"defect"`` or the number of a hole of the beam; or if the corrugation or
        the hole does not fit in the cell.
    """
    from netgen.occ import Glue, WorkPlane

    a, r, hx, hy = design.cell(which)
    w, t = design.width, design.thickness
    if hx >= a - slab.MIN_WEB:
        raise ValueError(f"The corrugation ({hx} µm long) does not fit in the cell (spacing {a} µm).")
    if 2 * r >= a - slab.MIN_WEB:
        raise ValueError(f"The hole ({2 * r} µm across) does not fit in the cell (spacing {a} µm).")
    material = material or Silicon()
    drawing = slab.SlabDesign(
        outline=[P.rectangle(a, w), P.rectangle(hx, w + 2 * hy)], holes=[P.circle(0.0, 0.0, r)], thickness=t
    )
    drawing.check()  # the hole inside the silicon
    plate = drawing.pieces[0].face() + drawing.pieces[1].face() - drawing.holes[0].face()
    plate = plate * WorkPlane().MoveTo(-a / 2, 0.0).Rectangle(a, w / 2 + hy).Face()
    silicon = P.extrude(plate, 0.0, t / 2).mat("si")
    lid = (w / 2 + hy + air, t / 2 + air)
    air_box = (P.box((-a / 2, 0, 0), (a / 2, lid[0], lid[1])) - silicon).mat("air")
    shape = Glue([silicon, air_box])
    P.name_outside_faces(shape, mirrors=("y", "z"), periodic={"x": a}, outer={"y": lid[0], "z": lid[1]})

    # From the drawing: the thickness, the beam beside the hole, the hole's outline. Across the periodic faces: the
    # web to the next hole and the air between two corrugations, each from the face, half of it.
    features = _features(drawing, ("y",), "si", [], None, [(0, -a / 2), (0, a / 2)])
    y_web, y_stub, z = 1e-3 * w, w / 2 + hy / 2, t / 4
    features.append(
        ft.across("web between holes", [((r, y_web, z), (a / 2, y_web, z))], group="web", region="si", mirrored=True)
    )
    if a - hx < 2 * t:
        line = [((hx / 2, y_stub, z), (a / 2, y_stub, z))]
        features.append(ft.across("gap between corrugations", line, group="gap", region="air", mirrored=True))
    label = which if isinstance(which, str) else f"hole {which}"
    return Structure(
        geometry=shape,
        materials={"si": material, "air": Vacuum()},
        mirrors=("y", "z"),
        periodic={"x": a},
        features=features,
        nominal=nominal or _nominal(a),
        views=[("z", 0.0), ("y", 0.0)],
        recipe={"builder": "corrugated_nanobeam.unit_cell", "design": P.recipe_of(design), "which": which, "air": air},
        name=f"corrugated_nanobeam.unit_cell({design.name}, {label})",
    )


# ------------------------------------------------------------------------------------------------- cavity


@registry.builder("corrugated_nanobeam.cavity")
def cavity(
    design: CorrugatedDesign,
    air: float = 1.0,
    pml: float = 0.5,
    material: Material | None = None,
    nominal: Mapping[str, float] | None = None,
    pml_strength: complex = 2j,
) -> Structure:
    """The cavity: one octant (x, y, z > 0) of the whole beam in air with a box PML, as a Structure.

    Built by ``slab.planar`` from ``design.slab_design(pml)``, with its regions (si, si_pml, air, pml) and the
    features it finds in the drawing. The selector ``defect_fraction`` is the share of a mode's energy at
    x < ``design.defect_end()``.

    Parameters
    ----------
    design : CorrugatedDesign
        The beam.
    air : float, default 1.0
        Air beyond the corrugations (y) and above the beam (z), before the PML, in µm.
    pml : float, default 0.5
        PML thickness (µm). The beam runs on through it at its end (region si_pml) and is clamped where it
        ends, at x = length/2 ("outer").
    material : Material, optional
        The beam's material. Default: ``Silicon()``.
    nominal : dict of str to float, optional
        ``{"optics": Hz, "mechanics": Hz}`` for the mesh sizes. Default: scaled from Ortiz 2024 by the mirror
        spacing.
    pml_strength : complex, default 2j
        The optical PML's stretching α.

    Returns
    -------
    Structure
        The octant of the cavity, with the mode selector ``defect_fraction``.
    """
    built = slab.planar(
        design.slab_design(pml),
        nominal=nominal or _nominal(design.spacing()[-1]),
        air=air,
        pml=pml,
        continues=("x",),
        material=material,
        pml_strength=pml_strength,
    )
    built.selectors = _selectors(design.defect_end())
    built.recipe = {
        "builder": "corrugated_nanobeam.cavity",
        "design": P.recipe_of(design),
        "air": air,
        "pml": pml,
        "pml_strength": pml_strength,
    }
    built.name = f"corrugated_nanobeam.cavity({design.name})"
    return built


def _selectors(defect_end: float) -> dict[str, Callable[[Model, Mode], float]]:
    """The mode selectors of a cavity octant (ModeSet.select). defect_end: x where the mirror starts."""

    def defect_fraction(model, mode):
        """Share of the mode's energy (ε|E|² or ρ|u|², outside the PML) at x < defect_end: near 1 for a mode
        confined in the defect, small for a mirror, waveguide or air mode."""
        from ..solve.eigen import modes

        return modes.box_share(model, mode, high=(defect_end, None, None))

    return {"defect_fraction": defect_fraction}


__all__ = ["CorrugatedDesign", "PUBLISHED", "cavity", "published", "unit_cell"]
