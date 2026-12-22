r"""Split-beam cavities: a nanobeam with elliptical holes cut across at its centre.

The geometry of Primo et al. 2020 (Fig. 3, read from their finite-element model and the mesh saved with it), for the
dissipative coupling (VALIDATION.md, "Primo 2020 split beam": frequency within 0.07%, Q within 5%, g_κ within
0.6% of their finite differences).

A slot (width `gap`) across the beam at x = 0 cuts it into two half-beams, end to end (Hryciw and Barclay 2013; Wu
et al. 2014). Each half has a row of elliptical holes that taper towards the slot; the light sits in the slot. The
halves are moved apart along z by `offset`, the one at +x up by offset/2 and the one at -x down: seen from the side
(x along, z up)::

                         +offset/2  ______________
                                   |  o  o  o  o  |    moving half: a cantilever, clamped at its far end
       ______________              |______________|
      |  o  o  o  o  |  -offset/2
      |______________|       slot (gap along x)
         held half

Only the half at +x moves, as in Primo's model: a cantilever clamped at its far end (where a held box of air meets
it, `Structure.held`). The half at -x is held still: the light sees it, the mechanics does not. Its own modes would
otherwise have the same frequencies as the moving half's (the two are images under a half turn about y), and mix
with them.

The holes: hole n (n = 0, 1, ..., N) has its centre at x_n = a_0 + a_1 + ... + a_n from the middle of the slot,
with a_n = a - (a - a_min) 2^(-(n / taper)^exponent) (so a_0 = a_min), and semi-axes r_x,n and r_y,n tapered the same
way from (r_x,min, r_y,min) to (r_x, r_y). The slot (gap = 2 r_x,min in Primo's design) comes on top: hole 0 is a
small hole a_min from its middle, not the slot. Their model has a Move by -a_min that would put hole 0 on the slot,
but it is switched off, and the mesh saved with it has 13 holes per half, the first at 400.8 nm with a half-width of
36 nm (read 12 December 2026). Each half ends at x_N + a, one period past the last hole (L_beam in their model).

Modelled: y >= 0 (mirror plane y = 0), all of x and z (the offset breaks the planes x = 0 and z = 0), in a box of
air inside a box PML.

>>> design = split_beam.design("Primo2020")
>>> beam = split_beam.cavity(design, offset=0.05)     # a Structure, the halves 50 nm apart along z

(``benchmarks.primo2020.split_structure(offset)`` is that with the silicon of Primo's model.)

Lengths in µm, frequencies in Hz.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np

from ..materials import Silicon, Vacuum
from ..model import PMLSpec, Structure
from ..model import features as ft
from . import primitives as P
from . import registry

if TYPE_CHECKING:
    from typing import Any

    from ..materials import Material
    from ..model.features import Feature

# Primo 2020's scale factor on the lattice constants, "to match experimental result": 214.47/194 * 199.75/194
PRIMO_SCALE = 214.47 / 194 * 199.75 / 194
# Optics: the cavity mode at 195.9 THz (1530 nm). Mechanics: the cantilever's first bending mode, 7.16 MHz.
NOMINAL = dict(optics=196e12, mechanics=7e6)


@registry.design()
@dataclass(frozen=True)
class SplitDesign:
    """A split beam (module docstring). Lengths in µm.

    Parameters
    ----------
    width, thickness : float
        Of the beam.
    gap : float
        The slot across the beam at x = 0, along x.
    period, period_min : float
        The lattice constant of the mirror (a), and of the holes next to the slot (a_min).
    hole_x, hole_x_min : float
        The semi-axis of the holes along x, in the mirror and next to the slot.
    hole_y, hole_y_min : float
        The same across the beam.
    holes : int
        Holes in each half, hole 0 included; at least 2.
    taper : float
        Over how many holes the taper grows: a_n = a - (a - a_min) 2^(-(n / taper)^exponent).
    exponent : float
        Its exponent.
    name : str
        For reports.
    """

    width: float
    thickness: float
    gap: float
    period: float
    period_min: float
    hole_x: float
    hole_x_min: float
    hole_y: float
    hole_y_min: float
    holes: int = 13
    taper: float = 4.0
    exponent: float = 2.0
    name: str = ""

    def __post_init__(self) -> None:
        if self.holes < 2:
            raise ValueError(f"A split beam needs at least 2 holes in each half, not {self.holes}.")

    def tapered(self, n: np.ndarray | float, mirror: float, centre: float) -> np.ndarray:
        """A length of hole n on the taper: `centre` at the slot (n = 0), `mirror` far from it.

        Parameters
        ----------
        n : float or ndarray
            The hole's number.
        mirror : float
            The length in the mirror.
        centre : float
            The length next to the slot.

        Returns
        -------
        ndarray
            The length: mirror - (mirror - centre) 2^(-(n / taper)^exponent).
        """
        return mirror - (mirror - centre) * 2.0 ** (-((np.asarray(n, float) / self.taper) ** self.exponent))

    def hole_table(self) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """The holes of the half at +x: centres and semi-axes of holes 0 to `holes` - 1.

        Returns
        -------
        tuple of ndarray
            The centres x from the middle of the slot, the semi-axes along x, and those along y.
        """
        n = np.arange(self.holes)
        x = np.cumsum(self.tapered(n, self.period, self.period_min))
        return x, self.tapered(n, self.hole_x, self.hole_x_min), self.tapered(n, self.hole_y, self.hole_y_min)

    @property
    def length(self) -> float:
        """Where each half ends, from the middle of the slot.

        a_0 + ... + a_N + a, one period past the last hole (Primo's L_beam; module docstring).
        """
        return float(self.hole_table()[0][-1] + self.period)


DESIGNS = {
    # Primo et al., PRL 125, 233601 (2020), Fig. 3: the model file in Zenodo 10.5281/zenodo.3981647
    # (read 11 December 2026). gap = 2 r_x,min; periods 355 and 352 nm times PRIMO_SCALE.
    "Primo2020": SplitDesign(
        width=0.540,
        thickness=0.220,
        gap=0.072,
        period=0.355 * PRIMO_SCALE,
        period_min=0.352 * PRIMO_SCALE,
        hole_x=0.115,
        hole_x_min=0.036,
        hole_y=0.1875,
        hole_y_min=0.1325,
        name="Primo2020",
    ),
}


def design(name: str) -> SplitDesign:
    """A published design by name.

    Parameters
    ----------
    name : str
        One of DESIGNS: "Primo2020".

    Returns
    -------
    SplitDesign
        The design.

    Raises
    ------
    KeyError
        If there is no such design.
    """
    if name not in DESIGNS:
        raise KeyError(f"No split-beam design {name!r}; there are {sorted(DESIGNS)}.")
    return DESIGNS[name]


@registry.builder("split_beam.cavity")
def cavity(
    design: SplitDesign,
    offset: float = 0.0,
    air: float = 1.0,
    air_x: float = 0.3,
    pml: float = 0.75,
    pml_strength: complex = 2j,
    anchor: float = 0.1,
    pml_size: float | None = 0.17,
    material: Material | None = None,
    nominal: dict[str, float] | None = None,
) -> Structure:
    """A split beam in a box of air inside a box PML: one half moving, the other held (module docstring).

    Parameters
    ----------
    design : SplitDesign
        The beam and its holes.
    offset : float, default 0
        How far apart the halves are along z (Primo's gap_z): the half at +x moves up by offset/2, the other
        down.
    air : float, default 1.0
        Air beside and above and below the beams, before the PML.
    air_x : float, default 0.3
        Air beyond the ends of the beams, along x; at least `anchor` + 0.1, to keep the anchor out of the PML.
    pml : float, default 0.75
        The PML's thickness. With the default strength 2j, 2 k₀ Im(α) d = 12.3 at 196 THz: the dissipative
        coupling needs 12 (VALIDATION.md, "Complex coupling: what g_κ needs").
    pml_strength : complex, default 2j
        The PML's optical strength.
    anchor : float, default 0.1
        How far the held box of air that clamps the moving half's far end reaches beyond it, along x.
    pml_size : float or None, default 0.17
        The largest element in the PML (``Structure.zones``): k₀ Im(α) h = 1.4 at 196 THz with 2j, under the 1.5
        that g_κ needs (``mesh.measurements.pml_resolution``). None: the mesh preset's.
    material : Material, optional
        The beams' material. Default: ``Silicon()``; Primo's is ``benchmarks.primo2020.silicon()``.
    nominal : dict, optional
        The nominal frequencies (Hz) that size the mesh, ``{"optics": ..., "mechanics": ...}``, either or both;
        default NOMINAL.

    Returns
    -------
    Structure
        Regions "si" (the moving half), "si_held" (the held half), "anchor" (held air at the moving half's end),
        "air" and "pml"; mirror plane y; held ("si_held", "anchor").
    """
    from netgen.occ import Glue

    d = design
    material = material or Silicon()
    nominal = {**NOMINAL, **(nominal or {})}
    w, t, length, lift = d.width, d.thickness, d.length, offset / 2
    x_holes, rx, ry = d.hole_table()

    def half(side: int, z_centre: float) -> Any:
        """The half at side * x > 0, its holes cut, centred on z_centre."""
        low, high = sorted((side * d.gap / 2, side * length))
        beam = P.box((low, 0, z_centre - t / 2), (high, w / 2, z_centre + t / 2))
        for x, a, b in zip(x_holes, rx, ry):
            hole = P.extrude(P.ellipse_face(side * float(x), 0.0, float(a), float(b)), z_centre - t, z_centre + t)
            beam = beam - hole
        return beam

    moving, held = half(1, lift).mat("si"), half(-1, -lift).mat("si_held")
    clamp = P.box((length, 0, lift - t / 2), (length + anchor, w / 2, lift + t / 2)).mat("anchor")
    x_air, y_air, z_air = length + max(air_x, anchor + 0.1), w / 2 + air, t / 2 + abs(lift) + air
    inner = P.box((-x_air, 0, -z_air), (x_air, y_air, z_air))
    outer = (x_air + pml, y_air + pml, z_air + pml)
    air_box = (inner - moving - held - clamp).mat("air")
    pml_shell = (P.box((-outer[0], 0, -outer[2]), outer) - inner).mat("pml")
    shape = Glue([moving, held, clamp, air_box, pml_shell])
    P.name_outside_faces(
        shape, mirrors=("y",), outer={"x": (-outer[0], outer[0]), "y": outer[1], "z": (-outer[2], outer[2])}
    )

    return Structure(
        geometry=shape,
        materials={"si": material, "si_held": material, "anchor": Vacuum(), "air": Vacuum(), "pml": Vacuum()},
        mirrors=("y",),
        pml=PMLSpec(
            regions=("pml",),
            thickness=pml,
            start=(x_air, y_air, z_air),
            start_low=(-x_air, None, -z_air),
            optical_strength=pml_strength,
        ),
        held=("si_held", "anchor"),
        zones={} if pml_size is None else {"pml": pml_size},
        features=_features(d, lift, (x_air, y_air, z_air), outer),
        nominal=nominal,
        core=[((-2 * d.period, None, None), (2 * d.period, None, None))],
        views=[("y", 0.05), ("z", lift)],
        recipe={
            "builder": "split_beam.cavity",
            "design": P.recipe_of(d),
            "offset": offset,
            "air": air,
            "air_x": air_x,
            "pml": pml,
            "pml_strength": pml_strength,
            "anchor": anchor,
            "pml_size": pml_size,
            "nominal": nominal,
        },
        name=f"split_beam.cavity({d.name}, offset {offset * 1e3:g} nm)",
    )


def _features(
    design: SplitDesign, lift: float, air_edge: tuple[float, float, float], outer: tuple[float, float, float]
) -> list[Feature]:
    """The beam's thickness and width, the rails beside the holes (thinnest in the mirror), the slot, and the PML's
    thickness along x, y and z. lift: offset/2; air_edge: where the PML starts; outer: its outer walls."""
    d = design
    w, t = d.width, d.thickness
    x_holes, _, ry = d.hole_table()
    x_web = float((x_holes[-2] + x_holes[-1]) / 2)  # between the last two holes: plain beam across
    features = []
    for region, side, z_centre in (("si", 1, lift), ("si_held", -1, -lift)):
        features += [
            ft.across(
                f"thickness, {region}",
                [((side * x_web, w / 4, z_centre - t / 2), (side * x_web, w / 4, z_centre + t / 2))],
                group="thickness",
                region=region,
                whole_region=True,
            ),
            ft.across(
                f"width, {region}",
                [((side * x_web, 0, z_centre), (side * x_web, w / 2, z_centre))],
                group="width",
                region=region,
                mirrored=True,
            ),
            ft.across(
                f"rails, {region}",
                [
                    ((side * float(x), float(b), z_centre), (side * float(x), w / 2, z_centre))
                    for x, b in zip(x_holes, ry)
                ],
                group="web",
                region=region,
            ),
        ]
    features.append(ft.across("slot", [((-d.gap / 2, w / 4, 0), (d.gap / 2, w / 4, 0))], group="gap", region="air"))
    x_air, y_air, z_air = air_edge
    y_beside = (w / 2 + y_air) / 2  # in the air beside the beams
    features += [
        ft.across("PML along x", [((x_air, y_beside, 0), (outer[0], y_beside, 0))], group="pml", region="pml"),
        ft.across("PML along y", [((0.3, y_air, 0), (0.3, outer[1], 0))], group="pml", region="pml"),
        ft.across("PML along z", [((0.3, y_beside, z_air), (0.3, y_beside, outer[2]))], group="pml", region="pml"),
    ]
    return features


__all__ = ["DESIGNS", "NOMINAL", "PRIMO_SCALE", "SplitDesign", "cavity", "design"]
