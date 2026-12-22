r"""Angle-etched nanobeams: a beam of triangular cross-section with elliptical holes, the diamond optomechanical
crystals of Burek et al., Optica 3, 1404 (2016), which Ortiz et al., Phys. Rev. A 109, 023504 (2024) heat.

The beam is etched at an angle θ from both sides of a mask of width w, so its cross-section is a triangle: the top
face w wide at z = h/2, the apex at z = -h/2, h = (w/2) / tan θ. The holes are elliptical, hx along x and hy across
(full axes, as Burek give them), and go straight down through the whole beam; where the beam is narrower than a
hole the hole cuts it through::

        z = h/2    ___________________        top face, w wide
                   \       |       /
                    \      |      /           θ between each side and the vertical
                     \     |     /
                      \    |    /
        z = -h/2       \___|___/  apex

The cavity is centred on a hole at x = 0: from the defect cell there, the lattice constant and the hole axes change
over `taper` cells into the mirror cells, as (i / taper)^power (quadratic by default; Ortiz 2024, Fig. 4: "a
quadratic tapering"); the hole i + 1 lies (a_i + a_{i+1}) / 2 beyond hole i. The beam is the same at -x and +x and
at -y and +y, so one quarter (x, y > 0) is modelled. It has no mirror plane z = 0.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np

from ..materials import Vacuum
from ..model import Structure
from ..model import features as ft
from . import primitives as P
from . import registry
from . import surroundings as S

if TYPE_CHECKING:
    from collections.abc import Callable, Mapping

    from ..materials import Material
    from ..model import Model
    from ..model.features import Feature
    from ..results import Mode

PERIMETER_INSET = 0.002  # µm: the hole outlines' probe points lie this far inside the beam


@registry.design()
@dataclass(frozen=True)
class AngledDesign:
    """An angle-etched nanobeam cavity, centred on a hole, by its defect and mirror cells (module docstring).

    Lengths in µm.

    Parameters
    ----------
    width : float
        Width w of the beam's top face (µm).
    etch_angle : float
        Angle θ between each side and the vertical, in degrees: the height is (w/2) / tan θ.
    defect : (float, float, float)
        (a, hx, hy) of the defect cell at x = 0: its lattice constant and its hole's full axes (µm).
    mirror : (float, float, float)
        (a, hx, hy) of the mirror cells (µm).
    taper : int
        Cells from the defect cell to the first mirror cell: cell i in between has p_defect + (p_mirror - p_defect)
        (i / taper)^power of each parameter.
    mirrors : int
        Mirror cells on each side, after the taper.
    power : float, default 2.0
        The power of the taper (2: quadratic).
    beam_past_holes : float, optional
        Plain beam beyond the last hole's cell before the clamp (µm). Default: none, the beam ends half a mirror
        period after its last hole.
    name : str, default "angle-etched beam"
        Name of the design, used in the names of the structures built from it.
    source : str, default ""
        Where the design comes from.

    Raises
    ------
    ValueError
        If a length or the angle is not positive, the angle is not below 90°, `taper` is below 1 or `mirrors`
        below 0, or a hole is longer than its cell.
    """

    width: float
    etch_angle: float
    defect: tuple[float, float, float]
    mirror: tuple[float, float, float]
    taper: int
    mirrors: int
    power: float = 2.0
    beam_past_holes: float = 0.0
    name: str = "angle-etched beam"
    source: str = ""

    def __post_init__(self) -> None:
        object.__setattr__(self, "defect", tuple(float(v) for v in self.defect))
        object.__setattr__(self, "mirror", tuple(float(v) for v in self.mirror))
        if min(self.width, *self.defect, *self.mirror) <= 0 or not 0 < self.etch_angle < 90:
            raise ValueError("The width, the cells' a, hx and hy must be positive, and the angle between 0 and 90°.")
        if self.taper < 1 or self.mirrors < 0 or self.beam_past_holes < 0:
            raise ValueError("taper must be at least 1, mirrors and beam_past_holes at least 0.")
        a, hx, _ = self.cells()
        if np.any(hx >= a):
            raise ValueError("A hole is longer along x than its cell.")

    @property
    def height(self) -> float:
        """The beam's height h = (w/2) / tan θ, in µm."""
        return self.width / 2 / np.tan(np.radians(self.etch_angle))

    def cells(self) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """The cells' lattice constants and hole axes, from the centre outwards.

        Returns
        -------
        a : numpy.ndarray
            The lattice constant of each cell, one per hole at x >= 0, in µm.
        hx : numpy.ndarray
            The hole's full axis along x, in µm.
        hy : numpy.ndarray
            The hole's full axis across the beam, in µm.
        """
        n = self.taper + self.mirrors + 1
        s = np.minimum(np.arange(n) / self.taper, 1.0) ** self.power
        d, m = np.array(self.defect), np.array(self.mirror)
        values = d[:, None] + (m - d)[:, None] * s[None, :]
        return values[0], values[1], values[2]

    def positions(self) -> np.ndarray:
        """The hole centres at x >= 0, from 0 outwards.

        Returns
        -------
        numpy.ndarray
            The x of each hole, in µm.
        """
        a = self.cells()[0]
        return np.concatenate([[0.0], np.cumsum((a[:-1] + a[1:]) / 2)])

    def clamp(self) -> float:
        """Where the beam is clamped: half a mirror period after the last hole, plus `beam_past_holes`.

        Returns
        -------
        float
            The x of the clamped end, in µm.
        """
        return float(self.positions()[-1] + self.cells()[0][-1] / 2 + self.beam_past_holes)

    def defect_end(self) -> float:
        """Where the mirror begins: half way between the last taper hole and the first mirror hole.

        Returns
        -------
        float
            That x, in µm.
        """
        x = self.positions()
        return float((x[self.taper - 1] + x[self.taper]) / 2) if self.taper < len(x) else float(x[-1])


def burek2016() -> AngledDesign:
    """The diamond cavity of Burek et al., Optica 3, 1404 (2016), as Ortiz et al. 2024 model it.

    Mirror cell (a, w, hx, hy) = (580, 929, 250, 590) nm and θ = 35° (Burek, Fig. 1); defect cell (a, hx, hy) =
    (464, 327, 289) nm (Burek, Fig. 1 caption; Ortiz, Fig. 2: rx, ry = 163.5, 144.5 nm). Ortiz, Fig. 4a: 7 mirror,
    6 transition and 1 defect cell on each side, a quadratic taper; Burek's Fig. S3a shows the same cells, the
    lattice constant 0.80, 0.80, 0.815, 0.835, 0.865, 0.90, 0.945, 1 of the mirror's from the centre outwards, as
    0.8 + 0.2 (i/7)². Ortiz's Fig. 4a ends the beam about half a period after the last hole.

    Returns
    -------
    AngledDesign
        The design.
    """
    return AngledDesign(
        width=0.929,
        etch_angle=35.0,
        defect=(0.464, 0.327, 0.289),
        mirror=(0.580, 0.250, 0.590),
        taper=7,
        mirrors=6,
        name="Burek2016",
        source="Burek et al., Optica 3, 1404 (2016), Fig. 1 and Fig. S3; Ortiz et al., PRA 109, 023504 (2024), Fig. 4",
    )


def _prism(width: float, height: float, x0: float, x1: float):
    """The half (y > 0) of the triangular beam from x0 to x1."""
    from netgen.occ import Axes, WorkPlane, X, Y

    face = WorkPlane(Axes((x0, 0, 0), n=X, h=Y)).MoveTo(0, height / 2).LineTo(0, -height / 2)
    face = face.LineTo(width / 2, height / 2).Close().Face()
    solid = face.Extrude(x1 - x0)
    return solid if solid.mass > 0 else face.Reversed().Extrude(x1 - x0)


@registry.builder("angled_nanobeam.cavity")
def cavity(
    design: AngledDesign,
    light_mirrors: int | None = None,
    air: float = 0.75,
    pml: float = 0.5,
    material: Material | None = None,
    nominal: Mapping[str, float] | None = None,
    pml_strength: complex = 2j,
) -> Structure:
    """The cavity: one quarter (x, y > 0) of the whole beam, its centre in air with a cylindrical PML, as a Structure.

    The light's air ends in the web after `light_mirrors` mirror cells; the beam runs on through the PML (region
    si_pml) and beyond it, bare (si_far, for the mechanics only), to its clamped end at ``design.clamp()``
    ("outer"), as ``sliced_nanobeam.cavity`` does. For the mechanics the beam in the PML is plain material. Regions
    si, si_pml and si_far are the beam (named as on the silicon builders, whatever the material), air and pml the
    air. The mirror planes are x = 0 and y = 0; there is none at z = 0.

    Parameters
    ----------
    design : AngledDesign
        The beam.
    light_mirrors : int, optional
        Mirror cells inside the light's air. Default: as many as leave room for the PML before the clamp.
    air : float, default 0.75
        Air around the beam before the PML (µm): the cylinder's radius is the beam's farthest corner plus this.
    pml : float, default 0.5
        PML thickness (µm).
    material : Material, optional
        The beam's material. Default: ``Diamond()``, [110] along x.
    nominal : dict of str to float, optional
        ``{"optics": Hz, "mechanics": Hz}`` for the mesh sizes. Default: Burek's cavity, 196 THz and 6.18 GHz,
        scaled by the mirror period.
    pml_strength : complex, default 2j
        The optical PML's stretching α.

    Returns
    -------
    Structure
        The quarter of the cavity, with the mode selector ``defect_fraction``.

    Raises
    ------
    ValueError
        If the PML after `light_mirrors` mirror cells does not end before the clamp.
    """
    from ..materials import Diamond

    material = material or Diamond()
    w, h = design.width, design.height
    a, hx, hy = design.cells()
    x = design.positions()
    clamp = design.clamp()
    webs = (x[:-1] + hx[:-1] / 2 + x[1:] - hx[1:] / 2) / 2  # the middle of the web after each hole but the last
    fits = [k for k in range(1, design.mirrors) if webs[design.taper + k] + pml < clamp - 1e-3]
    if light_mirrors is None and fits:
        light_mirrors = fits[-1]
    if light_mirrors not in fits:
        raise ValueError(
            f"light_mirrors={light_mirrors} leaves no beam beyond the PML before the clamp."
            + (f" Possible: {fits[0]} to {fits[-1]}." if fits else " Lower pml or add mirror cells.")
        )
    x_pml = float(webs[design.taper + light_mirrors])
    around = S.air_and_pml("cylinder", x_pml, w / 2, h, air, pml, mirrors=("x", "y"), x_far=clamp)
    beam = _prism(w, h, 0.0, clamp)
    for xc, sx, sy in zip(x, hx / 2, hy / 2):
        beam = beam - P.extrude(P.ellipse_face(float(xc), 0.0, float(sx), float(sy)), -h, h)
    shape = S.light_in_the_centre(beam, around, ("x", "y"), clamps=[clamp])
    period = design.mirror[0]
    inside = int(np.sum(x + hx / 2 < x_pml))  # the holes in the light's domain carry its features
    return Structure(
        geometry=shape,
        materials={"si": material, "si_pml": material, "si_far": material, "air": Vacuum(), "pml": Vacuum()},
        mirrors=("x", "y"),
        # mechanical_strength 0: the beam in the optical PML is real material for the mechanics
        pml=S.pml_spec("cylinder", x_pml, around, pml, pml_strength, mechanical_strength=0),
        features=_features(x[:inside], hx[:inside] / 2, hy[:inside] / 2, w, h, x_pml, around, float(hy.max()) / 2),
        nominal=dict(nominal) if nominal else {"optics": 196e12 * 0.58 / period, "mechanics": 6.18e9 * 0.58 / period},
        selectors={"defect_fraction": _defect_fraction(design.defect_end())},
        views=[("z", h / 4), ("y", 0.0), ("x", 0.0)],
        recipe={
            "builder": "angled_nanobeam.cavity",
            "design": P.recipe_of(design),
            "light_mirrors": light_mirrors,  # the number used, also when it was left to the default
            "air": air,
            "pml": pml,
            "pml_strength": pml_strength,
        },
        mechanics_only=("si_far",),
        name=f"angled_nanobeam.cavity({design.name})",
    )


def _features(
    x: np.ndarray,
    sx: np.ndarray,
    sy: np.ndarray,
    w: float,
    h: float,
    x_pml: float,
    around: S.Surroundings,
    widest: float,
) -> list[Feature]:
    """The beam's height through each web, each web along x, the beam beside each hole and each hole's outline, all
    at z = h/4 (where the beam is 3/4 of its width), and the PML.

    x, sx, sy: the centres and semi-axes of the holes in the light's air; w, h: the beam's width and height; x_pml:
    where the light's air ends; around: the air and PML (S.air_and_pml); widest: the largest semi-axis across."""
    z = h / 4
    half_width = w / 2 * (z + h / 2) / h
    y_web = 1e-3 * w
    features = []
    for i in range(len(x) - 1):
        start, end = x[i] + sx[i], x[i + 1] - sx[i + 1]
        middle = (start + end) / 2
        features.append(
            ft.across(
                f"height, web {i}-{i + 1}",
                [((middle, y_web, -h / 2 + 1e-3), (middle, y_web, h / 2))],
                group="thickness",
                region="si",
            )
        )
        features.append(
            ft.across(f"web, holes {i}-{i + 1}", [((start, y_web, z), (end, y_web, z))], group="web", region="si")
        )
    for i, (xc, hx, hy) in enumerate(zip(x, sx, sy)):
        if hy < half_width:
            line = max(float(xc), 1e-4)
            features.append(
                ft.across(f"beam beside hole {i}", [((line, hy, z), (line, half_width, z))], group="width", region="si")
            )
        start, end = (0.0, 90.0) if abs(xc) < 1e-12 else (0.0, 180.0)
        features.append(
            ft.perimeter(
                f"hole {i} outline",
                P.ellipse_points(xc, 0.0, hx, hy, z, start, end, inset=PERIMETER_INSET),
                region="si",
                fraction=(end - start) / 360,
            )
        )
    # the beam in the PML has holes on its centre line: probe it in the strip beside them
    return features + S.pml_features(x_pml, w / 2, h, around, "cylinder", (widest + half_width) / 2)


def _defect_fraction(defect_end: float) -> Callable[[Model, Mode], float]:
    """The share of a mode's energy (ε|E|² or ρ|u|², outside the PML) at x < defect_end."""

    def defect_fraction(model, mode):
        from ..solve.eigen import modes

        return modes.box_share(model, mode, high=(defect_end, None, None))

    return defect_fraction


__all__ = ["AngledDesign", "burek2016", "cavity"]
