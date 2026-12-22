"""A ring beside an absorbing ring: Primo et al., PRL 125, 233601 (2020), Fig. 2, as a wedge of 180°/m.

>>> structure = ring.absorber_wedge(ring.design("Primo2020"), 0.05, material=gaas, absorber=doped)   # m = 35

(``benchmarks.primo2020.ring_structure(gap)`` is that with the materials of Primo's model.)

A GaAs ring (outer radius R, width w, thickness t) carries a whispering-gallery mode of azimuthal order m, and a
second ring of doped GaAs (conductivity σ) runs around it at a distance `gap`: the mode leaks into the absorber, so
its loss, and the change of its loss as the inner ring breathes, depend on the gap. That change is dissipative
coupling by absorption, not radiation: Primo's model has no PML; a metal wall (PEC) closes it all round, and
touches the absorber's outer face.

Primo's finite-element model (their Fig. 2, Zenodo 4066676, read 11 December 2026) is
axisymmetric, of order m. Its section in (r, z): the ring over r in [R - w, R], the absorber over [R + gap,
R + gap + w_abs], both over the thickness t; air from the wall at r = r_in (their rDead, 70 nm) out to the
absorber's outer face, and over a height H centred on the ring; PEC on every outer face. R = 3.5 µm, w = 0.5 µm,
t = 250 nm, w_abs = 2 µm, H = 1 µm. Not modelled: a 10 nm fillet of their sketch.

Here: the wedge between the mirror planes "a" (y = 0) and "b" (at 180°/m), the exact 3D equivalent of the
axisymmetric model of order m (`disk.pedestal_wedge`), and the half z >= 0 (mirror plane "z"). The ring is the
moving solid; the absorber is a held region (``Structure.held``): it is a solid that does not move, so g0's
displacement extension keeps it still. A whispering-gallery mode of the class {a: pec, b: pec} or {a: pmc, b: pmc}
(cos or sin of mφ) and the breathing mode {a: symmetric, b: symmetric, z: symmetric}.

Lengths in µm, frequencies in Hz.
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

if TYPE_CHECKING:
    from ..materials import Material

NOMINAL = {"optics": 200e12, "mechanics": 4.1e9}  # Primo's mode: about 200 THz (m = 35) and 4.09 GHz


@registry.design()
@dataclass(frozen=True)
class RingAbsorber:
    """A ring and an absorbing ring around it (module docstring). Lengths in µm.

    Parameters
    ----------
    radius : float
        The ring's outer radius R.
    width : float
        The ring's width w (it runs from R - w to R).
    thickness : float
        The thickness t of both rings.
    absorber_width : float
        The absorber's width w_abs.
    inner_wall : float
        The radius of the metal wall on the inside (Primo's rDead).
    height : float
        The height H of the model, centred on the rings.
    m : int
        The azimuthal order of the optical mode: the wedge spans 180°/m.
    name : str, default "ring absorber"
        Name of the design.
    """

    radius: float
    width: float
    thickness: float
    absorber_width: float
    inner_wall: float
    height: float
    m: int
    name: str = "ring absorber"


DESIGNS = {
    "Primo2020": RingAbsorber(
        radius=3.5,
        width=0.5,
        thickness=0.25,
        absorber_width=2.0,
        inner_wall=0.07,
        height=1.0,
        m=35,
        name="Primo2020",
    )
}


def design(name: str) -> RingAbsorber:
    """A design by name.

    Parameters
    ----------
    name : str
        One of DESIGNS: ``"Primo2020"``.

    Returns
    -------
    RingAbsorber
        The design.

    Raises
    ------
    KeyError
        If there is no such design.
    """
    if name not in DESIGNS:
        raise KeyError(f"No ring design {name!r}; there are {sorted(DESIGNS)}.")
    return DESIGNS[name]


@registry.builder("ring.absorber_wedge")
def absorber_wedge(
    design: RingAbsorber,
    gap: float,
    material: Material,
    absorber: Material,
    nominal: dict[str, float] | None = None,
) -> Structure:
    """The wedge of 180°/m of a ring and its absorber, the half z >= 0: a Structure (module docstring).

    Parameters
    ----------
    design : RingAbsorber
        The rings.
    gap : float
        The gap between the ring and the absorber (µm).
    material : Material
        The ring's material (e.g. ``benchmarks.primo2020.gaas()``). On a wedge a photoelastic tensor given in
        (r, φ, z) turns with the azimuth: ``Material.photoelastic_frame = "cylindrical"``.
    absorber : Material
        The absorber's material, with a complex ε (e.g. ``benchmarks.primo2020.doped_gaas(frequency)``: a
        conductor's ε depends on the frequency, so on the optical mode's).
    nominal : dict, optional
        The nominal frequencies (Hz) that size the mesh, ``{"optics": ..., "mechanics": ...}``, either or both;
        default NOMINAL.

    Returns
    -------
    Structure
        Regions "ring" (moving), "absorber" (held) and "air"; mirror planes "a", "b" and "z"; no PML: the outer
        faces are "outer", a metal wall.

    Raises
    ------
    ValueError
        If the design's `m` is less than 2.
    """
    from netgen.occ import Axes, Cylinder, Glue, Pnt, Z

    from ..model import plane

    nominal = {**NOMINAL, **(nominal or {})}
    m = int(design.m)
    angle = np.pi / m
    R, w, t = float(design.radius), float(design.width), float(design.thickness)
    outer_radius = R + gap + float(design.absorber_width)
    top = float(design.height) / 2
    wedge, second_plane = P.wedge(m, 2 * outer_radius, -0.5, top + 0.5)

    def annulus(inner, outer, high):
        return (Cylinder(Axes(Pnt(0, 0, 0), Z), outer, high) - Cylinder(Axes(Pnt(0, 0, 0), Z), inner, high)) * wedge

    ring_part = annulus(R - w, R, t / 2).mat("ring")
    absorber_part = annulus(R + gap, outer_radius, t / 2).mat("absorber")
    box = annulus(float(design.inner_wall), outer_radius, top)
    air = (box - ring_part - absorber_part).mat("air")
    shape = Glue([ring_part, absorber_part, air])
    mirrors = {"a": plane((0.0, 1.0, 0.0)), "b": second_plane, "z": "z"}
    # Every outside face that is not a mirror is the wall: the top, and the inner and outer cylinders (the
    # absorber's outer face among them), found by their radius. Not by name_outside_faces(free=...), which names
    # the interfaces too, nor by naming the box before the rings are cut out, which passes to the rings' surfaces.
    P.name_outside_faces(shape, mirrors=mirrors, outer={"z": top})
    for face in shape.faces:
        low, high = face.bounding_box
        curved = high.z - low.z > 1e-6 and high.y - low.y > 1e-6  # not a plane z = const or a mirror face
        if curved and min(abs(high.x - float(design.inner_wall)), abs(high.x - outer_radius)) < 1e-6:
            face.name = "outer"

    middle = np.array([np.cos(angle / 2), np.sin(angle / 2), 0.0])
    z_probe = t / 4
    features = [
        ft.thickness("ring thickness", *((R - w / 2) * middle[:2]), t, "ring"),
        ft.across(
            "gap",
            [(tuple(R * middle + [0, 0, z_probe]), tuple((R + gap) * middle + [0, 0, z_probe]))],
            group="gap",
            region="air",
        ),
    ]
    return Structure(
        geometry=shape,
        materials={"ring": material, "absorber": absorber, "air": Vacuum()},
        mirrors=mirrors,
        held=("absorber",),
        features=features,
        nominal=nominal,
        views=[("z", t / 4)],
        recipe={
            "builder": "ring.absorber_wedge",
            "design": P.recipe_of(design),
            "gap": gap,
            "nominal": nominal,
        },
        name=f"ring.absorber_wedge({design.name}, gap {gap * 1e3:g} nm, 180°/{m})",
    )


__all__ = ["DESIGNS", "NOMINAL", "RingAbsorber", "absorber_wedge", "design"]
