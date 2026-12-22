"""Microdisks: a free disk of radius R and thickness t in air, the Balram 2014 benchmark; and a disk on a pedestal as a
wedge, for the photothermal force of Primo et al. 2021.

>>> design = disk.Disk(radius=1.0, thickness=0.22)
>>> structure = disk.microdisk(design, material=GaAs())     # one octant, air, a cylindrical PML
>>> structure = disk.pedestal_wedge(disk.PedestalDisk(6.0, 0.25, 0.75, 2.0), m=70, ...)   # a wedge of 180°/m

A disk carries whispering-gallery optical modes along its rim (TE_1,m: the field in the plane, one radial
maximum, m wavelengths around) and a radial breathing mechanical mode (the whole disk expands and contracts in the
plane). Both are symmetric under the mirror planes x = 0, y = 0 and z = 0 (the breathing mode exactly; a
whispering-gallery mode as a standing wave cos(m φ) or sin(m φ), one per symmetry class), so one octant is
modelled.

The disk is free: no pedestal. Balram et al. 2014 simulate the disks without one (the pedestal changes Q_m, which
is not compared, and shifts the breathing mode a little).

Optics: air out to R + air, then a PML `pml` thick, radial across z and along z above the air (``PMLSpec(radius,
axis="z")``), and a metal wall outside ("outer"). Mechanics: the disk alone; its surface is free.

Lengths in µm, frequencies in Hz.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from typing import TYPE_CHECKING

import numpy as np

from ..materials import Vacuum
from ..model import PMLSpec, Structure
from ..model import features as ft
from . import primitives as P
from . import registry
from .primitives import PERIMETER_INSET

if TYPE_CHECKING:
    from collections.abc import Callable
    from typing import Any

    from ..materials import Material
    from ..model import Model
    from ..results import Mode

BREATHING = 2.049  # ξ of the lowest radial contour mode of a free disk, f = ξ c / (2π R), for ν ≈ 0.3


@registry.design()
@dataclass(frozen=True)
class Disk:
    """A disk of radius R and thickness t (µm).

    Parameters
    ----------
    radius : float
        The radius R (µm).
    thickness : float
        The thickness t (µm).
    name : str, default "disk"
        Name of the design.
    """

    radius: float
    thickness: float
    name: str = "disk"

    def replace(self, **changes: Any) -> Disk:
        """A copy with some parameters changed.

        Parameters
        ----------
        **changes
            The parameters to change and their new values.

        Returns
        -------
        Disk
            The changed copy.
        """
        return replace(self, **changes)


def breathing_estimate(radius: float, material: Material) -> float:
    """The radial breathing frequency of a thin free disk, from the plate wave speed.

    Parameters
    ----------
    radius : float
        The radius R of the disk (µm).
    material : Material
        The disk's material: its stiffness and density give the wave speed.

    Returns
    -------
    float
        The frequency in Hz: ξ c / (2π R), with c = √((C11 - C12² / C11) / ρ), the plane-stress modulus
        E / (1 - ν²) for an isotropic material, and ξ = ``BREATHING``.
    """
    c11, c12 = material.stiffness[0, 0], material.stiffness[0, 1]
    speed = np.sqrt((c11 - c12**2 / c11) / material.density)
    return BREATHING * speed / (2 * np.pi * radius * 1e-6)


@registry.builder("disk.microdisk")
def microdisk(
    design: Disk,
    material: Material | None = None,
    air: float = 0.6,
    pml: float = 0.5,
    optical: float = 194e12,
    region: str = "disk",
) -> Structure:
    """One octant (x, y, z > 0) of a free disk in air: a Structure.

    Parameters
    ----------
    design : Disk
        The disk.
    material : Material, optional
        The disk's material. Default: ``materials.GaAs()``, Balram 2014's isotropic GaAs.
    air : float, default 0.6
        Air beside and above the disk, before the PML (µm).
    pml : float, default 0.5
        PML thickness (µm), radial and above.
    optical : float, default 194e12
        The nominal optical frequency (Hz), for the mesh sizes; the mechanical one is `breathing_estimate`.
    region : str, default "disk"
        The disk's region name.

    Returns
    -------
    Structure
        The octant: the disk, air and a PML, with the mode selector ``azimuthal_order``.

    Raises
    ------
    ValueError
        If the radius or the thickness of the disk is not positive.
    """
    from netgen.occ import Axes, Cylinder, Glue, Pnt, Z

    from ..materials import GaAs

    material = material or GaAs()
    R, t = float(design.radius), float(design.thickness)
    if R <= 0 or t <= 0:
        raise ValueError(f"A disk needs a positive radius and thickness, not R = {R}, t = {t} µm.")
    air_radius, air_top = R + air, t / 2 + air
    outer_radius, outer_top = air_radius + pml, air_top + pml
    big = 2 * outer_radius + outer_top

    def octant(radius, height):
        return Cylinder(Axes(Pnt(0, 0, 0), Z), radius, height) * P.box((0, 0, 0), (big, big, big))

    solid = octant(R, t / 2).mat(region)
    inner = octant(air_radius, air_top)
    outer = octant(outer_radius, outer_top)
    for face in outer.faces:  # every face of the outer cylinder that is not cut by a mirror plane later
        face.name = "outer"
    air_region = (inner - solid).mat("air")
    pml_region = (outer - inner).mat("pml")
    shape = Glue([solid, air_region, pml_region])
    P.name_outside_faces(shape, mirrors=("x", "y", "z"), outer={"z": outer_top})

    z_probe = t / 4
    rim = P.ellipse_points(0, 0, R, R, z_probe, 0, 90, inset=-PERIMETER_INSET)  # just inside the rim
    diagonal = np.array([np.cos(np.pi / 4), np.sin(np.pi / 4), 0.0])
    x_half, y_half = 0.5 * R * diagonal[0], 0.5 * R * diagonal[1]  # halfway out along the diagonal
    features = [
        ft.thickness("disk thickness", x_half, y_half, t, region),
        ft.perimeter("rim", rim, region=region, fraction=0.25),
        ft.across(
            "PML, radial",
            [(tuple(air_radius * diagonal + [0, 0, z_probe]), tuple(outer_radius * diagonal + [0, 0, z_probe]))],
            group="pml",
            region="pml",
        ),
        ft.across(
            "PML, above",
            [((x_half, y_half, air_top), (x_half, y_half, outer_top))],
            group="pml",
            region="pml",
        ),
    ]
    return Structure(
        selectors={"azimuthal_order": _azimuthal_order(R, t)},
        geometry=shape,
        materials={region: material, "air": Vacuum(), "pml": Vacuum()},
        mirrors=("x", "y", "z"),
        pml=PMLSpec(regions=("pml",), thickness=pml, radius=air_radius, axis="z", start=(None, None, air_top)),
        features=features,
        nominal={"optics": optical, "mechanics": breathing_estimate(R, material)},
        views=[("z", 0.0), ("y", 0.0)],
        recipe={
            "builder": "disk.microdisk",
            "design": P.recipe_of(design),
            "air": air,
            "pml": pml,
            "optical": optical,
            "region": region,
        },
        name=f"disk.microdisk(R = {R:g} µm, t = {t:g} µm)",
    )


def _azimuthal_order(R: float, t: float) -> Callable[[Model, Mode], int | None]:
    """The selector azimuthal_order (ModeSet.select): m of an optical whispering-gallery mode."""

    def azimuthal_order(model, mode):
        """m, the number of wavelengths around the rim, of an optical mode: from the sign changes of E_r on an arc
        just inside the rim across the octant, and its parity from the symmetry class. As a standing wave the mode
        is cos(m φ) (PMC on y = 0, E_r ≠ 0 there) or sin(m φ) (PEC on y = 0); PEC on x = 0 makes E_r vanish at
        φ = 90°, which takes m odd for cos and even for sin. None for a mechanical mode."""
        if mode.physics != "optics":
            return None
        phi = np.radians(np.linspace(0.05, 89.95, 900))
        radius = R - min(0.05, R / 10)
        points = np.column_stack([radius * np.cos(phi), radius * np.sin(phi), np.full_like(phi, t / 8)])
        field = np.array([np.asarray(mode.field(model.mesh(*p)), dtype=complex) for p in points])
        radial = field[:, 0] * np.cos(phi) + field[:, 1] * np.sin(phi)
        # The phase of a mode is arbitrary: take the real direction that carries most of it.
        radial = np.real(radial * np.exp(-1j * np.angle(np.sum(radial**2)) / 2))
        crossings = int(np.sum(np.sign(radial[1:]) != np.sign(radial[:-1])))
        cosine = mode.symmetry.get("y") == "pmc"
        odd = (mode.symmetry.get("x") == "pec") == cosine
        # cos(m φ) on (0, 90°): floor(m / 2) zeros; sin(m φ): ceil(m / 2) - 1.
        if cosine:
            return 2 * crossings + 1 if odd else 2 * crossings
        return 2 * crossings + 1 if odd else 2 * crossings + 2

    return azimuthal_order


@registry.design()
@dataclass(frozen=True)
class PedestalDisk:
    """A disk of radius R and thickness t (µm) on a cylindrical pedestal below it.

    Parameters
    ----------
    radius : float
        The radius R of the disk (µm).
    thickness : float
        The thickness t of the disk (µm).
    pedestal_radius : float
        The radius of the pedestal (µm).
    pedestal_height : float
        The height of the pedestal (µm).
    name : str, default "pedestal disk"
        Name of the design.
    """

    radius: float
    thickness: float
    pedestal_radius: float
    pedestal_height: float
    name: str = "pedestal disk"


@registry.builder("disk.pedestal_wedge")
def pedestal_wedge(
    design: PedestalDisk,
    m: int,
    material: Material,
    pedestal_material: Material,
    air: float = 0.8,
    pml: float = 0.5,
    optical: float = 193e12,
    mechanical: float | None = None,
    region: str = "disk",
) -> Structure:
    """A wedge of angle 180°/m of a disk on a pedestal: a Structure.

    The wedge lies between the mirror planes "a" (y = 0) and "b" (at 180°/m from it), and runs from the pedestal's
    foot (z = -pedestal_height) up.

    The pedestal's foot is "outer": clamped, at the bath temperature, and a metal wall for the light (pedestal_height
    below the disk). The substrate is left out: its spreading resistance, 1 / (4 k_Si r_ped), is about 4% of the
    pedestal's (BENCHMARK_DATA.md, Primo 2021). The pedestal is a cylinder; Primo's has the arc of an undercut.

    Parameters
    ----------
    design : PedestalDisk
        The disk and its pedestal.
    m : int
        The azimuthal order: the wedge spans 180°/m. At least 2 (a quarter disk).
    material : Material
        The disk's material (e.g. from ``materials.algaas_primo2021()``).
    pedestal_material : Material
        The pedestal's material (e.g. from ``materials.algaas_primo2021()``).
    air : float, default 0.8
        Air beside and above the disk (µm).
    pml : float, default 0.5
        PML thickness (µm), radial and above (none below: the wall is there).
    optical : float, default 193e12
        The nominal optical frequency (Hz), for the mesh.
    mechanical : float, optional
        The nominal mechanical frequency (Hz), for the mesh. Default: `breathing_estimate`.
    region : str, default "disk"
        The disk's region name.

    Returns
    -------
    Structure
        The wedge: the disk (region `region`), the pedestal (region "pedestal"), air and a PML.

    Raises
    ------
    ValueError
        If `m` is less than 2.

    Notes
    -----
    Why a wedge: a whispering-gallery standing wave cos(mφ) is even or odd about both planes, so the wedge holds
    exactly the modes of azimuthal order m (and its multiples) of one class; an axisymmetric field (the breathing
    mode, the temperature of a travelling wave) is even about any plane. The wedge of the 3D code is thus the exact
    equivalent of an axisymmetric model of order m (as Primo et al. 2021 use). m = 2 is a quarter disk: for
    what is axisymmetric only, it is the cheapest.
    """
    from netgen.occ import Axes, Cylinder, Glue, Pnt, Z

    from ..model import plane

    R, t = float(design.radius), float(design.thickness)
    r_ped, h = float(design.pedestal_radius), float(design.pedestal_height)
    angle = np.pi / m
    air_radius, air_top = R + air, t + air
    outer_radius, outer_top = air_radius + pml, air_top + pml
    wedge, second_plane = P.wedge(m, 2 * outer_radius, -h - 0.5, outer_top + 0.5)

    def cylinder(radius, low, high):
        return Cylinder(Axes(Pnt(0, 0, low), Z), radius, high - low) * wedge

    disk_part = cylinder(R, 0.0, t).mat(region)
    pedestal = cylinder(r_ped, -h, 0.0).mat("pedestal")
    inner = cylinder(air_radius, -h, air_top)
    outer = cylinder(outer_radius, -h, outer_top)
    for face in outer.faces:
        face.name = "outer"
    air_region = (inner - disk_part - pedestal).mat("air")
    pml_region = (outer - inner).mat("pml")
    shape = Glue([disk_part, pedestal, air_region, pml_region])
    mirrors = {"a": plane((0.0, 1.0, 0.0)), "b": second_plane}
    P.name_outside_faces(shape, mirrors=mirrors, outer={"z": (-h, outer_top)})

    z_probe = t / 2
    middle = np.array([np.cos(angle / 2), np.sin(angle / 2), 0.0])
    rim = P.ellipse_points(0, 0, R, R, z_probe, 0, np.degrees(angle), points=16, inset=-PERIMETER_INSET)
    features = [
        ft.thickness("disk thickness", *(0.5 * R * middle[:2]), t, region),
        ft.perimeter("rim", rim, region=region, fraction=angle / (2 * np.pi)),
        ft.across(
            "PML, radial",
            [(tuple(air_radius * middle + [0, 0, z_probe]), tuple(outer_radius * middle + [0, 0, z_probe]))],
            group="pml",
            region="pml",
        ),
    ]
    return Structure(
        geometry=shape,
        materials={region: material, "pedestal": pedestal_material, "air": Vacuum(), "pml": Vacuum()},
        mirrors=mirrors,
        pml=PMLSpec(regions=("pml",), thickness=pml, radius=air_radius, axis="z", start=(None, None, air_top)),
        features=features,
        nominal={"optics": optical, "mechanics": mechanical or breathing_estimate(R, material)},
        views=[("z", t / 2)],
        recipe={
            "builder": "disk.pedestal_wedge",
            "design": P.recipe_of(design),
            "m": m,
            "air": air,
            "pml": pml,
            "optical": optical,
            "region": region,
        },
        name=f"disk.pedestal_wedge(R = {R:g} µm, t = {t:g} µm, pedestal {r_ped:g} x {h:g} µm, 180°/{m})",
    )


__all__ = ["Disk", "PedestalDisk", "breathing_estimate", "microdisk", "pedestal_wedge"]
