"""Benchmark: a sphere in a plane wave, its absorption and extinction against the exact Mie series.

``driven.plane_wave`` drives the scattered field of a sphere in a
homogeneous medium; ``driven.cross_sections`` gives σ_abs from ½ ω ε₀ ∫ Im ε ``|E|²`` and σ_ext from the work of the
incident wave on the sphere's currents. Both against Bohren & Huffman's series (`mie_efficiencies`), with ε the same
at every frequency (the material's one value) in the model and in the series.

Two spheres, each in a quarter model (mirror planes x = 0 and y = 0; the wave along z, polarized along x, is in the
class ``{"x": "pec", "y": "pmc"}``), a shell of the medium and a radial PML:

* silicon (ε = 15.072 + 0.152i, Zograf et al.'s value at 632.8 nm) of radius 0.1 µm in vacuum, through its
  magnetic dipole (x = kR ≈ 0.78), its electric dipole and magnetic quadrupole (1.05-1.15) and electric quadrupole
  (1.4);
* gold (ε = -11.573 + 1.259i) of radius 50 nm in water (n = 1.33), across its dipole plasmon
  (x ≈ 0.75 in the water).

The medium reaches λ/4 beyond the sphere and the PML is 3λ/4 thick, λ the longest wavelength in the medium: a PML
of 4 R (a third of a wavelength for gold at x = 0.5) reflected enough to put Q_ext 2.7% off. The mesh is curved to
the order the level solves at (`sphere_structure` is the Structure that ``baffou2011`` and ``zograf2017`` use too).

Units: radii and element sizes in µm, as the meshes; `mie_efficiencies` takes the size parameter and permittivities.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np
from scipy.special import spherical_jn, spherical_yn

from .. import units
from . import BenchmarkReport, Comparison, references

if TYPE_CHECKING:
    from collections.abc import Mapping

    from netgen.occ import TopoDS_Shape

    from ..materials import Material
    from ..model import Model, Structure

SILICON = 15.072 + 0.152j  # Zograf et al., at 632.8 nm
GOLD = -11.573 + 1.259j
WATER = 1.33**2

SPHERES = {
    #        permittivity, radius (µm), medium's ε, the size parameters x = n_medium k R solved
    "silicon": dict(permittivity=SILICON, radius=0.1, medium=1.0, sizes=(0.70, 0.78, 0.85, 1.05, 1.15, 1.40)),
    "gold": dict(permittivity=GOLD, radius=0.05, medium=WATER, sizes=(0.50, 0.75, 1.00)),
}

LEVELS = {
    #         element order, elements in the sphere and in the medium as fractions of its radius
    "smoke": dict(order=3, in_sphere=0.3, in_medium=1.0),
    "full": dict(order=3, in_sphere=0.15, in_medium=0.6),
}

MEDIUM_WAVELENGTHS = 0.25  # the medium out to R + λ/4, then the PML; λ the longest wavelength in the medium
PML_WAVELENGTHS = 0.75  # a PML 3λ/4 thick: with α = 1j it reflects about exp(-4π · 3/4) = 1e-4
PML_STRENGTH = 1j


def mie_efficiencies(permittivity: complex, medium: float, size: float) -> tuple[float, float]:
    """Q_ext and Q_abs of a sphere, from Bohren & Huffman's series (Eqs. 4.53, 4.61, 4.62).

    Parameters
    ----------
    permittivity : complex
        The sphere's relative permittivity.
    medium : float
        The medium's relative permittivity (real).
    size : float
        The size parameter x = n_medium k R.

    Returns
    -------
    tuple of float
        (Q_ext, Q_abs): the cross sections over πR².
    """
    m = np.sqrt(permittivity / medium)
    n = np.arange(1, int(size + 4 * size ** (1 / 3) + 2) + 1)

    def psi(z):  # Riccati-Bessel ψ_n(z) = z j_n(z), and its derivative
        return z * spherical_jn(n, z), spherical_jn(n, z) + z * spherical_jn(n, z, derivative=True)

    h = spherical_jn(n, size) + 1j * spherical_yn(n, size)
    dh = spherical_jn(n, size, derivative=True) + 1j * spherical_yn(n, size, derivative=True)
    xi, dxi = size * h, h + size * dh
    (p_in, dp_in), (p_out, dp_out) = psi(m * size), psi(size)
    a = (m * p_in * dp_out - p_out * dp_in) / (m * p_in * dxi - xi * dp_in)
    b = (p_in * dp_out - m * p_out * dp_in) / (p_in * dxi - m * xi * dp_in)
    q_ext = 2 / size**2 * np.sum((2 * n + 1) * (a + b).real)
    q_sca = 2 / size**2 * np.sum((2 * n + 1) * (abs(a) ** 2 + abs(b) ** 2))
    return float(q_ext), float(q_ext - q_sca)


def geometry(radius: float, in_sphere: float, start: float, outer: float) -> TopoDS_Shape:
    """A quarter (x, y ≥ 0) of a sphere, a shell of the medium and a radial PML.

    Parameters
    ----------
    radius : float
        The sphere's radius R, in µm.
    in_sphere : float
        The element size set on the sphere, in µm.
    start : float
        The outer radius of the medium, where the PML starts, in µm.
    outer : float
        The outer radius of the PML, in µm.

    Returns
    -------
    netgen.occ.TopoDS_Shape
        Regions "sphere", "medium", "pml"; faces "outer", ``sym_x``, ``sym_y``.
    """
    from netgen.occ import Box, Glue, Pnt, Sphere

    from ..geom import primitives as P

    centre = Pnt(0, 0, 0)
    quarter = Box(Pnt(0, 0, -2 * outer), Pnt(2 * outer, 2 * outer, 2 * outer))
    sphere = (Sphere(centre, radius) * quarter).mat("sphere")
    sphere.maxh = in_sphere
    shell = ((Sphere(centre, start) - Sphere(centre, radius)) * quarter).mat("medium")
    outside = Sphere(centre, outer)
    outside.faces.name = "outer"
    pml = ((outside - Sphere(centre, start)) * quarter).mat("pml")
    return P.name_outside_faces(Glue([sphere, shell, pml]), mirrors=("x", "y"))


def sphere_structure(
    shape: TopoDS_Shape,
    materials: Mapping[str, Material],
    in_sphere: float,
    in_medium: float,
    start: float,
    thickness: float,
    frequency: float,
    name: str,
) -> Structure:
    """The Structure of a sphere in a radial PML (quarter models, mirrors x and y), with its element sizes as zones.

    Parameters
    ----------
    shape : netgen.occ.TopoDS_Shape
        From `geometry`, `substrate_geometry` or a geometry of the same regions.
    materials : dict of str to Material
        The material of each region: "sphere", the PML's regions (their names begin with "pml") and the rest.
    in_sphere : float
        The element size in the sphere, in µm.
    in_medium : float
        The element size around it, in µm; twice that in the PML.
    start : float
        The radius where the PML starts, in µm.
    thickness : float
        The PML's thickness, in µm.
    frequency : float
        The nominal optical frequency, in Hz.
    name : str
        The structure's name.

    Returns
    -------
    Structure
        The structure, not meshed.
    """
    from ..model import PMLSpec, Structure

    pml = tuple(region for region in materials if region.startswith("pml"))
    zones = {
        region: in_sphere if region == "sphere" else 2 * in_medium if region in pml else in_medium
        for region in materials
    }
    return Structure(
        shape,
        materials,
        mirrors=("x", "y"),
        pml=PMLSpec(regions=pml, radius=start, thickness=thickness, optical_strength=PML_STRENGTH),
        nominal={"optics": frequency},
        zones=zones,
        name=name,
    )


def build(name: str, level: str) -> Model:
    """The meshed quarter model of one sphere (`SPHERES`).

    Parameters
    ----------
    name : {"silicon", "gold"}
        The sphere.
    level : {"smoke", "full"}
        The element sizes (`LEVELS`).

    Returns
    -------
    Model
        The model, its sphere's material of the sphere's ε and its medium and PML of the medium's; curved to
        the level's order.
    """
    from ..materials import Isotropic
    from ..mesh.meshing import preset

    sphere, settings = SPHERES[name], LEVELS[level]
    radius = sphere["radius"]
    in_sphere, in_medium = settings["in_sphere"] * radius, settings["in_medium"] * radius
    around = Isotropic("medium", permittivity=sphere["medium"])
    frequency = _frequency(sphere, sphere["sizes"][len(sphere["sizes"]) // 2])
    longest = 2 * np.pi * radius / min(sphere["sizes"])  # µm, in the medium
    start, thickness = radius + MEDIUM_WAVELENGTHS * longest, PML_WAVELENGTHS * longest
    structure = sphere_structure(
        geometry(radius, in_sphere, start, start + thickness),
        {"sphere": Isotropic(name, permittivity=sphere["permittivity"]), "medium": around, "pml": around},
        in_sphere,
        in_medium,
        start,
        thickness,
        frequency,
        f"{name} sphere in a plane wave",
    )
    return structure.mesh("smoke", settings=preset("smoke", order=settings["order"]), quiet=True)


def run(level: str = "smoke", spheres: tuple[str, ...] = ("silicon", "gold")) -> BenchmarkReport:
    """Absorption and extinction σ of each sphere at its size parameters, against the Mie series.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        The element sizes and the tolerance.
    spheres : tuple of str, default ("silicon", "gold")
        Which spheres.

    Returns
    -------
    BenchmarkReport
        Q_abs and Q_ext at each size parameter.
    """
    from ..solve import driven

    tolerance = references("mie_absorption")[level]["rel_tol"]
    order = LEVELS[level]["order"]
    report = BenchmarkReport("mie_absorption", level)
    for name in spheres:
        sphere = SPHERES[name]
        model = build(name, level)
        frequencies = [_frequency(sphere, x) for x in sphere["sizes"]]
        wave = driven.plane_wave((0, 0, 1), (1, 0, 0), background=sphere["medium"])
        response = driven.solve(model, wave, frequencies, order=order, quiet=True)
        sigma = driven.cross_sections(response)
        area = np.pi * sphere["radius"] ** 2
        for j, x in enumerate(sphere["sizes"]):
            q_ext, q_abs = mie_efficiencies(sphere["permittivity"], sphere["medium"], x)
            report.comparisons.append(
                Comparison(f"{name}, x = {x:.2f}: Q_abs", sigma["absorption"][j] / area, q_abs, tolerance, "Mie")
            )
            report.comparisons.append(
                Comparison(f"{name}, x = {x:.2f}: Q_ext", sigma["extinction"][j] / area, q_ext, tolerance, "Mie")
            )
        report.notes[f"{name}: unknowns, largest residual"] = (
            f"{len(response.free_dofs):,}, {response.residuals.max():.1e}"
        )
    return report


def _frequency(sphere: dict, size: float) -> float:
    """The frequency (Hz) of the size parameter x = n_medium k R."""
    k = size / (np.sqrt(sphere["medium"]) * sphere["radius"])  # µm⁻¹
    return float(k * units.SPEED_OF_LIGHT / units.METRES_PER_MICROMETRE / (2 * np.pi))


# Barella et al. 2021: an 80 nm gold sphere in water on glass and on sapphire, at 532 nm
BARELLA_WAVELENGTH = 0.532  # µm
BARELLA_RADIUS = 0.04  # µm
BARELLA_SIGMA = {"glass": 16.9e-3, "sapphire": 18.9e-3}  # µm², their FEM (p. 16 of arXiv:2108.10954)
SINK = 0.001  # µm: the sphere sinks 1 nm into the substrate, a flat contact 9 nm in radius, not a point
SUBSTRATES = ("glass", "sapphire")


def barella_permittivities() -> dict[str, complex]:
    """The permittivities at 532 nm of the gold, the water and the two substrates, from the material classes.

    Johnson & Christy's gold (`materials.Gold`), Daimon & Masumura's water (`materials.Water`), Malitson's fused silica
    (`materials.FusedSilica`) and Malitson & Dodge's sapphire, ordinary ray (`materials.Sapphire`). Barella et al.'s
    ESI (§2.2) gives glass 1.52 and sapphire 1.77, and a gold "fitted from" Johnson & Christy whose ε it does not
    give.

    Returns
    -------
    dict of str to complex
        ``{"gold", "water", "glass", "sapphire"}``.
    """
    from ..materials import FusedSilica, Gold, Sapphire, Water

    w = BARELLA_WAVELENGTH
    return {
        "gold": Gold(w).permittivity,
        "water": Water(w).permittivity.real,
        "glass": FusedSilica(w).permittivity.real,
        "sapphire": Sapphire(w).permittivity.real,
    }


def substrate_geometry(radius: float, centre: float, in_sphere: float, start: float, outer: float) -> TopoDS_Shape:
    """A quarter (x, y ≥ 0) of a sphere above (or sunk into) a substrate below z = 0, in a medium, with a radial PML.

    Parameters
    ----------
    radius : float
        The sphere's radius, in µm.
    centre : float
        The height of its centre, in µm: less than `radius` sinks it into the substrate, where it is cut off flat.
    in_sphere : float
        The element size set on the sphere, in µm.
    start : float
        Where the PML starts, in µm from the origin.
    outer : float
        The outer radius of the PML, in µm.

    Returns
    -------
    netgen.occ.TopoDS_Shape
        Regions "sphere", "medium", "substrate", "pml_medium", "pml_substrate"; faces "outer", ``sym_x``, ``sym_y``.
    """
    from netgen.occ import Box, Glue, Pnt, Sphere

    from ..geom import primitives as P

    origin = Pnt(0, 0, 0)
    up = Box(Pnt(0, 0, 0), Pnt(2 * outer, 2 * outer, 2 * outer))
    down = Box(Pnt(0, 0, -2 * outer), Pnt(2 * outer, 2 * outer, 0))
    ball = Sphere(Pnt(0, 0, centre), radius) * up
    sphere = ball.mat("sphere")
    sphere.maxh = in_sphere
    inner = Sphere(origin, start)
    outside = Sphere(origin, outer)
    outside.faces.name = "outer"
    shell = outside - inner
    parts = [
        sphere,
        (inner * up - ball).mat("medium"),
        (inner * down).mat("substrate"),
        (shell * up).mat("pml_medium"),
        (shell * down).mat("pml_substrate"),
    ]
    return P.name_outside_faces(Glue(parts), mirrors=("x", "y"))


def build_on_substrate(
    level: str, permittivity: complex, radius: float, centre: float, medium: float, substrate: float, frequency: float
) -> Model:
    """The meshed quarter model of `substrate_geometry`, the PML sized by the wavelength in the medium.

    Parameters
    ----------
    level : {"smoke", "full"}
        The element sizes (`LEVELS`).
    permittivity : complex
        The sphere's ε.
    radius : float
        Its radius, in µm.
    centre : float
        The height of its centre, in µm.
    medium : float
        The medium's ε.
    substrate : float
        The substrate's ε.
    frequency : float
        The frequency, in Hz.

    Returns
    -------
    Model
        The model.
    """
    from ..materials import Isotropic
    from ..mesh.meshing import preset

    settings = LEVELS[level]
    in_sphere, in_medium = settings["in_sphere"] * radius, settings["in_medium"] * radius
    wavelength = units.SPEED_OF_LIGHT / frequency * 1e6 / np.sqrt(medium)  # µm, in the medium
    start = centre + radius + MEDIUM_WAVELENGTHS * wavelength
    thickness = PML_WAVELENGTHS * wavelength
    above, below = Isotropic("medium", permittivity=medium), Isotropic("substrate", permittivity=substrate)
    structure = sphere_structure(
        substrate_geometry(radius, centre, in_sphere, start, start + thickness),
        {
            "sphere": Isotropic("sphere", permittivity=permittivity),
            "medium": above,
            "substrate": below,
            "pml_medium": above,
            "pml_substrate": below,
        },
        in_sphere,
        in_medium,
        start,
        thickness,
        frequency,
        "sphere on a substrate in a plane wave",
    )
    return structure.mesh("smoke", settings=preset("smoke", order=settings["order"]), quiet=True)


def run_substrate(level: str = "smoke") -> BenchmarkReport:
    """The Mie check on a substrate, and Barella 2021: a gold sphere in water on a substrate, at normal incidence.

    * Exact: on a "substrate" of water itself, 10 nm below the gold sphere of `run` (50 nm), the layered background
      is the homogeneous one, and σ_abs and σ_ext are Mie's.
    * Barella et al. 2021: an 80 nm sphere at 532 nm, sunk 1 nm into fused silica or sapphire, lit from
      above (from the water) and from below (through the substrate), σ_abs against their FEM (16.9 and
      18.9 × 10³ nm²), in the notes only. Here Johnson & Christy, both sides, σ = P / I₀ in the medium the light
      comes from. With these, sapphire absorbs 5-6% less than glass (a stronger reflection, r = -0.14, and the
      plasmon shifted away from 532 nm), where their FEM has 12% more; lit from below and normalized by the
      intensity in the water instead, the ratio would be 1.16 (theirs 1.118). Their ESI (§2.2) gives glass 1.52,
      the sphere 2 nm embedded and gold "fitted from" Johnson & Christy, but neither the side lit nor the
      normalization: with its glass and contact, lit through the substrate and normalized in the water, the ratio
      is 1.108, within 1% of theirs, while each σ_abs stays 0.83-0.84 of theirs (their gold and normalization not
      stated; VALIDATION.md, "A particle in a plane wave").

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        The element sizes and the tolerance.

    Returns
    -------
    BenchmarkReport
        The exact comparisons; Barella's case in its notes.
    """
    report = BenchmarkReport("mie_absorption substrate", level)
    _over_the_medium(report, level)
    _barella(report, level)
    return report


def _over_the_medium(report: BenchmarkReport, level: str) -> None:
    """The exact check of `run_substrate`: gold over a "substrate" of water, from above and from below, against Mie."""
    from ..solve import driven

    tolerances = references("mie_absorption")[level]
    order = LEVELS[level]["order"]
    gold = SPHERES["gold"]
    radius, gap, x = gold["radius"], 0.01, 0.75  # µm, µm, the size parameter
    frequency = _frequency(gold, x)
    q_ext, q_abs = mie_efficiencies(GOLD, WATER, x)
    area = np.pi * radius**2
    model = build_on_substrate(level, GOLD, radius, radius + gap, WATER, WATER, frequency)
    for direction in ((0, 0, -1), (0, 0, 1)):
        wave = driven.plane_wave(direction, (1, 0, 0), background=WATER, substrate=WATER, interface=0.0)
        sigma = driven.cross_sections(driven.solve(model, wave, [frequency], order=order, quiet=True))
        side = "from above" if direction[2] < 0 else "from below"
        report.comparisons.append(
            Comparison(
                f"gold over water {side}, x = {x}: Q_abs",
                sigma["absorption"][0] / area,
                q_abs,
                tolerances["rel_tol"],
                "Mie",
            )
        )
        report.comparisons.append(
            Comparison(
                f"gold over water {side}, x = {x}: Q_ext",
                sigma["extinction"][0] / area,
                q_ext,
                tolerances["rel_tol"],
                "Mie",
            )
        )


def _barella(report: BenchmarkReport, level: str) -> None:
    """In the notes of `run_substrate`: Barella's sphere on glass and on sapphire, lit from either side."""
    from ..solve import driven

    order = LEVELS[level]["order"]
    frequency = units.SPEED_OF_LIGHT / (BARELLA_WAVELENGTH * 1e-6)
    eps = barella_permittivities()
    values = {}
    for substrate in SUBSTRATES:
        model = build_on_substrate(
            level, eps["gold"], BARELLA_RADIUS, BARELLA_RADIUS - SINK, eps["water"], eps[substrate], frequency
        )
        for direction in ((0, 0, -1), (0, 0, 1)):
            wave = driven.plane_wave(
                direction, (1, 0, 0), background=eps["water"], substrate=eps[substrate], interface=0.0
            )
            sigma = driven.cross_sections(driven.solve(model, wave, [frequency], order=order, quiet=True))
            values[substrate, direction[2]] = sigma["absorption"][0]
    for side, sign in (("from above", -1), ("from below", 1)):
        ratio = values["sapphire", sign] / values["glass", sign]
        theirs = BARELLA_SIGMA["sapphire"] / BARELLA_SIGMA["glass"]
        report.notes[f"σ_abs sapphire / glass, lit {side}"] = f"{ratio:.4f} (Barella {theirs:.4f})"
        for substrate in SUBSTRATES:
            report.notes[f"σ_abs on {substrate}, lit {side} (10³ nm²)"] = (
                f"{values[substrate, sign] * 1e3:.2f} (Barella {BARELLA_SIGMA[substrate] * 1e3:.1f})"
            )
    report.notes["gold at 532 nm (Johnson & Christy, interpolated)"] = f"{eps['gold']:.4f}"
    report.notes["n of glass, sapphire, water"] = ", ".join(f"{np.sqrt(eps[m]):.4f}" for m in (*SUBSTRATES, "water"))
