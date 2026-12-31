r"""Benchmark: plasmons whose ε follows the frequency (``dispersive=True``), against published values and exact ones.

A metal's ε changes so fast with the frequency that a mode has to be solved with the ε of its own complex frequency.
Five cases, each a metal with the Drude model's ε(ω) = 1 - ω_p² / (ω² + iωγ), the gold of the antenna with a Lorentz term too:

* **The crystal of Lalanne et al., JOSA A 36, 686 (2019)** (`run_crystal`): metal squares in air, a benchmark that seven
  codes of six groups solved. The lowest mode at k_x = π/(2a), H along the squares.
* **The antenna of the same paper** (`run_antenna`): a silver cylinder 70 nm across on 8 nm of polymer on gold. Its
  magnetic-dipole mode, whose field is in the gap: the complex wavelength, the mode volume, and the balance of the power that
  leaves and is absorbed (``optics.outcoupling.loss_rates``) with the decay of the mode.
* **The rod of Sauvan et al., PRL 110, 237401 (2013)** (`run_rod`): a gold cylinder 30 nm across and 100 nm long in
  n = 1.5, its dipole mode's complex wavelength and mode volume, and (`run_rod_spectrum`) the power of a dipole 10 nm from
  its end over the wavelength, their Fig. 2b: the driven sweep.
* **A flat metal face** (`run_surface`), exactly: a surface plasmon of wavevector k has the complex frequency at which
  k² = (ω/c)² ε / (1 + ε), with ε at that frequency.
* **The gold sphere of Sauvan's supplement** (`sphere_wavelength`), no solve: the root of the Mie resonance condition with
  ε at the root itself, the reference of tests/test_dispersive.py, against their 0.607 + 0.239i µm.

**The crystal and the face as boxes between mirrors.** The mode at k_x = π/(2a) and the one at -k_x have the same
frequency, and their sum and difference are standing waves, of which one has the tangential H zero in the plane x = 0
through the middle of a square and the tangential E zero in the plane x = a through the next. That box, half a period
high in y (E_x = 0 on both faces) and a thin slice in z (nothing depends on z), holds the mode without a Bloch
condition. The top and bottom of the slice are both named ``sym_z``.

**The antenna's mode volume.** Its mode is one of two, turned by 90° (E_z as cos φ or sin φ). The paper gives Ṽ for a dipole
25√2 nm from the axis, of which Fig. 7b shows the place for the cube: x = y = 25 nm, at 45° to either mode, and that is where
it is taken here. On the x axis, where the one mode is strongest, Ṽ is half of it.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from ..units import SPEED_OF_LIGHT, VACUUM_IMPEDANCE, optical_frequency
from . import BenchmarkReport, Comparison, references

if TYPE_CHECKING:
    from netgen.occ import TopoDS_Shape

    from ..materials import Drude, OpticalData
    from ..model import Structure

CRYSTAL_SQUARE = 0.25  # w / a, the side of the squares
CRYSTAL_DAMPING = 0.01  # γ / ω_p, with ω_p a / 2πc = 1
GOLD = dict(eps_inf=1.0, plasma_frequency=1.26e16 / (2 * np.pi), damping=1.41e14 / (2 * np.pi))  # Sauvan 2013, p. 4
ROD_DIAMETER, ROD_LENGTH, ROD_INDEX = 0.03, 0.1, 1.5  # µm; the medium
ROD_DIPOLE = 0.01  # µm, from the end of the rod, on its axis and along it
ROD_WAVELENGTH = 0.92  # µm, where the materials are made and the search starts
SOURCE_WIDTH = 0.002  # µm: outside the metal a round charge distribution acts as a point
ROD_AIR, ROD_PML = 0.15, 0.3  # µm, the radius where the PML starts and its thickness
SPHERE_RADIUS = 0.1  # µm, the sphere of the supplement, in vacuum
ANTENNA_RADIUS, ANTENNA_HEIGHT, ANTENNA_GAP, ANTENNA_INDEX = 0.035, 0.065, 0.008, 1.5  # µm; the polymer
SILVER_PLASMA = 0.138  # µm, 2πc / ω_p
ANTENNA_RAMP = 0.1  # µm: the band of the loss rates before the PML
LEVELS = {
    #        the order; crystal: the elements in air, in the metal and at its corners over a, and the slice's height;
    #        rod: the elements in the metal, at its rims, in the medium and in the PML, in µm;
    #        antenna: the element sizes and the box (`antenna`)
    "smoke": dict(
        order=3,
        crystal=(0.12, 0.05, 0.01, 0.05),
        rod=(0.01, 0.004, 0.05, 0.07),
        rod_order=2,
        antenna=dict(
            particle=0.025, gap=0.01, rim=0.002, far=0.055, pml=0.15, side=0.15, top=0.2, depth=0.15, layer=0.3
        ),
        antenna_order=2,
    ),
    "full": dict(
        order=3,
        crystal=(0.12, 0.05, 0.003, 0.05),
        rod=(0.008, 0.0015, 0.05, 0.055),
        rod_order=3,
        antenna=dict(
            particle=0.035, gap=0.016, rim=0.001, far=0.1, pml=0.18, side=0.18, top=0.25, depth=0.15, layer=0.35
        ),
        antenna_order=3,
    ),
}


def _hertz(wavelength: complex) -> complex:
    return SPEED_OF_LIGHT / wavelength * 1e6


def gold() -> Drude:
    """The Drude gold of Sauvan et al. 2013: ω_p = 1.26e16 and γ = 1.41e14 rad/s.

    Returns
    -------
    Drude
        The metal, its one ε at ROD_WAVELENGTH.
    """
    from ..materials import Drude

    return Drude(**GOLD, wavelength=ROD_WAVELENGTH, name="gold (Sauvan 2013)")


# ------------------------------------------------------------------------------------------------- the crystal
def crystal(air: float, metal: float, corner: float, height: float) -> Structure:
    """The box of the plasmonic crystal between mirrors (the module), with a = 1 µm.

    Parameters
    ----------
    air, metal, corner : float
        The element size in air, in the metal and along the corners of the squares, in µm.
    height : float
        The height of the slice, in µm.

    Returns
    -------
    Structure
        Regions "square", "next" (the halves of two neighbouring squares) and "air".
    """
    from netgen.occ import Glue

    from ..geom import primitives as P
    from ..materials import Drude, Vacuum
    from ..model import Structure

    half, plasma = CRYSTAL_SQUARE / 2, float(_hertz(1.0))
    squares = [P.box((0, 0, 0), (half, half, height)), P.box((1 - half, 0, 0), (1, half, height))]
    for square, x in zip(squares, (half, 1 - half)):
        for edge in square.edges:
            c = edge.center
            if max(abs(c.x - x), abs(c.y - half), abs(c.z - height / 2)) < 1e-9:
                edge.maxh = corner
    box = P.box((0, 0, 0), (1, 0.5, height))
    shape = Glue([squares[0].mat("square"), squares[1].mat("next"), (box - squares[0] - squares[1]).mat("air")])
    _name_slice(shape, {"x": 1, "y": 0.5}, "z", height)
    reference = references("lalanne2019_crystal")["frequency"][0]
    drude = Drude(1.0, plasma, CRYSTAL_DAMPING * plasma, wavelength=1 / reference)
    return Structure(
        shape,
        {"square": drude, "next": drude, "air": Vacuum()},
        mirrors=("x", "y", "z"),
        nominal={"optics": reference * plasma},
        zones={"square": metal, "next": metal, "air": air},
        name="plasmonic crystal",
    )


def _name_slice(shape: TopoDS_Shape, outer: dict[str, float | tuple[float, float]], axis: str, height: float) -> None:
    """Names the outside faces of a box of which nothing depends on `axis`: both its faces there are ``sym_<axis>``."""
    from ..geom import primitives as P

    P.name_outside_faces(shape, mirrors=("x", "y", "z") if axis == "z" else ("x", "y"), outer=outer)
    for face in shape.faces:
        if abs(getattr(face.center, axis) - height) < 1e-9:
            face.name = f"sym_{axis}"


def run_crystal(level: str = "smoke", backend: str = "auto") -> BenchmarkReport:
    """The plasmonic crystal of Lalanne et al. 2019, example 1: the complex frequency of the lowest mode at k_x = π/2a.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        The elements at the corners of the squares, where the field is singular, and the tolerances.
    backend : str, default "auto"
        The direct solver.

    Returns
    -------
    BenchmarkReport
        The frequency as ω a / 2πc, its real and imaginary part, against Table 2 (FMM3, extrapolated;
        FMM2 and FEM1 give the same to 2e-7 of the frequency).
    """
    from ..physics import optics

    settings, reference = LEVELS[level], references("lalanne2019_crystal")
    model = crystal(*settings["crystal"]).mesh("smoke", quiet=True)
    unit = float(_hertz(1.0))
    modes = optics.solve(
        model,
        near=0.23 * unit,
        n_modes=1,
        symmetry={"x": "pmc", "y": "pec", "z": "pmc"},
        order=settings["order"],
        q_min=0,
        dispersive=True,
        quiet=True,
        backend=backend,
    )
    ours, (real, imaginary) = modes[0].frequency / unit, reference["frequency"]
    tolerance = reference[level]
    report = BenchmarkReport("plasmon_modes crystal", level, results={"optics": modes})
    report.comparisons = [
        Comparison("Re ω a / 2πc", ours.real, real, tolerance["real_rel_tol"], "Lalanne 2019, Table 2"),
        Comparison("Im ω a / 2πc", ours.imag, imaginary, tolerance["imaginary_rel_tol"], "Lalanne 2019, Table 2"),
    ]
    report.notes = {
        "|ω / reference - 1|": f"{abs(ours / complex(real, imaginary) - 1):.1e}",
        "ε of the metal at the mode": f"{modes[0].permittivities['square'][0]:.4f}",
        "elements": model.mesh.ne,
    }
    return report


# ------------------------------------------------------------------------------------------------- the flat face
def surface_plasmon(wavevector: float, data: OpticalData, start: complex) -> complex:
    """The complex frequency of the surface plasmon of a flat metal face in vacuum, at a real wavevector.

    Parameters
    ----------
    wavevector : float
        The wavevector along the face, in rad/µm.
    data : OpticalData
        The metal's ε against the frequency.
    start : complex
        A frequency to start from, in Hz.

    Returns
    -------
    complex
        The root of k² = (ω/c)² ε(ω) / (1 + ε(ω)), in Hz.

    Raises
    ------
    RuntimeError
        If the iteration does not settle.
    """
    f = complex(start)
    for _ in range(200):
        eps = data.at(f)[0]
        new = complex(optical_frequency(wavevector**2 * (1 + eps) / eps))
        if abs(new / f - 1) < 1e-14:
            return new
        f = (f + new) / 2
    raise RuntimeError("the surface plasmon's frequency did not settle")


def run_surface(level: str = "smoke", backend: str = "auto") -> BenchmarkReport:
    """The surface plasmon of a flat face of Sauvan's gold, at a wavevector where ε is about -5, exactly.

    Half a period of the standing wave between two metal walls, the fields of which die out before the box ends.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        The element size and the tolerance.
    backend : str, default "auto"
        The direct solver.

    Returns
    -------
    BenchmarkReport
        The real and imaginary part of the frequency against the exact ones.
    """
    from netgen.occ import Glue

    from ..geom import primitives as P
    from ..materials import Vacuum
    from ..model import Structure
    from ..physics import optics

    tolerance = references("surface_plasmon")[level]
    size = {"smoke": 0.05, "full": 0.025}[level]
    metal, half = gold(), 0.18  # µm, half the plasmon's wavelength
    exact = surface_plasmon(np.pi / half, metal.optical_data, 750e12)
    low, high, height = -0.25, 1.2, 0.04  # the field falls by e^-10 in the metal and e^-8 in the vacuum
    shape = Glue(
        [P.box((0, 0, low), (half, height, 0)).mat("metal"), P.box((0, 0, 0), (half, height, high)).mat("air")]
    )
    _name_slice(shape, {"x": half, "z": (low, high)}, "y", height)
    structure = Structure(
        shape,
        {"metal": metal, "air": Vacuum()},
        mirrors=("x", "y"),
        nominal={"optics": exact.real},
        zones={"metal": size, "air": 1.5 * size},
        name="flat metal face",
    )
    modes = optics.solve(
        structure.mesh("smoke", quiet=True),
        near=1.02 * exact.real,
        n_modes=1,
        symmetry={"x": "pec", "y": "pmc"},
        order=3,
        q_min=0,
        dispersive=True,
        quiet=True,
        backend=backend,
    )
    ours = modes[0].frequency
    report = BenchmarkReport("plasmon_modes surface", level, results={"optics": modes})
    report.comparisons = [
        Comparison("Re f (Hz)", ours.real, exact.real, tolerance["real_rel_tol"], "exact"),
        Comparison("Im f (Hz)", ours.imag, exact.imag, tolerance["imaginary_rel_tol"], "exact"),
    ]
    report.notes = {"ε of the metal at the mode": f"{modes[0].permittivities['metal'][0]:.4f}"}
    return report


# ------------------------------------------------------------------------------------------------- the antenna
def antenna_metals() -> tuple[Drude, Drude]:
    """The silver and the gold of Lalanne et al. 2019, Fig. 7: a Drude metal, and one with a Lorentz term.

    Returns
    -------
    tuple of Drude
        Silver and gold, their one ε at the published wavelength.
    """
    from ..materials import Drude

    wavelength, plasma = references("lalanne2019_antenna")["wavelength_um"][0], float(_hertz(SILVER_PLASMA))
    silver = Drude(1.0, plasma, 0.0023 * plasma, wavelength, name="silver (Lalanne 2019)")
    drude, bound = (1.317e16, 6.216e13), (4.572e15, 1.332e15)  # rad/s: ω and γ
    lorentz = [(1.5, *(value / (2 * np.pi) for value in bound))]
    gold = Drude(6.0, *(value / (2 * np.pi) for value in drude), wavelength, "gold (Lalanne 2019)", lorentz=lorentz)
    return silver, gold


def antenna(
    particle: float, gap: float, rim: float, far: float, pml: float, side: float, top: float, depth: float, layer: float
) -> Structure:
    """A quarter of the silver cylinder on polymer on gold, in a box with a PML at the sides and the top.

    Parameters
    ----------
    particle, gap, rim, far, pml : float
        The element size in the cylinder, in the polymer under it, along the rim of its lower face (three times as much along
        the upper), in the rest of the box and in the PML, in µm.
    side, top : float
        Where the PML starts, from the axis and above the gold, in µm.
    depth : float
        How deep the gold goes, in µm; the field falls by e every 29 nm in it.
    layer : float
        The thickness of the PML, in µm.

    Returns
    -------
    Structure
        Regions "particle", "film", "gold", "air" and the PML of the last three, "film_pml" and so on.
    """
    from netgen.occ import Cylinder, Glue, Pnt, Z

    from ..geom import primitives as P
    from ..materials import Isotropic, Vacuum
    from ..model import PMLSpec, Structure

    wall, ceiling, film = side + layer, top + layer, ANTENNA_GAP
    quarter = P.box((0, 0, -depth), (wall, wall, ceiling))
    cylinder = Cylinder(Pnt(0, 0, film), Z, ANTENNA_RADIUS, ANTENNA_HEIGHT) * quarter
    for edge in cylinder.edges:
        c = edge.center
        if min(c.x, c.y) > 1e-6 and min(abs(c.z - film), abs(c.z - film - ANTENNA_HEIGHT)) < 1e-9:
            edge.maxh = rim if c.z < 2 * film else 3 * rim
    under = Cylinder(Pnt(0, 0, 0), Z, ANTENNA_RADIUS + 0.005, film) * quarter
    under.maxh = gap
    parts = [cylinder.mat("particle"), under.mat("film")]
    inside = P.box((0, 0, -depth), (side, side, top))
    for name, low, high in (("film", 0, film), ("gold", -depth, 0), ("air", film, ceiling)):
        slab = P.box((0, 0, low), (wall, wall, high)) - cylinder - under
        parts += [(slab * inside).mat(name), (slab - inside).mat(f"{name}_pml")]
    silver, gold_ = antenna_metals()
    media = {"film": Isotropic(n=ANTENNA_INDEX), "gold": gold_, "air": Vacuum()}
    zones = {"film": far, "gold": far, "air": far}
    return Structure(
        P.name_outside_faces(Glue(parts), mirrors=("x", "y"), outer={"x": wall, "y": wall, "z": (-depth, ceiling)}),
        {"particle": silver, **media, **{f"{name}_pml": medium for name, medium in media.items()}},
        mirrors=("x", "y"),
        pml=PMLSpec(regions=tuple(f"{name}_pml" for name in media), thickness=layer, start=(side, side, top)),
        nominal={"optics": float(_hertz(silver.wavelength))},
        zones={"particle": particle, **zones, **{f"{name}_pml": pml for name in media}},
        name="silver cylinder on gold",
    )


def run_antenna(level: str = "smoke", backend: str = "auto") -> BenchmarkReport:
    """The nanocylinder antenna of Lalanne et al. 2019, example 3: its magnetic-dipole mode in the gap.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        The mesh, the order and the tolerances. Full takes about 3 minutes and 10 GB.
    backend : str, default "auto"
        The direct solver.

    Returns
    -------
    BenchmarkReport
        The wavelength 2πc/ω̃ and the mode volume against Table 6 (FMM3, extrapolated), and the sum of the loss rates over
        that of the eigenfrequency; the rates in the notes.
    """
    from ..physics import optics
    from ..physics.optics.mode_volume import ModeVolume

    settings, reference = LEVELS[level], references("lalanne2019_antenna")
    tolerance = reference[level]
    model = antenna(**settings["antenna"]).mesh("smoke", quiet=True)
    real, imaginary = reference["wavelength_um"]
    modes = optics.solve(
        model,
        near=float(_hertz(real)),
        n_modes=1,
        symmetry={"x": "pec", "y": "pmc"},
        order=settings["antenna_order"],
        q_min=0,
        dispersive=True,
        quiet=True,
        backend=backend,
    )
    wavelength = complex(_hertz(modes[0].frequency))
    volume = 1e4 * ModeVolume(model, modes[0]).volume((0.025, 0.025, ANTENNA_GAP / 2), (0, 0, 1))
    rates = optics.outcoupling.loss_rates(model, modes[0], ramp=ANTENNA_RAMP)
    report = BenchmarkReport("plasmon_modes antenna", level, results={"optics": modes, "rates": rates})
    report.comparisons = [
        Comparison("Re 2πc/ω̃ (µm)", wavelength.real, real, tolerance["real_rel_tol"], "Lalanne 2019, Table 6"),
        Comparison(
            "Im 2πc/ω̃ (µm)", wavelength.imag, imaginary, tolerance["imaginary_rel_tol"], "Lalanne 2019, Table 6"
        ),
        Comparison(
            "Re Ṽ (10⁻⁴ µm³)", volume.real, reference["volume"][0], tolerance["volume_rel_tol"], "Lalanne 2019, Table 6"
        ),
        Comparison(
            "Im Ṽ (10⁻⁴ µm³)",
            volume.imag,
            reference["volume"][1],
            tolerance["volume_im_rel_tol"],
            "Lalanne 2019, Table 6",
        ),
        Comparison("Σ of the loss rates / κ", rates.kappa_flux / rates.kappa, 1.0, tolerance["balance_tol"], "exact"),
    ]
    lost = {name: f"{rates.share(name):.1%}" for name in rates.parts}
    report.notes = {"where the power goes": lost, "Q": f"{modes[0].Q:.2f}", "elements": model.mesh.ne}
    return report


# ------------------------------------------------------------------------------------------------- the rod
def rod(metal: float, rim: float, medium: float, pml: float, mirrors: tuple[str, ...] = ("x", "y", "z")) -> Structure:
    """Sauvan's gold rod along z in a sphere of its medium with a PML shell, cut by mirror planes.

    Parameters
    ----------
    metal, rim, medium, pml : float
        The element size in the rod, along the rims of its ends, in the medium and in the PML, in µm.
    mirrors : tuple of str, default ("x", "y", "z")
        The mirror planes; ``("x", "y")`` for a source at one end, with the elements there as at the rims.

    Returns
    -------
    Structure
        Regions "rod", "medium" and "pml".
    """
    from netgen.occ import Box, Cylinder, Glue, Pnt, Sphere, Z

    from ..geom import primitives as P
    from ..materials import Isotropic
    from ..model import PMLSpec, Structure

    outer = ROD_AIR + ROD_PML
    low = [0 if axis in mirrors else -2 * outer for axis in "xyz"]
    part, centre, half = Box(Pnt(*low), Pnt(2 * outer, 2 * outer, 2 * outer)), Pnt(0, 0, 0), ROD_LENGTH / 2
    cylinder = Cylinder(Pnt(0, 0, -half), Z, ROD_DIAMETER / 2, ROD_LENGTH) * part
    for edge in cylinder.edges:
        c = edge.center
        if abs(abs(c.z) - half) < 1e-9 and min(c.x, c.y) > 1e-6:
            edge.maxh = rim
    parts = [cylinder.mat("rod")]
    inside = Sphere(centre, ROD_AIR) * part
    if "z" not in mirrors:  # the elements around the source, a ball between the rod's end and twice its distance
        ball = Sphere(Pnt(0, 0, half + ROD_DIPOLE), 0.9 * ROD_DIPOLE) * part
        ball.maxh = 1.5 * SOURCE_WIDTH
        parts.append(ball.mat("medium"))
        inside = inside - ball
    shell = Sphere(centre, outer)
    shell.faces.name = "outer"  # the name stays on this face through the cut
    parts += [(inside - cylinder).mat("medium"), (shell * part - Sphere(centre, ROD_AIR)).mat("pml")]
    background = Isotropic(n=ROD_INDEX)
    return Structure(
        P.name_outside_faces(Glue(parts), mirrors=mirrors),
        {"rod": gold(), "medium": background, "pml": background},
        mirrors=mirrors,
        pml=PMLSpec(regions=("pml",), radius=ROD_AIR, thickness=ROD_PML, optical_strength=3j),
        nominal={"optics": float(_hertz(ROD_WAVELENGTH))},
        zones={"rod": metal, "medium": medium, "pml": pml},
        name="gold rod",
    )


def run_rod(level: str = "smoke", backend: str = "auto") -> BenchmarkReport:
    """The dipole mode of Sauvan's gold rod: its complex wavelength 2πc/ω̃ and its mode volume 10 nm from the end.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        The mesh, the order and the tolerances.
    backend : str, default "auto"
        The direct solver.

    Returns
    -------
    BenchmarkReport
        The wavelength against the 920 + 47i nm of Fig. 2, and Re Ṽ against the (5 - 0.4i) λ³/10⁴ of p. 4, printed to one
        digit; Im Ṽ in the notes.
    """
    from ..physics import optics
    from ..physics.optics.mode_volume import ModeVolume

    settings, reference = LEVELS[level], references("sauvan2013_rod")
    tolerance = reference[level]
    model = rod(*settings["rod"]).mesh("smoke", quiet=True)
    modes = optics.solve(
        model,
        near=float(_hertz(ROD_WAVELENGTH)),
        n_modes=1,
        symmetry={"x": "pmc", "y": "pmc", "z": "pec"},
        order=settings["rod_order"],
        q_min=0,
        dispersive=True,
        quiet=True,
        backend=backend,
    )
    wavelength = complex(_hertz(modes[0].frequency)) * 1e3
    volume = ModeVolume(model, modes[0]).volume((0, 0, ROD_LENGTH / 2 + ROD_DIPOLE), (0, 0, 1))
    volume *= 1e4 / (wavelength.real * 1e-3) ** 3
    real, imaginary = reference["wavelength_nm"]
    report = BenchmarkReport("plasmon_modes rod", level, results={"optics": modes})
    report.comparisons = [
        Comparison("Re 2πc/ω̃ (nm)", wavelength.real, real, tolerance["real_rel_tol"], "Sauvan 2013, Fig. 2"),
        Comparison("Im 2πc/ω̃ (nm)", wavelength.imag, imaginary, tolerance["imaginary_rel_tol"], "Sauvan 2013, Fig. 2"),
        Comparison(
            "Re Ṽ (λ³/10⁴)", volume.real, reference["volume"][0], tolerance["volume_rel_tol"], "Sauvan 2013, p. 4"
        ),
    ]
    report.notes = {
        "Im Ṽ (λ³/10⁴), theirs": f"{volume.imag:.2f}, {reference['volume'][1]:g}",
        "Q": f"{modes[0].Q:.2f}",
        "elements": model.mesh.ne,
    }
    return report


def run_rod_spectrum(level: str = "smoke", backend: str = "auto") -> BenchmarkReport:
    """The power of a dipole 10 nm from the end of Sauvan's rod over that in the medium alone, over the wavelength.

    A driven sweep with ε at each frequency (``driven.solve(..., dispersive=True)``), against the circles of Fig. 2b:
    their solution of Maxwell's equations by an aperiodic Fourier modal method, without modes.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        The mesh, the order and the tolerance.
    backend : str, default "auto"
        The direct solver.

    Returns
    -------
    BenchmarkReport
        The normalized decay rate at the wavelengths read off the figure.
    """
    from ..solve import driven

    settings, reference = LEVELS[level], references("sauvan2013_rod")
    wavelengths, rates = np.array(reference["spectrum"]).T
    model = rod(*settings["rod"], mirrors=("x", "y")).mesh("smoke", quiet=True)
    moment, frequencies = 1e-12, _hertz(wavelengths)
    source = driven.current_element(
        (0, 0, ROD_LENGTH / 2 + ROD_DIPOLE), (0, 0, moment), SOURCE_WIDTH, regions=["medium"]
    )
    response = driven.solve(
        model,
        source,
        frequencies,
        {"x": "pmc", "y": "pmc"},
        settings["rod_order"],
        quiet=True,
        backend=backend,
        dispersive=True,
    )
    k0 = 2 * np.pi / wavelengths * 1e6
    alone = VACUUM_IMPEDANCE * ROD_INDEX * (k0 * moment) ** 2 / (12 * np.pi)  # W, in the medium
    ours, tolerance = response.power() / alone, reference[level]["spectrum_rel_tol"]
    report = BenchmarkReport("plasmon_modes rod spectrum", level, results={"driven": response})
    report.comparisons = [
        Comparison(f"decay rate at {1e3 * w:.0f} nm", rate, theirs, tolerance, "Sauvan 2013, Fig. 2b [fig]")
        for w, rate, theirs in zip(wavelengths, ours, rates)
    ]
    report.notes = {"elements": model.mesh.ne, "largest residual": f"{response.residuals.max():.1e}"}
    return report


# ------------------------------------------------------------------------------------------------- the sphere
def sphere_pole(data: OpticalData, radius: float, start: complex) -> complex:
    """The complex frequency of the dipole plasmon of a sphere in vacuum, exactly.

    The root of the Mie resonance condition (``mie_sphere``) with ε at the complex frequency of the root itself.

    Parameters
    ----------
    data : OpticalData
        The metal's ε against the frequency.
    radius : float
        The sphere's radius, in µm.
    start : complex
        A frequency to start from, in Hz.

    Returns
    -------
    complex
        The frequency, in Hz.

    Raises
    ------
    RuntimeError
        If the iteration does not settle.
    """
    from . import mie_sphere

    def mismatch(k: complex) -> complex:
        eps = data.at(complex(optical_frequency(k**2)))[0]
        return np.log(mie_sphere._resonance_near(k, 1, "TM", (eps,), (radius,)) / k)

    k, step = 2 * np.pi / complex(_hertz(start)), 1e-6
    for _ in range(50):
        off = mismatch(k)
        change = -off * step / (mismatch(k * (1 + step)) - off)
        k = k * np.exp(change)
        if abs(change) < 1e-12:
            return complex(optical_frequency(k**2))
    raise RuntimeError("the sphere's plasmon did not settle")


def sphere_wavelength(radius: float = SPHERE_RADIUS, start: complex = 0.6 + 0.2j) -> complex:
    """The complex wavelength of the dipole plasmon of a sphere of Sauvan's gold in vacuum, exactly (`sphere_pole`).

    The supplement of Sauvan et al. 2013 (Table S1) prints 0.607 + 0.239i µm for a radius of 100 nm.

    Parameters
    ----------
    radius : float, default SPHERE_RADIUS
        The sphere's radius, in µm.
    start : complex, default 0.6 + 0.2j
        A wavelength to start from, in µm.

    Returns
    -------
    complex
        2πc/ω̃, in µm.
    """
    return complex(_hertz(sphere_pole(gold().optical_data, radius, complex(_hertz(start)))))
