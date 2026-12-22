r"""Benchmark under CW light: silicon nanoblocks on quartz in air whose absorption follows their temperature,
against Duh et al., Nat. Commun. 11, 4101 (2020), Fig. 3. The block cooling in oil
(their Fig. 4b), and the silicon and quartz of both, are in `duh2020`.

Their Fig. 3e-g: blocks 100, 170 and 190 nm wide, 150 nm high, on quartz, under 561 nm light from above; the
block's ΔT against the intensity, from the iteration of C_abs(T) (their FDTD, with the index of their Eqs. 1-2:
`materials.silicon.silicon_duh_index`, fitted from 300 to 700 K and used by them to 1000 K) and the heating
(their Table 1, `duh2020`).

The model: a quarter of the block (mirrors through its centre) on a quartz half-space under air, in a sphere with a
PML for the light (`lit`); for the heat the same mesh, h = k/r on its outer face (`on_quartz`). One temperature for
the whole block in the optics, as they iterate.

What is compared (``run``):

- **The crossing against direct solves** (pass/fail): for each width of WIDTHS, σ_abs at TEMPERATURES and the
  heating at a few powers on each quartz of STEADY_QUARTZ, and their crossings (``particle.particle_states``). At
  CHECK, the rise of the crossing against the root of T - T₀ - ΔT(I σ(T)) with the optics and the heat solved
  directly at each T (secant): their iteration, done exactly.
- **Their Fig. 3e-g** (context): ΔT at the intensities read off the dots' colours, ours swept up, on quartz of 1.29
  and 8.7 W/(m K); the bistable intensities.
- **Switched on** (notes): the CHECK block at the intensities of SWITCHED, the reduced model of its heat with σ(T)
  (``particle.particle_transient``): the rise at 10 µs beside the crossing's, and the times to 63% and 90% with σ(T)
  and with σ held.

Their air and quartz conduct along curves in T (their Table 1, read with their refs. 42-43: `duh2020`), and so do
this model's: air along `materials.air_thermal`, quartz along `duh2020.table1_quartz`. Held at 300 K they made ours
up to twice as hot as theirs where the feedback takes over (VALIDATION.md, "Fig. 3 with air and quartz along their
curves"). Crystalline quartz (8.7 W/(m K), `duh2020.quartz("crystalline")`) is the second quartz of STEADY_QUARTZ.
"""

from __future__ import annotations

import dataclasses
import warnings
from typing import TYPE_CHECKING

import numpy as np

from ..messages import SimulationWarning
from . import BenchmarkReport, Comparison, references
from .duh2020 import BATH, HEIGHT, LIGHT, quartz, silicon

if TYPE_CHECKING:
    from ..materials import Material
    from ..model import Model

SUBSTRATE_INDEX = 1.46  # their FDTD's quartz
WIDTHS = (0.100, 0.170, 0.190)  # µm, their Fig. 3e, f, g
TEMPERATURES = tuple(np.linspace(300.0, 1400.0, 12))  # K, where C_abs is sampled
TEMPERATURES_SHOWN = (300.0, 700.0, 1100.0)  # K: those of TEMPERATURES whose σ_abs the notes print
INTENSITIES = np.arange(0.25, 7.51, 0.25) * 1e9  # W/m², the sweep: beyond, the 190 nm block passes 1400 K
FIG3 = {
    0.100: {2.0: 71.0, 4.0: 159.0, 5.0: 217.0, 6.0: 270.0, 7.0: 333.0},
    0.170: {2.0: 52.0, 4.0: 118.0, 5.0: 165.0, 7.3: 653.0},
    0.190: {2.0: 85.0, 4.0: 231.0, 5.0: 363.0, 6.0: 628.0, 7.0: 716.0},
}
"""Their Fig. 3e, f, g: the block's ΔT (K) at intensity I (mW/µm²), read off by the colour of the dots on the colour
bar (400 dpi; labels 0-800 K at 72.5 px per 200 K; median over the columns of ±0.06 mW/µm², colours matched to 25 RGB
levels). Where the dots bunch up (170 nm, 5.5-7 mW/µm²) their colours are blurred and left out. The bar is pure red
from 166 to 310 K, so 217, 270 (100 nm) and 231 K (190 nm) are anywhere in that band. The bar starts at the bath, and
for 190 nm the dots' scattering gives the same ΔT within 8 K (VALIDATION.md, "Fig. 3's colour scale")."""
STEADY_QUARTZ = (None, "crystalline")  # None: Table 1's, fused along T (`duh2020.quartz`); √(k∥ k⊥) = 8.7
SWITCHED = (3e9, 5e9)  # W/m²: the CHECK block switched on, in time (the notes)
CHECK = (0.190, None, 3e9)  # the width (µm), the quartz (`duh2020.quartz`) and the intensity (W/m²) of the check
LIT_LEVELS = {
    #        order; elements in the block over its height, in the air and quartz over λ
    "smoke": dict(order=3, in_block=1 / 3, in_medium=0.25),
    "full": dict(order=4, in_block=1 / 6, in_medium=0.15),
}


@dataclasses.dataclass
class Sampled:
    """A lit block on one quartz, sampled: what its steady states are found from (`sweep`).

    Parameters
    ----------
    model : Model
        From `lit`, shared by the quartzes of one width: set its quartz (`on_quartz`) before a solve.
    sigma : ndarray of float
        The absorption cross section σ_abs at TEMPERATURES, in m².
    powers, means : ndarray of float
        The absorbed powers (W) and the block's mean rise at each (K), from `heating`.
    """

    model: Model
    sigma: np.ndarray
    powers: np.ndarray
    means: np.ndarray


def lit_radii(width: float) -> tuple[float, float]:
    """Where the PML starts and ends: λ/4 beyond the block's corner from its centre, then 3λ/4 (λ in air).

    Parameters
    ----------
    width : float
        The block's side, in µm.

    Returns
    -------
    tuple of float
        The two radii, in µm.
    """
    from .mie_absorption import MEDIUM_WAVELENGTHS, PML_WAVELENGTHS

    corner = np.sqrt(2 * (width / 2) ** 2 + (HEIGHT / 2) ** 2)
    start = corner + MEDIUM_WAVELENGTHS * LIGHT
    return start, start + PML_WAVELENGTHS * LIGHT


def lit_quartz(k_quartz: float | str | None = None) -> Material:
    """The quartz under a lit block: ``duh2020.quartz(k_quartz)`` with the index of their FDTD at 561 nm.

    Parameters
    ----------
    k_quartz : float, "crystalline" or None, default None
        The quartz (``duh2020.quartz``): None, Table 1's.

    Returns
    -------
    Material
        The quartz with ε = SUBSTRATE_INDEX².
    """
    glass = quartz(k_quartz)
    material = type(glass)(LIGHT, thermal=glass.thermal, permittivity=SUBSTRATE_INDEX**2)
    return material.cite("permittivity", "Duh et al. 2020, Methods: their FDTD's quartz, n = 1.46")


def lit(width: float, level: str, temperature: float = BATH) -> Model:
    """A quarter of a block `width` x `width` x HEIGHT on quartz in air, centred at the origin, for light and heat.

    Parameters
    ----------
    width : float
        The block's side, in µm.
    level : {"smoke", "full"}
        The element sizes and order (`LIT_LEVELS`).
    temperature : float, default BATH
        The block's temperature for its index (`lit_silicon`); `absorption` sets another.

    Returns
    -------
    Model
        Regions "block", "medium" (air), "substrate" (quartz below z = -HEIGHT/2), "pml_medium", "pml_substrate";
        faces "outer", ``sym_x``, ``sym_y``.
    """
    from netgen.occ import Box, Glue, Pnt, Sphere

    from .. import units
    from ..geom import primitives as P
    from ..materials import AIR_THERMAL_SETS, Material
    from ..mesh.meshing import preset
    from ..model import PMLSpec, Structure
    from .mie_absorption import PML_STRENGTH

    settings = LIT_LEVELS[level]
    start, end = lit_radii(width)
    interface, big = -HEIGHT / 2, 2 * end
    up = Box(Pnt(0, 0, interface), Pnt(big, big, big))
    down = Box(Pnt(0, 0, -big), Pnt(big, big, interface))
    block = Box(Pnt(0, 0, interface), Pnt(width / 2, width / 2, HEIGHT / 2)).mat("block")
    inner, outside = Sphere(Pnt(0, 0, 0), start), Sphere(Pnt(0, 0, 0), end)
    outside.faces.name = "outer"
    parts = [
        block,
        (inner * up - block).mat("medium"),
        (inner * down).mat("substrate"),
        ((outside - inner) * up).mat("pml_medium"),
        ((outside - inner) * down).mat("pml_substrate"),
    ]
    shape = P.name_outside_faces(Glue(parts), mirrors=("x", "y"))
    air = Material("air", 1.0, thermal=AIR_THERMAL_SETS["lemmon2004"])  # Table 1: k along T (their ref. 42)
    substrate = lit_quartz()
    in_block, in_medium = settings["in_block"] * HEIGHT, settings["in_medium"] * LIGHT
    structure = Structure(
        shape,
        {
            "block": lit_silicon(temperature),
            "medium": air,
            "substrate": substrate,
            "pml_medium": air,
            "pml_substrate": substrate,
        },
        mirrors=("x", "y"),
        pml=PMLSpec(
            regions=("pml_medium", "pml_substrate"), radius=start, thickness=end - start, optical_strength=PML_STRENGTH
        ),
        nominal={"optics": units.SPEED_OF_LIGHT / (LIGHT * 1e-6)},
        zones={
            "block": in_block,
            "medium": in_medium,
            "substrate": in_medium,
            "pml_medium": 2 * in_medium,
            "pml_substrate": 2 * in_medium,
        },
        name=f"Duh 2020: a silicon block {width * 1e3:g} x {width * 1e3:g} x {HEIGHT * 1e3:g} nm on quartz in air",
    )
    return structure.mesh(settings=preset("medium", order=settings["order"]), quiet=True)


def lit_silicon(temperature: float) -> Material:
    """The block's silicon at 561 nm with the index of `temperature` and the thermal set of ``duh2020.silicon``.

    Parameters
    ----------
    temperature : float
        The temperature for the index, in K.

    Returns
    -------
    Material
        ``Silicon`` with ε = (n + ik)² of their Eqs. 1-2 (``silicon_duh_permittivity``).

    Notes
    -----
    TEMPERATURES go to 1400 K, beyond the 1000 K to which Duh et al. use their fits: the extrapolation is this
    benchmark's choice, so the warning of ``silicon_duh_index`` about it is not passed on for each sample.
    """
    from ..materials import Silicon
    from ..materials.silicon import silicon_duh_permittivity

    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="Duh 2020's n", category=SimulationWarning)
        permittivity = silicon_duh_permittivity(temperature)
    return Silicon(wavelength=LIGHT, permittivity=permittivity, thermal=silicon().thermal)


def absorption(model: Model, temperature: float, backend: str = "auto") -> float:
    """The absorption cross section of the block at `temperature` (its index uniform), lit from above along x.

    Parameters
    ----------
    model : Model
        From `lit`; its block's material is replaced.
    temperature : float
        The block's temperature, in K.
    backend : str, default "auto"
        The direct solver.

    Returns
    -------
    float
        The cross section σ_abs, in µm².
    """
    from .. import units
    from ..solve import driven

    model.materials["block"] = lit_silicon(temperature)
    wave = driven.plane_wave((0, 0, -1), (1, 0, 0), background=1.0, substrate=SUBSTRATE_INDEX**2, interface=-HEIGHT / 2)
    frequency = units.SPEED_OF_LIGHT / (LIGHT * 1e-6)
    response = driven.solve(model, wave, [frequency], order=int(model.settings.order), quiet=True, backend=backend)
    return float(driven.cross_sections(response)["absorption"][0])


def heating(model: Model, k_quartz: float | str | None = None, rises=None, backend: str = "auto"):
    """The block's mean rise at a few absorbed powers, heated uniformly as in their model (Q = F C_abs / V).

    Silicon's, the air's and Table 1's quartz's k along their curves (crystalline quartz held); h = k/r on the outer
    face on each side, k at the bath there (exact for the 1/r tail, as zograf2017).

    Parameters
    ----------
    model : Model
        From `lit`; its quartz is replaced by ``quartz(k_quartz)``.
    k_quartz : float, "crystalline" or None, default None
        The quartz (``duh2020.quartz``): None, Table 1's.
    rises : sequence of float, optional
        The mean rises to aim at (K): the powers are these over the linear resistance. Default 100-1125 K, 100 K
        apart: the crossings interpolate ΔT(P) linearly, and along the curves it bends (the surroundings conduct more
        as they warm), so a chord of 275 K put the crossing at 3 mW/µm² 4.8% low and one of 100 K about 0.6%. On
        quartz conducting more than 2 W/(m K) 50-400 K, where the block is far from uniform and its top would leave
        silicon's data (1681 K) before its mean reached 1125 K.
    backend : str, default "auto"
        The direct solver.

    Returns
    -------
    powers : ndarray of float
        The absorbed powers, in W.
    means : ndarray of float
        The block's mean rise at each, in K.
    """
    from ..physics import thermal

    kw = on_quartz(model, k_quartz, backend)
    if rises is None:
        rises = (
            (*np.arange(100.0, 1001.0, 100.0), 1125.0)
            if quartz(k_quartz).thermal.conductivity < 2
            else (50.0, 100.0, 200.0, 400.0)
        )
    source = thermal.uniform(model, ["block"])
    linear = thermal.respond(model, source, 0.0, **kw).thermal_resistance(0).real
    powers = np.array(rises) / linear
    means = np.array([thermal.heat(model, source, p, **kw).thermal_resistance() * p for p in powers])
    return powers, means


def on_quartz(model: Model, k_quartz: float | str | None = None, backend: str = "auto") -> dict:
    """Put quartz of `k_quartz` under the lit block and give the keywords of its heat.

    Parameters
    ----------
    model : Model
        From `lit`; its "substrate" and "pml_substrate" become ``quartz(k_quartz)`` with the index 1.46.
    k_quartz : float, "crystalline" or None, default None
        The quartz (``duh2020.quartz``): None, Table 1's.
    backend : str, default "auto"
        The direct solver.

    Returns
    -------
    dict
        The keywords for ``thermal.respond`` and ``thermal.heat``: h = k/r on the outer face, the air's above the
        quartz's top and the quartz's below, nothing fixed.
    """
    from ngsolve import IfPos, z

    substrate = lit_quartz(k_quartz)
    model.materials["substrate"] = model.materials["pml_substrate"] = substrate
    pml = model.structure.pml
    radius = (pml.radius + pml.thickness) * 1e-6
    above = model.materials["medium"].thermal.conductivity / radius
    below = substrate.thermal.conductivity / radius
    return dict(
        fixed=[],
        convective={"outer": IfPos(z + HEIGHT / 2, above, below)},
        order=int(model.settings.order),
        quiet=True,
        backend=backend,
    )


def _quartz_label(k_quartz: float | str | None) -> str:
    """The quartz as the notes print it."""
    if k_quartz is None:
        return "Table 1's (fused, along T)"
    if k_quartz == "crystalline":
        return f"crystalline, {quartz('crystalline').thermal.conductivity:.2g}"
    return f"{k_quartz:g}"


def crossing(sampled: Sampled, intensity: float) -> dict:
    """The coldest steady state of a sampled block at exactly `intensity`: where it settles, switched on from the bath.

    Parameters
    ----------
    sampled : Sampled
        The block's σ(T) and heating (`sweep`).
    intensity : float
        The intensity, in W/m².

    Returns
    -------
    dict
        The state of ``particle.particle_states`` with the lowest temperature (``"temperature"``, ``"rise"``, ...).

    Raises
    ------
    RuntimeError
        If the sampled curves do not cross between the first and the last of TEMPERATURES at this intensity.
    """
    from ..physics.thermal import particle

    states = particle.particle_states(
        np.array(TEMPERATURES), sampled.sigma, sampled.powers, sampled.means, [intensity], BATH
    )
    if not states.states[0]:
        raise RuntimeError(
            f"No steady state at {intensity * 1e-9:g} mW/µm² between {TEMPERATURES[0]:g} and {TEMPERATURES[-1]:g} K: "
            "the sampled absorption and heating do not cross there."
        )
    return min(states.states[0], key=lambda s: s["temperature"])


def sweep(report: BenchmarkReport, level: str, backend: str = "auto") -> dict[tuple[float, float | None], Sampled]:
    """Each width of WIDTHS on each quartz of STEADY_QUARTZ: σ_abs(T), the heating, their crossings; Fig. 3 as notes.

    Parameters
    ----------
    report : BenchmarkReport
        The report; the notes are added to it.
    level : {"smoke", "full"}
        The mesh (`LIT_LEVELS`).
    backend : str, default "auto"
        The direct solver.

    Returns
    -------
    dict
        ``{(width, k_quartz): Sampled}``.
    """
    from ..physics.thermal import particle

    temperatures = np.array(TEMPERATURES)
    shown = [int(np.argmin(np.abs(temperatures - t))) for t in TEMPERATURES_SHOWN]
    found = {}
    for width in WIDTHS:
        model = lit(width, level)
        sigma = np.array([absorption(model, t, backend=backend) for t in temperatures]) * 1e-12
        at = ", ".join(f"{t:g}" for t in TEMPERATURES_SHOWN)
        report.notes[f"w = {width * 1e3:g} nm: σ_abs (µm²) at {at} K; the mesh"] = (
            ", ".join(f"{sigma[i] * 1e12:.4f}" for i in shown) + f"; {model.mesh.ne:,} elements"
        )
        for k in STEADY_QUARTZ:
            powers, means = heating(model, k, backend=backend)
            found[width, k] = Sampled(model, sigma, powers, means)
            states = particle.particle_states(temperatures, sigma, powers, means, INTENSITIES, BATH)
            up = states.follow(+1) - BATH
            label = _quartz_label(k)
            picks = sorted(FIG3[width])
            ours = [np.interp(i * 1e9, INTENSITIES, up) for i in picks]
            report.notes[
                f"w = {width * 1e3:g} nm, quartz {label}: ΔT (K) at I (mW/µm²), ours swept up (theirs, Fig. 3)"
            ] = ", ".join(f"{i:g}: {a:.0f} ({FIG3[width][i]:.0f})" for i, a in zip(picks, ours))
            bistable = states.intensities[states.bistable]
            if len(bistable):
                report.notes[f"w = {width * 1e3:g} nm, quartz {label}: bistable from, to (mW/µm²)"] = (
                    f"{bistable.min() * 1e-9:.2f}, {bistable.max() * 1e-9:.2f}"
                )
    return found


def compare_direct_root(report: BenchmarkReport, sampled: Sampled, tolerance: float, backend: str = "auto") -> None:
    """At CHECK: the rise of the sampled curves' crossing against the root by direct solves at each temperature.

    Parameters
    ----------
    report : BenchmarkReport
        The report; the comparison and the number of solves are added to it.
    sampled : Sampled
        The block of CHECK on its quartz (`sweep`).
    tolerance : float
        The relative tolerance on the rise.
    backend : str, default "auto"
        The direct solver.
    """
    from scipy.optimize import newton

    from ..physics import thermal

    width, k, intensity = CHECK
    model = sampled.model
    start = crossing(sampled, intensity)
    source = thermal.uniform(model, ["block"])
    kw = on_quartz(model, k, backend)  # the sweep leaves the model on its last quartz
    evaluations = []

    def excess(t):
        p = intensity * absorption(model, t, backend=backend) * 1e-12
        rise = thermal.heat(model, source, p, **kw).thermal_resistance() * p
        evaluations.append(t)
        return t - BATH - rise

    direct = newton(excess, start["temperature"], x1=start["temperature"] + 10.0, tol=1e-6)
    report.comparisons.append(
        Comparison(
            f"w = {width * 1e3:g} nm on quartz {_quartz_label(k)}, {intensity * 1e-9:g} mW/µm²: ΔT (K), the "
            "crossing of the sampled curves",
            start["rise"],
            direct - BATH,
            tolerance,
            "direct solves (secant)",
        )
    )
    report.notes["the direct root: solves (optics and heat each)"] = f"{len(evaluations)}"


def note_switched_on(report: BenchmarkReport, sampled: Sampled, backend: str = "auto") -> None:
    """The CHECK block switched on at the intensities of SWITCHED: the reduced model of its heat with its σ(T).

    The reduced model is linear: every k is held at the bath, where the crossing follows the curves. As the
    surroundings conduct more when warm, its rise at 10 µs lies above the crossing's, the more so the hotter.

    Parameters
    ----------
    report : BenchmarkReport
        The report; the notes are added to it.
    sampled : Sampled
        The block of CHECK on its quartz (`sweep`).
    backend : str, default "auto"
        The direct solver.
    """
    from ..physics import thermal
    from ..physics.thermal import particle

    width, k, _ = CHECK
    model, sigma = sampled.model, sampled.sigma
    temperatures = np.array(TEMPERATURES)
    source = thermal.uniform(model, ["block"])
    kw = on_quartz(model, k, backend)
    reduced = thermal.reduce(model, source, times=(1e-11, 1e-5), **kw)
    times = np.concatenate([[0.0], np.geomspace(1e-11, 1e-5, 601)])
    arguments = (reduced.taus, reduced.thermal_resistances())
    for intensity in SWITCHED:
        on = particle.particle_transient(temperatures, sigma, *arguments, intensity, times, BATH)
        held = particle.particle_transient(
            temperatures, np.full_like(sigma, sigma[0]), *arguments, intensity, times, BATH
        )
        steady = crossing(sampled, intensity)
        report.notes[
            f"switched on at {intensity * 1e-9:g} mW/µm² ({width * 1e3:g} nm, quartz {_quartz_label(k)}): ΔT at 10 "
            f"µs, k held at {BATH:g} K (the crossing's, along the curves); to 63% and 90% (ns), with σ(T) (σ held at "
            f"{TEMPERATURES[0]:g} K)"
        ] = (
            f"{on.rises[-1]:.0f} ({steady['rise']:.0f}); {on.time_to(1 - np.exp(-1)) * 1e9:.3g}, "
            f"{on.time_to(0.9) * 1e9:.3g} ({held.time_to(1 - np.exp(-1)) * 1e9:.3g}, {held.time_to(0.9) * 1e9:.3g})"
        )
    report.notes["the block's reduced model: vectors; error"] = f"{len(reduced)}; {reduced.error:.1e}"


def run(level: str = "smoke", backend: str = "auto") -> BenchmarkReport:
    """Duh 2020 under CW light: the block's steady states against direct solves; their Fig. 3e-g as context.

    For each width of WIDTHS: σ_abs at TEMPERATURES with the index of their Eqs. 1-2 (one temperature for the whole
    block, as they iterate C_abs(T)), the heating at a few powers on each quartz of STEADY_QUARTZ, and their
    crossings (`sweep`). Pass/fail: at CHECK, the rise of the crossing against the root of T - T₀ - ΔT(I σ(T)) with
    both solved directly at each T (`compare_direct_root`). Notes: the CHECK block switched on (`note_switched_on`).

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        Mesh, order and tolerances (LIT_LEVELS; references.toml, under "duh2020").
    backend : str, default "auto"
        The direct solver.

    Returns
    -------
    BenchmarkReport
        The comparison and notes, as the case "duh2020_steady".
    """
    tolerances = references("duh2020")[level]
    report = BenchmarkReport("duh2020_steady", level)
    found = sweep(report, level, backend)
    sampled = found[CHECK[0], CHECK[1]]
    compare_direct_root(report, sampled, tolerances["crossing_rel_tol"], backend)
    note_switched_on(report, sampled, backend)
    return report
