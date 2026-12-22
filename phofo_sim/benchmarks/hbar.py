r"""Benchmark: two high-overtone bulk acoustic resonators (HBARs) as 1D thickness models, against their papers'
analytic coupling g and their free spectral ranges.

An HBAR is a thin c-axis AlN film on a thick substrate: the substrate's longitudinal thickness modes (a phononic
Fabry-Pérot, FSR = v / 2t) are driven by e33 E_z in the AlN. Both cases are solved as a thin column of the stack (50 nm
across, meshed in prisms), its four sides mirror faces of the symmetric class (u_x = u_y = 0 there: plane waves, the
piston limit of a wide resonator), free at its top and bottom faces (``mechanics.solve``); the longitudinal modes (u_z
carrying more than `LONGITUDINAL` = 90% of ∫ ρ ``|u|²``) are kept, and the FSR is the median spacing of neighbouring
ones (a mode the filter drops doubles one spacing, which the median leaves out). The mirror images count four columns in
the mass and in the capacitance alike, so k² and g, ratios of the two, are those of one.

**Han, Zou & Tang 2016** (PRL 117, 123603): 550 nm AlN on 500 µm Si, near 10.17 GHz (n0 ≈ 1100), FSR 9.12 MHz
measured. Their supplement estimates g of a thickness mode to an LC resonator whose field passes through the stack:
g = e33 √2 / √(ε0 ε_AlN ρ) · 1 / √(t t_e) · η (S Eq. 12), 2π × 1.9 MHz in the "3D LC" limit (the stack between
parallel plates, η = 1, t_e = d + (ε_AlN / ε_Si) t) and 2π × 50 MHz with the field in the AlN alone (t_e = d).
The model puts the plates on the stack (``electrode_top`` on the AlN, ``electrode_bottom`` under the Si; or, for the
second limit, on the AlN-Si interface), solves the coupled modes with both grounded, and takes each mode's
motional branch (``piezo.transduction``): g = ½ Ω √(C_m / (C0 + C_m)), the LC's capacitance being C0 itself. Their
constants are not stated; the guessed set that reproduces their numbers is e33 = 1.55 C/m²
(phofo_sim's AlN), ε_AlN = 9 (isotropic; phofo_sim's clamped ε33 is 10.73), ε_Si = 11.7, and ρ = ρ_Si: here the real
stack (AlN 3260 kg/m³), whose mass is the silicon's (the AlN is 0.15% of it) and whose AlN is near half an
acoustic wavelength thick, which is what their uniform model assumes. The Si orientation is not stated: [110] along
the normal (9.14 km/s), the one consistent with their v_Si ≈ 9.2 km/s and the measured FSR; [100] (8.43 km/s) gives
an FSR 7.7% lower. The thermal oxide (thickness not stated) is left out.

**Chu et al. 2017** (Science 358, 199): an AlN disk (≈900 nm, 200 µm diameter) on 420 µm sapphire (c-axis, v_l =
1.11 × 10⁴ m/s), FSR 13.2 MHz, the l = 503 mode at 6.65235 GHz. Their supplement's model (Eqs. S1-S4): modes
s_l,m = β sin(lπz/h) J0(2 j_0,m r/d) of a fictitious cylinder of the disk's diameter, ω_l,m² = (lπ v_l/h)² +
(2 j_0,m v_t / d)², v_t = 8.78 × 10³ m/s (an effective value), and ħg = ∫ c33 d33 E S dV with c33 = 390 GPa,
d0 = 1 pm/V and E0 = 2.9 × 10⁻² V/m in the AlN: g/2π ≈ 300 kHz (310 recomputed), × 0.85 to fit the data (260 kHz).
`chu_formula` is that model. The FE column gives the longitudinal profile instead of sin(lπz/h): its mode is
normalized as theirs (the peak strain energy ħω/2 over the disk's cylinder, ∫ ρ ``|u|²`` dV = ħ/ω), g =
c33 d0 E0 ∫_disk (u_top - u_interface) dA / ħ with the J0 profile across. Their cylinder is one material with
c33 = 390 GPa and v_l = 11.1 km/s, a density of 3165 kg/m³; the FE stack is sapphire (3986 kg/m³, Wachtman's
constants as in sarabalis2020): g ∝ ρ^(-1/2) puts it 11% below their formula, a priori.

Compared (references.toml, [han2016], [chu2017]): Han: the FE g in the 3D-LC limit against 1.9 MHz and against
S Eq. 12 in the same constants, the FE g with the field in the AlN against 50 MHz, the FSR against 9.12 MHz. Chu:
`chu_formula` against Fig. S4a's 260 kHz (× 0.85); the FE column's FSR against 13.2 MHz and its g against the
formula's. The formula's g against its recomputed 310 kHz and the offsets of the m = 1, 2 transverse modes against
their recomputed +0.363, +1.015 MHz are the same equations evaluated twice: kept as regression pins
(``by_construction``); the measured offsets (+0.34, +1.0 MHz) and the text's "~300 kHz" are notes.

References
----------
Han, Zou & Tang, "Multimode strong coupling in superconducting cavity piezoelectromechanics", PRL 117, 123603
(2016), doi 10.1103/PhysRevLett.117.123603, and its supplement.
Chu, Kharel, Renninger, Burkhart, Frunzio, Rakich & Schoelkopf, "Quantum acoustics with superconducting qubits",
Science 358, 199 (2017), doi 10.1126/science.aao1511, and its supplementary materials.

Examples
--------
>>> from phofo_sim.benchmarks import hbar
>>> print(hbar.run_han("smoke").table())
>>> print(hbar.run_chu("smoke").table())
"""

from __future__ import annotations

import time
from typing import TYPE_CHECKING

import numpy as np
from scipy.constants import hbar

from ..materials import EPSILON_0
from . import BenchmarkReport, Comparison, references
from .shared import set_constant

if TYPE_CHECKING:
    from collections.abc import Sequence

    from ngsolve import CoefficientFunction

    from ..materials import Material
    from ..model import Model
    from ..physics.piezo import Electrodes
    from ..results import ModeSet

COLUMN = 0.05  # µm, the column's side: its lateral modes (2 triangles across) far above the window
LONGITUDINAL = 0.9  # a longitudinal mode: u_z carries more than this share of ∫ ρ |u|² (shear modes carry ~0)
# Han 2016
HAN_ALN = 0.55  # µm, d
HAN_SILICON = 500.0  # µm, t
HAN_FREQUENCY = 10.1733e9  # Hz, the thickness mode n0 of the fits
HAN_GUESSED = dict(e33=1.55, eps_aln=9.0, eps_si=11.7, rho=2329.0)  # guessed: reproduces their numbers
# Chu 2017
CHU_ALN = 0.9  # µm
CHU_SAPPHIRE = 420.0  # µm, h
CHU_DIAMETER = 200.0  # µm, d
CHU_FREQUENCY = 6.65235e9  # Hz, ν0 of the l = 503 mode (Fig. 2A)
CHU_MODEL = dict(v_l=1.11e4, v_t=8.78e3, c33=390e9, d0=1e-12, E0=2.9e-2, l=503, fit=0.85)  # S p. 7

LEVELS = {
    #          element order, element size along the stack (µm), longitudinal modes asked for
    "smoke": dict(order=3, size=0.3, n_modes=24),
    "full": dict(order=4, size=0.15, n_modes=24),
}


def silicon(direction: str = "110") -> Material:
    """Silicon with [110] or [100] along z (Hall's constants at 295 K, ``Silicon()``'s), ε = 11.7.

    Parameters
    ----------
    direction : {"110", "100"}, default "110"
        The crystal direction along z.

    Returns
    -------
    Material
        ``Silicon`` turned so.

    Raises
    ------
    ValueError
        For another direction.
    """
    from ..materials import Silicon

    if direction == "110":
        s = 1 / np.sqrt(2)
        R = np.array([[0.0, 0.0, 1.0], [s, -s, 0.0], [s, s, 0.0]])  # columns: crystal x, y, z; z_sim = [110]
    elif direction == "100":
        R = np.eye(3)
    else:
        raise ValueError(f'direction must be "110" or "100", not {direction!r}.')
    return Silicon(rotation=R, permittivity=HAN_GUESSED["eps_si"])


def aluminium_nitride(dielectric: float | None = HAN_GUESSED["eps_aln"]) -> Material:
    """c-axis AlN (phofo_sim's constants), its clamped ε replaced by an isotropic `dielectric`.

    Parameters
    ----------
    dielectric : float or None, default HAN_GUESSED["eps_aln"]
        The relative permittivity; None keeps phofo_sim's clamped (ε11, ε33).

    Returns
    -------
    Material
        AlN, with the replaced value in its constants too.
    """
    from ..materials import AluminiumNitride

    material = AluminiumNitride()
    if dielectric is not None:
        guessed = "guessed: the set that reproduces Han 2016's numbers (hbar)"
        set_constant(material, "dielectric", dielectric, "dielectric constant (ε11, ε33), clamped",
                     (dielectric, dielectric), guessed)  # fmt: skip
    return material


def column(
    film: float,
    substrate: float,
    materials: dict[str, Material],
    frequency: float,
    size: float = 0.3,
    electrodes: str | None = "plates",
    order: int = 3,
) -> Model:
    """A column of the stack, `COLUMN` µm across, the AlN on z ∈ [substrate, substrate + film] over the substrate,
    meshed in prisms (``mesh.film.extrude_stack``): a 500 µm column of tetrahedra takes netgen minutes.

    The four sides are mirror faces (``sym_x`` on both x sides, ``sym_y`` on both y sides): with the symmetric
    class, u_x = 0 and u_y = 0 there, so the modes below the column's own lateral ones are plane waves along z, as
    periodic sides at k = 0 would give.

    Parameters
    ----------
    film, substrate : float
        The AlN's and the substrate's thickness, in µm.
    materials : dict of str to Material
        For the regions ``aln`` and ``substrate``.
    frequency : float
        The nominal mechanical frequency, in Hz.
    size : float, default 0.3
        The prisms' height, in µm (at least three across the AlN).
    electrodes : {"plates", "film"} or None, default "plates"
        ``"plates"``: ``electrode_top`` on the AlN, ``electrode_bottom`` under the substrate; ``"film"``:
        ``electrode_bottom`` between the AlN and the substrate, the substrate's bottom ``free``; None: both faces
        ``free``.
    order : int, default 3
        The element order.

    Returns
    -------
    Model
        The column, with its mirror planes x and y.
    """
    from netgen.occ import MoveTo

    from ..mesh.film import extrude_stack
    from ..mesh.meshing import preset
    from ..model import Model

    a = COLUMN
    outline = MoveTo(0, 0).Rectangle(a, a).Face()
    for edge in outline.edges:
        centre = edge.center
        edge.name = "sym_x" if min(abs(centre.x), abs(centre.x - a)) < 1e-9 else "sym_y"
    layers = [("substrate", substrate, max(int(np.ceil(substrate / size)), 1)),
              ("aln", film, max(int(np.ceil(film / size)), 3))]  # fmt: skip
    between = ["electrode_bottom" if electrodes == "film" else "interface"]
    bottom = "electrode_bottom" if electrodes == "plates" else "free"
    top = "electrode_top" if electrodes else "free"
    mesh = extrude_stack(outline, layers, 2 * a, between=between, bottom=bottom, top=top)
    return Model.from_mesh(
        mesh,
        materials,
        mirrors=("x", "y"),
        nominal={"mechanics": frequency},
        settings=preset("smoke", order=order),
        name="HBAR column",
    )


PLANE_WAVES = {"x": "symmetric", "y": "symmetric"}


def density(model: Model) -> CoefficientFunction:
    """ρ of the column's regions as a coefficient function (kg/m³): the weight of ∫ ρ ``|u|²``."""
    return model.mesh.MaterialCF({r: model.materials[r].density for r in model.materials}, default=0.0)


def longitudinal_modes(
    model: Model, near: float, n_modes: int, order: int, electrodes: Electrodes | None = None, backend: str = "auto"
) -> ModeSet:
    """The column's plane-wave modes near `near` whose u_z carries more than `LONGITUDINAL` of ∫ ρ ``|u|²``.

    Parameters
    ----------
    model : Model
        The column (`column`).
    near : float
        Where to look, in Hz.
    n_modes : int
        How many modes to solve for, before the longitudinal ones are kept.
    order : int
        The element order.
    electrodes : Electrodes, optional
        With the potential, these electrodes; default the mechanics alone.
    backend : str, default "auto"
        The direct solver.

    Returns
    -------
    ModeSet
        The longitudinal modes of ``mechanics.solve``.

    Raises
    ------
    RuntimeError
        If none of the modes is longitudinal.
    """
    from ngsolve import Conj

    from ..physics import mechanics
    from ..results import ModeSet
    from ..solve.eigen.modes import integrate

    modes = mechanics.solve(model, near=near, n_modes=n_modes, symmetry=PLANE_WAVES, order=order, quiet=True,
                            piezoelectric=electrodes if electrodes is not None else False, backend=backend)  # fmt: skip
    rho = density(model)

    def longitudinal(mode) -> bool:
        u = mode.vector()
        uz = mode.field.components[2]
        along = integrate(rho * uz * Conj(uz), model.mesh).real
        return along > LONGITUDINAL * integrate(rho * (u * Conj(u)), model.mesh).real

    kept = [mode for mode in modes if longitudinal(mode)]
    if not kept:
        raise RuntimeError(f"None of the {len(modes)} modes near {near / 1e9:g} GHz is longitudinal.")
    return ModeSet("mechanics", kept, mesh_report=model.report, order=order, model=model, parameters=modes.parameters)


def free_spectral_range(frequencies: Sequence[complex]) -> float:
    """The median spacing of neighbouring longitudinal modes (Hz).

    The median, not the mean: a mode missing from the list (one the longitudinal filter dropped) doubles one
    spacing, which would move the mean by its share of the list.

    Parameters
    ----------
    frequencies : sequence of complex or float
        The modes' frequencies, in Hz (the real parts count).

    Returns
    -------
    float
        The FSR, in Hz.

    Raises
    ------
    ValueError
        For fewer than two modes.
    """
    f = np.sort(np.real(frequencies))
    if len(f) < 2:
        raise ValueError(f"The FSR needs two modes or more, not {len(f)}.")
    return float(np.median(np.diff(f)))


def han_analytic(t_e: float, constants: dict | None = None) -> float:
    """S Eq. 12 at the optimum, η = 1: g/2π (Hz) = e33 √2 / √(ε0 ε_AlN ρ) / √(t t_e) / 2π.

    Parameters
    ----------
    t_e : float
        The electrical thickness t_e, in µm (t is `HAN_SILICON`).
    constants : dict, optional
        e33, eps_aln and rho; default `HAN_GUESSED`.

    Returns
    -------
    float
        g/2π, in Hz.
    """
    c = constants or HAN_GUESSED
    pre = c["e33"] * np.sqrt(2) / np.sqrt(EPSILON_0 * c["eps_aln"] * c["rho"])
    return float(pre / np.sqrt(HAN_SILICON * 1e-6 * t_e * 1e-6) / (2 * np.pi))


def han_g(level: str, electrodes: str, direction: str = "110", backend: str = "auto") -> dict:
    """The FE g of the Han stack with the plates on it (``"plates"``) or on the AlN alone (``"film"``).

    Parameters
    ----------
    level : {"smoke", "full"}
        `LEVELS`.
    electrodes : {"plates", "film"}
        Where the plates are (`column`).
    direction : {"110", "100"}, default "110"
        The Si axis along the normal.
    backend : str, default "auto"
        The direct solver.

    Returns
    -------
    dict
        frequencies (Hz) and g (g/2π, Hz) of the longitudinal modes, best (the index of the mode nearest
        `HAN_FREQUENCY`), fsr (Hz), elements, and the capacitance (F) and k² of the best mode.
    """
    from ..physics import piezo

    settings = LEVELS[level]
    materials = {"aln": aluminium_nitride(), "substrate": silicon(direction)}
    model = column(HAN_ALN, HAN_SILICON, materials, HAN_FREQUENCY, settings["size"], electrodes, settings["order"])
    terminals = piezo.Electrodes({"top": ["electrode_top"], "bottom": ["electrode_bottom"]})
    modes = longitudinal_modes(model, HAN_FREQUENCY, settings["n_modes"], settings["order"], terminals, backend)
    table = piezo.transduction(modes, piezo.capacitance(model, terminals, order=settings["order"], backend=backend))
    rows = [r for r in table if r["terminal"] == "top"]
    g = [table.coupling(r, r["capacitance"]) / (2 * np.pi) for r in rows]
    best = int(np.argmin([abs(r["frequency"].real - HAN_FREQUENCY) for r in rows]))  # the mode n0 of the fits
    return dict(
        frequencies=[r["frequency"].real for r in rows],
        g=g,
        best=best,
        fsr=free_spectral_range([r["frequency"] for r in rows]),
        elements=model.mesh.ne,
        capacitance=rows[best]["capacitance"],
        k2=rows[best]["k2"],
    )


def run_han(level: str = "smoke", direction: str = "110", backend: str = "auto") -> BenchmarkReport:
    """Han 2016: the 3D-LC and field-in-the-AlN limits of g, and the FSR (the module).

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        `LEVELS`, and the tolerances.
    direction : {"110", "100"}, default "110"
        The Si axis along the normal.
    backend : str, default "auto"
        The direct solver.

    Returns
    -------
    BenchmarkReport
        g in both limits against the paper and against S Eq. 12, the FSR against the measured; ``results``: the
        two `han_g` dicts.
    """
    reference = references("han2016")
    tolerance = reference[level]
    started = time.perf_counter()
    plates = han_g(level, "plates", direction, backend)
    film = han_g(level, "film", direction, backend)
    seconds = time.perf_counter() - started
    c = HAN_GUESSED
    analytic_3d = han_analytic(HAN_ALN + c["eps_aln"] / c["eps_si"] * HAN_SILICON)
    analytic_film = han_analytic(HAN_ALN)
    g3d, gfilm = plates["g"][plates["best"]], film["g"][film["best"]]
    source = "Han 2016, supplement p. 2"
    report = BenchmarkReport("han2016", level)
    report.comparisons = [
        Comparison("g/2π, 3D-LC limit (Hz)", g3d, reference["g_3d_MHz"] * 1e6, tolerance["g_rel_tol"], source),
        Comparison("g/2π, 3D-LC limit, against S Eq. 12 (Hz)", g3d, analytic_3d, tolerance["formula_rel_tol"],
                   "S Eq. 12, guessed constants"),
        Comparison("g/2π, field in the AlN (Hz)", gfilm, reference["g_max_MHz"] * 1e6, tolerance["g_rel_tol"],
                   source),
        Comparison("g/2π, field in the AlN, against S Eq. 12 (Hz)", gfilm, analytic_film,
                   tolerance["formula_rel_tol"], "S Eq. 12, guessed constants"),
        Comparison("FSR (Hz)", plates["fsr"], reference["fsr_MHz"] * 1e6, tolerance["fsr_rel_tol"],
                   "Han 2016, p. 4 (measured)"),
    ]  # fmt: skip
    report.notes = {
        "modes, plates (GHz: g/2π MHz)": "; ".join(
            f"{f / 1e9:.5f}: {g / 1e6:.3f}" for f, g in zip(plates["frequencies"], plates["g"])
        ),
        "modes, field in the AlN (GHz: g/2π MHz)": "; ".join(
            f"{f / 1e9:.5f}: {g / 1e6:.2f}" for f, g in zip(film["frequencies"], film["g"])
        ),
        "C0 per column, k² (plates)": f"{plates['capacitance'] * 1e18:.4f} aF, {plates['k2']:.3e}",
        "constants (guessed)": f"e33 {c['e33']} C/m², ε_AlN {c['eps_aln']}, ε_Si {c['eps_si']}, Si [{direction}]",
        "elements": f"{plates['elements']} (plates), {film['elements']} (film)",
        "seconds": round(seconds, 1),
    }
    report.results = {"plates": plates, "film": film}
    return report


def chu_formula(m: int = 0, l: int = CHU_MODEL["l"], fit: float = 1.0) -> tuple[float, float]:
    """Chu's Eqs. S2-S4: the frequency and g of the mode (l, m) of their fictitious cylinder.

    Parameters
    ----------
    m : int, default 0
        The transverse order.
    l : int, default 503
        The longitudinal order.
    fit : float, default 1.0
        The factor on g (their 0.85 to fit the data).

    Returns
    -------
    tuple of float
        f_l,m and g_l,m/2π times `fit`, both in Hz.
    """
    from scipy.integrate import quad
    from scipy.special import j0, jn_zeros

    p = CHU_MODEL
    h, d = CHU_SAPPHIRE * 1e-6, CHU_DIAMETER * 1e-6
    zero = jn_zeros(0, m + 1)[m]
    omega = np.sqrt((l * np.pi / h * p["v_l"]) ** 2 + (2 * zero / d * p["v_t"]) ** 2)
    square = quad(lambda r: j0(2 * zero * r / d) ** 2 * r, 0, d / 2)[0]
    overlap = quad(lambda r: j0(2 * zero * r / d) * r, 0, d / 2)[0]
    beta = np.sqrt(hbar * omega / (np.pi * h * p["c33"] * square))
    wavelength = 2 * np.pi * p["v_l"] / omega
    g = 2 * p["c33"] * p["d0"] * p["E0"] * wavelength * beta * overlap / hbar
    return float(omega / (2 * np.pi)), float(fit * g / (2 * np.pi))


def j0_factor() -> float:
    """The J0 profile of the m = 0 mode against a piston of the same energy: (∫ J0 dA / A) / √(∫ J0² dA / A)."""
    from scipy.integrate import quad
    from scipy.special import j0, jn_zeros

    d, zero = CHU_DIAMETER, jn_zeros(0, 1)[0]
    area = (d / 2) ** 2 / 2
    mean = quad(lambda r: j0(2 * zero * r / d) * r, 0, d / 2)[0] / area
    square = quad(lambda r: j0(2 * zero * r / d) ** 2 * r, 0, d / 2)[0] / area
    return float(mean / np.sqrt(square))


def chu_fe(level: str = "smoke", backend: str = "auto") -> dict:
    """The FE column of the Chu stack: the longitudinal modes near 6.65 GHz, the FSR, and g of the one nearest
    ν0 with their coupling (module).

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        `LEVELS`.
    backend : str, default "auto"
        The direct solver.

    Returns
    -------
    dict
        frequencies (Hz) of the longitudinal modes, fsr (Hz), frequency (Hz) of the mode nearest ν0, its g/2π
        (Hz) as a piston (g_piston) and with the J0 profile (g), elements.
    """
    from ngsolve import Conj, Integrate

    from ..materials import rotation_about, sapphire_crystal

    settings = LEVELS[level]
    # c-axis sapphire, its a axis along y: the frame of sarabalis2020.sapphire() (Wachtman's constants)
    materials = {"aln": aluminium_nitride(None), "substrate": sapphire_crystal(rotation_about("z", 90.0))}
    model = column(CHU_ALN, CHU_SAPPHIRE, materials, CHU_FREQUENCY, settings["size"], None, settings["order"])
    modes = longitudinal_modes(model, CHU_FREQUENCY, settings["n_modes"], settings["order"], None, backend)
    mode = min(modes, key=lambda m: abs(m.frequency.real - CHU_FREQUENCY))
    frequency, u = mode.frequency, mode.field
    mesh = model.mesh
    U = mode.vector()
    per_area = Integrate(density(model) * (U * Conj(U)), mesh).real * 1e-18 / (COLUMN * 1e-6) ** 2  # kg/m² · (u units)²
    surface = CHU_SAPPHIRE + CHU_ALN
    top = u.components[2](mesh(COLUMN / 2, COLUMN / 2, surface))
    interface = u.components[2](mesh(COLUMN / 2, COLUMN / 2, CHU_SAPPHIRE))
    omega = 2 * np.pi * frequency.real
    area = np.pi * (CHU_DIAMETER * 1e-6 / 2) ** 2
    scale = np.sqrt(hbar / omega / (per_area * area))  # ∫ ρ |u|² dV = ħ/ω over the disk's cylinder
    p = CHU_MODEL
    g_piston = p["c33"] * p["d0"] * p["E0"] * area * abs(top - interface) * scale / hbar / (2 * np.pi)
    return dict(
        frequencies=[m.frequency.real for m in modes], fsr=free_spectral_range([m.frequency for m in modes]),
        frequency=frequency.real, g_piston=g_piston, g=g_piston * j0_factor(), elements=mesh.ne,
    )  # fmt: skip


def run_chu(level: str = "smoke", backend: str = "auto") -> BenchmarkReport:
    """Chu 2017: their semi-analytic g and transverse offsets, and the FE column's FSR and g (the module).

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        `LEVELS`, and the tolerances.
    backend : str, default "auto"
        The direct solver.

    Returns
    -------
    BenchmarkReport
        The formula's g against Fig. S4a, the FE FSR against the measured and the FE g against the formula; the
        formula's g and offsets against their recomputation, by construction; ``results``: the `chu_fe` dict.
    """
    reference = references("chu2017")
    tolerance = reference[level]
    f0, g0 = chu_formula(0)
    offsets = [chu_formula(m)[0] - f0 for m in (1, 2)]
    started = time.perf_counter()
    fe = chu_fe(level, backend)
    seconds = time.perf_counter() - started
    source = "Chu 2017, S p. 7 (Eqs. S2-S4)"
    report = BenchmarkReport("chu2017", level)
    report.comparisons = [
        Comparison("formula g/2π, l = 503, m = 0 (Hz)", g0, reference["g_formula_kHz"] * 1e3,
                   tolerance["formula_rel_tol"], f"{source}, recomputed", by_construction=True),
        Comparison("formula g/2π × 0.85 (Hz)", g0 * CHU_MODEL["fit"], reference["g_fit_kHz"] * 1e3,
                   tolerance["figure_rel_tol"], "Chu 2017, Fig. S4a, read off"),
        Comparison("formula offset m = 1 (Hz)", offsets[0], reference["offsets_MHz"][0] * 1e6,
                   tolerance["formula_rel_tol"], f"{source}, recomputed", by_construction=True),
        Comparison("formula offset m = 2 (Hz)", offsets[1], reference["offsets_MHz"][1] * 1e6,
                   tolerance["formula_rel_tol"], f"{source}, recomputed", by_construction=True),
        Comparison("FE FSR (Hz)", fe["fsr"], reference["fsr_MHz"] * 1e6, tolerance["fsr_rel_tol"],
                   "Chu 2017, p. 2 (measured)"),
        Comparison("FE g/2π, J0 profile (Hz)", fe["g"], reference["g_formula_kHz"] * 1e3, tolerance["fe_g_rel_tol"],
                   f"{source}, recomputed"),
    ]  # fmt: skip
    report.notes = {
        "measured": f"m = 1 at +{reference['measured_offsets_MHz'][0]} MHz, m = 2 at "
        f"+{reference['measured_offsets_MHz'][1]} MHz; g/2π 260 ± 10 kHz; the text's g/2π ~300 kHz",
        "FE mode nearest ν0": f"{fe['frequency'] / 1e9:.6f} GHz (l ≈ {fe['frequency'] / fe['fsr']:.1f}); "
        f"ν0 {CHU_FREQUENCY / 1e9} GHz",
        "FE g/2π piston, J0, × 0.85 (kHz)": f"{fe['g_piston'] / 1e3:.1f}, {fe['g'] / 1e3:.1f}, "
        f"{0.85 * fe['g'] / 1e3:.1f}",
        "FE longitudinal modes (GHz)": ", ".join(f"{f / 1e9:.5f}" for f in fe["frequencies"]),
        "elements": fe["elements"],
        "seconds": round(seconds, 1),
    }
    report.results = {"fe": fe}
    return report
