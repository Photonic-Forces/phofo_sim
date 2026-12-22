r"""Benchmark: a gold nanodisk on a 40 nm silica membrane under an 80 MHz pulse train, after Panais, Rouxel,
Lascoux, Marguet, Maioli, Banfi, Vallée, Del Fatti & Crut, J. Phys. Chem. Lett. 14, 5343 (2023).

Their model (pp. 5347-5348, Fig. 3a): a gold disk D = 100 nm, h = 10 nm at the centre of a silica membrane h_m = 40
nm thick and D_m = 2 µm across, G = 100 MW/(m² K) between them; c = 2.49 and 1.59 MJ/(m³ K), k = 317 and 1.4 W/(m K)
for gold and silica (``Gold(thermal="panais2023")``, ``FusedSilica(thermal="panais2023")``); the membrane's faces
insulated, its rim at the bath; 2D axisymmetric, in frequency: the response h̃(f) of the disk to a sinusoidal heating,
then T(t) under a train of Dirac pulses at f_rep = 80 MHz by the inverse Fourier transform. Fig. 3c: ``|h̃|`` and its
phase from 1 kHz to 100 GHz for the reference and with G, D_m, h_m and k_m halved in turn; Fig. 3d, the changes;
Fig. 3e, the disk's T(t) under the train over one period, and after one pulse; Fig. 3f, the same less its value before
the pulse. Their reduced limit, an isothermal disk on an isothermal membrane: h̃ = (1/GS)/(1 + 2πifτ), τ = h c_Au/G
= 0.25 ns.

Here a quarter of the disk on a quarter of the membrane (mirrors x and y). Their convention e^{+iωt}: h̃(f) is the
reduced model's transfer at s = 2πif (``ReducedThermal.transfer``), the conjugate of ``thermal.respond`` at ω = 2πf.

What is compared (``run``):

* **The disk on a sink, exact** (pass/fail): the disk alone, h = G on its bottom face: its mean per watt at s = 2πif
  is q/(cs) [1 - G sinh(mh)/(mh (km sinh(mh) + G cosh(mh)))], m = √(cs/k), q = 1/V.
* **Two routes** (pass/fail): the reference's h̃(f) by the reduced model against the conjugate of
  ``thermal.respond``, modulus and phase; at the disk's centre, the reduced model under two flashes of the train
  against the inverse Laplace transform (``thermal.invert``), 1 ns after the second.
* **The periodic sum** (pass/fail): the reduced model's periodic steady state at the disk's centre
  (``ReducedThermal.periodic_at``) against a train of TRAIN_COUNT pulses through the same reduced model: the sum
  over the earlier pulses, not the model.
* **Fig. 3** (their FEM, read off; pass/fail): ``|h̃|`` (normalized at 1 kHz) and its phase for the reference; the
  change of ``|h̃|`` at 1 kHz and 80 MHz for each halving; ΔT'(t) of the reference under the train and after one pulse.
"""

from __future__ import annotations

import dataclasses
from typing import TYPE_CHECKING

import numpy as np

from . import BenchmarkReport, Comparison, nanoparticle, references, shared

if TYPE_CHECKING:
    from ..materials import FusedSilica, Gold, Material
    from ..model import Model
    from ..physics.thermal import ReducedThermal

DISK_D, DISK_H = 0.1, 0.01  # µm
MEMBRANE_H, MEMBRANE_D = 0.04, 2.0  # µm
CONDUCTANCE = 100e6  # W/(m² K)
REPETITION = 80e6  # Hz
VARIANTS = {  # Fig. 3c's legend: each halved in turn
    "reference": {},
    "G/2": dict(conductance=CONDUCTANCE / 2),
    "D_m/2": dict(diameter=MEMBRANE_D / 2),
    "h_m/2": dict(thickness=MEMBRANE_H / 2),
    "k_m/2": dict(k_scale=0.5),
}
# Fig. 3, read off at 400 dpi from the article's PDF (axes from their tick marks: 87 px a decade of f; |h̃| 111.4 px a
# decade, phase 314 px a rad; Fig. 3d 505 px a unit; Fig. 3f 466 px a decade, 278 px a ns): one pixel is 2% of |h̃|,
# 0.003 rad, 0.002 in Fig. 3d, 0.5% in Fig. 3f.
# The reference's black line lies under the four dashed ones from 1 MHz on, so its visible edge is read (about 2 px
# low, 4%); at 300 MHz it is hidden.
FIG3C_MODULUS = {1e6: 0.788, 1e7: 0.500, 3e7: 0.369, 1e8: 0.2353, 1e9: 0.0647}  # the reference, over 1 kHz
FIG3C_PHASE = {1e5: -0.0446, 1e6: -0.2691, 3e7: -0.5414, 1e8: -0.7006, 3e8: -0.9347, 1e9: -1.2651}  # rad
FIG3D_LOW = {"G/2": 0.116, "D_m/2": 0.173, "h_m/2": 0.759, "k_m/2": 0.878}  # |change of |h̃||, at low f
FIG3D_80MHZ = {"G/2": 0.295, "k_m/2": 0.228}  # the same at 80 MHz: the mean of 6 px either side of its dashed line
FIG3F = {  # ΔT' = (T - T(0⁻)) / (T(0⁺) - T(0⁻)) under the train, at t in ns
    "reference": {0.5: 0.4029, 1.0: 0.2288, 1.5: 0.1639, 2.0: 0.1252, 2.4: 0.1056},
    "G/2": {0.5: 0.5057, 1.0: 0.3233, 1.5: 0.2260, 2.0: 0.1655},
    "k_m/2": {0.5: 0.4825, 1.0: 0.3233, 1.5: 0.2374, 2.0: 0.1850, 2.4: 0.1587},
    "h_m/2": {1.0: 0.2966, 2.4: 0.1735},
}
FIG3E_BEFORE = {"reference": 0.219, "D_m/2": 0.255, "h_m/2": 0.343, "k_m/2": 0.362}  # T(0⁻)/T(0⁺), Fig. 3e: notes
TRAIN_COUNT = 400  # pulses: 5 µs, 25 times the membrane's slowest time
WINDOW = (1 / (2 * np.pi * 1e11), 1 / (2 * np.pi * 1e3))  # s: the reduced models' times, for 1 kHz to 100 GHz
LEVELS = {
    #        order; the disk's elements over h, the interface's over D (the membrane: D_m/8, graded from the disk)
    "smoke": dict(order=3, in_disk=0.5, at_interface=0.125),
    "full": dict(order=4, in_disk=0.25, at_interface=0.0625),
}


def materials(k_scale: float = 1.0) -> tuple[Gold, FusedSilica]:
    """Gold and silica with Panais et al.'s constants.

    Parameters
    ----------
    k_scale : float, default 1.0
        A factor on the silica's conductivity (Fig. 3's "2x smaller Λ_m": 0.5).

    Returns
    -------
    tuple of Gold and FusedSilica
        The two materials.
    """
    from ..materials import FusedSilica, Gold

    silica = FusedSilica(thermal="panais2023")
    if k_scale != 1.0:
        k = silica.thermal.conductivity * k_scale
        source = f"{silica.thermal.source}; k scaled by {k_scale:g} (a sweep of this benchmark)"
        silica = FusedSilica(thermal=dataclasses.replace(silica.thermal, conductivity=k, source=source))
    return Gold(thermal="panais2023"), silica


def build(
    level: str,
    thickness: float = MEMBRANE_H,
    diameter: float | None = MEMBRANE_D,
    k_scale: float = 1.0,
    membrane: Material | None = None,
) -> Model:
    """A quarter of the disk on a quarter of the membrane, mirrors x and y.

    Parameters
    ----------
    level : {"smoke", "full"}
        The element sizes and order (`LEVELS`).
    thickness : float, default MEMBRANE_H
        The membrane's thickness h_m, in µm.
    diameter : float or None, default MEMBRANE_D
        D_m, in µm; None for the disk alone (its bottom face then "outer").
    k_scale : float, default 1.0
        A factor on the membrane's conductivity.
    membrane : Material, optional
        The membrane's material; by default their silica (`materials`, with `k_scale`).

    Returns
    -------
    Model
        Regions "particle" (and "membrane"); faces "interface" between them, "outer" the membrane's rim, "free" the
        other outside faces, ``sym_x``, ``sym_y``.
    """
    from netgen.occ import Box, Cylinder, Glue, Pnt, Z

    from ..geom import primitives as P

    settings = LEVELS[level]
    radius = DISK_D / 2
    big = 4 * (diameter or DISK_D)
    quarter = Box(Pnt(0, 0, -big), Pnt(big, big, big))
    disk = Cylinder(Pnt(0, 0, 0), Z, radius, DISK_H) * quarter
    disk.mat("particle")
    disk.maxh = settings["in_disk"] * DISK_H
    gold, silica = materials(k_scale)
    film = silica if membrane is None else membrane
    name = "Panais 2023: a gold disk"

    def at_the_bottom(face) -> bool:
        return abs(face.center.z) < 1e-12

    if diameter is None:
        shape = P.name_outside_faces(disk, mirrors=("x", "y"), free="free")
        nanoparticle.mark_faces(shape, [(at_the_bottom, "outer", None)])
        regions, maxh = {"particle": gold}, DISK_D / 4
    else:
        slab = Cylinder(Pnt(0, 0, -thickness), Z, diameter / 2, thickness) * quarter
        slab.mat("membrane")

        def distances(face) -> list[float]:
            return [np.hypot(v.p.x, v.p.y) for v in face.vertices]

        def under_the_disk(face) -> bool:
            return at_the_bottom(face) and max(distances(face)) < radius * (1 + 1e-9)

        def on_the_rim(face) -> bool:
            return face.name == "free" and all(abs(r - diameter / 2) < 1e-9 for r in distances(face))

        shape = P.name_outside_faces(Glue([disk, slab]), mirrors=("x", "y"), free="free")
        nanoparticle.mark_faces(
            shape, [(under_the_disk, "interface", settings["at_interface"] * DISK_D), (on_the_rim, "outer", None)]
        )
        regions, maxh = {"particle": gold, "membrane": film}, diameter / 8
        name += f" on a {thickness * 1e3:g} nm membrane, {diameter:g} µm across"
    return nanoparticle.quarter_model(shape, regions, settings["order"], maxh, name)


def sink_transfer(conductance: float, s) -> np.ndarray:
    """The exact mean per watt of the disk alone at the Laplace variable s, h = G on its bottom face.

    Parameters
    ----------
    conductance : float
        G, in W/(m² K).
    s : array_like of complex
        The Laplace variable, in 1/s.

    Returns
    -------
    ndarray of complex
        The mean rise per watt, in K/W.
    """
    gold, _ = materials()
    k, c = gold.thermal.conductivity, gold.volumetric_heat_capacity
    h = DISK_H * 1e-6
    volume = np.pi * (DISK_D * 1e-6 / 2) ** 2 * h
    s = np.asarray(s, dtype=complex)
    m = np.sqrt(c * s / k)
    q = 1 / volume
    x = m * h
    # 1 - G sinh x / (x (k m sinh x + G cosh x)) over one denominator, x cosh x - sinh x by its series where x is
    # small: as a difference it lost six digits at 1 kHz (1 - 1.6e-6), and the phase there to 1.5e-5
    terms = np.arange(1, 30)
    weights = 2 * terms / np.array([float(np.prod(np.arange(1.0, 2 * n + 2))) for n in terms])
    small = np.abs(x) < 1
    bent = np.where(
        small,
        (x[..., None] ** (2 * terms + 1) * weights).sum(axis=-1),
        x * np.cosh(x) - np.sinh(x),
    )
    rest = (x * k * m * np.sinh(x) + conductance * bent) / (x * (k * m * np.sinh(x) + conductance * np.cosh(x)))
    return q / (c * s) * rest


def reduced(model: Model, conductance: float | None, order: int, backend: str = "auto", **kw) -> ReducedThermal:
    """The reduced model of the disk heated evenly, over 1 kHz to 100 GHz (WINDOW).

    Parameters
    ----------
    model : Model
        From `build`.
    conductance : float or None
        G on "interface", in W/(m² K) (ignored for the disk alone).
    order : int
        The element order.
    backend : str, default "auto"
        The direct solver.
    **kw
        Passed to ``thermal.reduce`` (``fixed``, ``convective``).

    Returns
    -------
    ReducedThermal
        The model.
    """
    kw.setdefault("fixed", ["outer"])
    interfaces = {"interface": conductance} if "membrane" in model.materials else {}
    return nanoparticle.reduced_particle(model, WINDOW, order, backend, interfaces=interfaces, **kw)


def response(model_r: ReducedThermal, frequencies) -> np.ndarray:
    """The disk's mean per watt h̃(f) under a heating e^{+2πift}, from a reduced model.

    Parameters
    ----------
    model_r : ReducedThermal
        From `reduced`.
    frequencies : array_like of float
        The frequencies f, in Hz.

    Returns
    -------
    ndarray of complex
        The mean rise per watt, in K/W.
    """
    row = model_r.model.mass_factor * model_r.load
    return np.array([row @ model_r.transfer(2j * np.pi * f) for f in np.atleast_1d(frequencies)])


def train_curves(model_r: ReducedThermal, times) -> tuple[np.ndarray, np.ndarray]:
    """ΔT(t) under the 80 MHz train and after one pulse, each over its peak, the disk's mean.

    Parameters
    ----------
    model_r : ReducedThermal
        From `reduced`.
    times : array_like of float
        Times within one period, in s.

    Returns
    -------
    tuple of ndarray
        Under the train, over its value just after the pulse; after one pulse, over ΔT₀. "Just after": at twice
        the flash's width.
    """
    flash, just_after = nanoparticle.flash(), [2 * nanoparticle.FLASH]
    times = np.asarray(times, dtype=float)
    train = model_r.periodic_source_weighted(flash, REPETITION, times)
    peak = model_r.periodic_source_weighted(flash, REPETITION, just_after)[0]
    single = model_r.source_weighted(flash, times)
    start = model_r.source_weighted(flash, just_after)[0]
    return train / peak, single / start


def variant(name: str, level: str, backend: str = "auto") -> ReducedThermal:
    """The reduced model of one of Fig. 3's cases.

    Parameters
    ----------
    name : str
        A key of VARIANTS.
    level : {"smoke", "full"}
        The mesh.
    backend : str, default "auto"
        The direct solver.

    Returns
    -------
    ReducedThermal
        Its reduced model.
    """
    kw = VARIANTS[name]
    model = build(
        level,
        thickness=kw.get("thickness", MEMBRANE_H),
        diameter=kw.get("diameter", MEMBRANE_D),
        k_scale=kw.get("k_scale", 1.0),
    )
    return reduced(model, kw.get("conductance", CONDUCTANCE), LEVELS[level]["order"], backend)


def before_the_pulse() -> float:
    """The last time of a period, just before the next pulse: where T(0⁻) is read.

    Returns
    -------
    float
        (1 - 10⁻⁹)/f_rep, in s.
    """
    return (1 - 1e-9) / REPETITION


def primed(model_r: ReducedThermal, times) -> np.ndarray:
    """Fig. 3f's ΔT': the mean under the train less its value before the pulse, over the jump.

    Parameters
    ----------
    model_r : ReducedThermal
        From `reduced`.
    times : array_like of float
        Times within one period, in s.

    Returns
    -------
    ndarray of float
        ΔT' at each time.
    """
    train, _ = train_curves(model_r, np.concatenate([np.asarray(times, dtype=float), [before_the_pulse()]]))
    before = train[-1]
    return (train[:-1] - before) / (1 - before)


def _compare_sink(report: BenchmarkReport, level: str, order: int, backend: str, tolerance: float) -> None:
    """The disk alone on a sink against the exact transfer, modulus and phase."""
    alone = build(level, diameter=None)
    on_sink = reduced(alone, None, order, backend, fixed=[], convective={"outer": CONDUCTANCE})
    checks = np.array([1e3, 1e6, 1e8, 1e9, 1e10, 1e11])
    for f, a, b in zip(checks, response(on_sink, checks), sink_transfer(CONDUCTANCE, 2j * np.pi * checks)):
        report.comparisons.append(
            Comparison(f"the disk on a sink: |h̃| at {f:.0e} Hz (K/W)", abs(a), abs(b), tolerance, "exact")
        )
        report.comparisons.append(
            Comparison(f"the disk on a sink: arg h̃ at {f:.0e} Hz (rad)", np.angle(a), np.angle(b), tolerance, "exact")
        )


def _compare_with_respond(
    report: BenchmarkReport, ref: ReducedThermal, order: int, backend: str, tolerance: float
) -> None:
    """The reference's h̃(f) by the reduced model against ``thermal.respond``, modulus and phase."""
    from ..physics import thermal

    omegas = 2 * np.pi * np.array([1e6, 1e8, 1e10])
    full = thermal.respond(
        ref.model,
        thermal.uniform(ref.model, ["particle"]),
        omegas,
        fixed=["outer"],
        interfaces={"interface": CONDUCTANCE},
        order=order,
        quiet=True,
        backend=backend,
    )
    for i, omega in enumerate(omegas):
        # respond solves (K - iΩC) T = b, the response to e^{-iΩt}: transfer(s) = (K + sC)⁻¹ b at s = -iΩ. h̃(f) is
        # the response to e^{+2πift}, transfer(+2πif), and K, C and b are real: the conjugate of respond's.
        direct = np.conj(shared.region_mean_complex(ref.model, full.temperature(i)))
        ours = response(ref, [omega / (2 * np.pi)])[0]
        at = f"at {omega / (2 * np.pi):.0e} Hz, reduced against respond"
        report.comparisons.append(
            Comparison(f"reference: |h̃| {at} (K/W)", abs(ours), abs(direct), tolerance, "respond")
        )
        report.comparisons.append(
            Comparison(f"reference: arg h̃ {at} (rad)", np.angle(ours), np.angle(direct), tolerance, "respond")
        )


def _compare_periodic_sum(report: BenchmarkReport, ref: ReducedThermal, tolerance: float) -> None:
    """The periodic steady state at the disk's centre against a long train through the same reduced model: this
    checks the sum over the earlier pulses (``periodic_at``), not the reduced model."""
    from ..physics.thermal import pulses

    centre = (0.0, 0.0, DISK_H / 2)
    times = np.array([0.1, 1.0, 6.0, 12.0]) * 1e-9
    flash = nanoparticle.flash()
    endless = ref.periodic_at(centre, flash, REPETITION, times)
    long = ref.at(
        centre, pulses.Train(flash, rate=REPETITION, count=TRAIN_COUNT), times + (TRAIN_COUNT - 1) / REPETITION
    )
    for t, a, b in zip(times, endless, long):
        report.comparisons.append(
            Comparison(
                f"reference under the train: the centre at {t * 1e9:g} ns, the periodic sum (K/J)",
                a,
                b,
                tolerance,
                f"{TRAIN_COUNT} pulses, same reduced model",
            )
        )


def _compare_two_flashes(
    report: BenchmarkReport, ref: ReducedThermal, order: int, backend: str, tolerance: float
) -> None:
    """Two flashes of the train: the reduced model at the disk's centre, 1 ns after the second, against the inverse
    Laplace transform under the same two (each flash's two edges a piece: 48 complex solves)."""
    from ..physics import thermal
    from ..physics.thermal import pulses

    centre = (0.0, 0.0, DISK_H / 2)
    two = pulses.Train(nanoparticle.flash(), rate=REPETITION, count=2)
    after = 1e-9  # s, since the second flash began
    when = [1 / REPETITION + after]
    inverted = thermal.invert(
        ref.model,
        thermal.uniform(ref.model, ["particle"]),
        two,
        when,
        fixed=["outer"],
        interfaces={"interface": CONDUCTANCE},
        order=order,
        quiet=True,
        backend=backend,
    )
    report.comparisons.append(
        Comparison(
            f"reference, two flashes: the centre {after * 1e9:g} ns after the second, reduced (K/J)",
            ref.at(centre, two, when)[0],
            inverted.at(centre)[0],
            tolerance,
            "Laplace",
        )
    )


def _compare_figure_3cd(report: BenchmarkReport, models: dict[str, ReducedThermal], tolerances: dict) -> None:
    """Fig. 3c, ``|h̃|`` over its value at 1 kHz and its phase for the reference; Fig. 3d, the change of ``|h̃|`` at
    1 kHz and at 80 MHz for each halving."""
    source = "Panais FEM (read off)"
    ref = models["reference"]
    low = {name: abs(response(m, [1e3])[0]) for name, m in models.items()}
    nanoparticle.compare_figure(
        report,
        "Fig. 3c: |h̃| / |h̃(1 kHz)| at {:.0e} Hz",
        [abs(h) / low["reference"] for h in response(ref, list(FIG3C_MODULUS))],
        FIG3C_MODULUS,
        tolerances["modulus_tol"],
        source,
    )
    nanoparticle.compare_figure(
        report,
        "Fig. 3c: arg h̃ at {:.0e} Hz (rad)",
        [float(np.angle(response(ref, [f])[0])) for f in FIG3C_PHASE],
        FIG3C_PHASE,
        tolerances["phase_tol"],
        source,
    )
    nanoparticle.compare_figure(
        report,
        "Fig. 3d: {}, |change of |h̃|| at 1 kHz",
        [abs(low[name] / low["reference"] - 1) for name in FIG3D_LOW],
        FIG3D_LOW,
        tolerances["change_tol"],
        source,
    )
    at80 = {name: abs(response(m, [REPETITION])[0]) for name, m in models.items()}
    nanoparticle.compare_figure(
        report,
        "Fig. 3d: {}, change of |h̃| at 80 MHz",
        [abs(at80[name] / at80["reference"] - 1) for name in FIG3D_80MHZ],
        FIG3D_80MHZ,
        tolerances["change_tol"],
        source,
    )
    report.notes["the sign of D_m/2 at 1 kHz: ours (the rim at the bath, nearer)"] = (
        f"{low['D_m/2'] / low['reference'] - 1:+.3f}; theirs drawn above the reference in Fig. 3c and 3e"
    )


def _compare_figure_3f(report: BenchmarkReport, models: dict[str, ReducedThermal], tolerance: float) -> None:
    """Fig. 3f: ΔT' under the train, for the reference and three of the halvings."""
    for name, values in FIG3F.items():
        paper = dict(sorted(values.items()))
        nanoparticle.compare_figure(
            report,
            f"Fig. 3f: {name}, ΔT' at {{:g}} ns",
            primed(models[name], np.array(list(paper)) * 1e-9),
            paper,
            tolerance,
            "Panais FEM (read off)",
        )


def doubled_dc(model_r: ReducedThermal, times) -> np.ndarray:
    """ΔT(t) under the train as Panais et al.'s Fourier synthesis appears to give it: its zero-frequency term twice.

    A one-sided spectrum doubles the terms n ≥ 1 for their partners at -n; the term n = 0 has none. Doubled too, it
    adds the period's mean M = f_rep E h̃(0) to the whole curve: (ΔT + M)/(ΔT(0⁺) + M). With it ours gives their Fig.
    3e and Panais 2024's Fig. 3a within 0.009 (VALIDATION.md, "The DC term counted twice").

    Parameters
    ----------
    model_r : ReducedThermal
        From `reduced`.
    times : array_like of float
        Times within one period, in s.

    Returns
    -------
    ndarray of float
        Under the train with the mean added, over its value just after the pulse (as `train_curves`).
    """
    flash, just_after = nanoparticle.flash(), [2 * nanoparticle.FLASH]
    train = model_r.periodic_source_weighted(flash, REPETITION, np.asarray(times, dtype=float))
    peak = model_r.periodic_source_weighted(flash, REPETITION, just_after)[0]
    mean = REPETITION * response(model_r, [0.0]).real[0]  # f_rep h̃(0), per joule of the flash
    return (train + mean) / (peak + mean)


def _note_figure_3e(
    report: BenchmarkReport, models: dict[str, ReducedThermal], level: str, backend: str = "auto"
) -> None:
    """Fig. 3e: the level just before each pulse under the train, and one pulse's tail at 12 ns; as their synthesis
    gives it (`doubled_dc`), and their "D_m/2" curve as 2 D_m."""
    before = {}
    for name, m in models.items():
        train, single = train_curves(m, [before_the_pulse(), 12e-9])
        before[name] = train[0]
        if name == "reference":
            report.notes["one pulse: ΔT/ΔT₀ at 12 ns (Fig. 3e, grey, about 0.02)"] = f"{single[1]:.4f}"
    report.notes["Fig. 3e: T(0⁻)/T(0⁺) under the train, ours (theirs)"] = ", ".join(
        f"{name} {before[name]:.3f}" + (f" ({FIG3E_BEFORE[name]})" if name in FIG3E_BEFORE else "") for name in VARIANTS
    )
    doubled = {name: doubled_dc(m, [before_the_pulse()])[0] for name, m in models.items()}
    wider = reduced(build(level, diameter=2 * MEMBRANE_D), CONDUCTANCE, LEVELS[level]["order"], backend)
    doubled["2 D_m"] = doubled_dc(wider, [before_the_pulse()])[0]
    report.notes["Fig. 3e with the zero-frequency term twice (`doubled_dc`): ours (theirs; their D_m/2 as 2 D_m)"] = (
        ", ".join(
            f"{name} {value:.3f}"
            + (
                f" ({FIG3E_BEFORE['D_m/2' if name == '2 D_m' else name]})"
                if name in FIG3E_BEFORE or name == "2 D_m"
                else ""
            )
            for name, value in doubled.items()
            if name != "D_m/2"
        )
    )


def run(level: str = "smoke", backend: str = "auto") -> BenchmarkReport:
    """Panais 2023: the disk on a sink against the exact transfer, two routes, Panais's Fig. 3.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        Mesh, order and tolerances (LEVELS, references.toml).
    backend : str, default "auto"
        The direct solver.

    Returns
    -------
    BenchmarkReport
        The comparisons and notes listed in the module docstring.
    """
    settings, tolerances = LEVELS[level], references("panais2023")[level]
    order = settings["order"]
    report = BenchmarkReport("panais2023", level)
    _compare_sink(report, level, order, backend, tolerances["sink_rel_tol"])
    models = {name: variant(name, level, backend) for name in VARIANTS}
    ref = models["reference"]
    report.notes["unknowns (reference)"] = f"{ref.info['unknowns']:,}; reduced model of {len(ref.rates)} vectors"
    _compare_with_respond(report, ref, order, backend, tolerances["routes_rel_tol"])
    _compare_periodic_sum(report, ref, tolerances["routes_rel_tol"])
    _compare_two_flashes(report, ref, order, backend, tolerances["laplace_rel_tol"])
    _compare_figure_3cd(report, models, tolerances)
    _compare_figure_3f(report, models, tolerances["primed_tol"])
    _note_figure_3e(report, models, level, backend)
    return report
