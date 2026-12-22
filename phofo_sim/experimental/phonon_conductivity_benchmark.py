r"""Benchmark of `phonon_conductivity` against measured silicon films and a wire (experimental).

``run(model="spectral")`` compares the phonon model, ``run(model="gray")`` the gray boundary term of
`materials.silicon_conductivity` (for a film: the bulk value reduced by Fuchs-Sondheimer with the one gray mean free
path 3 k / (C v), the "GRAY" curve of Ju & Goodson's Fig. 2), with the same data and tolerances. The data are read
off the figures of the papers' PDFs (BENCHMARK_DATA.md, "Silicon thermal conductivity of films and wires", has how);
the points and tolerances are in references.toml, ``[phonon_conductivity]``:

- Ju & Goodson, Appl. Phys. Lett. 74, 3005 (1999) **[read]**, Fig. 2: SOI layers of 74-240 nm (p. 3006, Fig. 1),
  300 K, (110) heat flow in (111) wafers, purity "comparable with those of bulk samples". Error bars of about
  ±13 W/(m K) read off the figure: the tolerance is 20%.
- Asheghi, Touzelbaev, Goodson, Leung & Wong, J. Heat Transfer 120, 30 (1998) **[read]**, Fig. 5: BESOI layers of
  0.42, 0.83 and 1.6 µm (die no. 1), 20-300 K, boron below 1e15 cm⁻³. "The relative uncertainties of the measured
  values of k_s are near 21 percent at room temperature" and up to 25% cold (p. 33): the tolerance is 25%. Their
  own Holland model agrees with the 1.6 µm layer; the thinner two are lower, which they put down to imperfections
  of the epitaxial growth (p. 35). Six points per layer, the ones nearest 20, 30, 50, 85, 150 and 300 K.
- Bourgeois, Fournier & Chaussy, arXiv cond-mat/0608705 **[read]** (J. Appl. Phys. 101, 016104 (2007)
  **[memory]**): an SOI wire of 130 x 200 nm and 5 µm, K = 2.6e-11 T³ W/K above 1.3 K, heated along its length
  and cooled at both ends. Reported, not compared: see `run`'s notes.
"""

from __future__ import annotations

import numpy as np

from ..benchmarks import BenchmarkReport, Comparison, references
from ..materials.silicon import (
    SILICON_DENSITY,
    SILICON_PHONON_SPEED,
    casimir_length,
    silicon_bulk_conductivity,
    silicon_conductivity,
    silicon_heat_capacity,
)
from . import phonon_conductivity as pc

# Bourgeois et al.: the wire's thermal conductance K = 2.6e-11 T³ W/K, two halves of 2.5 µm in parallel, so its
# conductivity is k = K (L/2) / (2 S), S = w t [derived].
BOURGEOIS_WIRE = (0.2, 0.13, 5.0)  # width, thickness, length, µm
BOURGEOIS_CONDUCTANCE_PER_T3 = 2.6e-11  # W/K⁴, K / T³
BOURGEOIS_CONDUCTIVITY_PER_T3 = (
    BOURGEOIS_CONDUCTANCE_PER_T3
    * (BOURGEOIS_WIRE[2] / 2)
    * 1e-6
    / (2 * BOURGEOIS_WIRE[0] * 1e-6 * BOURGEOIS_WIRE[1] * 1e-6)
)  # W/(m K⁴), k / T³

# The zipper of Jansen, Kersul & Verhagen 2026: a beam of 335 x 220 nm.
ZIPPER = (0.335, 0.22)


def gray_film(T: float, thickness: float) -> float:
    """The gray model for a film: k_bulk F(d/ℓ, 0), ℓ = 3 k_bulk / (ρ c_p v), v = `SILICON_PHONON_SPEED`.

    Parameters
    ----------
    T : float
        The temperature, in K.
    thickness : float
        The film's thickness d, in µm.

    Returns
    -------
    float
        k along the film, in W/(m K).
    """
    bulk = silicon_bulk_conductivity(T)
    mfp = 3 * bulk / (SILICON_DENSITY * silicon_heat_capacity(T) * SILICON_PHONON_SPEED)
    return bulk * float(pc.fuchs_sondheimer(np.array(thickness * 1e-6 / mfp)))


def _film(model: str, T: float, thickness: float, roughness: float) -> float:
    if model == "gray":
        return gray_film(T, thickness)
    return float(pc.conductivity(T, thickness=thickness, roughness=roughness)[0])


def _beam(model: str, T: float, width: float, thickness: float, roughness: float) -> float:
    length = casimir_length(width, thickness)
    if model == "gray":
        return silicon_conductivity(T, length)
    return float(pc.conductivity(T, casimir_length=length, roughness=roughness)[0])


def run(level: str = "smoke", model: str = "spectral", roughness: float = 0.0) -> BenchmarkReport:
    """Compare a conductivity model with the measured films, and report the wire and the zipper.

    Parameters
    ----------
    level : str, default "smoke"
        Not used: the model has no mesh. For the interface of the benchmarks.
    model : {"spectral", "gray"}, default "spectral"
        `phonon_conductivity.conductivity`, or the gray term of `materials.silicon_conductivity`.
    roughness : float, default 0
        The rms roughness of the surfaces for the spectral model, in µm.

    Returns
    -------
    BenchmarkReport
        One comparison per measured point; notes on the heat capacity, the bulk fit, the wire of Bourgeois et al.,
        the zipper, and the model's mean free paths at 300 K.
    """
    if model not in ("spectral", "gray"):
        raise ValueError(f"model is 'spectral' or 'gray', not {model!r}.")
    report = BenchmarkReport(f"phonon_conductivity_{model}", level)
    reference = references("phonon_conductivity")
    for d, k in reference["ju_goodson_1999"]:
        report.comparisons.append(
            Comparison(
                f"k, {d:g} nm film, 300 K (W/(m K))",
                _film(model, 300.0, d / 1000, roughness),
                k,
                reference["ju_goodson_rel_tol"],
                "Ju & Goodson 1999, Fig. 2",
            )
        )
    for layer in reference["asheghi_1998"]:
        d = layer["thickness_um"]
        for T, k in layer["points"]:
            report.comparisons.append(
                Comparison(
                    f"k, {d:g} um film, {T:g} K (W/(m K))",
                    _film(model, T, d, roughness),
                    k,
                    reference["asheghi_rel_tol"],
                    "Asheghi et al. 1998, Fig. 5",
                )
            )

    w, t, _ = BOURGEOIS_WIRE
    ratios = [BOURGEOIS_CONDUCTIVITY_PER_T3 * T**3 / _beam(model, T, w, t, roughness) for T in (1.5, 2.0, 3.0, 4.0)]
    report.notes["wire 130 x 200 nm, measured / model at 1.5, 2, 3, 4 K"] = ", ".join(f"{r:.2f}" for r in ratios)
    for T in (30.0, 295.0):
        report.notes[f"zipper beam 335 x 220 nm, {T:g} K (W/(m K))"] = round(_beam(model, T, *ZIPPER, roughness), 2)
    if model == "spectral":
        misfit = pc.bulk_misfit()  # of BULK_FIT, which the values above use
        report.notes["model / bulk curve, 3-600 K"] = f"{misfit.min():.2f}-{misfit.max():.2f}"
        heat = {T: pc.heat_capacity(T)[0] / (SILICON_DENSITY * silicon_heat_capacity(T)) for T in (2, 10, 30, 100, 300)}
        report.notes["C_v / Desai at 2, 10, 30, 100, 300 K"] = ", ".join(f"{c:.3f}" for c in heat.values())
        share = pc.accumulation(300.0, [0.05, 0.3, 1.0])
        report.notes["share of bulk k at 300 K from mean free paths below 50 nm, 300 nm, 1 um"] = ", ".join(
            f"{s:.2f}" for s in share
        )
    return report
