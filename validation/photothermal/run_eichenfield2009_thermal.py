"""The heat of the zipper of Eichenfield et al., Nature 459, 550 (2009), against its supplement: a thermal benchmark.

The supplement's SI §V.C-D and §III; a thermal benchmark at room temperature.

What the SI gives. Silicon nitride: κ = 30 W/(m K), c = 0.7 J/(g K), ρ = 3100 kg/m³, α = 3.3e-6 1/K, 1 GPa of
tensile stress (§V.C). The device of §V.B (l = 36 µm, w = 650 nm, s = 120 nm, t = 400 nm, 55 holes of 330 x 330 nm)
is the model of validation/prestress/zippers.py (EICHENFIELD2009: Chan 2009's grade and pads, where the paper gives
none). The numbers (§V.D, §III):

- FEM: "an effective thermal resistance of R_th = 1.09 × 10⁶ K/W and a thermal decay rate of γ_th = 5.26 × 10⁴ s⁻¹
  for temperature at the center of the zipper cavity"; their estimate R_th ≈ l / (8 t w κ_eff) = 1.15e6 K/W with
  κ_eff half the bulk value (the holes)
- FEM: "the resulting in-plane displacement is x = 80 pm for ΔT₀ = 60 K at the center of the zipper cavity"

What it does not give: where the heat goes in. Two sources, side by side: the heat put in at the centre (within one
period of x = 0, through the beams: their estimate's assumption) and spread as a Gaussian of the cavity mode's size
(exp(-x²/σ²), σ = 2 µm). And two models: the beams with their holes at the bulk κ, and solid beams at κ_eff = κ/2,
which §V.D says the patterned beams were "taken as" (the heat capacity of solid beams then stays).
R_th and γ_th are of the hottest point. γ_th is 1/τ, with τ the time that point takes to reach 1 - 1/e of its final
temperature after the heat is switched on (from the thermal modes), as Hauer et al. 2019 define it.
The displacement is u_y of the beam's inner edge at x = 0 with the centre 60 K hotter.

Run from the repository root::

    python validation/photothermal/run_eichenfield2009_thermal.py                 # minutes on an office computer
    python validation/photothermal/run_eichenfield2009_thermal.py --size 0.08

Writes validation/photothermal/results/eichenfield2009_thermal_<arguments>_<computer>_<date>.txt (run_output.py).
The numbers are in VALIDATION.md, "Eichenfield 2009 zipper: heat".
"""

import argparse
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # validation/: run_output
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "prestress"))  # zippers

import zippers  # noqa: E402
from run_output import start_output  # noqa: E402
from zippers import EICHENFIELD2009 as D  # noqa: E402

from phofo_sim import mechanics, thermal  # noqa: E402
from phofo_sim.materials import ThermalConstants  # noqa: E402

SIN = ThermalConstants(30.0, 700.0, 3.3e-6, name="LPCVD SiN (Eichenfield 2009 SI §V.C)", source="SI §V.C")
PAPER = {"R_th": 1.09e6, "R_th_estimate": 1.15e6, "gamma": 5.26e4, "displacement_pm": 80.0, "rise": 60.0}
SIGMA = 2.0  # µm, the mode-sized source


HOMOGENIZED = ThermalConstants(
    15.0, 700.0, 3.3e-6, name="SiN at κ_eff = κ/2 (the SI's patterned beams)", source="SI §V.D"
)
MODELS = {
    "with its holes, κ = 30": dict(holes=True, thermal=SIN),
    "solid beams, κ_eff = 15": dict(holes=False, thermal=HOMOGENIZED),
}


def model(size, holes=True, thermal=SIN):
    """The zipper of zippers.EICHENFIELD2009 (1 GPa, SI §V.C), nitride only.

    Parameters
    ----------
    size : float
        The element size, in µm.
    holes : bool, default True
        The beams with their holes; False: solid beams.
    thermal : ThermalConstants, default SIN
        The thermal constants of the nitride.

    Returns
    -------
    Model
        One octant of the zipper, meshed (zippers.zipper).
    """
    m = zippers.zipper(D._replace(film=1e9), size=size, holes=holes)
    m.materials["sin"].thermal = thermal
    return m


def sources(m):
    """The two heat sources: in the central period, and a Gaussian of the cavity mode's size.

    Parameters
    ----------
    m : Model
        The zipper (`model`).

    Returns
    -------
    dict of str to HeatSource
        "at the centre": uniform within one period of x = 0; "mode-sized": exp(-x²/σ²) with σ = SIGMA. Both in the
        nitride.
    """
    from ngsolve import IfPos, exp, x

    period = D.period * D.centre_period
    return {
        "at the centre": thermal.from_density(m, IfPos(period / 2 - x, 1.0, 0.0), ["sin"], label="the central period"),
        "mode-sized": thermal.from_density(m, exp(-(x * x) / SIGMA**2), ["sin"], label=f"Gaussian σ = {SIGMA} µm"),
    }


def hottest(m, response):
    """The vertex with the largest static temperature, and that temperature.

    Parameters
    ----------
    m : Model
        The zipper.
    response : ThermalResponse
        The static response to a source (thermal.respond at 0).

    Returns
    -------
    point : tuple of float
        The vertex, (x, y, z) in µm.
    r_th : float
        Its temperature per watt absorbed, in K/W.
    """
    values = np.real(response.values[0][: m.mesh.nv])
    i = int(np.argmax(values))
    return tuple(m.mesh.vertices[i].point), float(values[i])


def rise_time(m, source, point, n_modes, order):
    """The time a point takes to reach 1 - 1/e of its final temperature after the heat is switched on.

    The step response is summed over the thermal modes, at 6000 times from 1 ns to 10 ms.

    Parameters
    ----------
    m : Model
        The zipper.
    source : HeatSource
        The heat source.
    point : tuple of float
        The point, (x, y, z) in µm.
    n_modes : int
        The number of thermal modes.
    order : int
        The element order.

    Returns
    -------
    tau : float
        The rise time, in s.
    modes : ThermalModes
        The thermal modes.
    """
    modes = thermal.modes(m, n_modes=n_modes, source=source, order=order, quiet=True)
    times = np.geomspace(1e-9, 1e-2, 6000)
    curve = modes.step_response(point, times)
    return float(np.interp((1 - np.exp(-1)) * curve[-1], curve, times)), modes


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--size", type=float, default=0.12, help="element size (µm), as the zipper runs of prestress/")
    parser.add_argument("--order", type=int, default=2)
    parser.add_argument("--modes", type=int, default=60)
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--memory-gb", type=float, default=None)
    args = parser.parse_args()
    start_output("eichenfield2009_thermal", __file__, args.threads, args.memory_gb)

    estimate = (D.beam_length * 1e-6) / (8 * D.thickness * 1e-6 * D.width * 1e-6 * 0.5 * SIN.conductivity)
    print(f"{D.name}, nitride only, elements {args.size} µm, order {args.order}")
    print(f"the SI's estimate l / (8 t w κ/2) with our l, t, w: {estimate:.4g} K/W (SI: 1.15e6)")
    print(f"the SI's FEM: R_th {PAPER['R_th']:.4g} K/W, γ_th {PAPER['gamma']:.4g} 1/s")
    header = f"{'source':>14} {'R_th (K/W)':>11} {'/ SI FEM':>9} {'τ (µs)':>8} {'γ_th (1/s)':>11} {'/ SI':>6}"
    for label, options in MODELS.items():
        m = model(args.size, **options)
        print(f"\n{label}:\n  {header}  hottest point")
        results = {}
        for name, source in sources(m).items():
            response = thermal.respond(m, source, 0.0, order=args.order, quiet=True)
            point, r_th = hottest(m, response)
            tau, modes = rise_time(m, source, point, args.modes, args.order)
            results[name] = (response, r_th)
            print(
                f"  {name:>14} {r_th:>11.4g} {r_th / PAPER['R_th']:>9.3f} {tau * 1e6:>8.3f} {1 / tau:>11.4g} "
                f"{1 / tau / PAPER['gamma']:>6.3f}  ({point[0]:.2f}, {point[1]:.2f}, {point[2]:.2f}) µm"
            )
            sys.stdout.flush()
        print(f"  slowest thermal mode: τ_1 = {modes.taus[0] * 1e6:.3f} µs (1/τ_1 = {1 / modes.taus[0]:.4g} 1/s)")
        print(f"  the centre {PAPER['rise']:g} K hotter, the thermal strain released (less the film's own release):")
        film = mechanics.release(m, order=args.order, quiet=True)
        probe = (0.0, D.gap / 2 + 0.01, 0.0)  # the beam's inner edge at x = 0, mid-thickness
        for name, (response, r_th) in results.items():
            heat = response.static_temperature(PAPER["rise"] / r_th)
            released = mechanics.release(m, order=args.order, quiet=True, temperature=heat)
            u = np.asarray(released.vector()(m.mesh(*probe))) - np.asarray(film.vector()(m.mesh(*probe)))
            stiffened = mechanics.release(m, order=args.order, quiet=True, temperature=heat, prestress=film)
            v = np.asarray(stiffened.vector()(m.mesh(*probe)))
            print(
                f"  {name:>14}: u_y at the inner edge {u[1] * 1e6:+.1f} pm without the tension's geometric stiffness, "
                f"{v[1] * 1e6:+.1f} pm with it (SI: {PAPER['displacement_pm']:g} pm)"
            )
