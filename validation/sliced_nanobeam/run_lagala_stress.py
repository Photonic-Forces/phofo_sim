"""The stress of La Gala's sliced nanobeams from the paper's measured modes at four notch lengths.

See phofo_sim.benchmarks.lagala2022 and VALIDATION.md, "La Gala 2022 sliced nanobeams on notches".

Unstressed, the first differential and common modes are 2.2 to 2.6 times below the measured ones, while their
ratio follows the measured one at every notch. A tensile stress raises f² by an amount that differs between modes
and notches, so the measured modes say how much stress there is, and whether one stress explains them all: the
paper gives the frequencies of the 10 µm notch (a, b and the third-order c, Fig. 5 caption) and a/b at every notch
(Fig. 5(c), three devices averaged; references.toml, lagala2022). For each notch and each film stress σ (before
release; the beam is released with mechanics.release and its modes carry what is left), the first differential and
common modes; then, interpolating f² between the stresses run, the σ each measured frequency needs on its own, the
stress that leaves in the beam's rails, the one σ that fits the 10 µm notch's a and b best (least squares in
f / f_measured - 1), and the one σ that fits the four a/b of Fig. 5(c) best.

Run from the repository root::

    python validation/sliced_nanobeam/run_lagala_stress.py                           # smoke, 0 to 400 MPa, ~12 min
    python validation/sliced_nanobeam/run_lagala_stress.py --stresses 0 100 200 300 400 --gap 0.070

Writes validation/sliced_nanobeam/results/lagala_stress_<arguments>_<computer>_<date>.txt (run_output.py).
"""

import argparse
import sys
from dataclasses import dataclass
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # validation/: run_output

import numpy as np  # noqa: E402
from run_output import start_output  # noqa: E402

from phofo_sim import mechanics  # noqa: E402
from phofo_sim.benchmarks import lagala2022, references  # noqa: E402
from phofo_sim.materials.base import film_stress_voigt  # noqa: E402

MODES = ("differential", "common")


def measured():
    """The paper's measured frequencies of the 10 µm notch, and its measured a/b at every notch.

    Returns
    -------
    values : dict of (float, str) to float
        {(10.0, mode): MHz}, the mode "differential" (a) or "common" (b): Fig. 5 caption.
    ratios : dict of float to float
        {notch: a/b}, the notch in µm: Fig. 5(c), three devices averaged.
    """
    ref = references("lagala2022")
    values = {(10.0, mode): ref["paper_10um_MHz"][mode] for mode in MODES}
    ratios = {notch: ref["fig5c_ratio"][f"{notch:g}"] for notch in lagala2022.NOTCHES}
    return values, ratios


@dataclass
class Runs:
    """The modes at each notch and film stress.

    Parameters
    ----------
    stresses : ndarray of float
        The film stresses run, in Pa (before release).
    found : dict of (float, str) to list of float
        {(notch, mode): [f in Hz of the first differential or common mode at each stress]}.
    higher : dict of float to list
        {notch: [the differential modes beyond the first at each stress, Hz]}.
    rails : dict of float to list of float
        {notch: [σ_xx in a rail after release at each stress, MPa]}.
    """

    stresses: np.ndarray
    found: dict
    higher: dict
    rails: dict

    def frequency(self, sigma, key):
        """The frequency of a mode at a film stress, interpolated between the runs.

        f² is interpolated, not f: under tension f² is close to linear in σ. Predicting the 10 µm notch at 300 MPa
        from 150 and 400, f² is 0.2% off and f 2%.

        Parameters
        ----------
        sigma : float or ndarray of float
            The film stress, in Pa.
        key : (float, str)
            (notch, mode), the notch in µm.

        Returns
        -------
        float or ndarray of float
            The frequency, in MHz.
        """
        return np.sqrt(np.interp(sigma, self.stresses, (np.array(self.found[key]) / 1e6) ** 2))

    def needed(self, key, value):
        """The film stress at which a mode has a given frequency, f² interpolated between the runs.

        Parameters
        ----------
        key : (float, str)
            (notch, mode), the notch in µm.
        value : float
            The frequency, in MHz.

        Returns
        -------
        float
            The film stress, in Pa.
        """
        return np.interp(value**2, (np.array(self.found[key]) / 1e6) ** 2, self.stresses)

    def rail(self, sigma, notch):
        """The stress σ_xx in a rail after release, at a film stress, interpolated between the runs.

        Parameters
        ----------
        sigma : float or ndarray of float
            The film stress, in Pa.
        notch : float
            The notch, in µm.

        Returns
        -------
        float or ndarray of float
            The stress σ_xx, in MPa.
        """
        return np.interp(sigma, self.stresses, self.rails[notch])


def run_stresses(level, gap, stresses):
    """Release and solve each notch at each film stress.

    Parameters
    ----------
    level : str
        A key of ``lagala2022.LEVELS``: "smoke" or "full".
    gap : float
        The width of the slit, in µm.
    stresses : ndarray of float
        The film stresses before release, in Pa; 0 for no stress and no release.

    Returns
    -------
    Runs
        The modes at each notch and film stress.
    """
    runs = Runs(stresses, {}, {}, {})
    for notch in lagala2022.NOTCHES:
        # one mesh per notch; only the film stress changes, and mechanics.release reads it when it runs (the three
        # silicon regions share one material)
        model = lagala2022.structure(notch, gap).mesh(lagala2022.LEVELS[level], quiet=True)
        silicon = model.materials["si"]
        for sigma in stresses:
            silicon.film_stress = film_stress_voigt(sigma) if sigma else None
            released = mechanics.release(model, quiet=True) if sigma else None
            left = released.stress_at((0.02, 0.27, 0.05))[0] / 1e6 if released else 0.0  # σ_xx in a rail, MPa
            modes = lagala2022.first_modes(model, prestress=released)
            for mode in MODES:
                runs.found.setdefault((notch, mode), []).append(modes[mode][0])
            runs.higher.setdefault(notch, []).append(modes["differential"][1:])
            runs.rails.setdefault(notch, []).append(left)
            print(
                f"notch {notch:4g} µm, σ {sigma / 1e6:5.0f} MPa (σ_xx in a rail after release {left:6.1f} MPa): "
                f"differential {', '.join(f'{f / 1e6:.4f}' for f in modes['differential'])} MHz; common "
                f"{', '.join(f'{f / 1e6:.4f}' for f in modes['common'])} MHz",
                flush=True,
            )
    return runs


def print_stress_per_frequency(runs, target):
    """Print the film stress each measured frequency needs on its own.

    Parameters
    ----------
    runs : Runs
        The modes at each notch and film stress.
    target : dict of (float, str) to float
        {(notch, mode): MHz} of the measured devices, as `measured` returns them.
    """
    print("\nthe stress each measured frequency needs on its own (interpolated between the runs)")
    print(f"{'notch':>6} {'mode':>12} {'measured':>9} {'σ before release':>17} {'σ_xx in a rail after':>21}")
    for key in target:
        sigma = runs.needed(key, target[key])
        notch, mode = key
        after = runs.rail(sigma, notch)
        print(f"{notch:>6g} {mode:>12} {target[key]:>9.4f} {sigma / 1e6:>13.0f} MPa {after:>17.1f} MPa")


def print_one_stress(runs, label, keys, measured_values):
    """Print the one film stress that fits a set of measured frequencies best, and what it leaves of every frequency.

    The fit is least squares in f / measured - 1, over the measured frequencies of `keys`; the errors are printed for
    every frequency in `measured_values`, and the 10 µm third-order differential mode against the paper's.

    Parameters
    ----------
    runs : Runs
        The modes at each notch and film stress.
    label : str
        The name of the set, for the printed line.
    keys : sequence of (float, str)
        The (notch, mode) to fit.
    measured_values : dict of (float, str) to float
        {(notch, mode): MHz} of the measured devices.
    """
    grid = np.linspace(runs.stresses[0], runs.stresses[-1], 4001)
    cost = [sum((runs.frequency(s, key) / measured_values[key] - 1) ** 2 for key in keys) for s in grid]
    sigma = grid[int(np.argmin(cost))]
    errors = {key: runs.frequency(sigma, key) / value - 1 for key, value in measured_values.items()}
    print(
        f"\none σ for {label}: {sigma / 1e6:.0f} MPa before release (in a rail after: "
        + ", ".join(f"{n:g} µm {runs.rail(sigma, n):.0f}" for n in lagala2022.NOTCHES)
        + " MPa); f / measured - 1: "
        + ", ".join(f"{key[0]:g} µm {key[1][:4]} {e:+.1%}" for key, e in errors.items())
    )
    print_third_order(runs, sigma)


def print_third_order(runs, sigma):
    """Print the 10 µm notch's third-order differential mode c at a film stress, against the paper's.

    Parameters
    ----------
    runs : Runs
        The modes at each notch and film stress.
    sigma : float
        The film stress, in Pa.
    """
    a = runs.frequency(sigma, (10.0, "differential"))
    c = np.sqrt(np.interp(sigma, runs.stresses, [(modes[0] / 1e6) ** 2 for modes in runs.higher[10.0]]))
    print(f"   10 µm third-order differential {c:.2f} MHz (paper 8.66), c / a {c / a:.2f} (paper 3.38)")


def print_ratio_stress(runs, ratios):
    """Print the one film stress that fits the measured a/b of every notch (Fig. 5(c)) best, and a/b there.

    The fit is least squares in (a/b) / measured - 1 over the four notches.

    Parameters
    ----------
    runs : Runs
        The modes at each notch and film stress.
    ratios : dict of float to float
        {notch: a/b} of Fig. 5(c), as `measured` returns them.
    """

    def ratio(sigma, notch):
        return runs.frequency(sigma, (notch, "differential")) / runs.frequency(sigma, (notch, "common"))

    grid = np.linspace(runs.stresses[0], runs.stresses[-1], 4001)
    cost = [sum((ratio(s, n) / r - 1) ** 2 for n, r in ratios.items()) for s in grid]
    sigma = grid[int(np.argmin(cost))]
    print(
        f"\none σ for a/b of Fig. 5(c): {sigma / 1e6:.0f} MPa before release; a/b (Fig. 5(c)): "
        + ", ".join(f"{n:g} µm {ratio(sigma, n):.3f} ({r:.3f})" for n, r in ratios.items())
    )
    print(
        "   unstressed a/b (Fig. 5(c)): "
        + ", ".join(f"{n:g} µm {ratio(runs.stresses[0], n):.3f} ({r:.3f})" for n, r in ratios.items())
    )


def main():
    """Run the film stresses and print the stress each measured frequency needs and the one-stress fits."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--level", default="smoke", choices=sorted(lagala2022.LEVELS))
    parser.add_argument(
        "--stresses", type=float, nargs="*", default=[0.0, 150.0, 300.0, 400.0], help="MPa, before release"
    )
    parser.add_argument("--gap", type=float, default=0.065)
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--memory-gb", type=float, default=None)
    args = parser.parse_args()
    start_output("lagala_stress", __file__, args.threads, args.memory_gb)

    runs = run_stresses(args.level, args.gap, np.array(args.stresses) * 1e6)
    target, ratios = measured()
    print_stress_per_frequency(runs, target)
    print_one_stress(runs, "the 10 µm notch's a and b (the paper's device)", list(target), target)
    print_ratio_stress(runs, ratios)


if __name__ == "__main__":
    main()
