"""Which cross-section, if any, gives Chan 2009's twisting and compression modes together.

See VALIDATION.md, "Chan 2009 zipper: the cross-section and the labels".

The ratio of the twisting to the compression mode, t1 / c1, does not depend on the beam's length, Young's modulus or
density, only on ν and the shape of the cross-section: for a uniform beam t1 / c1 = √(G J / (E I_p)). Table 1 has
0.520 and the stated beams 0.452 (run_chan2009_zipper.py), which ν alone could only close at ν ≈ −0.07. So this
script changes the cross-section of the beams, one dimension at a time, released from 1 GPa as before, and prints
t1 / c1, the mass of the two beams (the paper's m_u is 43 pg), the splitting of the t1 and c1 pairs (Table 1: 0.1
and 0.8 MHz) and the modes of Table 1.

Part 2 lists every mode of the stated beams between 30 and 120 MHz, with its splitting, against Table 1's t1 and c1:
the other candidates for what the paper labels twisting and compression.

Part 3 (``--fitted``) solves each of nine cross-sections unstressed (f0) and released from 1 GPa (f1) and fits
f² = s f0² + S (f1² − f0²) to all 18 modes of Table 1, with S the film stress in GPa and s = Y / 290 GPa: once with Y
fixed at 290 GPa and once with Y fitted. f² is linear in the stress, and the released stress does not depend on Y,
so two solves give every stress and every Y. It prints t1/c1, the mass, the fits, their rms and the spread of each
family (VALIDATION.md, "Chan 2009 zipper: the cross-section and the labels", the run of 17 December 2026). About 75 s a
cross-section on 4 threads, 12 minutes in all, under 1 GB.

Parts 1 and 2 take about seven minutes on an office computer (4 threads). It writes what it prints to
validation/prestress/results/chan2009_cross_section_<arguments>_<computer>_<date>.txt.

Run from the repository root, in the phofo_sim conda environment::

    python validation/prestress/run_chan2009_cross_section.py
    python validation/prestress/run_chan2009_cross_section.py "Y 250"     # only the cases whose name has these words
    python validation/prestress/run_chan2009_cross_section.py --fitted    # part 3 only (add words to run only some)
"""

import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tests"))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # validation/: run_output

import conftest  # noqa: E402, F401  (it puts the package on the path)
import zippers  # noqa: E402
from run_chan2009_zipper import PAPER, differences  # noqa: E402
from run_output import start_output  # noqa: E402
from zippers import CHAN2009 as D  # noqa: E402

SHOWN = ("v1c", "h1d", "h3d", "h9d", "t1d", "t1c", "c1c", "c1d")
PAPER_RATIO = (PAPER["t1d"] + PAPER["t1c"]) / (PAPER["c1c"] + PAPER["c1d"])


def _f(modes, label):
    return modes[label][0] if label in modes else np.nan  # nan: not in the window that table_1 searches


def ratio(modes):
    """The ratio t1 / c1 of the twisting to the compression mode, each the mean of its pair.

    Parameters
    ----------
    modes : dict of str to tuple
        The modes by their Table 1 labels, as `zippers.table_1` gives them.

    Returns
    -------
    float
        The ratio t1 / c1; nan when a mode is not in the window that table_1 searches.
    """
    return (_f(modes, "t1d") + _f(modes, "t1c")) / (_f(modes, "c1c") + _f(modes, "c1d"))


def split(modes, kind):
    """The splitting of a pair of modes: the common against the differential one.

    Parameters
    ----------
    modes : dict of str to tuple
        The modes by their Table 1 labels, as `zippers.table_1` gives them.
    kind : str
        The pair without its last letter, e.g. "t1" or "c1".

    Returns
    -------
    float
        |f_c - f_d| in MHz; nan when a mode is not in the window that table_1 searches.
    """
    return abs(_f(modes, f"{kind}c") - _f(modes, f"{kind}d")) / 1e6


def cross_sections(only=()):
    """Part 1: change the cross-section one dimension at a time and print t1 / c1, the mass and the modes.

    Each case is released from its film stress (1 GPa unless the case says otherwise).

    Parameters
    ----------
    only : sequence of str, default ()
        Run only the cases whose name has one of these words; empty: every case.
    """
    print("1. The cross-section, one dimension at a time; released from 1 GPa; frequencies in MHz")
    head = " ".join(f"{label:>6}" for label in SHOWN)
    print(f"   {'':34} {'t1/c1':>6} {'mass':>6} {'t1 sp':>6} {'c1 sp':>6} {head} {'mean':>7} {'largest':>8}")
    paper = " ".join(f"{PAPER[label]:>6.2f}" for label in SHOWN)
    print(f"   {'Table 1':34} {PAPER_RATIO:>6.3f} {43.0:>6.1f} {0.1:>6.2f} {0.8:>6.2f} {paper}")
    cases = {
        "as stated: w 700, t 400, holes 267 × 400": {},
        "t 300 nm": dict(thickness=0.3),
        "t 500 nm": dict(thickness=0.5),
        "w 600 nm (rails 100 nm)": dict(width=0.6),
        "w 800 nm (rails 200 nm)": dict(width=0.8),
        "holes 500 across (rails 100 nm)": dict(hole_y=0.5),
        "holes 300 across (rails 200 nm)": dict(hole_y=0.3),
        "holes 350 along": dict(hole_x=0.35),
        "holes 350 along, 500 across": dict(hole_x=0.35, hole_y=0.5),
        "holes 450 across (rails 125 nm)": dict(hole_y=0.45),
        "holes 550 across (rails 75 nm)": dict(hole_y=0.55),
        "holes 500 across, t 450 nm": dict(hole_y=0.5, thickness=0.45),
        "holes 500 across, 230 along": dict(hole_y=0.5, hole_x=0.23),
        "holes 550 across, Y 250 GPa": dict(hole_y=0.55, modulus=250e9),
        "holes 550 across, Y 250 GPa, 1.2 GPa": dict(hole_y=0.55, modulus=250e9, film=1.2e9),
        "holes 550 across, Y 250 GPa, 1.4 GPa": dict(hole_y=0.55, modulus=250e9, film=1.4e9),
    }
    for name, changes in cases.items():
        if only and not any(word in name for word in only):
            continue
        started = time.perf_counter()
        design = D._replace(**changes)
        _, _, modes = zippers.solve(design)
        values = " ".join(f"{modes[label][0] / 1e6:>6.2f}" if label in modes else f"{'-':>6}" for label in SHOWN)
        d = differences(modes)
        print(
            f"   {name:34} {ratio(modes):>6.3f} {zippers.beams_mass(design) * 1e15:>6.1f} {split(modes, 't1'):>6.2f} "
            f"{split(modes, 'c1'):>6.2f} {values} {d.mean():>+7.1%} {np.abs(d).max():>8.1%} "
            f"({time.perf_counter() - started:.0f} s)",
            flush=True,
        )


def spectrum():
    """Part 2: print every mode pair of the stated beams from 30 to 120 MHz, against Table 1's t1 and c1."""
    print("\n2. Every mode of the stated beams from 30 to 120 MHz, released from 1 GPa")
    _, _, modes = zippers.solve(D)
    pairs = {}
    for label, (f, _, _) in modes.items():
        if 30e6 <= f <= 120e6:
            pairs.setdefault(label[:-1], {})[label[-1]] = f
    print(f"   {'pair':>5} {'c (MHz)':>8} {'d (MHz)':>8} {'split':>6} {'mean / t1':>10} {'mean / c1':>10}")
    t1, c1 = (PAPER["t1d"] + PAPER["t1c"]) / 2, (PAPER["c1c"] + PAPER["c1d"]) / 2
    h3 = (modes["h3d"][0] + modes["h3c"][0]) / 2e6 / ((PAPER["h3d"] + PAPER["h3c"]) / 2)  # ours / Table 1 for h3
    for kind, pair in sorted(pairs.items(), key=lambda item: min(item[1].values())):
        c, d = pair.get("c"), pair.get("d")
        mean = np.mean([v for v in (c, d) if v]) / 1e6
        cells = [f"{v / 1e6:>8.2f}" if v else f"{'-':>8}" for v in (c, d)]
        gap = f"{abs(c - d) / 1e6:>6.2f}" if c and d else f"{'-':>6}"
        print(f"   {kind:>5} {cells[0]} {cells[1]} {gap} {mean / t1:>10.3f} {mean / c1:>10.3f}")
    print(
        f"   Table 1: t1 {t1:.2f} MHz (split 0.1), c1 {c1:.2f} MHz (split 0.8); h3 here is {h3:.3f} times Table 1's, "
        "so a mode of the paper's model sits at about this run's frequency divided by that"
    )


FITTED = {
    "as stated: rails 150 nm": {},
    "holes 500 across (rails 100)": dict(hole_y=0.50),
    "holes 550 across (rails 75)": dict(hole_y=0.55),
    "holes 600 across (rails 50)": dict(hole_y=0.60),
    "t 550 nm": dict(thickness=0.55),
    "t 650 nm": dict(thickness=0.65),
    "w 600 nm (rails 100)": dict(width=0.60),
    "w 550 nm (rails 75)": dict(width=0.55),
    "holes 200 along": dict(hole_x=0.20),
}
FAMILIES = {"flexural": "vh", "twisting": "t", "compression": "c"}
STATED_MODULUS = 290.0  # GPa, the paper's Y (zippers.CHAN2009)


def fit(f0, f1, free_modulus):
    """Fit f² = s f0² + S (f1² − f0²) to Table 1, least squares on f / f_paper − 1.

    Parameters
    ----------
    f0, f1 : dict of str to float
        The frequencies (MHz) by Table 1 label, unstressed and released from 1 GPa.
    free_modulus : bool
        Fit s = Y / 290 GPa as well; otherwise s = 1.

    Returns
    -------
    tuple
        (s, S, residuals): S in GPa, the residuals f / f_paper − 1 in PAPER's order.
    """
    labels = list(PAPER)
    a = np.array([f0[k] for k in labels])
    b = np.array([f1[k] for k in labels])
    paper = np.array([PAPER[k] for k in labels])
    k = b**2 - a**2

    def unpacked(x):
        """(s, S) from the fitted parameters: s fixed at 1 unless the modulus is fitted."""
        return (x[0], x[1]) if free_modulus else (1.0, x[0])

    def residuals(x):
        s, stress = unpacked(x)
        return np.sqrt(np.maximum(s * a**2 + stress * k, 1e-9)) / paper - 1

    x = least_squares(residuals, [1.0, 1.0] if free_modulus else [1.0]).x
    return *unpacked(x), residuals(x)


def fitted(only=()):
    """Part 3: solve nine cross-sections unstressed and released from 1 GPa, and fit the stress and Y to Table 1.

    Parameters
    ----------
    only : sequence of str, default ()
        Run only the cases whose name has one of these words; empty: every case.
    """
    print("\n3. One dimension at a time, f² = s f0² + S (f1² − f0²) fitted to Table 1's 18 modes (s = Y / 290 GPa)")
    head = "rms   flexural     t1     c1"
    print(f"   {'':30} {'t1/c1':>6} {'mass':>5} | Y 290: {'S':>5} {head} | Y fitted: {'Y':>4} {'S':>5} {head}")
    labels = list(PAPER)
    for name, changes in FITTED.items():
        if only and not any(word in name for word in only):
            continue
        started = time.perf_counter()
        design = D._replace(**changes)
        f0, f1 = ({k: v[0] / 1e6 for k, v in zippers.solve(design, prestressed=p)[2].items()} for p in (False, True))
        missing = [k for k in labels if k not in f0 or k not in f1]
        if missing:
            print(f"   {name:30} modes not found: {missing}")
            continue
        out = f"   {name:30} {(f1['t1d'] + f1['t1c']) / (f1['c1c'] + f1['c1d']):>6.3f} "
        out += f"{zippers.beams_mass(design) * 1e15:>5.1f} |"
        for free in (False, True):
            s, stress, r = fit(f0, f1, free)
            family = {fam: r[[i for i, k in enumerate(labels) if k[0] in letters]] for fam, letters in FAMILIES.items()}
            flexural = f"{family['flexural'].min():+.0%} to {family['flexural'].max():+.0%}"
            lead = f" {s * STATED_MODULUS:4.0f} {stress:5.2f}" if free else f" {stress:5.2f}"
            out += (
                f"{lead} {np.sqrt(np.mean(r**2)):5.1%} {flexural:>12} {family['twisting'].mean():+6.1%} "
                f"{family['compression'].mean():+6.1%} |"
            )
        print(f"{out} ({time.perf_counter() - started:.0f} s)", flush=True)
    print(f"   Table 1: t1/c1 {PAPER_RATIO:.3f}, m_u 43 pg")


if __name__ == "__main__":
    args = sys.argv[1:]
    start_output("chan2009_cross_section", __file__)
    if "--fitted" in args:
        fitted([word for word in args if word != "--fitted"])  # part 3 only
    else:
        only = args  # words of the case names to run, without the spectrum; none: parts 1 and 2
        if not only:
            spectrum()
        cross_sections(only)
