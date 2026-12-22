"""Which taper profile do Weaver's holes follow? Fit the published taper families to the measured spacings.

Data: the spacings outward from the cavity's centre hole, both sides averaged, from van Thiel's SEM and from
Weaver's Fig. 1d (paper/measured.json, read by readings.py). The mirror period is fixed at Table S1's 490 nm.
Families (BENCHMARK_DATA.md, "Defect tapers"):

- linear: a straight ramp in period over n_t transition holes after n_d defect spacings (the beam's taper until
  16 December 2026);
- chan: phofo_sim's Chan 2012 reconstruction, a cubic smoothstep sharpened by eta (`nanobeam_designs.chan_holes`),
  the model's taper since (`weaver2024.taper()`);
- quadratic: a(k) = a_d + (a_m - a_d) (k / n)^2, flat from k = n (zipper / Balram style, on a hole);
- gaussian: a(k) = a_d + (a_m - a_d) exp(-9 (k - n)^2 / (2 n^2)), flat from k = n (Kersul / Chen).

Here k is the index of a spacing (1 = from the centre hole to the next), each spacing's period taken at its
midpoint, k - 1/2, for the quadratic and Gaussian. Prints the best fit of each, with a warning where it ends on the
edge of its search, and writes figures/taper_fits.png.

Run from the repository root, after paper_panels.py::

    python -X utf8 validation/piezo_devices/weaver_geometry/taper_fits.py

The review is in README.md next to this script ("Taper profile").
"""

from __future__ import annotations

import dataclasses
import sys
from itertools import product
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))  # the repository root: phofo_sim

import matplotlib  # noqa: E402
import numpy as np  # noqa: E402
from readings import MIRROR_PERIOD_NM, fig1d_rescale, load_measured, sem_holes  # noqa: E402
from scipy.optimize import minimize_scalar  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from phofo_sim.benchmarks import weaver2024 as W  # noqa: E402
from phofo_sim.geom.nanobeam_designs import chan_holes  # noqa: E402

HERE = Path(__file__).resolve().parent
A_M = MIRROR_PERIOD_NM
K = np.arange(1, 10)  # spacings 1..9 outward
A_D_BOUNDS = (330.0, 400.0)  # nm, the search for the defect period
GRIDS = {  # each family's other parameters, searched on these grids
    "linear": dict(n_d=range(1, 4), n_t=range(1, 9)),
    "chan": dict(m=range(4, 11), eta=np.arange(0.6, 2.01, 0.1)),
    "bell": dict(n=np.arange(3.0, 10.01, 0.25)),
}
LEAST = {"n_d": 1}  # a grid's natural least value: no defect spacing at all is not a defect
EXTRA_HOLES = 10  # holes past the taper in `chan`: enough for the 9 spacings of K


def on_edge(name: str, value: float, grid: dict) -> bool:
    """Whether a fitted parameter sits on an edge of its search that is not its natural least value."""
    if name == "a_d":
        return min(abs(value - b) for b in A_D_BOUNDS) < 0.5
    values = list(grid[name])
    ends = [v for v in (min(values), max(values)) if v != LEAST.get(name)]
    return bool(np.isclose(value, ends).any())


def measured() -> dict[str, np.ndarray]:
    """The mean spacing at each k of `K`, both sides averaged (nm): van Thiel's SEM, and Fig. 1d rescaled."""
    readings = load_measured()
    out = {}
    for key, label in (("vanthiel_fig1a", "van Thiel SEM"), ("weaver_fig1d", "Weaver Fig. 1d")):
        holes = sem_holes(readings, key)
        idx, sp = holes["index"], holes["spacing"]
        if key == "weaver_fig1d":  # no scale bar: put its outer spacings at 490
            sp = sp * fig1d_rescale(holes)
        out[label] = np.array([np.nanmean(sp[np.abs(idx) == k]) if np.any(np.abs(idx) == k) else np.nan for k in K])
    return out


def linear(a_d: float, n_d: int, n_t: int) -> np.ndarray:
    s = np.full(len(K), A_M)
    for i, k in enumerate(K):
        if k <= n_d:
            s[i] = a_d
        elif k <= n_d + n_t:
            s[i] = a_d + (k - n_d) / (n_t + 1) * (A_M - a_d)
    return s


def chan(a_d: float, m: int, eta: float) -> np.ndarray:
    """The spacings of `weaver2024.taper()` with the defect period `a_d` (nm), `m` tapering holes and `eta`."""
    design = dataclasses.replace(
        W.taper(), cavity_period=a_d / 1e3, tapering_holes=m, total_holes=m + EXTRA_HOLES, eta=eta
    )
    pos = chan_holes(design)["pos_list"]
    return np.diff(pos)[: len(K)] * 1e3


def bell(kind: str, a_d: float, n: float) -> np.ndarray:
    k = np.minimum(K - 0.5, n)
    f = (k / n) ** 2 if kind == "quadratic" else np.exp(-9 * (k - n) ** 2 / (2 * n**2))
    return a_d + (A_M - a_d) * f


def fit(data: np.ndarray, family: str):
    """The best fit of `family` to `data`: (rms in nm, parameters, curve), and a warning if it is on an edge."""
    ok = np.isfinite(data)

    def rms(s):
        return float(np.sqrt(np.mean((s[ok] - data[ok]) ** 2)))

    def curves():  # (parameters, curve of a_d) for each point of the family's grid
        if family == "linear":
            for n_d, n_t in product(*GRIDS["linear"].values()):
                yield (n_d, n_t), lambda a, n_d=n_d, n_t=n_t: linear(a, n_d, n_t)
        elif family == "chan":
            for m, eta in product(*GRIDS["chan"].values()):
                yield (m, round(float(eta), 2)), lambda a, m=m, eta=eta: chan(a, m, eta)
        else:
            for n in GRIDS["bell"]["n"]:
                yield (float(n),), lambda a, n=n: bell(family, a, n)

    best = (np.inf, None, None)
    for params, curve in curves():
        r = minimize_scalar(lambda a: rms(curve(a)), bounds=A_D_BOUNDS, method="bounded")
        if r.fun < best[0]:
            best = (r.fun, (round(float(r.x), 1), *params), curve(r.x))
    grid = GRIDS["bell" if family in ("quadratic", "gaussian") else family]
    edges = [name for name, value in zip(("a_d", *grid), best[1], strict=True) if on_edge(name, value, grid)]
    if edges:
        print(f"  warning: the {family} fit ends on the edge of its search in {', '.join(edges)}")
    return best


def main() -> None:
    data = measured()
    names = {"linear": "linear (a_d, n_d, n_t)", "chan": "Chan smoothstep (a_d, M, eta)",
             "quadratic": "quadratic (a_d, n)", "gaussian": "Gaussian (a_d, n)"}  # fmt: skip
    model = linear(372.0, 2, 3)  # the beam's taper until 16 December 2026
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.2), sharey=True)
    for ax, (label, d) in zip(axes, data.items(), strict=True):
        ax.plot(K, d, "ks", mfc="none", ms=8, label=f"{label} (both sides averaged)")
        ok = np.isfinite(d)
        ax.plot(
            K,
            model,
            "k--",
            lw=0.8,
            label=f"linear taper until 16 Dec: rms {np.sqrt(np.mean((model[ok] - d[ok]) ** 2)):.1f} nm",
        )
        print(label, "data:", np.round(d, 1))
        for family in names:
            r, params, curve = fit(d, family)
            print(f"  {names[family]:32s} rms {r:5.1f} nm  {params}  -> {np.round(curve, 0)}")
            ax.plot(K, curve, "o-", ms=3, lw=1, label=f"{family} {params}: rms {r:.1f}")
        ax.set_title(label)
        ax.set_xlabel("spacing index from the centre hole")
        ax.legend(fontsize=7)
        ax.grid(alpha=0.3)
    axes[0].set_ylabel("spacing (nm)")
    fig.tight_layout()
    (HERE / "figures").mkdir(exist_ok=True)
    fig.savefig(HERE / "figures" / "taper_fits.png", dpi=180)


if __name__ == "__main__":
    main()
