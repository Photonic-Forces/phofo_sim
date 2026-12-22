"""The hole readings of paper/measured.json (written by paper_panels.py), shared by geometry_figures.py and
taper_fits.py: each SEM's or figure's holes about its own centre hole, and the rescale of Weaver's Fig. 1d."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from phofo_sim.benchmarks import weaver2024 as W

HERE = Path(__file__).resolve().parent
MEASURED = HERE / "paper" / "measured.json"
MIRROR_PERIOD_NM = W.WAVEGUIDE[0] * 1e3  # Table S1's waveguide period, nm
FIG1D_OUTER = 7  # Fig. 1d has no scale bar: its spacings from this index out (7 and 8 a side) are put at 490 nm


def load_measured() -> dict:
    """paper/measured.json."""
    return json.loads(MEASURED.read_text(encoding="utf-8"))


def sem_holes(measured: dict, key: str) -> dict[str, np.ndarray]:
    """The holes of van Thiel's SEM ("vanthiel_fig1a") or of Weaver's Fig. 1d ("weaver_fig1d") about its centre hole.

    Parameters
    ----------
    measured : dict
        paper/measured.json (`load_measured`).
    key : {"vanthiel_fig1a", "weaver_fig1d"}
        The reading.

    Returns
    -------
    dict of str to numpy.ndarray
        "index" from the centre hole (negative on the block's side), "x" the centre (µm) from the centre hole's,
        "spacing" to the next hole towards the centre (nm; nan at the centre), "along" and "across" the hole's axes
        (nm).
    """
    m = measured[key]
    pixels = m["hole_x_px"] if key == "vanthiel_fig1a" else m["y_px"]
    pos = np.array(pixels) * m["nm_per_px"] / 1e3
    c = m["centre_index"]
    idx = np.arange(len(pos)) - c
    pos = pos - pos[c]
    spacing = np.full(len(pos), np.nan)
    for i in range(len(pos)):
        if idx[i] > 0:
            spacing[i] = pos[i] - pos[i - 1]
        elif idx[i] < 0:
            spacing[i] = pos[i + 1] - pos[i]
    return dict(
        index=idx,
        x=pos,
        spacing=spacing * 1e3,
        along=np.array(m["along_nm"], float),
        across=np.array(m["across_nm"], float),
    )


def fig1d_rescale(holes: dict[str, np.ndarray]) -> float:
    """The factor that puts the mean of Fig. 1d's outer spacings (`FIG1D_OUTER` out) at `MIRROR_PERIOD_NM`.

    Parameters
    ----------
    holes : dict
        ``sem_holes(measured, "weaver_fig1d")``.
    """
    return MIRROR_PERIOD_NM / np.nanmean(holes["spacing"][np.abs(holes["index"]) >= FIG1D_OUTER])
