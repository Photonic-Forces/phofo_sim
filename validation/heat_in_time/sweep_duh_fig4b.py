"""Duh 2020 Fig. 4b: what would make our cooling block fall as theirs does? A sweep at smoke level (2 minutes).

VALIDATION.md, "A silicon nanoblock cooling on quartz". Their curve (FIG4B, read off the colours) falls 1.3-5
times faster than ours for any quartz k in their Table 1's range. Each variant here is the reduced model's impulse
response (`duh2020.impulse`, the constants at 300 K: silicon's k(T) moves the curve by about 10%), against their dots
from 0.1 to 6 ns (7 ns is at the dark end of their colour bar). Printed for each: ours at six times; A, the scale of
the start that fits best in log (their curve is A times ours); the rms of log(theirs / ours) at A = 1 and at the
best A; and the slowest time fitted over 1-6 ns (theirs: 2.0 ns).

1. The domain: the outer radius R held at 300 K, 0.3-1 µm; the quartz at 8.7 and 11.52 W/(m K); the block in oil,
   or in quartz all round.
2. The constants: the oil's k raised, silicon's ρc_p halved.
3. The time axis: theirs(t) = A ours(s t).
4. The quartz's k alone, beyond Table 1's range.

Read later the same day: their colours span their data's range, from the last dot's ΔT up, so FIG4B as labelled
is not their ΔT, and the factors found here fit that scale, not their model (VALIDATION.md, "Fig. 4b's colour
scale"; `duh2020.colour_scale`).

Run from the repository root::

    python validation/heat_in_time/sweep_duh_fig4b.py [--threads 4]

Writes validation/heat_in_time/results/sweep_duh_fig4b_smoke_<date>.txt.
"""

import argparse
import itertools
import sys
import time
from contextlib import contextmanager
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))  # the repository root: its phofo_sim first

import phofo_sim as ps  # noqa: E402
from phofo_sim.benchmarks import duh2020  # noqa: E402

LEVEL = "smoke"
SHOWN = (0.1, 0.3, 1.0, 2.5, 4.0, 6.0)  # ns
READ = [t for t in sorted(duh2020.FIG4B) if t <= 6.0]
THEIRS = np.array([duh2020.FIG4B[t] for t in READ])
TIMES = np.array(READ) * 1e-9
LATE = np.array(READ) >= 1.0


@contextmanager
def changed(outer=None, oil_k=None, si_cp=None):
    """duh2020's module constants changed for one build, and put back."""
    saved = duh2020.OUTER, dict(duh2020.OIL), dict(duh2020.SILICON)
    try:
        if outer is not None:
            duh2020.OUTER = outer
        if oil_k is not None:
            duh2020.OIL["conductivity"] = oil_k
        if si_cp is not None:
            duh2020.SILICON["heat_capacity"] = si_cp
        yield
    finally:
        duh2020.OUTER = saved[0]
        duh2020.OIL.update(saved[1])
        duh2020.SILICON.update(saved[2])


def cooling(k_quartz, around="oil", scale=1.0, **constants):
    """Ours at TIMES * scale: the block's mean rise after an impulse of the warm start's heat."""
    order = duh2020.LEVELS[LEVEL]["order"]
    with changed(**constants):
        model = duh2020.build(LEVEL, k_quartz=k_quartz)
        if around == "quartz":
            model.materials["oil"] = duh2020.quartz(k_quartz)
        return duh2020.impulse(model, TIMES * scale, order=order)[0]


def row(label, ours):
    """One line: ours at SHOWN, the best A, the rms at A = 1 and at the best A, the slowest time over 1-6 ns."""
    ratio = np.log(THEIRS / ours)
    tau = -1 / np.polyfit(TIMES[LATE], np.log(ours[LATE]), 1)[0]
    fit = np.sqrt(np.mean((ratio - ratio.mean()) ** 2))
    values = " ".join(f"{ours[READ.index(t)]:>6.0f}" for t in SHOWN)
    return (
        f"{label:>34} | {values} | {np.exp(ratio.mean()):.2f} {np.sqrt(np.mean(ratio**2)):>8.3f} {fit:>6.3f}"
        f" {tau * 1e9:>6.2f} ns"
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()
    ps.limit_threads(args.threads)
    start, lines = time.time(), []

    def say(text):
        print(text, flush=True)
        lines.append(text)

    head = f"{'':>34} | " + " ".join(f"{t:>6g}" for t in SHOWN) + " |    A  rms(A=1) rms(A)  τ 1-6 ns"
    tau = -1 / np.polyfit(TIMES[LATE], np.log(THEIRS[LATE]), 1)[0]
    say(
        f"{'theirs (Fig. 4b)':>34} | "
        + " ".join(f"{duh2020.FIG4B[t]:>6.0f}" for t in SHOWN)
        + f" | τ {tau * 1e9:.2f} ns"
    )
    say("\n1. The domain: R held at 300 K; the quartz's k; the block in oil or in quartz all round")
    say(head)
    for outer, k, around in itertools.product((0.3, 0.4, 0.5, 0.7, 1.0), (8.7, 11.52), ("oil", "quartz")):
        say(row(f"R {outer:g} µm, k_q {k:g}, in {around}", cooling(k, around, outer=outer)))
    say("\n2. The constants (R = 1 µm)")
    say(head)
    for k in (8.7, 11.52):
        for label, constants in (
            ("Table 1", {}),
            ("oil k 0.5", dict(oil_k=0.5)),
            ("oil k 1.4", dict(oil_k=1.4)),
            ("Si c_p 356 (halved)", dict(si_cp=356.0)),
            ("oil k 1.4, Si c_p 356", dict(oil_k=1.4, si_cp=356.0)),
        ):
            say(row(f"k_q {k:g}, {label}", cooling(k, **constants)))
    say("\n3. The time axis: theirs(t) = A ours(s t), Table 1's constants (R = 1 µm)")
    say(head)
    for k in (8.7, 11.52):
        for s in np.arange(1.0, 4.01, 0.25):
            say(row(f"k_q {k:g}, s {s:.2f}", cooling(k, scale=s)))
    say("\n4. The quartz's k alone (R = 1 µm, in oil)")
    say(head)
    for k in (14.0, 17.4, 20.0, 23.0, 26.0, 30.0):
        say(row(f"k_q {k:g}", cooling(k)))
    say(f"\n{time.time() - start:.0f} s")
    results = Path(__file__).parent / "results"
    results.mkdir(exist_ok=True)
    out = results / f"sweep_duh_fig4b_{LEVEL}_{time.strftime('%Y%m%d_%H%M')}.txt"
    out.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"written to {out}")


if __name__ == "__main__":
    main()
