"""The MHz modes of the zipper of Chan et al., Opt. Express 17, 3802 (2009), released, against its Table 1.

The zipper is released from its film stress. See VALIDATION.md, "Chan 2009 zipper: the MHz modes under 1 GPa".

Two silicon nitride beams, 700 nm wide and 400 nm thick, 100 nm apart, each with 55 holes (267 nm along the beam,
400 nm across; rectangles, which is what the paper's filling fraction of 25.4% says), period 600 nm, graded to 90%
over the central 15 holes; "clamped at both ends using fixed boundary conditions at the far ends of the clamping
pads". Material: ρ = 3100 kg/m³, Y = 290 GPa, internal tensile stress 1 GPa. Table 1: 18 frequencies from 5.95 to
168 MHz (simulated), in common (c) and differential (d) pairs: out of plane (v), in plane (h), twisting (t) and
compression (c).

What the paper does not give, and this script has to choose:

- the size of the clamping pads. Its Fig. 9 draws them: a rectangle across both beams, about twice as wide as
  the pair of beams and about 0.06 to 0.085 of the beam's length long. Here 3 µm wide and 2 µm long (PAD_WIDTH,
  PAD_LENGTH), read off that figure to a few tenths of a µm
- what l = 36 µm spans: here the beams between the pads (BEAM_LENGTH), the holes centred on them
- Poisson's ratio: NU = 0.23
- how the stress entered their model: here as a film stress of 1 GPa, released on the structure (mechanics.release)
- how the period is graded, and whether the holes shrink with it: here a_m (0.9 + 0.1 (j/7)²) for hole j from
  the centre, the holes kept at their size

What came out (17 November 2026): Table 1 is not reproduced, and not because of these choices. Its compression
mode, 78.6 MHz, hardly feels the stress or the pads, and lies below what two beams of this length, Young's modulus
and density can have at all (part 3). The table of variants (part 2) shows what each choice does.

One octant is modelled (mirror planes x = 0, z = 0, and y = 0 through the middle of the gap), the nitride only. The
class of the plane y = 0 separates the pair: "symmetric" holds the differential in-plane modes (the beams move
against each other) and the common out-of-plane and compression modes.

About fifteen minutes on an office computer (4 threads). It writes what it prints to
validation/prestress/results/chan2009_zipper_<arguments>_<computer>_<date>.txt.

Run from the repository root, in the phofo_sim conda environment::

    python validation/prestress/run_chan2009_zipper.py
"""

import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tests"))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # validation/: run_output

import conftest  # noqa: E402, F401  (it puts the package on the path)
import zippers  # noqa: E402  (this folder: the geometry, shared with run_chan2009_coupling.py)
from run_output import start_output  # noqa: E402
from zippers import CHAN2009, table_1, zipper  # noqa: E402

D = CHAN2009  # the choices of the docstring are in zippers.CHAN2009
PERIOD, WIDTH, HOLE_X, HOLE_Y, GAP = D.period, D.width, D.hole_x, D.hole_y, D.gap  # µm (p. 3808, 3812)
E, RHO, FILM, NU = D.modulus, D.density, D.film, D.nu  # Pa, kg/m³, Pa; ν not in the paper
BEAM_LENGTH, PAD_LENGTH, PAD_WIDTH = D.beam_length, D.pad_length, D.pad_width  # µm; the pad read off Fig. 9
ORDER, SIZE = 2, 0.12  # element order and size (µm)

# Table 1, MHz
PAPER = {
    "v1c": 5.95,
    "v1d": 6.15,
    "v2c": 12.3,
    "v2d": 12.7,
    "v3c": 19.2,
    "v3d": 20.0,
    "h1d": 7.91,
    "h1c": 7.94,
    "h2d": 18.2,
    "h2c": 18.3,
    "h3d": 31.8,
    "h3c": 32.0,
    "h9d": 167.7,
    "h9c": 168.0,
    "t1d": 41.0,
    "t1c": 41.1,
    "c1c": 78.6,
    "c1d": 79.4,
}


def solve(prestressed=True, order=ORDER, size=SIZE, holes=True, **changes):
    """A zipper, its release and its Table 1 modes.

    Parameters
    ----------
    prestressed : bool, default True
        Release the film stress on the zipper; False: no stress.
    order : int, default ORDER
        The element order.
    size : float, default SIZE
        The element size, in µm.
    holes : bool, default True
        False: solid beams.
    **changes
        Changes to the Design (beam_length, pad_length, pad_width, modulus, nu, film).

    Returns
    -------
    model : Model
        The nitride of the zipper.
    released : Release or None
        Its release; None when not `prestressed`.
    modes : dict of str to tuple
        The modes by their Table 1 labels, as `zippers.table_1` gives them.
    """
    return zippers.solve(D._replace(**changes), prestressed=prestressed, order=order, size=size, holes=holes)


def differences(modes):
    """The relative difference of each mode found from Table 1.

    Parameters
    ----------
    modes : dict of str to tuple
        The modes by their Table 1 labels, as `zippers.table_1` gives them.

    Returns
    -------
    ndarray of float
        The difference f / f_paper - 1 for each label of PAPER that is in `modes`, in PAPER's order.
    """
    return np.array([modes[label][0] / (PAPER[label] * 1e6) - 1 for label in PAPER if label in modes])


def base_case():
    """Part 1: print the released zipper's modes against Table 1, with and without the stress.

    Returns
    -------
    dict of str to tuple
        The released zipper's modes by their Table 1 labels, as `zippers.table_1` gives them.
    """
    from ngsolve import IfPos, Integrate, x

    print(
        f"1. The zipper released from {FILM / 1e9:g} GPa: beams {BEAM_LENGTH:g} µm, pads {PAD_LENGTH:g} µm long and "
        f"{PAD_WIDTH:g} µm wide, Y = {E / 1e9:g} GPa, ν = {NU}; order {ORDER}, element size {SIZE} µm"
    )
    started = time.perf_counter()
    model, released, modes = solve()
    _, _, plain = solve(prestressed=False)
    centres, array_end = zippers.hole_centres(D)
    # the two beams without their pads, as the paper's m_u: 8 octants of the nitride up to the beam's end
    beams = 8 * RHO * Integrate(IfPos(BEAM_LENGTH / 2 - x, 1.0, 0.0), model.mesh, order=4) * 1e-18  # kg
    print(f"   {model.mesh.ne:,} elements, {released.info['unknowns']:,} unknowns; holes up to x = {array_end:.3f} µm")
    print("   " + released.table().replace("\n", "\n   "))
    web, rail = (centres[10] + centres[11]) / 2, centres[10]  # between two holes; beside a hole
    y_mid, y_rail = GAP / 2 + WIDTH / 2, GAP / 2 + 0.075
    print(
        f"   σ_xx in the web between two holes {released.stress_at((web, y_mid, 0.05))[0] / 1e6:.0f} MPa, in the rail "
        f"beside a hole {released.stress_at((rail, y_rail, 0.05))[0] / 1e6:.0f} MPa"
    )
    print(f"   mass of the two beams {beams * 1e15:.1f} pg (paper: m_u = 43 pg, which is 55 periods of 600 nm: 33 µm)")
    header = ("mode", "paper (MHz)", "released", "difference", "D_Q", "no stress", "difference")
    print("   {:>5} {:>11} {:>9} {:>10} {:>6} {:>10} {:>10}".format(*header))
    for label, published in PAPER.items():
        ours, without = modes.get(label), plain.get(label)
        line = f"   {label:>5} {published:>11.2f} "
        if ours:
            line += f"{ours[0] / 1e6:>9.3f} {ours[0] / (published * 1e6) - 1:>+10.1%} {ours[1]:>6.2f} "
        else:
            line += f"{'not found':>27} "
        if without:
            line += f"{without[0] / 1e6:>10.3f} {without[0] / (published * 1e6) - 1:>+10.1%}"
        else:
            line += f"{'not found':>21}"
        print(line)
    d = differences(modes)
    print(
        f"   released: mean {d.mean():+.1%}, largest {np.abs(d).max():.1%} over {len(d)} modes; "
        f"without stress: mean {differences(plain).mean():+.1%} ({time.perf_counter() - started:.0f} s)"
    )
    others = sorted(set(modes) - set(PAPER), key=lambda label: modes[label][0])
    print("   other modes found: " + ", ".join(f"{label} {modes[label][0] / 1e6:.2f}" for label in others))
    return modes


def variants(base):
    """Part 2: print what each choice does, one line per change, against Table 1.

    Parameters
    ----------
    base : dict of str to tuple
        The modes of part 1 (`base_case`), shown as the first line.
    """
    print("\n2. What the choices do: each line changes one of them; frequencies in MHz, differences over all 18 modes")
    shown = ("v1c", "v1d", "v3c", "h1d", "h1c", "h3d", "h9d", "t1d", "c1c", "c1d")
    print(f"   {'':47} " + " ".join(f"{label:>6}" for label in shown) + f" {'mean':>7} {'largest':>8}")
    print(f"   {'Table 1':47} " + " ".join(f"{PAPER[label]:>6.2f}" for label in shown))

    def line(name, modes):
        d = differences(modes)
        values = " ".join(f"{modes[label][0] / 1e6:>6.2f}" if label in modes else f"{'-':>6}" for label in shown)
        print(f"   {name:47} {values} {d.mean():>+7.1%} {np.abs(d).max():>8.1%}", flush=True)

    line("as above", base)
    cases = {
        "order 3": dict(order=3),
        "element size 0.08 µm": dict(size=0.08),
        "ν = 0.27": dict(nu=0.27),
        "pads 1 µm long, 1.5 µm wide": dict(pad_length=1.0, pad_width=2 * WIDTH + GAP),
        "pads 3 µm long": dict(pad_length=3.0),
        "pads 5 µm long": dict(pad_length=5.0),
        "no pads: each beam clamped at its end": dict(pad_length=0.0),
        "36 µm with the pads: beams 32.44, pads 1.78 µm": dict(
            beam_length=None, pad_length=18.0 - zippers.hole_centres(D)[1]
        ),
        "Y = 250 GPa (a common library value)": dict(modulus=250e9),
        "Y = 145 GPa (half)": dict(modulus=145e9),
    }
    for name, changes in cases.items():
        line(name, solve(**changes)[2])
    model = zipper()
    line("1 GPa along x everywhere, not released", table_1(model, (FILM, 0, 0, 0, 0, 0)))
    line("1 GPa in x and y, not released", table_1(model, (FILM, FILM, 0, 0, 0, 0)))


def compression_mode():
    """Part 3: print the lowest compression mode that beams of this length, Y and ρ can have, against Table 1's."""
    print("\n3. The compression mode, which the stress and the pads hardly change")
    length = BEAM_LENGTH * 1e-6
    solid = np.sqrt(E / RHO) / (2 * length)
    rails = (WIDTH - HOLE_Y) / WIDTH  # the part of the section that the holes leave, at a hole
    filling = HOLE_X * HOLE_Y / (PERIOD * WIDTH)
    lowest = solid * np.sqrt(rails / (1 - filling))
    # the first mode of a clamped beam: (βl)² = 4.730² = 22.373, radius of gyration w / √12
    in_plane = 22.373 / (2 * np.pi * length**2) * np.sqrt(E / RHO) * WIDTH * 1e-6 / np.sqrt(12)
    modes = solve(prestressed=False, pad_length=0.0, holes=False)[2]
    print(
        f"   solid beams without stress or pads, {BEAM_LENGTH:g} µm: c1 {modes['c1c'][0] / 1e6:.2f} MHz for "
        f"√(Y/ρ) / 2l = {solid / 1e6:.2f} MHz; h1 {modes['h1c'][0] / 1e6:.3f} MHz for the clamped beam's "
        f"{in_plane / 1e6:.3f} MHz"
    )
    print(
        f"   with holes the beam is softer along x, but not softer than its two rails alone ({rails:.3f} of the "
        f"section) carrying all its mass ({1 - filling:.3f}): c1 > {lowest / 1e6:.1f} MHz"
    )
    print(
        f"   Table 1: c1c = {PAPER['c1c']} MHz. With Y = {E / 1e9:g} GPa and ρ = {RHO:g} kg/m³ that needs beams of "
        f"{BEAM_LENGTH * lowest / (PAPER['c1c'] * 1e6):.0f} µm or longer; with l = {BEAM_LENGTH:g} µm, Y below "
        f"{E / 1e9 * (PAPER['c1c'] * 1e6 / lowest) ** 2:.0f} GPa"
    )


if __name__ == "__main__":
    start_output("chan2009_zipper", __file__)
    variants(base_case())
    compression_mode()
