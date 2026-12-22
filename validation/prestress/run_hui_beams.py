r"""Hui et al., Microsyst. Nanoeng. 12, 132 (2026): SOI cantilevers and microbridges lifted by their buried oxide.

Their wafer is 1.0 µm of silicon on 3.0 µm of thermal oxide (Smart Cut), released in 49% HF. Their own model of the
wafer's process leaves the oxide at about −380 MPa and the device layer nearly unstressed; the oxide, pushing out at
the edge of what the undercut leaves, bends the released silicon up. They measured (confocal profilometer, five
samples each, Supplementary Tables S1 to S3):

- cantilevers 10 to 65 µm long, the tip lift rising linearly with length (75 nm at 10 µm, 226 nm at 65 µm), and
  26 nm at the root, whatever the length; 15 µm of undercut at the root;
- microbridges 50 to 180 µm long, not buckled, the lift at the centre 118 to 474 nm; 20 µm of undercut.

Here the oxide carries −380 MPa before release (La Gala's wafer and Iwase's, VALIDATION.md; here also the paper's
own), the device layer nothing of its own, and nothing is fitted. The lift is u_z at mid-thickness against a point
on the bonded device layer beyond the undercut, as their profiles are drawn against the unreleased surface.

The geometry, from their Fig. 6 (main text and Supplementary Information give no widths; read off the images in
pixels, the scale bars and the labelled undercut disagreeing by up to a factor 1.9 for the cantilevers):

- a microbridge is the strip of device layer between two slots etched through it, each slot as long as the
  bridge, the undercut reaching 20 µm around the pair of slots (a rounded rectangle): the strip ~15.6 µm wide,
  the slots ~6 µm; a quarter of it, mirrors x = 0 and y = 0;
- a cantilever leaves the straight edge of the bulk, which the HF undercuts by 15 µm along its whole length; the
  cantilevers 3.3 to 6.2 µm wide, 17 to 30 µm apart; half of one, between the mirrors y = 0 and y = pitch/2 (the
  array: the second mirror holds u_y = 0 on y = pitch/2).

The oxide's edge is tapered (the trapezoid the wet etch leaves, their Fig. 6b): the undercut is the given one at the
top of the oxide and `taper` less at its bottom, 6.7 µm as measured in Fig. 6b. The lifts depend on it most of all
(VALIDATION.md). Cubic silicon, [110] along the beams (--along 100 for [100]); one element through the device
layer, order 2.

Run from the repository root, in the phofo_sim conda environment::

    python validation/prestress/run_hui_beams.py --cantilevers                 # 10 to 65 µm, linear: minutes
    python validation/prestress/run_hui_beams.py --bridges 50 120 180          # nonlinear release
    python validation/prestress/run_hui_beams.py --cantilevers 10 40 65 --width 6 --pitch 30  # other reading of Fig. 6d
    python validation/prestress/run_hui_beams.py --cantilevers 10 65 --taper 0                # a straight oxide edge

Writes validation/prestress/results/hui_beams_<arguments>_<computer>_<date>.txt (run_output.py). The numbers belong
to VALIDATION.md, "Hui 2026 cantilevers and microbridges".
"""

import argparse
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))  # run_output

import numpy as np  # noqa: E402
from netgen.occ import Axes, Glue, Prism, ThruSections, Vec, WorkPlane, X, Y, Z  # noqa: E402
from run_output import start_output  # noqa: E402

import phofo_sim as ps  # noqa: E402
from phofo_sim import mechanics  # noqa: E402
from phofo_sim.geom import primitives as P  # noqa: E402
from phofo_sim.materials import Isotropic, Silicon  # noqa: E402

SOI_T, BOX_H, HANDLE_H = 1.0, 3.0, 8.0  # µm
OXIDE = -380e6  # Pa, biaxial, before release
BEYOND = 15.0  # µm of bonded wafer beyond the undercut, to the clamped outer wall
TAPER = 6.7  # µm: the oxide reaches this much further in at its bottom than at its top (their SEM, Fig. 6b: the
# anchor 16.0 µm wide at the top, 29.4 µm at the bottom, measured in its pixels against the 10 µm bar)
CANT_UNDERCUT, CANT_WIDTH, CANT_PITCH, CANT_END = 15.0, 4.0, 20.0, 5.0  # µm; END: open trench beyond the tip
BRIDGE_UNDERCUT, BRIDGE_WIDTH, SLOT_WIDTH = 20.0, 15.6, 6.0  # µm

# Supplementary Tables S1 to S3: length (µm): (measured mean of five, their FEM), nm; the root of the cantilevers:
# mean of three, nm
HUI_BRIDGES = {50: (118.2, 117.3), 60: (131.4, 130.3), 70: (153.9, 144.1), 80: (168.2, 163.5), 90: (188.7, 181.1),
               100: (213.9, 204.4), 110: (242.9, 228.1), 120: (266.4, 259.3), 130: (291.8, 287.3),
               140: (321.7, 322.3), 150: (362.3, 353.2), 160: (395.5, 388.1), 170: (450.4, 421.5),
               180: (473.9, 448.9)}  # fmt: skip
HUI_CANTILEVERS = {10: (74.9, 67.2), 15: (88.3, 79.4), 20: (103.4, 91.8), 25: (114.7, 103.9), 30: (124.9, 116.0),
                   35: (136.6, 127.8), 40: (151.5, 139.4), 45: (161.9, 150.4), 50: (177.9, 166.1),
                   55: (193.6, 178.5), 60: (207.8, 191.3), 65: (225.8, 203.4)}  # fmt: skip
HUI_ROOT = {10: 26.78, 15: 26.78, 20: 26.59, 25: 26.94, 30: 26.02, 35: 26.50, 40: 26.91, 45: 26.15, 50: 25.51,
            55: 26.25, 60: 25.89, 65: 26.00}  # fmt: skip


def materials(along, oxide_stress):
    """The silicon and the stressed oxide.

    Parameters
    ----------
    along : str
        "110" or "100": the crystal direction along the beams (x).
    oxide_stress : float
        The oxide's stress before release, in Pa, biaxial.

    Returns
    -------
    silicon : Material
    oxide : Material
    """
    silicon = Silicon(orientation=45.0 if along == "110" else 0.0)
    oxide = Isotropic("SiO2 (thermal)", n=1.444, E=72e9, nu=0.17, rho=2200, film_stress=oxide_stress or None)
    return silicon, oxide


def thickness_features(beam_point, bulk_point, oxide_point):
    """The thickness of the device layer (beam and bulk) and of the oxide, for Structure.mesh(across=...).

    Parameters
    ----------
    beam_point, bulk_point, oxide_point : tuple of 2 float
        (x, y) of a point in the beam, in the bulk of the device layer, and in the bonded oxide, in µm.

    Returns
    -------
    list of Feature
    """
    features = []
    for name, (x, y) in (("beam", beam_point), ("bulk", bulk_point)):
        features.append(ps.features.across(f"{name} thickness", [((x, y, 0), (x, y, SOI_T))], group="thickness",
                                           region=name, whole_region=True))  # fmt: skip
    ox, oy = oxide_point
    features.append(ps.features.across("oxide thickness", [((ox, oy, -BOX_H), (ox, oy, 0))], group="thickness",
                                       region="sio2"))  # fmt: skip
    return features


def cantilever_on_oxide(length, width=CANT_WIDTH, pitch=CANT_PITCH, undercut=CANT_UNDERCUT, taper=TAPER,
                        oxide_stress=OXIDE, along="110"):  # fmt: skip
    """Half of one cantilever of an array, the bulk's edge it leaves, the oxide the undercut leaves, the handle.

    The bulk's edge is x = 0, the cantilever runs to x = length; the oxide ends at x = −undercut at its top and
    x = −(undercut − taper) at its bottom, straight along the edge. Mirrors y = 0 (the cantilever's axis) and
    y = pitch/2 (halfway to the next one).

    Parameters
    ----------
    length : float
        The cantilever's length from the bulk's edge, in µm.
    width, pitch, undercut, taper : float
        In µm.
    oxide_stress : float, default OXIDE
        In Pa.
    along : str, default "110"
        The crystal direction along the cantilever.

    Returns
    -------
    Structure
    """
    side, x_near, x_far = pitch / 2, -(undercut + BEYOND), length + CANT_END
    beam = P.box((0, 0, 0), (length, width / 2, SOI_T)).mat("beam")
    bulk = P.box((x_near, 0, 0), (0, side, SOI_T)).mat("bulk")
    profile = WorkPlane(Axes((0, 0, 0), n=-Y, h=X))  # local (u, v) = (x, z)
    profile = profile.MoveTo(x_near, -BOX_H).LineTo(-(undercut - taper), -BOX_H).LineTo(-undercut, 0)
    oxide = Prism(profile.LineTo(x_near, 0).Close().Face(), Vec(0, side, 0)).mat("sio2")
    handle = P.box((x_near, 0, -BOX_H - HANDLE_H), (x_far, side, -BOX_H)).mat("handle")
    shape = Glue([beam, bulk, oxide, handle])
    P.name_outside_faces(shape, mirrors=("y",), outer={"x": (x_near, x_far), "z": -BOX_H - HANDLE_H}, free="free")
    for face in shape.faces:  # the second mirror, halfway to the next cantilever: the faces flat in y = side
        low, high = face.bounding_box
        if abs(low.y - side) < 1e-6 and abs(high.y - side) < 1e-6:  # noqa: PLR2004
            face.name = "sym_y"
    silicon, oxide_material = materials(along, oxide_stress)
    return ps.Structure(
        geometry=shape,
        materials={"beam": silicon, "bulk": silicon, "sio2": oxide_material, "handle": silicon},
        mirrors=("y",),
        features=thickness_features((length / 2, width / 4), (-undercut / 2, side / 2), (x_near + 2, side / 2)),
        zones={"bulk": 1.0, "sio2": 1.5, "handle": 4.0},
        nominal={"mechanics": 5e6},
        name=f"Hui 2026 cantilever, {length:g} µm, on its oxide",
    )


def bridge_on_oxide(length, width=BRIDGE_WIDTH, slot=SLOT_WIDTH, undercut=BRIDGE_UNDERCUT, taper=TAPER,
                    oxide_stress=OXIDE, along="110"):  # fmt: skip
    """A quarter of one microbridge: the strip between two slots, the device layer around, the oxide, the handle.

    The slots run x ∈ (−length/2, length/2), y ∈ ±(width/2, width/2 + slot). The oxide is gone within `undercut` of
    the slots at its top and `undercut − taper` at its bottom (a rounded rectangle, lofted). Mirrors x = 0, y = 0.

    Parameters
    ----------
    length : float
        The bridge's length (the slots'), in µm.
    width, slot, undercut, taper : float
        In µm.
    oxide_stress : float, default OXIDE
        In Pa.
    along : str, default "110"
        The crystal direction along the bridge.

    Returns
    -------
    Structure
    """
    half, outside = length / 2, width / 2 + slot
    x_far, y_far = half + undercut + BEYOND, outside + undercut + BEYOND
    beam = P.box((0, 0, 0), (half, width / 2, SOI_T)).mat("beam")
    layer = P.box((0, 0, 0), (x_far, y_far, SOI_T)) - P.box((0, 0, 0), (half, outside, SOI_T))
    oxide = P.box((0, 0, -BOX_H), (x_far, y_far, 0))

    def ring(z):  # the undercut's edge at height z, the oxide's top z = 0, its bottom −BOX_H
        reach = undercut + taper * z / BOX_H
        return WorkPlane(Axes((0, 0, z), n=Z, h=X)).RectangleC(length, 2 * outside).Offset(reach).Wire()

    gone = ThruSections([ring(-BOX_H - 0.5), ring(0.5)])  # past both faces of the oxide, for a clean cut
    oxide = (oxide - gone).mat("sio2")
    handle = P.box((0, 0, -BOX_H - HANDLE_H), (x_far, y_far, -BOX_H)).mat("handle")
    shape = Glue([beam, layer.mat("bulk"), oxide, handle])
    P.name_outside_faces(shape, mirrors=("x", "y"), outer={"x": x_far, "y": y_far, "z": -BOX_H - HANDLE_H}, free="free")
    silicon, oxide_material = materials(along, oxide_stress)
    return ps.Structure(
        geometry=shape,
        materials={"beam": silicon, "bulk": silicon, "sio2": oxide_material, "handle": silicon},
        mirrors=("x", "y"),
        features=thickness_features((half / 2, width / 4), (half + undercut / 2, 0.1), (x_far - 2, y_far - 2)),
        zones={"bulk": 1.0, "sio2": 1.5, "handle": 4.0},
        nominal={"mechanics": 5e6},
        name=f"Hui 2026 microbridge, {length:g} µm, on its oxide",
    )


def lift(result, point, reference):
    """u_z at a point against u_z at a reference point, in nm."""
    return (result.displacement_at(point)[2] - result.displacement_at(reference)[2]) * 1e3


def run_cantilevers(lengths, args):
    """Release each cantilever (linear, or nonlinear with --nonlinear) and print its lift against Tables S2, S3."""
    print(f"\nCANTILEVERS: width {args.width:g} µm, pitch {args.pitch:g} µm, undercut {args.cant_undercut:g} µm at the "
          f"top of the oxide, {args.cant_undercut - args.taper:g} µm at its bottom", flush=True)  # fmt: skip
    rows = []
    for length in lengths:
        structure = cantilever_on_oxide(length, args.width, args.pitch, args.cant_undercut, args.taper,
                                        args.oxide * 1e6, args.along)  # fmt: skip
        model = structure.mesh("smoke", quiet=True, across={"thickness": args.across})
        started = time.time()
        result = mechanics.release(model, quiet=True, nonlinear=args.nonlinear)
        seconds = time.time() - started
        reference = (-(args.cant_undercut + BEYOND / 2), args.pitch / 4, SOI_T / 2)
        edge = (-0.01, args.pitch / 2 - 0.01, SOI_T / 2)  # the bulk's edge, halfway between two cantilevers
        row = dict(length=length, tip=lift(result, (length - 0.01, 0.0, SOI_T / 2), reference),
                   root=lift(result, (0.01, 0.0, SOI_T / 2), reference), edge=lift(result, edge, reference),
                   reference=result.displacement_at(reference)[2] * 1e3)  # fmt: skip
        rows.append(row)
        print(f"  {length:g} µm: {result.info['unknowns']:,} unknowns, {seconds:.0f} s; tip {row['tip']:.1f} nm, root "
              f"{row['root']:.1f} nm, the bulk's edge between cantilevers {row['edge']:.1f} nm (reference point "
              f"{row['reference']:+.2f} nm)", flush=True)  # fmt: skip
        del model, result

    print(f"\n{'length':>6} {'tip':>7} {'Hui':>7} {'FEM':>7} {'ours/Hui':>8} {'ours/FEM':>8}   {'root':>6} {'Hui':>6}"
          f"   {'edge':>6}   (µm; nm)")  # fmt: skip
    for row in rows:
        measured, theirs = HUI_CANTILEVERS.get(round(row["length"]), (np.nan, np.nan))
        root = HUI_ROOT.get(round(row["length"]), np.nan)
        print(f"{row['length']:>6g} {row['tip']:>7.1f} {measured:>7.1f} {theirs:>7.1f} {row['tip'] / measured - 1:>+8.1%} "
              f"{row['tip'] / theirs - 1:>+8.1%}   {row['root']:>6.1f} {root:>6.1f}   {row['edge']:>6.1f}")  # fmt: skip
    if len(rows) > 1:
        x = np.array([r["length"] for r in rows])
        slope, intercept = np.polyfit(x, [r["tip"] for r in rows], 1)
        known = [L for L in x if round(L) in HUI_CANTILEVERS]
        print(f"\nA line through ours: {slope:.3f} nm/µm, {intercept:.1f} nm at zero length", end="")
        if len(known) > 1:
            hui_slope, hui_intercept = np.polyfit(known, [HUI_CANTILEVERS[round(L)][0] for L in known], 1)
            print(f"; through theirs at the same lengths: {hui_slope:.3f} nm/µm, {hui_intercept:.1f} nm", end="")
        print()


def run_bridges(lengths, args):
    """Release each microbridge, linear and nonlinear, and print its lift against Table S1."""
    print(f"\nMICROBRIDGES: strip {args.bridge_width:g} µm, slots {args.slot:g} µm, undercut {args.bridge_undercut:g} µm "
          f"at the top of the oxide, {args.bridge_undercut - args.taper:g} µm at its bottom", flush=True)  # fmt: skip
    rows = []
    for length in lengths:
        structure = bridge_on_oxide(length, args.bridge_width, args.slot, args.bridge_undercut, args.taper,
                                    args.oxide * 1e6, args.along)  # fmt: skip
        model = structure.mesh("smoke", quiet=True, across={"thickness": args.across})
        x_far = length / 2 + args.bridge_undercut + BEYOND
        reference = (x_far - BEYOND / 2, 0.1, SOI_T / 2)
        centre, end = (0.0, 0.1, SOI_T / 2), (length / 2 - 0.01, 0.1, SOI_T / 2)
        linear = mechanics.release(model, quiet=True)
        started = time.time()
        nonlinear = mechanics.release(model, quiet=True, nonlinear=True)
        seconds = time.time() - started
        info = nonlinear.info
        row = dict(length=length, lift=lift(nonlinear, centre, reference), end=lift(nonlinear, end, reference),
                   linear=lift(linear, centre, reference), stress=nonlinear.mean_stress("beam")[0] / 1e6,
                   linear_stress=linear.mean_stress("beam")[0] / 1e6)  # fmt: skip
        rows.append(row)
        print(f"  {length:g} µm: {info['unknowns']:,} unknowns, {len(info['newton'])} Newton steps in "
              f"{len(info['load_steps'])} load steps, {seconds:.0f} s, stable {info['stable']}; lift {row['lift']:.1f} "
              f"nm (linear {row['linear']:.1f}), at the bridge's end {row['end']:.1f} nm; mean σ_xx in the bridge "
              f"{row['stress']:.1f} MPa (linear {row['linear_stress']:.1f})", flush=True)  # fmt: skip
        del linear, nonlinear, model

    print(f"\n{'length':>6} {'lift':>7} {'linear':>7} {'end':>6} {'σ_xx':>7}   {'Hui':>7} {'FEM':>7} {'ours/Hui':>8} "
          f"{'ours/FEM':>8}   (µm; nm; MPa)")  # fmt: skip
    for row in rows:
        measured, theirs = HUI_BRIDGES.get(round(row["length"]), (np.nan, np.nan))
        print(
            f"{row['length']:>6g} {row['lift']:>7.1f} {row['linear']:>7.1f} {row['end']:>6.1f} {row['stress']:>7.1f}"
            f"   {measured:>7.1f} {theirs:>7.1f} {row['lift'] / measured - 1:>+8.1%} {row['lift'] / theirs - 1:>+8.1%}"
        )


def main():
    """Release the cantilevers and microbridges asked for and print their lifts against the paper's tables."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--cantilevers", type=float, nargs="*", help="lengths, µm; none given: 10 to 65 in steps of 5")
    parser.add_argument("--bridges", type=float, nargs="*", help="lengths, µm; none given: 50 to 180 in steps of 10")
    parser.add_argument("--oxide", type=float, default=OXIDE / 1e6, help="MPa, the oxide's stress before release")
    parser.add_argument(
        "--taper", type=float, default=TAPER, help="µm less undercut at the oxide's bottom than its top"
    )
    parser.add_argument("--along", choices=["110", "100"], default="110", help="the crystal direction along the beams")
    parser.add_argument("--width", type=float, default=CANT_WIDTH, help="µm, the cantilevers")
    parser.add_argument("--pitch", type=float, default=CANT_PITCH, help="µm between the cantilevers")
    parser.add_argument("--cant-undercut", type=float, default=CANT_UNDERCUT, help="µm, at the oxide's top")
    parser.add_argument("--nonlinear", action="store_true", help="release the cantilevers nonlinearly instead")
    parser.add_argument("--across", type=int, default=1, help="elements through the device layer")
    parser.add_argument("--bridge-width", type=float, default=BRIDGE_WIDTH, help="µm, the strip between the slots")
    parser.add_argument("--slot", type=float, default=SLOT_WIDTH, help="µm, the width of each slot")
    parser.add_argument("--bridge-undercut", type=float, default=BRIDGE_UNDERCUT, help="µm, at the oxide's top")
    parser.add_argument("--tag", default="", help="added to the output file's name")
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--memory-gb", type=float, help="the factorization limit (ps.limit_memory)")
    args = parser.parse_args()
    if args.cantilevers is None and args.bridges is None:
        parser.error("give --cantilevers and/or --bridges")
    start_output("hui_beams", __file__, args.threads, args.memory_gb)
    print(f"oxide {args.oxide:g} MPa before release, BOX {BOX_H:g} µm, device layer {SOI_T:g} µm with no stress of "
          f"its own, [{args.along}] along the beams; smoke mesh, {args.across} element(s) through the device layer; the lift is "
          f"u_z at mid-thickness against the bonded device layer {BEYOND / 2:g} µm beyond the undercut", flush=True)  # fmt: skip
    if args.cantilevers is not None:
        run_cantilevers(args.cantilevers or list(range(10, 66, 5)), args)
    if args.bridges is not None:
        run_bridges(args.bridges or list(range(50, 181, 10)), args)


if __name__ == "__main__":
    main()
