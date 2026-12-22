r"""Iwase et al., J. Micromech. Microeng. 22, 065028 (2012): the buckles of doubly clamped SOI beams.

Their beams are 220 nm of silicon on 2 µm of buried oxide, released in HF vapour, all buckled. Here the buckle
that the oxide left beyond the beam's ends gives them, from the geometrically nonlinear release
(mechanics.release(nonlinear=True)), against all of their Fig. 2b: 11 beams drawn 4, 10, 20, ..., 100 µm long,
buckled up (all 11) or down (9, from 20 µm), measured with an optical profilometer. Their fit puts 30 to 39 MPa of compression in the device layer instead; here the device layer carries
no stress of its own, and the oxide −380 MPa (La Gala's wafer, VALIDATION.md; not fitted to Iwase's). The
numbers belong to VALIDATION.md, "Iwase 2012 beams past buckling".

Compared beam by beam, by drawn length: Fig. 2b plots each beam at its drawn length + 28.3 µm (read off the figure:
its 11 points pair one to one with the 11 lengths), where its caption says l_eff = l + 23 µm. The paper does not
say from where the deflection is measured, so the lift above the beam's own ends is printed beside the lift.

The model is notebook 12's (examples/12_stress.ipynb, "Pushed together"): a quarter of one beam 3 µm wide, the
undercut 11.5 µm at each end, the bulk 15 µm to the side of the beam's axis and 10 µm beyond the undercut, cubic
silicon with [110] along the beam, one element through the device layer.

Run from the repository root, in the phofo_sim conda environment::

    python validation/prestress/run_iwase_buckles.py          # 4, 10, 20, 40, 100 µm: about 15 minutes, 4 threads
    python validation/prestress/run_iwase_buckles.py --lengths 10 --across 2       # two elements through the layer
    python validation/prestress/run_iwase_buckles.py --lengths 10 20 40 100 --oxide 0 --device -30
                                    # Iwase's mechanism: Euler's post-buckling, with which effective length?
    python validation/prestress/run_iwase_buckles.py --lengths 100 --threads 16 --tag t16  # a timing, in its own file

Writes validation/prestress/results/iwase_buckles_<arguments>_<computer>_<date>.txt (run_output.py), and with the
default stresses, undercut and mesh each beam's linear and nonlinear release to runs/iwase_<length>um (ps.save, in
the folder it runs from), to load and look at::

    run = ps.load("runs/iwase_100um")
    ps.view3d.plot_release(run["nonlinear"], colour="uz", parts=["beam", "bulk", "sio2"]).show()
"""

import argparse
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))  # run_output

import numpy as np  # noqa: E402
from netgen.occ import Cylinder, Glue, Pnt, Sphere, Vec  # noqa: E402
from run_output import start_output  # noqa: E402

import phofo_sim as ps  # noqa: E402
from phofo_sim import mechanics  # noqa: E402
from phofo_sim.geom import primitives as P  # noqa: E402
from phofo_sim.materials import Isotropic, Silicon  # noqa: E402

SOI_T, BEAM_W, BOX_H, UNDERCUT = 0.22, 3.0, 2.0, 11.5  # µm
SIDE, BEYOND, HANDLE_H = 15.0, 10.0, 8.0  # µm of bulk beside the beam's axis, beyond the undercut; of handle
OXIDE = -380e6  # Pa, biaxial, before release
E110 = 169e9  # Pa, silicon along [110], as in Iwase's fit
# Iwase Fig. 2b, read off by marker colour: drawn length (µm): (buckled up, buckled down), µm; None: not measured
IWASE = {4: (0.073, None), 10: (0.251, None), 20: (0.432, 0.376), 30: (0.567, 0.522), 40: (0.651, 0.606),
         50: (0.745, 0.709), 60: (0.833, 0.741), 70: (0.911, 0.843), 80: (0.969, 0.899), 90: (1.007, 0.965),
         100: (1.068, 0.996)}  # fmt: skip


def beam_on_oxide(length, oxide_stress=OXIDE, device_stress=None, undercut=UNDERCUT):
    """A quarter of one doubly clamped beam and the bulk at its end, on what the undercut leaves of the oxide.

    As notebook 12's: cubic silicon with [110] along the beam, the handle below the oxide.

    Parameters
    ----------
    length : float
        The drawn length of the beam, in µm.
    oxide_stress : float, default OXIDE
        The oxide's stress before release, in Pa, biaxial; 0: none.
    device_stress : float, optional
        A stress of the device layer's own, in Pa, biaxial; None or 0: none.
    undercut : float, default UNDERCUT
        The undercut at each end, in µm.

    Returns
    -------
    Structure
        The quarter beam, the bulk, the oxide and the handle, with mirror planes x = 0 and y = 0.
    """
    half = length / 2
    x_far = half + undercut + BEYOND
    beam = P.box((0, 0, 0), (half, BEAM_W / 2, SOI_T)).mat("beam")
    bulk = P.box((half, 0, 0), (x_far, SIDE, SOI_T)).mat("bulk")
    oxide = P.box((half, 0, -BOX_H), (x_far, SIDE, 0))
    oxide = oxide - Cylinder(Pnt(half, BEAM_W / 2, 0), Vec(0, 1, 0), undercut, SIDE)
    oxide = (oxide - Sphere(Pnt(half, BEAM_W / 2, 0), undercut)).mat("sio2")
    handle = P.box((0, 0, -BOX_H - HANDLE_H), (x_far, SIDE, -BOX_H)).mat("handle")
    shape = Glue([beam, bulk, oxide, handle])
    P.name_outside_faces(shape, mirrors=("x", "y"), outer={"x": x_far, "y": SIDE, "z": -BOX_H - HANDLE_H}, free="free")
    silicon = Silicon(orientation=45.0)  # [110] along the beam
    layer = Silicon(orientation=45.0, film_stress=device_stress) if device_stress else silicon
    oxide_material = Isotropic("SiO2 (thermal)", n=1.444, E=72e9, nu=0.17, rho=2200, film_stress=oxide_stress or None)
    thickness = ps.features.across("beam thickness", [((half / 2, BEAM_W / 4, 0), (half / 2, BEAM_W / 4, SOI_T))],
                                   group="thickness", region="beam", whole_region=True)  # fmt: skip
    oxide_thickness = ps.features.across("oxide thickness", [((x_far - 2, SIDE - 2, -BOX_H), (x_far - 2, SIDE - 2, 0))],
                                         group="thickness", region="sio2")  # fmt: skip
    return ps.Structure(
        geometry=shape,
        materials={"beam": layer, "bulk": layer, "sio2": oxide_material, "handle": silicon},
        mirrors=("x", "y"),
        features=[thickness, oxide_thickness],
        zones={"bulk": 1.0, "sio2": 1.5, "handle": 4.0},  # µm: coarser away from the beam
        nominal={"mechanics": 5e6},
        name=f"Iwase 2012 beam, {length:g} µm, on its oxide",
    )


def euler_length(lift, stress):
    """The effective length with which Euler's post-buckling of a beam under a uniform stress gives a lift.

    The post-buckling of Iwase's fit (Fang and Wickert 1994): lift = 2 sqrt(σ/E l²/π² − t²/3), with E = E110.

    Parameters
    ----------
    lift : float
        The lift at the beam's centre, in µm.
    stress : float
        The uniform stress, in Pa (its size is used).

    Returns
    -------
    float
        The effective length l_eff, in µm.
    """
    return float(np.pi * np.sqrt(((lift / 2) ** 2 + SOI_T**2 / 3) * E110 / abs(stress)))


def main():
    """Release each beam, linear and nonlinear, and print its lift against Iwase's Fig. 2b."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--lengths", type=float, nargs="*", default=[4.0, 10.0, 20.0, 40.0, 100.0], help="drawn, µm")
    parser.add_argument("--oxide", type=float, default=OXIDE / 1e6, help="MPa, the oxide's stress before release")
    parser.add_argument("--device", type=float, default=0.0, help="MPa, a stress of the device layer's own")
    parser.add_argument("--undercut", type=float, default=UNDERCUT, help="µm at each end")
    parser.add_argument("--across", type=int, default=1, help="elements through the device layer")
    parser.add_argument("--no-save", action="store_true", help="do not keep the releases in runs/")
    parser.add_argument("--tag", default="", help="added to the output file's name (a timing run: nothing is saved)")
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()
    start_output("iwase_buckles", __file__, args.threads)  # the arguments name the file (run_output.label)
    changed = args.oxide != OXIDE / 1e6 or args.device or args.undercut != UNDERCUT or args.across != 1 or args.tag
    print(f"oxide {args.oxide:g} MPa before release, device layer {args.device:g} MPa, BOX {BOX_H:g} µm, undercut "
          f"{args.undercut:g} µm; smoke mesh, {args.across} element(s) through the device layer; the lift is |u_z| at "
          f"the beam's centre, mid-thickness, the end |u_z| at the beam's end", flush=True)  # fmt: skip
    rows = []
    for length in args.lengths:
        structure = beam_on_oxide(length, args.oxide * 1e6, args.device * 1e6, args.undercut)
        model = structure.mesh("smoke", quiet=True, across={"thickness": args.across})
        centre, end = (0.0, 0.1, SOI_T / 2), (length / 2 + 0.01, 0.1, SOI_T / 2)
        linear = mechanics.release(model, quiet=True)
        started = time.time()
        nonlinear = mechanics.release(model, quiet=True, nonlinear=True)
        seconds = time.time() - started
        info = nonlinear.info
        row = dict(
            length=length,
            lift=abs(nonlinear.displacement_at(centre)[2]),  # up or down: Iwase's beams buckle both ways
            end=abs(nonlinear.displacement_at(end)[2]),
            linear_lift=linear.displacement_at(centre)[2],
            linear_stress=linear.mean_stress("beam")[0],
            stress=nonlinear.mean_stress("beam")[0],
        )
        rows.append(row)
        print(f"\n== {length:g} µm: {info['unknowns']:,} unknowns, {len(info['newton'])} Newton steps in "
              f"{len(info['load_steps'])} load steps (the first at {info['load_steps'][0]:.3f} of the stress), "
              f"{seconds:.0f} s, stable {info['stable']}\n"
              f"  lift at the centre {row['lift'] * 1e3:.1f} nm (linear {row['linear_lift'] * 1e3:.1f}), at the beam's "
              f"end {row['end'] * 1e3:.1f} nm; mean σ_xx in the beam {row['stress'] / 1e6:.1f} MPa (linear "
              f"{row['linear_stress'] / 1e6:.1f})", flush=True)  # fmt: skip
        if not args.no_save and not changed:  # runs/ keeps the default inputs
            folder = ps.save(HERE / "runs" / f"iwase_{length:g}um", linear=linear, nonlinear=nonlinear, overwrite=True,
                             notes="run_iwase_buckles.py")  # fmt: skip
            print(f"  saved in {folder}", flush=True)
        del linear, nonlinear, model

    print(f"\n{'drawn':>6} {'lift':>7} {'end':>7} {'above':>7} {'σ_xx':>8}   {'Iwase up':>8} {'down':>6} {'mean':>6} "
          f"{'lift/mean':>9} {'above/mean':>10}   (µm; MPa; above: lift − end)")  # fmt: skip
    for row in rows:
        up, down = IWASE.get(round(row["length"]), (None, None))
        measured = [m for m in (up, down) if m is not None]
        mean = sum(measured) / len(measured) if measured else None
        above = row["lift"] - row["end"]
        line = f"{row['length']:>6g} {row['lift']:>7.3f} {row['end']:>7.3f} {above:>7.3f} {row['stress'] / 1e6:>8.1f}"
        if mean:
            down_shown = f"{down:.3f}" if down is not None else "-"
            line += (f"   {up:>8.3f} {down_shown:>6} {mean:>6.3f} {row['lift'] / mean - 1:>+9.0%} "
                     f"{above / mean - 1:>+10.0%}")  # fmt: skip
        print(line)
    if args.device:
        print(f"\nUnder the device layer's own {args.device:g} MPa: the l_eff with which Euler's post-buckling (Iwase's "
              f"fit, E = {E110 / 1e9:g} GPa) gives each lift")  # fmt: skip
        for row in rows:
            if row["lift"] > 0.01:
                effective = euler_length(row["lift"], args.device * 1e6)
                print(f"  {row['length']:g} µm: l_eff {effective:.1f} µm = drawn + {effective - row['length']:.1f}")
            else:
                print(f"  {row['length']:g} µm: no buckle")
        onset = np.pi * SOI_T * np.sqrt(E110 / (3 * abs(args.device) * 1e6))
        print(f"  Euler's onset: l_eff = {onset:.1f} µm")


if __name__ == "__main__":
    main()
