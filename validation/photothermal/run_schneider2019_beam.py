"""The thermal resistance of the GaP nanobeam of Schneider et al., Optica 6, 577 (2019): a check of the paper.

From the paper's Supplement 1, §4, Fig. S3 and Table S1; a check of the paper, not a benchmark that passes
(phofo_sim/benchmarks/BENCHMARK_DATA.md, "Schneider 2019").

The SI's FEM (steady state): half the structure; heat flux in through the cross-section at the centre of the
beam; the beam (542 x 300 nm, 11 elliptical holes on each side, "total freestanding length" 36 µm) in air at 1 atm
inside a cylinder of 10 µm radius whose wall and far face are at 298 K; GaP κ = 110 W/(m K) (Table S1); no
convection or radiation. Result: R_th = 1.93e3 K/mW (Si devices, 30 µm: 1.94e3 and 1.95e3). Fig. S3 shows the
model: the beam runs the whole length of the cylinder, from the heated face to the far face, about 36 µm by the
figure's own 10 µm arrow along it, about 1.1 µm above a plane at 298 K (the buried oxide removed under the device,
§3). The holes are read off Fig. 1(a) of the paper (a, r_a along the beam, r_b across it; holes 1 to 6 graded, then
497/174/125 nm).

Here:

* the beam alone (no air), its end at the bath, as stated (18 µm on each side of the centre) and as the readings of
  Fig. S3 (36 µm from the heated face to the bath; all the power into the half modelled);
* the SI's model with air (``air_model``): a quarter (mirror planes x = 0 and y = 0), air of 0.0257 W/(m K) inside
  the cylinder, the plane 1.1 µm under the beam, the cylinder's wall and far face at the bath, 18 and 36 µm long;
  and the temperature along the beam, against Fig. S3's colours.

Run from the repository root::

    python validation/photothermal/run_schneider2019_beam.py           # two minutes on an office computer

Writes validation/photothermal/results/schneider2019_beam_<arguments>_<computer>_<date>.txt (run_output.py).
The numbers are in VALIDATION.md, "Schneider 2019 beam".
"""

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # validation/: run_output

from run_output import start_output  # noqa: E402

import phofo_sim as ps  # noqa: E402
from phofo_sim import thermal  # noqa: E402
from phofo_sim.materials import Air, Isotropic, ThermalConstants  # noqa: E402
from phofo_sim.physics.thermal import HeatSource  # noqa: E402

WIDTH, THICKNESS = 0.542, 0.300  # µm
PERIOD = [0.344, 0.347, 0.361, 0.382, 0.414, 0.449] + [0.497] * 10  # µm, Fig. 1(a), read off
SEMI_X = [0.136, 0.139, 0.145, 0.150, 0.159, 0.166] + [0.174] * 10  # r_a, along the beam
SEMI_Y = [0.108, 0.109, 0.115, 0.118, 0.122, 0.125] + [0.125] * 10  # r_b, across it
GAP = ThermalConstants(110.0, 430.0, 4.65e-6, name="GaP (Schneider 2019, Table S1)", source="Table S1")
PAPER = 1.93e6  # K/W
AIR_RADIUS = 10.0  # µm, Fig. S3
BELOW = 1.1  # µm of air under the beam: the buried oxide removed (SI §3), down to the plane at 298 K of Fig. S3
# Fig. S3, read off its colours along the beam (hue against the colour bar): T / T_max at 0.55, 0.60, 0.65, 0.70
# and 0.75 of the way from the far face to the heated one. Below 0.3 the bar's dark reds differ in brightness only.
FIGURE_S3 = {0.55: 0.30, 0.60: 0.35, 0.65: 0.41, 0.70: 0.47, 0.75: 0.55}


def _drilled(half_length, holes, z):
    """The quarter beam (x from 0 to `half_length`, y from 0, z from z[0] to z[1]) with its first `holes` holes
    on the side x > 0 cut through it (``geom.nanobeam.drilled_beam``)."""
    from phofo_sim.geom.nanobeam import drilled_beam

    centres = [PERIOD[0] / 2]  # the first hole half a period from the centre
    for i in range(1, holes):  # each next one half of its period and the last one's further
        centres.append(centres[-1] + (PERIOD[i - 1] + PERIOD[i]) / 2)
    return drilled_beam(centres, SEMI_X[:holes], SEMI_Y[:holes], (0.0, half_length), (0.0, WIDTH / 2), z)


def _gap():
    return Isotropic("GaP", n=3.0, E=103e9, nu=0.31, rho=4138.0, thermal=GAP)


def model(half_length, holes=11, size=0.08):
    """The octant of the beam: x from the centre to the clamped end, the holes from Fig. 1(a).

    Parameters
    ----------
    half_length : float
        The length from the centre to the clamped end, in µm.
    holes : int, default 11
        The number of holes on each side of the centre.
    size : float, default 0.08
        The largest element size, in µm.

    Returns
    -------
    Model
        The GaP beam, with mirror planes x, y and z.
    """
    from netgen.occ import OCCGeometry
    from ngsolve import Mesh

    from phofo_sim.geom import primitives as P

    beam = _drilled(half_length, holes, (0.0, THICKNESS / 2)).mat("gap")
    P.name_outside_faces(beam, mirrors=("x", "y", "z"), outer={"x": half_length}, free="free")
    mesh = Mesh(OCCGeometry(beam).GenerateMesh(maxh=size))
    return ps.Model.from_mesh(mesh, {"gap": _gap()}, mirrors=("x", "y", "z"))


def air_model(half_length, below=BELOW, size=0.08, air_size=2.0):
    """The quarter of the SI's model (Fig. S3): the beam in air inside the cylinder, a plane at the bath under it.

    The cylinder's axis is the beam's; its wall, its far face and the plane `below` under the beam are "outer" (the
    bath); x = 0, the heated face, and y = 0 are mirror planes.

    Parameters
    ----------
    half_length : float
        The length from the heated face to the far face, in µm.
    below : float, default BELOW
        The air under the beam, down to the plane at the bath, in µm.
    size, air_size : float, default 0.08 and 2.0
        The largest element size in the beam and in the air, in µm.

    Returns
    -------
    Model
        Regions "gap" and "air", with mirror planes x and y.
    """
    from netgen.occ import Box, Cylinder, Glue, OCCGeometry, Pnt, X
    from ngsolve import Mesh

    from phofo_sim.geom import primitives as P

    z_low = -THICKNESS / 2
    beam = _drilled(half_length, 11, (z_low, -z_low))
    floor = z_low - below
    room = Cylinder(Pnt(0, 0, 0), X, r=AIR_RADIUS, h=half_length)
    room = room * Box(Pnt(-1, 0, floor), Pnt(half_length + 1, AIR_RADIUS + 1, AIR_RADIUS + 1))
    air = (room - beam).mat("air")
    beam = beam.mat("gap")
    beam.maxh, air.maxh = size, air_size
    shape = Glue([air, beam])
    for face in shape.faces:
        if P.on_plane(face, 0, 0.0):
            face.name = "sym_x"
        elif P.on_plane(face, 1, 0.0):
            face.name = "sym_y"
        elif (
            P.on_plane(face, 0, half_length)
            or P.on_plane(face, 2, floor)
            or all(abs((v.p.y**2 + v.p.z**2) ** 0.5 - AIR_RADIUS) < 1e-3 for v in face.vertices)
        ):
            face.name = "outer"
        else:
            face.name = "beam_air"  # between the two regions
    mesh = Mesh(OCCGeometry(shape).GenerateMesh(maxh=air_size, grading=0.3))
    return ps.Model.from_mesh(mesh, {"gap": _gap(), "air": Air()}, mirrors=("x", "y"))


def centre_resistance(half_length):
    """The thermal resistance of the beam, with the heat entering through the central cross-section.

    Parameters
    ----------
    half_length : float
        The length from the centre to the clamped end, in µm.

    Returns
    -------
    float
        The largest static temperature per watt, in K/W.
    """
    from ngsolve import CF

    m = model(half_length)
    source = HeatSource(m, surface={"sym_x": CF(1.0)}, label="through the central cross-section")
    return thermal.respond(m, source, 0.0, quiet=True).maximum()


def air_resistance(half_length):
    """The SI's model with air: R_th and the temperature along the beam.

    Parameters
    ----------
    half_length : float
        The length from the heated face to the far face, in µm.

    Returns
    -------
    resistance : float
        The largest static temperature per watt into the whole structure (both halves), in K/W.
    profile : dict of float to float
        T / T_max on the beam's top face near its edge, at the fractions of FIGURE_S3 of the way from the far face.
    unknowns : int
        The unknowns of the solve.
    """
    from ngsolve import IfPos, y, z

    m = air_model(half_length)
    on_beam = IfPos(WIDTH / 2 - y, 1.0, 0.0) * IfPos(THICKNESS / 2 - z, 1.0, 0.0) * IfPos(z + THICKNESS / 2, 1.0, 0.0)
    source = HeatSource(m, surface={"sym_x": on_beam}, label="through the beam's central cross-section")
    response = thermal.respond(m, source, 0.0, order=2, fixed=["outer"], quiet=True)
    resistance = response.maximum()
    point = (WIDTH / 2 - 0.02, THICKNESS / 2 - 0.01)  # clear of the holes
    profile = {f: abs(response.at(((1 - f) * half_length, *point))) / resistance for f in FIGURE_S3}
    return resistance, profile, response.info["unknowns"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()
    start_output("schneider2019_beam", __file__, args.threads)
    stated, long = centre_resistance(18.0), centre_resistance(36.0)
    area = WIDTH * THICKNESS * 1e-12
    print(f"GaP beam {WIDTH * 1e3:.0f} x {THICKNESS * 1e3:.0f} nm, 11 holes on each side; SI: {PAPER:.3g} K/W")
    print("No air, the end at the bath:")
    print(f"  1D, no holes, 18 µm each side: {18e-6 / (2 * GAP.conductivity * area):.3g} K/W")
    print(f"  as stated, 18 µm each side:              {stated:.3g} K/W ({stated / PAPER:.2f} of the SI's)")
    print(f"  36 µm each side:                         {long:.3g} K/W ({long / PAPER:.2f})")
    print(f"  36 µm each side, all the power into one: {2 * long:.3g} K/W ({2 * long / PAPER:.2f})")
    print(
        f"The SI's model (Fig. S3): air in a {AIR_RADIUS:g} µm cylinder, a plane at the bath {BELOW:g} µm under the beam:"
    )
    figure = " ".join(f"{v:.2f}" for v in FIGURE_S3.values())
    for half in (18.0, 36.0):
        r, profile, unknowns = air_resistance(half)
        ours = " ".join(f"{v:.2f}" for v in profile.values())
        print(
            f"  {half:g} µm from the heated face: {r:.3g} K/W ({r / PAPER:.2f}); all the power into the half modelled "
            f"{2 * r:.3g} K/W ({2 * r / PAPER:.2f}); {unknowns:,} unknowns"
        )
        print(f"    T / T_max at {', '.join(f'{f:g}' for f in FIGURE_S3)} of the way from the far face: {ours} "
              f"(Fig. S3: {figure})")  # fmt: skip
