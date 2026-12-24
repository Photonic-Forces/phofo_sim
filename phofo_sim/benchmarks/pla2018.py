r"""Benchmark: the strain under an aluminium wire on silicon after a cooldown, against Pla et al. 2018's model.

Pla, Bienfait, Pauka, ... Bertet, Morton, Phys. Rev. Applied 9, 044014 (2018), doi 10.1103/PhysRevApplied.9.044014:
bismuth donors implanted 50-150 nm under the 5 µm wide, 50 nm thick, 700 µm long aluminium inductor of a
superconducting LC resonator on (001) silicon, the wire along [110], measured at 20 mK. The donors' spin
resonance lines are split and broadened by the strain of the wire's thermal contraction, which their finite-element
model (App. D) reproduces "without a single free parameter": the aluminium stress-free at room temperature, where it was
evaporated, cooled to 20 mK with the temperature-dependent expansion of both materials and silicon's anisotropic
stiffness. Their Fig. 10 maps the six strain components under half the wire, 0-5 µm across it and 0-1 µm deep,
in the cubic axes, on a colour scale of ±2e-4.

The model here is the same: a cross-section of the wire on a silicon substrate, 30 µm wide (half, the mirror
x = 0 at the wire's centre) and 30 µm deep, clamped at its far faces, a slab along the wire between two mirror
planes (plane strain: the wire is 140 times longer than it is wide), cooled from 293.15 to 0.02 K
(``mechanics.Cooldown``). x is across the wire ([1-10]), y along it ([110]), z up, the silicon below z = 0.

Compared, at points 0-5 µm from the wire's centre and 0.1-0.6 µm deep, read off their Fig. 10 (BENCHMARK_DATA.md,
"Pla 2018"): the strain across the wire (ε_⊥ = ε_xx here; (ε_11 + ε_22)/2 ± ε_12 in the cubic axes, the strain
along the wire, the other sign, being zero), the vertical strain ε_zz and the shear ``|ε_⊥z|`` (√2 ``|ε_23|`` in the
cubic axes). Not their measurement: the strain is what their spectra were computed from, and the check of it against the
spectra is their paper's.

What is not known of their model, and so a part of the difference: the aluminium's E and ν (not given; Ranjan et
al. 2021, the same group and kind of device, give E = 70 GPa, ν = 0.33, used here), the size and the conditions
of their substrate, and the expansion data, which they took from Swenson 1983 (Si) and Nix & MacNair 1941 and Fang &
Lo 2000 (Al) and which are taken here from Middelmann 2015 and the sources of ``materials.electrode_metals``. The
figure is read to ±0.06e-4 away from the edge, and the edge of the wire in it lies at 2.41 µm, not 2.5: the
points 0.4-0.6 µm from the edge carry that too.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from . import BenchmarkReport, Comparison, references

if TYPE_CHECKING:
    from ..model import Model
    from ..physics.mechanics import Release

HALF_WIDTH, THICKNESS = 2.5, 0.05  # µm: the wire (App. D; Fig. 1a caption)
SUBSTRATE, DEPTH, SLAB = 30.0, 30.0, 0.5  # µm: the half-width and depth of the silicon, the slab along the wire
NEAR = (6.0, 2.0)  # µm: the half-width and depth of the refined block under the wire
COLD = 0.02  # K
SILICON_STIFFNESS = (165.7e9, 63.9e9, 79.6e9)  # Pa: Hopcroft, Nix & Kenny, JMEMS 19, 229 (2010), Pla's ref. [42]
ALUMINIUM = (70e9, 0.33, 2700.0)  # E (Pa), ν, ρ: Ranjan et al., PRX 11, 031036 (2021), Table II
READ = (1.0, 1.0, np.sqrt(2))  # the reading error of ε_⊥, ε_zz, |ε_⊥z| in that of one component (√2 |ε_23|)
STRONG = 0.4  # 1e-4: the strains read well enough (to ±0.1e-4) for the scale between theirs and ours
LEVELS = {
    "smoke": dict(order=2, near=0.1, wire=0.025, far=3.0),
    "full": dict(order=3, near=0.05, wire=0.0125, far=2.0),
}

# Their Fig. 10, digitized (BENCHMARK_DATA.md): (distance from the wire's centre, depth) in µm ->
# (ε_⊥, ε_zz, |ε_⊥z|), in units of 1e-4. "core": away from the wire's edge; "edge": 0.4-0.6 µm from it.
FIGURE_10 = {
    "core": {
        (0.0, 0.1): (-0.52, 0.17, 0.0),
        (0.0, 0.3): (-0.52, 0.17, 0.0),
        (0.0, 0.6): (-0.52, 0.17, 0.0),
        (1.0, 0.1): (-0.62, 0.23, 0.0),
        (1.0, 0.3): (-0.56, 0.17, 0.10),
        (4.0, 0.1): (0.24, -0.07, 0.0),
        (4.0, 0.3): (0.24, -0.07, 0.0),
        (5.0, 0.1): (0.12, -0.03, 0.0),
        (5.0, 0.3): (0.12, -0.03, 0.0),
    },
    "edge": {
        (2.0, 0.1): (-1.71, 0.33, 0.62),
        (2.0, 0.3): (-0.45, -0.32, 0.58),
        (3.0, 0.1): (0.81, -0.27, 0.18),
        (3.0, 0.3): (0.48, -0.03, 0.37),
    },
}


def materials() -> dict:
    """The silicon (the wire along [110]) and the aluminium, each with its α(T).

    Returns
    -------
    dict of str to Material
        ``{"si": ..., "si_near": ..., "al": ...}``.
    """
    from ..materials import Isotropic, Silicon, metal_expansion

    silicon = Silicon(stiffness=SILICON_STIFFNESS, orientation=45.0).cite(
        "(C11, C12, C44)", "Hopcroft, Nix & Kenny, JMEMS 19, 229 (2010) (Pla 2018's ref. [42])"
    )
    E, nu, rho = ALUMINIUM
    aluminium = Isotropic(
        "Al (Ranjan 2021)", E=E, nu=nu, rho=rho, thermal_expansion=metal_expansion("Al"),
        source="Ranjan et al., PRX 11, 031036 (2021), Table II; α(T): metal_expansion('Al')",
    )  # fmt: skip
    return {"si": silicon, "si_near": silicon, "al": aluminium}


def build_model(near: float, wire: float, far: float) -> Model:
    """The cross-section (module docstring), as a Model.

    Regions "si" (the substrate), "si_near" (the same silicon, a block refined under the wire) and "al"; faces
    ``sym_x`` (the wire's centre), ``sym_y`` (both faces of the slab), "outer" (the far side and the bottom),
    "free" (the surface and the wire).

    Parameters
    ----------
    near, wire, far : float
        The element sizes in the refined block, in the wire and elsewhere, in µm.

    Returns
    -------
    Model
        The model, with its mirror planes x and y.
    """
    from netgen.occ import Glue, OCCGeometry
    from ngsolve import Mesh

    from ..geom import primitives as P
    from ..model import Model

    block = P.box((0, 0, -NEAR[1]), (NEAR[0], SLAB, 0))
    substrate = (P.box((0, 0, -DEPTH), (SUBSTRATE, SLAB, 0)) - block).mat("si")
    block = block.mat("si_near")
    al = P.box((0, 0, 0), (HALF_WIDTH, SLAB, THICKNESS)).mat("al")
    substrate.maxh, block.maxh, al.maxh = far, near, wire
    shape = Glue([substrate, block, al])
    P.name_outside_faces(shape, mirrors=("x", "y"))
    for face in shape.faces:
        if P.on_plane(face, 1, SLAB):
            face.name = "sym_y"  # the slab's far face: a second mirror plane of the same parity (plane strain)
        elif (face.name or "").startswith("sym_"):
            continue
        elif P.on_plane(face, 0, SUBSTRATE) or P.on_plane(face, 2, -DEPTH):
            face.name = "outer"
        else:
            face.name = "free"
    mesh = Mesh(OCCGeometry(shape).GenerateMesh(maxh=far, grading=0.3))
    return Model.from_mesh(mesh, materials(), mirrors=("x", "y"), nominal={"mechanics": 1e9}, name="Pla 2018 wire")


def strains(released: Release, distance: float, depth: float) -> tuple[float, float, float, float]:
    """(ε_⊥, ε_zz, ``|ε_⊥z|``, ε_∥) at a point under or beside the wire, from the release.

    Parameters
    ----------
    released : Release
        The release of the cooldown.
    distance, depth : float
        From the wire's centre and below the surface, in µm.

    Returns
    -------
    tuple of float
        The strain across the wire, the vertical strain, the shear in the cross-section and the strain along the
        wire (zero in plane strain).
    """
    e = released.strain_at((distance, SLAB / 2, -depth))
    return float(e[0]), float(e[2]), float(abs(e[4])), float(e[1])


def run(level: str = "smoke", backend: str = "auto") -> BenchmarkReport:
    """The cross-section cooled to 20 mK, its strain against Pla 2018's Fig. 10.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        The mesh and element order (`LEVELS`).
    backend : str, default "auto"
        The direct solver.

    Returns
    -------
    BenchmarkReport
        The strain at each point against the figure; ``results``: the release and the model.
    """
    from ..physics import mechanics

    settings = LEVELS[level]
    entry = references("pla2018")
    tolerances = entry[level]
    model = build_model(settings["near"], settings["wire"], settings["far"])
    cooldown = mechanics.Cooldown(to=COLD)
    released = mechanics.release(model, order=settings["order"], cooldown=cooldown, backend=backend, quiet=True)
    report = BenchmarkReport("pla2018", level)
    source = "Pla 2018 Fig. 10, digitized"
    ours_all, theirs_all = [], []
    for where, points in FIGURE_10.items():
        relative, absolute = tolerances[f"{where}_rel_tol"], tolerances["abs_tol"]
        for (distance, depth), reference in points.items():
            ours = strains(released, distance, depth)
            for name, value, theirs, read in zip(("ε_⊥", "ε_zz", "|ε_⊥z|"), ours, reference, READ):
                # |ours - theirs| <= relative |theirs| + the reading of the figure, as a relative error
                tolerance = relative + read * absolute / abs(theirs) if theirs else read * absolute
                label = f"{name} at {distance:g} µm, {depth:g} µm deep (1e-4)"
                report.comparisons.append(Comparison(label, value * 1e4, theirs, tolerance, source))
                if abs(theirs) >= STRONG:
                    ours_all.append(value * 1e4)
                    theirs_all.append(theirs)
    along = max(abs(strains(released, d, z)[3]) for points in FIGURE_10.values() for d, z in points)
    report.comparisons.append(
        Comparison("largest |ε_∥| (1e-4; plane strain)", along * 1e4, 0.0, entry["plane_strain_abs_tol"], "exact")
    )
    ours_all, theirs_all = np.array(ours_all), np.array(theirs_all)
    report.notes = {
        "scale ours / theirs (least squares, |ε| ≥ 0.4e-4)": float(ours_all @ theirs_all / (theirs_all @ theirs_all)),
        "mismatch Al - Si, 293 K → 20 mK": float(cooldown.mismatch("al", model.materials["al"])[0]),
        "elements": model.mesh.ne,
        "unknowns": released.info["unknowns"],
        "seconds": released.info["seconds"],
    }
    report.results = {"release": released, "model": model}
    return report
