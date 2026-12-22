r"""Benchmarks: static piezoelectric problems, a PZT-4 strip in pure bending, a PVDF bimorph cantilever and a
shear-actuated sandwich beam.

**The strip** (Ansys verification VM231 and VM-WB-MECH-109, after Parton, Kudryavtsev & Senik, Electromagnetoelasticity,
Applied Mechanics: Soviet Reviews 2, p. 28): PZT-4 occupying ``|x|`` ≤ l = 1 mm, ``|y|`` ≤ h = 0.5 mm, poled along y,
under pure bending σ_x = σ1 y at x = ±l, σ1 = -20 N/mm³, no electrodes. The exact solution (plane stress, which is also
exact in 3D for faces normal to z free of load) has, with the compliances at constant field s, d and ε^T,

.. math::
    u_x = s_{11}(1 - k_{31}) \sigma_1 x y, \quad
    u_y = s_{13}(1 - k_s) \sigma_1 y^2/2 - s_{11}(1 - k_{31}) \sigma_1 x^2/2, \quad
    \varphi = d_{31} \sigma_1 y^2 / (2 \varepsilon^T_{33}),

k_31 = d31²/(s11 ε33^T), k_s = d33 d31/(s13 ε33^T). At (l, h): u_x = -0.110 µm, u_y = 0.115 µm, φ = 27.378 V (the
Ansys tables), E_y = -109.51 V/mm. The model is an eighth: mirror planes x = 0 (u_x = 0), y = 0 (u_x = u_z = 0: the
bending is odd in y, and since e is odd under that plane the potential is even), z = 0; the load σ1 y on the face
x = l; u_y held at the origin (the one rigid motion left), and φ pinned at one vertex (only differences count). The
solution is quadratic, so order-2 elements give it to round-off: a test of `piezo.static`, of point supports and of a
traction that varies over a face.

The constants are VM231's PZT-4 (c^E, e, ε^S, `STRIP_PZT4`); they reproduce its s11, s13, d31, d33 and ε33^T to 3e-5.

**The bimorph** (BENCHMARK_DATA.md, "Piezoelectric statics"): two PVDF layers of 0.5 mm, poled in opposite directions,
100 mm long, a cantilever, 100 V across the whole thickness. The beam theory gives the tip deflection
δ = 3 d31 V L² / (8 H2²) = 33.0 µm (H2 one layer); the MathWorks plane-stress model 32.90 µm. A PVDF set of
E = 2 GPa, ν = 0.29, d31 = d32 = 22 pC/N, d33 = -30 pC/N, ε^T = 12 ε0 (MathWorks, after Hwang & Park 1993). Here the
3D beam is 5 mm wide (Tzou & Tseng's), with a mirror plane along its middle, the clamp at x = 0 ("outer").

**The shear-actuated beam** (Mahmud, IOSR J. Mech. Civ. Eng. 18(5), 22 (2021), arXiv 2110.11834; after Benjeddou,
Trindade & Ohayon 1997): a 100 mm cantilever, 30 mm wide, of two 8 mm aluminium faces (70 GPa, ν 0.35) on a 2 mm foam
core (35.3 MPa, ν 0.383), the core PZT-5H between x = 55 and 65 mm, poled along x, 20 V across its thickness: the field
normal to the poling shears the core (e15) and bends the beam. The paper's tip deflection is 82.965 nm,
simulated; with our PZT-5H (Auld's, `PZT`) the converged value is 80.2 nm (order 3, 2 mm elements; 80.4 at 4 mm), 3.4 %
below. The paper does not print the PZT's elastic and piezoelectric constants. It lists the foam's modulus as 35.3 GPa,
most likely a misprint for the MPa used here. The case checks electrodes on faces inside the solid, a rotated poling and
layers that are not piezoelectric; the comparison is at the 5 % the constants allow. Half the width is modelled (a
mirror plane along the middle). The face sheets are the paper's aluminium (70 GPa, ν 0.35, ρ 2700 kg/m³: the density
does not enter a static solve), not ``electrode_metal("Al")``.

The published values and the tolerances are in references.toml, ``[piezo_statics]``; so are the meshes, which the
example notebook reads from there too.
"""

from __future__ import annotations

import time
from dataclasses import replace
from typing import TYPE_CHECKING

import numpy as np

from ..materials import EPSILON_0, Isotropic, Material, rotation_about
from ..materials.base import isotropic_stiffness
from ..materials.tensors import (
    hexagonal_piezoelectric,
    hexagonal_voigt_matrix,
    rotate_matrix,
    rotate_piezoelectric,
    rotate_voigt,
)
from . import BenchmarkReport, Comparison, references
from .shared import name_octant_faces

if TYPE_CHECKING:
    from ..model import Model

# --------------------------------------------------------------------------------------------- the strip

STRIP_L, STRIP_H, STRIP_W = 1000.0, 500.0, 250.0  # µm: half length, half height, half width (any width)
SIGMA1 = -20e9  # N/m³: σ_x = σ1 y
STRIP_PZT4 = dict(
    stiffness=(13.9e10, 7.78e10, 7.43e10, 11.5e10, 2.56e10, 3.06e10),  # c11, c12, c13, c33, c44, c66
    piezoelectric=(12.7, -5.2, 15.1),  # e15, e31, e33
    dielectric=(728.5, 634.7),  # ε11^S, ε33^S relative
    density=7500.0,
)


def strip_material() -> Material:
    """VM231's PZT-4, poled along y (the crystal z turned onto y)."""
    R = rotation_about("x", -90.0)  # crystal z -> simulation y
    data = STRIP_PZT4
    eps = np.diag([data["dielectric"][0], data["dielectric"][0], data["dielectric"][1]])
    return Material(
        "PZT-4 (Ansys VM231), poled along y",
        6.0,
        density=data["density"],
        stiffness=rotate_voigt(hexagonal_voigt_matrix(*data["stiffness"]), R),
        piezoelectric=rotate_piezoelectric(hexagonal_piezoelectric(*data["piezoelectric"]), R),
        dielectric=rotate_matrix(eps, R),
    )


def strip_exact(x: float, y: float) -> dict[str, float]:
    """u_x, u_y (µm), φ (V) and E_y (V/m) of the exact solution at (x, y) in µm, φ = 0 at y = 0."""
    data = STRIP_PZT4
    c = hexagonal_voigt_matrix(*data["stiffness"])
    e = hexagonal_piezoelectric(*data["piezoelectric"])
    s = np.linalg.inv(c)
    d = e @ s
    eps_t = np.diag([data["dielectric"][0], data["dielectric"][0], data["dielectric"][1]]) * EPSILON_0 + e @ s @ e.T
    s11, s13, d31, d33, ep33 = s[0, 0], s[0, 2], d[2, 0], d[2, 2], eps_t[2, 2]
    k31, ks = d31**2 / (s11 * ep33), d33 * d31 / (s13 * ep33)
    X, Y = x * 1e-6, y * 1e-6
    return {
        "u_x": s11 * (1 - k31) * SIGMA1 * X * Y * 1e6,
        "u_y": (s13 * (1 - ks) * SIGMA1 * Y**2 / 2 - s11 * (1 - k31) * SIGMA1 * X**2 / 2) * 1e6,
        "potential": d31 * SIGMA1 * Y**2 / (2 * ep33),
        "E_y": -d31 * SIGMA1 * Y / ep33,
    }


def strip_model(element_size: float = 250.0) -> Model:
    """The eighth of the strip: ``sym_x``, ``sym_y``, ``sym_z``, ``load_end`` at x = l, ``free`` elsewhere."""
    from netgen.occ import Box, OCCGeometry, Pnt, X
    from ngsolve import Mesh

    from ..model import Model

    box = name_octant_faces(Box(Pnt(0, 0, 0), Pnt(STRIP_L, STRIP_H, STRIP_W)).mat("pzt"))
    box.faces.Max(X).name = "load_end"
    mesh = Mesh(OCCGeometry(box).GenerateMesh(maxh=element_size))
    return Model.from_mesh(mesh, {"pzt": strip_material()}, mirrors=("x", "y", "z"), name="PZT-4 strip")


def run_strip(level: str = "smoke", backend: str = "auto") -> BenchmarkReport:
    """The strip in pure bending against the exact solution and the Ansys tables, at (l, h, 0).

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        The tolerance (the mesh is the same: the solution is exact at order 2).
    backend : str, default "auto"
        The direct solver.

    Returns
    -------
    BenchmarkReport
        u_x, u_y, φ and E_y at the corner against the exact values; φ against the Ansys target 27.378 V.
    """
    from ngsolve import CF, grad, y

    from ..physics import piezo

    reference = references("piezo_statics")
    tolerance = reference[level]["strip_rel_tol"]
    model = strip_model()
    started = time.perf_counter()
    response = piezo.static(
        model,
        piezo.Electrodes(outer="insulating"),
        tractions={"load_end": CF((SIGMA1 * y * 1e-6, 0, 0))},  # y in µm
        parities={"y": "even"},  # e odd under y = 0, the bending odd: the potential even
        order=2,
        supports={(0.0, 0.0, 0.0): "y"},
        backend=backend,
    )
    u, phi = response.at(STRIP_L, STRIP_H, 0.0)
    u0, phi0 = response.at(0.0, 0.0, 0.0)
    point = model.mesh(STRIP_L, STRIP_H, 0.0)
    field_y = -complex(grad(response.potential)(point)[1]).real * 1e6  # V/m
    exact = strip_exact(STRIP_L, STRIP_H)
    report = BenchmarkReport("piezo_strip", level)
    report.comparisons = [
        Comparison("u_x at (l, h) (µm)", u[0], exact["u_x"], tolerance, "exact"),
        Comparison("u_y at (l, h) (µm)", u[1] - u0[1], exact["u_y"], tolerance, "exact"),
        Comparison("φ(l, h) - φ(0, 0) (V)", phi - phi0, exact["potential"], tolerance, "exact"),
        Comparison("E_y at (l, h) (V/m)", field_y, exact["E_y"], tolerance, "exact"),
        Comparison(
            "φ(l, h) - φ(0, 0), against Ansys (V)",
            phi - phi0,
            reference["ansys_potential_V"],
            reference["ansys_rel_tol"],
            "Ansys VM231 target",
        ),  # fmt: skip
    ]
    report.notes = {"elements": model.mesh.ne, "seconds": f"{time.perf_counter() - started:.1f}"}
    return report


# --------------------------------------------------------------------------------------------- the bimorph

BIMORPH_L, BIMORPH_HALF_WIDTH, BIMORPH_LAYER = 100000.0, 2500.0, 500.0  # µm
PVDF = dict(E=2.0e9, nu=0.29, d31=2.2e-11, d33=-3.0e-11, permittivity=12.0, density=1800.0)


def pvdf(poling: int = 1) -> Material:
    """PVDF (MathWorks's set, BENCHMARK_DATA.md), isotropic in its elasticity, poled along +z (1) or -z (-1).

    e = d c^E and ε^S = ε^T - d c^E dᵀ, from d31 = d32, d33 (d15 = 0) and ε^T = 12 ε0.
    """
    c = isotropic_stiffness(PVDF["E"], PVDF["nu"])
    d = np.zeros((3, 6))
    d[2, 0] = d[2, 1] = PVDF["d31"]
    d[2, 2] = PVDF["d33"]
    e = d @ c
    eps_s = PVDF["permittivity"] * np.eye(3) - (d @ c @ d.T) / EPSILON_0
    return Material(
        f"PVDF, poled {'+' if poling > 0 else '-'}z",
        2.0,
        density=PVDF["density"],
        stiffness=c,
        piezoelectric=poling * e,
        dielectric=eps_s,
    )


def bimorph_model(elements_along: int = 20) -> Model:
    """Half the bimorph (y ≥ 0): layers "top" (poled -z) and "bottom" (+z), clamped at x = 0 (``outer``),
    ``electrode_top`` and ``electrode_bottom`` on its faces, ``sym_y`` on its middle plane."""
    from netgen.occ import Box, Glue, OCCGeometry, Pnt
    from ngsolve import Mesh

    from ..model import Model

    t = BIMORPH_LAYER
    bottom = Box(Pnt(0, 0, -t), Pnt(BIMORPH_L, BIMORPH_HALF_WIDTH, 0)).mat("bottom")
    top = Box(Pnt(0, 0, 0), Pnt(BIMORPH_L, BIMORPH_HALF_WIDTH, t)).mat("top")
    shape = Glue([bottom, top])
    for face in shape.faces:
        face.name = "free"
        center = face.center
        if abs(center.x) < 1e-6:
            face.name = "outer"
        elif abs(center.y) < 1e-6:
            face.name = "sym_y"
        elif abs(center.z - t) < 1e-6:
            face.name = "electrode_top"
        elif abs(center.z + t) < 1e-6:
            face.name = "electrode_bottom"
    mesh = Mesh(OCCGeometry(shape).GenerateMesh(maxh=BIMORPH_L / elements_along))
    return Model.from_mesh(mesh, {"top": pvdf(-1), "bottom": pvdf(1)}, mirrors=("y",), name="PVDF bimorph")


def run_bimorph(level: str = "smoke", backend: str = "auto") -> BenchmarkReport:
    """The bimorph's tip deflection at 100 V against the beam theory and the plane-stress FE of the reference.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        The mesh (`references`) and the tolerance.
    backend : str, default "auto"
        The direct solver.

    Returns
    -------
    BenchmarkReport
        The deflection along the beam's middle at x = L; the deflections at 20, 40, ... mm as notes.
    """
    from ..physics import piezo

    reference = references("piezo_statics")
    settings = reference[level]
    model = bimorph_model(settings["bimorph_elements_along"])
    electrodes = piezo.Electrodes({"top": ["electrode_top"], "bottom": ["electrode_bottom"]}, outer="insulating")
    started = time.perf_counter()
    response = piezo.static(
        model, electrodes, voltages={"top": 100.0}, order=settings["bimorph_order"], backend=backend
    )
    deflection = [response.at(x, 0.0, 0.0)[0][2] for x in np.linspace(20000.0, BIMORPH_L, 5)]
    beam = 3 * PVDF["d31"] * 100.0 * (BIMORPH_L * 1e-6) ** 2 / (8 * (BIMORPH_LAYER * 1e-6) ** 2) * 1e6
    report = BenchmarkReport("piezo_bimorph", level)
    report.comparisons = [
        Comparison(
            "|tip deflection|, beam theory (µm)",
            abs(deflection[-1]),
            beam,
            settings["bimorph_beam_rel_tol"],
            "beam theory",
        ),
        Comparison(
            "|tip deflection|, MathWorks FE (µm)",
            abs(deflection[-1]),
            reference["mathworks_deflection_um"],
            settings["bimorph_fe_rel_tol"],
            "MathWorks FE",
        ),  # fmt: skip
    ]
    report.notes = {
        "deflection at x = 20, 40, 60, 80, 100 mm (µm)": ", ".join(f"{w:.4f}" for w in deflection),
        "elements": model.mesh.ne,
        "seconds": f"{time.perf_counter() - started:.1f}",
    }
    return report


# --------------------------------------------------------------------------------------------- the shear beam

SHEAR_L, SHEAR_HALF_WIDTH, SHEAR_FACE, SHEAR_HALF_CORE = 100000.0, 15000.0, 8000.0, 1000.0  # µm
SHEAR_PIEZO = (55000.0, 65000.0)  # µm: the PZT part of the core
POLED_ALONG_X = np.array([[0.0, 0.0, 1.0], [0.0, 1.0, 0.0], [-1.0, 0.0, 0.0]])  # rows: x, y, z in crystal axes


def shear_model(element_size: float) -> Model:
    """Half the sandwich beam (y ≥ 0): regions "al", "foam", "pzt"; clamped at x = 0 (``outer``), the PZT's faces
    ``electrode_top`` (z = +1 mm) and ``electrode_bottom`` (z = -1 mm)."""
    from netgen.occ import Box, Glue, OCCGeometry, Pnt
    from ngsolve import Mesh

    from ..materials import PZT
    from ..model import Model

    L, W, face, core = SHEAR_L, SHEAR_HALF_WIDTH, SHEAR_FACE, SHEAR_HALF_CORE
    start, end = SHEAR_PIEZO
    shape = Glue(
        [
            Box(Pnt(0, 0, core), Pnt(L, W, core + face)).mat("al"),
            Box(Pnt(0, 0, -core - face), Pnt(L, W, -core)).mat("al"),
            Box(Pnt(0, 0, -core), Pnt(start, W, core)).mat("foam"),
            Box(Pnt(start, 0, -core), Pnt(end, W, core)).mat("pzt"),
            Box(Pnt(end, 0, -core), Pnt(L, W, core)).mat("foam"),
        ]
    )
    for f in shape.faces:
        center = f.center
        f.name = "free"
        if abs(center.x) < 1e-6:
            f.name = "outer"
        elif abs(center.y) < 1e-6:
            f.name = "sym_y"
        elif start < center.x < end and abs(abs(center.z) - core) < 1e-6:
            f.name = "electrode_top" if center.z > 0 else "electrode_bottom"
    mesh = Mesh(OCCGeometry(shape).GenerateMesh(maxh=element_size))
    materials = {
        # ε of the passive layers: any, the electrodes fix the PZT's field
        "al": Isotropic("aluminium", E=70e9, nu=0.35, rho=2700.0, dielectric=1.0, source="Mahmud 2021, Table 1"),
        "foam": Isotropic("foam", E=35.3e6, nu=0.383, rho=32.0, dielectric=1.0, source="Mahmud 2021, Table 1"),
        "pzt": PZT("PZT-5H", rotation=POLED_ALONG_X),
    }
    return Model.from_mesh(mesh, materials, mirrors=("y",), name="shear-actuated beam")


def run_shear(level: str = "smoke", backend: str = "auto") -> BenchmarkReport:
    """The shear-actuated beam's tip deflection at 20 V against Mahmud's 82.965 nm (2021).

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        The mesh and order (`references`).
    backend : str, default "auto"
        The direct solver.

    Returns
    -------
    BenchmarkReport
        ``|u_z|`` at the tip, on the middle line; the deflection along the beam as a note.
    """
    from ..physics import piezo

    reference = references("piezo_statics")
    settings = reference[level]
    model = shear_model(settings["shear_element_size"])
    electrodes = piezo.Electrodes({"top": ["electrode_top"], "bottom": ["electrode_bottom"]}, outer="insulating")
    started = time.perf_counter()
    response = piezo.static(model, electrodes, voltages={"top": 20.0}, order=settings["shear_order"], backend=backend)
    deflection = [response.at(x, 0.0, 0.0)[0][2] * 1e3 for x in np.linspace(20000.0, SHEAR_L, 5)]  # nm
    report = BenchmarkReport("piezo_shear_beam", level)
    report.comparisons = [
        Comparison(
            "|tip deflection|, Mahmud 2021 (nm)",
            abs(deflection[-1]),
            reference["mahmud_deflection_nm"],
            settings["shear_rel_tol"],
            "Mahmud 2021 (simulated)",
        ),  # fmt: skip
    ]
    report.notes = {
        "deflection at x = 20, 40, 60, 80, 100 mm (nm)": ", ".join(f"{w:.3f}" for w in deflection),
        "elements": model.mesh.ne,
        "seconds": f"{time.perf_counter() - started:.1f}",
    }
    return report


def run(level: str = "smoke", backend: str = "auto") -> BenchmarkReport:
    """The three cases in one report.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        The meshes and the tolerances.
    backend : str, default "auto"
        The direct solver.

    Returns
    -------
    BenchmarkReport
        The comparisons and notes of `run_strip`, `run_bimorph` and `run_shear`, each labelled with its case.
    """
    parts = {
        "strip": run_strip(level, backend),
        "bimorph": run_bimorph(level, backend),
        "shear": run_shear(level, backend),
    }
    report = BenchmarkReport("piezo_statics", level)
    for name, part in parts.items():
        report.comparisons += [replace(c, quantity=f"{name}: {c.quantity}") for c in part.comparisons]
        report.notes.update({f"{name}: {k}": v for k, v in part.notes.items()})
    return report
