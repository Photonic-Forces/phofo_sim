r"""Benchmark: the stress between two aluminium contacts on oxidized silicon at 3 K, against Conti et al. 2024.

Conti, Dhomkar, Ross, Mansir & Morton, "Donor-bound-exciton strain microscopy in silicon devices", arXiv
2408.17382 (2024): phosphorus donors implanted 150 nm deep between two 30 nm aluminium contacts (thermally
evaporated at 300 °C) on 11 nm of thermal oxide (grown at 950 °C) on float-zone silicon, measured at 3 K. The
splitting of the donor-bound exciton line, calibrated on bulk silicon under uniaxial stress (Table I, Eq. 4: the
von Mises stress σ_v ≈ C ΔE, C = 34(3) GPa/eV), maps the stress in the 20 µm gap between the contacts (Fig. 4a,
c), against their finite-element model (Fig. 4b, d) of the thermal contraction from the oxide's and the aluminium's
fabrication temperatures down to 3 K. Agreement is "good, quantitative" along the line midway between the contacts;
towards the contacts the model rises faster than the measurement.

The model here (``build_model``): the 20 x 50 µm² device of Fig. 4b, a quarter of it (mirror planes x = 0 and y =
0 at the centre of the gap), the contacts 50 µm long (x from -25 to 25 µm) and 10 µm wide (``|y|`` from 10 to 20 µm),
each with a 10 µm wide lead (``|x|`` < 5 µm) going on beyond ``|y|`` = 20 µm to the edge of the model; 11 nm of oxide
over all of the silicon; the silicon 80 µm deep and 80 µm out from the centre, clamped there. It is meshed as a stack of
prisms (``mesh.film.extrude_stack``), the aluminium covering the contacts' faces of the outline only. Cooled in
stages (``mechanics.Cooldown``): the oxide from 1223 K, the aluminium put down on it at 573 K, both to 3 K.

Compared: σ_v at the donors' depth, 150 nm, along the line between the contacts (y = 0) and across the gap (x =
0), read off their figure (BENCHMARK_DATA.md, "Conti 2024": a logarithmic colour bar, ±10 %):

* the shape of their model (Fig. 4b), σ_v over its value at the centre, from the cooldown as they state it (the
  aluminium stress-free at 573 K). Its size is not compared: this model gives 3.3 times theirs, the same factor all
  along both lines, so the difference is in what their model was given (the aluminium's stress-free temperature, its
  E, ...), not in the field;
* their measurement (Fig. 4a) along y = 0, where they find their model agrees, from the aluminium stress-free at
  room temperature: linear-elastic from 573 K the aluminium would carry about 1.1 GPa, far above a thin film's
  yield stress, while from room temperature it carries 0.42 GPa and σ_v at the donors is the measured one to about
  10 % (1.29 times their model's at the centre: theirs is 0.78 of this). That the film relaxed above room
  temperature is the reading here, not the paper's.

σ_v at the donors is linear in the aluminium's stress (2.55e-3 of it at the centre; the oxide over all the silicon
adds nothing there). So the size of their map is the aluminium carrying 0.33 GPa at 3 K, and the measured 0.40 GPa:
linear-elastic, stress-free at 249 K and 282 K. Put down at 573 K, a film that yields at 0.33 to 0.40 GPa while it
cools would give either, with the same shape. Their paper names no yield stress and no plasticity.

What is not known of their model: the elastic constants (not given; silicon's of Hall 1967 here, aluminium's and
the oxide's from ``electrode_metal`` and ``thermal_oxide``), the silicon's orientation (the contacts along <110>
here), its size and its conditions, whether the oxide is patterned (all over the silicon here: a thermal oxide
under MOS contacts), the depth their maps are taken at, and whether they are averaged over the 4 µm laser spot (not
here). The aluminium is linear elastic here: cooled from 573 K it would carry about 1.1 GPa, far above the yield
stress of a thin film.

The model is too big for a desktop shared with other runs even at "smoke" (219k unknowns, about 5 GB with what the
process holds): a simulation computer's.

References
----------
Conti, Dhomkar, Ross, Mansir and Morton, "Donor-bound-exciton strain microscopy in silicon devices", arXiv
2408.17382 (2024).

Examples
--------
>>> from phofo_sim.benchmarks import conti2024
>>> print(conti2024.run("smoke").table())
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from . import BenchmarkReport, Comparison, references

if TYPE_CHECKING:
    from ..model import Model
    from ..physics.mechanics import Release

GAP, CONTACT_LENGTH, CONTACT_WIDTH, LEAD = 20.0, 50.0, 10.0, 10.0  # µm (Fig. 4b, from the figure's paths)
OXIDE, ALUMINIUM = 0.011, 0.030  # µm (Methods)
SIDE, DEPTH = 80.0, 80.0  # µm: the quarter's side and the silicon's depth
DONORS = 0.150  # µm below the surface
COLD = 3.0  # K
STRESS_FREE = {"oxide": 1223.15, "al": 573.15}  # K: 950 °C growth, 300 °C evaporation
RELAXED = {"oxide": 1223.15, "al": 293.15}  # K: the aluminium stress-free at room temperature (module docstring)
LEVELS = {
    "smoke": dict(order=2, far=6.0, near=0.8, top_prism=0.05, ratio=1.6),
    "full": dict(order=2, far=4.0, near=0.5, top_prism=0.03, ratio=1.45),
}

# Fig. 4 is read off in references.toml, [conti2024] (fem_along_x, fem_along_y, measured_along_x): σ_v in MPa at 150
# nm (assumed) along y = 0 and along x = 0.
EDGE = 9.0  # µm: from here to the contact (at 10 µm) σ_v rises by about 3 centre values per µm: the figure's ±0.2 µm counts


def materials() -> dict:
    """Silicon (the contacts along [110]), the oxide and the aluminium, each with its α(T).

    Returns
    -------
    dict of str to Material
        ``{"si": ..., "oxide": ..., "al": ...}``.
    """
    from ..materials import Silicon, electrode_metal, thermal_oxide

    return {"si": Silicon(orientation=45.0), "oxide": thermal_oxide(), "al": electrode_metal("Al")}


def outline(near: float):
    """The quarter's outline: the contact, its lead, a refined band along the contact's edge, and the rest.

    Faces "contact", "lead", "near", "bare"; edges ``sym_x``, ``sym_y`` and "outer".

    Parameters
    ----------
    near : float
        The triangles' size in the band along the contact's inner edge and end, in µm.

    Returns
    -------
    netgen.occ.TopoDS_Shape
        The glued faces.
    """
    from netgen.occ import Glue, WorkPlane

    def rectangle(x0, y0, x1, y1):
        return WorkPlane().MoveTo(x0, y0).Rectangle(x1 - x0, y1 - y0).Face()

    half_gap, half_length = GAP / 2, CONTACT_LENGTH / 2
    contact = rectangle(0, half_gap, half_length, half_gap + CONTACT_WIDTH)
    lead = rectangle(0, half_gap + CONTACT_WIDTH, LEAD / 2, SIDE)
    band = rectangle(0, half_gap - 2.0, half_length + 2.0, half_gap) + rectangle(
        half_length, half_gap, half_length + 2.0, half_gap + CONTACT_WIDTH
    )
    band = band - contact
    bare = rectangle(0, 0, SIDE, SIDE) - contact - lead - band
    contact.name, lead.name, band.name, bare.name = "contact", "lead", "near", "bare"
    band.maxh = near
    shape = Glue([bare, band, contact, lead])
    for edge in shape.edges:
        x, y = edge.center.x, edge.center.y
        if abs(x) < 1e-9:
            edge.name = "sym_x"
        elif abs(y) < 1e-9:
            edge.name = "sym_y"
        elif abs(x - SIDE) < 1e-9 or abs(y - SIDE) < 1e-9:
            edge.name = "outer"
    return shape


def build_model(far: float, near: float, top_prism: float, ratio: float, order: int) -> Model:
    """The quarter of the device in prisms (module docstring), as a Model.

    Regions "si", "oxide", "al"; the silicon's surface at z = DEPTH.

    Parameters
    ----------
    far, near : float
        The triangles' size elsewhere and along the contact's edge, in µm.
    top_prism, ratio : float
        The thickness of the silicon's top prism, in µm, and the ratio from one prism to the next one down.
    order : int
        The element order (for the mesh's settings).

    Returns
    -------
    Model
        The model, with its mirror planes x and y.
    """
    from ..mesh.film import extrude_stack
    from ..mesh.meshing import preset
    from ..model import Model

    count = int(np.ceil(np.log(1 + DEPTH * (ratio - 1) / top_prism) / np.log(ratio)))
    prisms = top_prism * ratio ** np.arange(count)[::-1]  # bottom up
    layers = [("si", DEPTH, list(prisms)), ("oxide", OXIDE, 1), ("al", ALUMINIUM, 2, ["contact", "lead"])]
    mesh = extrude_stack(outline(near), layers, far, between=["si_oxide", "oxide_al"], bottom="outer")
    return Model.from_mesh(
        mesh, materials(), mirrors=("x", "y"), name="Conti 2024 device", settings=preset("medium", order=order),
        nominal={"mechanics": 1e8},
    )  # fmt: skip


def von_mises(released: Release, x: float, y: float, depth: float = DONORS) -> float:
    """σ_v (Pa) at a point under the surface.

    Parameters
    ----------
    released : Release
        The release of the cooldown.
    x, y : float
        The point in the plane, in µm, from the centre of the gap.
    depth : float, default DONORS
        Below the silicon's surface, in µm.

    Returns
    -------
    float
        The von Mises stress.
    """
    s = released.stress_at((x, y, DEPTH - depth))
    normal = (s[0] - s[1]) ** 2 + (s[1] - s[2]) ** 2 + (s[2] - s[0]) ** 2
    return float(np.sqrt(normal / 2 + 3 * (s[3] ** 2 + s[4] ** 2 + s[5] ** 2)))


def run(level: str = "smoke", backend: str = "auto") -> BenchmarkReport:
    """The device cooled to 3 K, σ_v at the donors against Conti 2024's Fig. 4.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        The mesh (`LEVELS`).
    backend : str, default "auto"
        The direct solver.

    Returns
    -------
    BenchmarkReport
        σ_v against their model and their measurement; ``results``: the release and the model.
    """
    from ..physics import mechanics

    settings = LEVELS[level]
    reference = references("conti2024")
    tolerances = reference[level]
    fem_along_x, fem_along_y, measured_along_x = (
        {float(at): float(value) for at, value in reference[key]}
        for key in ("fem_along_x", "fem_along_y", "measured_along_x")
    )
    model = build_model(settings["far"], settings["near"], settings["top_prism"], settings["ratio"], settings["order"])
    order = settings["order"]
    stated = mechanics.release(model, order=order, cooldown=mechanics.Cooldown(COLD, STRESS_FREE), backend=backend,
                               quiet=True)  # fmt: skip
    relaxed = mechanics.release(model, order=order, cooldown=mechanics.Cooldown(COLD, RELAXED), backend=backend,
                                quiet=True)  # fmt: skip
    report = BenchmarkReport("conti2024", level)
    shape, measured_source = "Conti 2024 Fig. 4b (their FEM), over its centre", "Conti 2024 Fig. 4a (measured)"
    centre, theirs_centre = von_mises(stated, 0.0, 0.0), fem_along_x[0.0]
    for x, theirs in fem_along_x.items():
        if x:
            report.comparisons.append(Comparison(f"σ_v at x = {x:g}, y = 0 µm / at the centre",
                                                 von_mises(stated, x, 0.0) / centre, theirs / theirs_centre,
                                                 tolerances["shape_rel_tol"], shape))  # fmt: skip
    for y, theirs in fem_along_y.items():
        tolerance = tolerances["edge_rel_tol" if y >= EDGE else "shape_rel_tol"]
        report.comparisons.append(Comparison(f"σ_v at x = 0, y = {y:g} µm / at the centre",
                                             von_mises(stated, 0.0, y) / centre, theirs / theirs_centre, tolerance,
                                             shape))  # fmt: skip
    for x, measured in measured_along_x.items():
        report.comparisons.append(Comparison(f"σ_v at x = {x:g}, y = 0 µm, Al stress-free at 293 K (MPa)",
                                             von_mises(relaxed, x, 0.0) / 1e6, measured,
                                             tolerances["measured_rel_tol"], measured_source))  # fmt: skip
    report.notes = {
        "σ_v at the centre from Al at 573 K / their model's": centre / 1e6 / theirs_centre,
        "σ_v at the centre from Al at 573 K / the measured": centre / 1e6 / measured_along_x[0.0],
        "stages (Al at 573 K)": [(s["start"], s["end"], s["born"]) for s in stated.info.get("stages", [])],
        "mean stress in the Al, xx yy (MPa), from 573 K": stated.mean_stress("al")[:2] / 1e6,
        "mean stress in the Al, xx yy (MPa), from 293 K": relaxed.mean_stress("al")[:2] / 1e6,
        "mean stress in the oxide, xx yy (MPa)": stated.mean_stress("oxide")[:2] / 1e6,
        "elements": model.mesh.ne,
        "unknowns": stated.info["unknowns"],
        "seconds": stated.info["seconds"] + relaxed.info["seconds"],
    }
    report.results = {"stated": stated, "relaxed": relaxed, "model": model}
    return report
