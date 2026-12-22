r"""What the nanoparticle benchmarks share (rouxel2020, panais2023, panais2024, park2012, fiedler2025, duh2020): no
case of its own.

A particle on a substrate or a membrane, a quarter of it between two mirrors, heated evenly by a flash of 1 J:

- ``flash()``: the flash, a rectangle FLASH = 1 fs long (a uniform start for every time these cases look at);
- ``flash_rise(model)``: ΔT₀ = 1/(c V), what the flash's heat makes of the particle before any of it leaves;
- ``reduced_particle(...)``: ``thermal.reduce`` of the particle heated evenly, kept in a dict when the same one is
  asked for again; ``normalized_cooling(reduced, times)``: its mean over ΔT₀;
- ``compare_with_laplace(...)``: the particle's mean by the reduced model against ``thermal.invert``, as rows of
  a report; ``compare_figure(...)``: rows against values read off a figure;
- ``mark_faces(shape, rules)`` and ``quarter_model(...)``: the faces of a builder named by predicates, and its tail
  (mesh, curve, Model).

>>> reduced = nanoparticle.reduced_particle(model, (1e-12, 1e-8), order, fixed=["outer"], interfaces={"interface": G})
>>> nanoparticle.normalized_cooling(reduced, times)                    # the particle's ΔT/ΔT₀ after the flash
"""

from __future__ import annotations

from typing import TYPE_CHECKING

from . import Comparison, shared

if TYPE_CHECKING:
    from collections.abc import Callable, Mapping, Sequence
    from typing import Any

    import numpy as np
    from netgen.occ import TopoDS_Shape
    from numpy.typing import ArrayLike

    from ..materials import Material
    from ..model import Model
    from ..physics.thermal import ReducedThermal
    from ..physics.thermal.pulses import Rectangle
    from . import BenchmarkReport

FLASH = 1e-15  # s, the pulse's width: a uniform start


def flash() -> Rectangle:
    """The flash: 1 J absorbed evenly over FLASH.

    Returns
    -------
    Rectangle
        ``pulses.Rectangle`` of power 1/FLASH and width FLASH, from t = 0.
    """
    from ..physics.thermal import pulses

    return pulses.Rectangle(power=1 / FLASH, width=FLASH)


def particle_volume(model: Model, region: str = "particle") -> float:
    """The whole particle's volume, in m³ (the model holds one of its mirror images).

    Parameters
    ----------
    model : Model
        The meshed structure.
    region : str, default "particle"
        The particle's region.

    Returns
    -------
    float
        The volume of the region on the (curved) mesh times the model's mirrors.
    """
    from ngsolve import Integrate

    part = Integrate(1.0, model.mesh, definedon=model.mesh.Materials(region)) * 1e-18
    return float(part * model.mass_factor)


def flash_rise(model: Model, region: str = "particle") -> float:
    """ΔT₀ of the flash: 1 J over the particle's heat capacity, 1/(c V), in K.

    Parameters
    ----------
    model : Model
        The meshed structure.
    region : str, default "particle"
        The particle's region.

    Returns
    -------
    float
        The rise of the particle were the flash's heat all in it, evenly.
    """
    return 1.0 / (model.materials[region].volumetric_heat_capacity * particle_volume(model, region))


def reduced_particle(
    model: Model,
    window: tuple[float, float],
    order: int,
    backend: str = "auto",
    cache: dict | None = None,
    **conditions: Any,
) -> ReducedThermal:
    """The reduced model of the particle heated evenly (``thermal.reduce``), kept in `cache` if one is given.

    Parameters
    ----------
    model : Model
        The meshed structure, with a region "particle".
    window : tuple of float
        (t_min, t_max) of ``thermal.reduce``, in s.
    order : int
        The element order.
    backend : str, default "auto"
        The direct solver.
    cache : dict, optional
        Where the reduced models are kept, by the model, the window, the order, the solver and the conditions: the
        same ones asked for again are not solved again. The dict keeps every model in it (and its matrices) alive:
        give one only where a reduced model is used more than once, and let it go with the run.
    **conditions
        The boundary conditions of ``thermal.reduce``: ``fixed``, ``convective``, ``interfaces``.

    Returns
    -------
    ReducedThermal
        The reduced model.
    """
    from ..physics import thermal

    key = (id(model), tuple(float(t) for t in window), order, backend, repr(sorted(conditions.items())))
    if cache is not None and key in cache:
        return cache[key]
    reduced = thermal.reduce(
        model,
        thermal.uniform(model, ["particle"]),
        times=window,
        order=order,
        quiet=True,
        backend=backend,
        **conditions,
    )
    if cache is not None:
        cache[key] = reduced  # holds its model, so the id stays this model's
    return reduced


def normalized_cooling(reduced: ReducedThermal, times: ArrayLike) -> np.ndarray:
    """The particle's mean after the flash over ΔT₀ = 1/(c V).

    Parameters
    ----------
    reduced : ReducedThermal
        From `reduced_particle`.
    times : array_like of float
        The times since the flash began, in s.

    Returns
    -------
    ndarray of float
        ΔT/ΔT₀ at each time: e^{-(t - FLASH/2)/τ} for a particle that cools with one time τ.
    """
    return reduced.source_weighted(flash(), times) / flash_rise(reduced.model)


def compare_with_laplace(
    report: BenchmarkReport,
    reduced: ReducedThermal,
    times: Sequence[float],
    tolerance: float,
    quantity: str,
    order: int,
    backend: str = "auto",
    over: float = 1.0,
    **conditions: Any,
) -> None:
    """Add to a report: the particle's mean after the flash by the reduced model against ``thermal.invert``.

    Parameters
    ----------
    report : BenchmarkReport
        The report; one comparison per time is appended.
    reduced : ReducedThermal
        From `reduced_particle`; the inverse Laplace transform is taken on its model.
    times : sequence of float
        The times, in s.
    tolerance : float
        The relative tolerance of each comparison.
    quantity : str
        The name of each comparison, a format string that takes the time in ns, e.g. ``"mean at {:g} ns (K/J)"``.
    order : int
        The element order.
    backend : str, default "auto"
        The direct solver.
    over : float, default 1.0
        Both sides are divided by this (`flash_rise` for ΔT/ΔT₀; 1 for K/J).
    **conditions
        The boundary conditions of ``thermal.invert``, those the reduced model was made with.
    """
    from ..physics import thermal

    model = reduced.model
    means = reduced.source_weighted(flash(), times) / over
    inverted = thermal.invert(
        model,
        thermal.uniform(model, ["particle"]),
        flash(),
        times,
        order=order,
        quiet=True,
        backend=backend,
        **conditions,
    )
    for j, t in enumerate(times):
        laplace = shared.region_mean(model, inverted.temperature(j))
        report.comparisons.append(Comparison(quantity.format(t * 1e9), means[j], laplace / over, tolerance, "Laplace"))


def compare_figure(
    report: BenchmarkReport,
    label: str,
    ours: Sequence[float],
    paper: Mapping[Any, float],
    tolerance: float | Sequence[float],
    source: str,
) -> None:
    """Add to a report: our values against those read off a figure, one comparison per point.

    Parameters
    ----------
    report : BenchmarkReport
        The report; one comparison per point of `paper` is appended, in its order.
    label : str
        The name of each comparison, a format string that takes the point's key, e.g. ``"Fig. 3f: ΔT' at {:g} ns"``.
    ours : sequence of float
        Our value at each point, in the order of `paper`.
    paper : dict
        ``{key: value}``: the figure's points (a time, a frequency, a name) and the values read off.
    tolerance : float or sequence of float
        The relative tolerance, of all points or of each.
    source : str
        Where the values come from, e.g. ``"Rouxel FEM (read off)"``.
    """
    tolerances = tolerance if isinstance(tolerance, (list, tuple)) else [tolerance] * len(paper)
    for (key, reference), value, allowed in zip(paper.items(), ours, tolerances):
        report.comparisons.append(Comparison(label.format(key), value, reference, allowed, source))


def mark_faces(
    shape: TopoDS_Shape, rules: Sequence[tuple[Callable[[Any], bool], str | None, float | None]]
) -> TopoDS_Shape:
    """Name and refine the faces of a shape by predicates: each face takes the first rule it satisfies.

    Parameters
    ----------
    shape : netgen.occ.TopoDS_Shape
        The geometry, its outside faces already named (``primitives.name_outside_faces``).
    rules : sequence of (callable, str or None, float or None)
        ``(predicate, name, maxh)``: a face for which ``predicate(face)`` holds gets the name (unless None) and
        the element size in µm (unless None); the rules after it are not tried for that face.

    Returns
    -------
    netgen.occ.TopoDS_Shape
        The shape itself.
    """
    for face in shape.faces:
        for predicate, name, maxh in rules:
            if predicate(face):
                if name is not None:
                    face.name = name
                if maxh is not None:
                    face.maxh = maxh
                break
    return shape


def quarter_model(shape: TopoDS_Shape, regions: dict[str, Material], order: int, maxh: float, name: str) -> Model:
    """The tail of a builder: mesh a quarter between the mirrors x and y, curve it, and make the Model.

    Parameters
    ----------
    shape : netgen.occ.TopoDS_Shape
        The geometry, its faces named.
    regions : dict of str to Material
        The material of each region.
    order : int
        The element order, of the curved mesh and of the Model's settings.
    maxh : float
        The largest element, in µm (grading 0.3).
    name : str
        The Model's name.

    Returns
    -------
    Model
        The meshed structure, mirrors x and y, with the "medium" preset at this order.
    """
    from netgen.occ import OCCGeometry
    from ngsolve import Mesh

    from ..mesh.meshing import preset
    from ..model import Model

    mesh = Mesh(OCCGeometry(shape).GenerateMesh(maxh=maxh, grading=0.3))
    mesh.Curve(order)
    return Model.from_mesh(mesh, regions, mirrors=("x", "y"), name=name, settings=preset("medium", order=order))
