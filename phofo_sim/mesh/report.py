"""The mesh report: the measurements of a mesh (measurements.py) against its targets (MeshSettings, meshing.py).
Structure.mesh shows it, and every result keeps it."""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np

from ..materials import wavelength
from ..messages import ShowsTable, warn
from ..units import format_frequency
from .measurements import element_geometry, folded_elements, measure
from .meshing import FEWEST_ACROSS, FEWEST_AROUND, PHYSICS, MeshSettings, coarsened, local_target

if TYPE_CHECKING:
    from ngsolve import Mesh

    from ..materials import Material
    from ..model import Structure
    from ..typehints import Physics
    from .measurements import FeatureMeasurement

SIZE_PERCENTILE = 90  # "the element size of a region" in points per wavelength: this percentile of element sizes


@dataclass
class MeshReport(ShowsTable):
    """What a mesh has, measured: shown by Structure.mesh, kept with every result.

    `build_report` makes it. ``print(report)`` shows its `table`; `status_line` is the one line that the result
    tables carry. Each solve checks points per wavelength again at the frequency it solved for
    (`check_frequency`).

    Parameters
    ----------
    title : str
        The title of the report: the name of the structure.
    settings : MeshSettings
        The targets the mesh is measured against.
    elements : int
        The number of volume elements.
    elements_per_region : dict of str to int
        ``{region: number of elements}``.
    region_size : dict of str to float
        ``{region: element size}`` in µm: the `SIZE_PERCENTILE` percentile of the element sizes per region.
    features : list of FeatureMeasurement
        What each declared feature got.
    nominal : dict of str to float
        From the structure, for the check at solve time: its nominal frequencies in Hz, per physics.
    carriers : dict of str to list of str
        From the structure, for the check at solve time: ``{physics: the regions that carry it}``.
    materials : dict of str to Material
        From the structure, for the check at solve time: ``{region: Material}``.
    points_per_wavelength : dict of str to dict of str to float
        ``{physics: {region: value}}`` at the nominal frequencies.
    quality_min : float
        The lowest shape quality of the tetrahedra (1 = regular tetrahedron); nan for a mesh of prisms only (a film).
    quality_5th_percentile : float
        The 5th percentile of the shape quality of the tetrahedra.
    folded : int
        The number of curved elements that fold over; integrals over them are wrong.
    convergence : str, default "unknown"
        The recorded convergence state: "unknown" until ``ps.convergence``.
    coarsened : bool, default False
        The mesh grows coarser away from the structure's core (``MeshSettings.coarsening``). The region sizes,
        and so the points per wavelength, are then those in the core (elements whose centre lies in it; a region
        without any, such as a PML: all its elements), and each feature's target is its coarsened one
        (``meshing.local_target``).
    straightened : int, default 0
        The elements left straight because they folded when curved (``meshing.curve``).
    """

    title: str
    settings: MeshSettings
    elements: int
    elements_per_region: dict[str, int]
    region_size: dict[str, float]
    features: list[FeatureMeasurement]
    nominal: dict[str, float]
    carriers: dict[str, list[str]]
    materials: dict[str, Material]
    points_per_wavelength: dict[str, dict[str, float]]
    quality_min: float
    quality_5th_percentile: float
    folded: int
    convergence: str = "unknown"
    coarsened: bool = False
    straightened: int = 0

    # ------------------------------------------------------------------------------------------- reading it
    @property
    def below_target(self) -> list[FeatureMeasurement]:
        """The features with fewer elements than their target."""
        return [m for m in self.features if m.low]

    @property
    def not_found(self) -> list[FeatureMeasurement]:
        """Declared features whose probe points do not lie in their region: the declaration or geometry is off."""
        return [m for m in self.features if not m.found]

    def worst_per_group(self) -> dict[str, tuple[FeatureMeasurement, int, int]]:
        """The worst feature of each group.

        Returns
        -------
        dict of str to tuple
            ``{group: (worst measurement, number of features in the group, number below target)}``. The worst is
            the one with the fewest elements against its target.
        """
        groups = {}
        for m in self.features:
            groups.setdefault(m.feature.group, []).append(m)
        return {g: (min(ms, key=lambda m: m.ratio), len(ms), sum(m.low for m in ms)) for g, ms in groups.items()}

    def status_line(self) -> str:
        """One line for the header of a result table.

        Returns
        -------
        str
            The preset, how many features are below target (and their groups), the folded elements if there are
            any, and the convergence state.
        """
        low = self.below_target
        groups = sorted({m.feature.group for m in low})
        problems = (
            f"{len(low)} feature{'s' if len(low) != 1 else ''} below target ({', '.join(groups)})"
            if low
            else "all features on target"
        )
        if self.folded:
            problems += f" · {self.folded} folded elements"
        return f"mesh {self.settings.name} · {problems} · convergence {self.convergence}"

    def table(self) -> str:
        """The report as text.

        Returns
        -------
        str
            A line for the worst feature of each group, with what to type when it is below target; the points
            per wavelength of each physics; the element quality and the folded elements; how the mesh is
            coarsened, if it is; the elements straightened, if any; and the convergence state.
        """
        lines = [f'Mesh "{self.settings.name}": {self.title}, order {self.settings.order}, {self.elements:,} elements']
        lines.append(f"  {'feature':<32} {'elements':>9} {'target':>7}")
        rows = self.worst_per_group()
        if not rows:
            lines.append("  No thin features declared. Check show_mesh() for regions that need refining.")
        for group, (m, count, low) in rows.items():
            label = m.feature.name if count == 1 else f"{m.feature.name} (worst of {count})"
            if not m.found:
                status = f"NOT FOUND: only {m.region_share:.0%} of the probe points are in {m.feature.region!r}"
            elif m.low:
                status = "LOW -> " + self._suggestion(m)
            else:
                status = "ok"
            lines.append(f"  {label:<32} {m.elements:>9.1f} {m.target:>7.0f}   {status}")
        for physics, values in self.points_per_wavelength.items():
            target = self.settings.points_per_wavelength[physics]
            text = ", ".join(f"{region} {value:.1f}" for region, value in values.items())
            low = [region for region, value in values.items() if value < target]
            flag = f"LOW in {', '.join(low)}" if low else "ok"
            lines.append(
                f"  points per wavelength, {physics} at {format_frequency(self.nominal[physics])}: "
                f"{text} (target {target})   {flag}"
            )
        missing = [p for p in PHYSICS if p not in self.points_per_wavelength]
        if missing:
            lines.append(f"  points per wavelength: no nominal frequency for {', '.join(missing)}, not checked")
        fold_text = "ok" if not self.folded else "FOLDED: integrals over these elements are wrong"
        lines.append(
            f"  quality: min {self.quality_min:.2f}, 5th percentile {self.quality_5th_percentile:.2f}; "
            f"folded after curving: {self.folded}   {fold_text}"
        )
        if self.coarsened:
            c = self.settings.coarsening
            lines.append(
                f"  coarsened away from the core: elements growing from its edge to {c.max_factor:g}x at "
                f"{c.reach():g} µm, features down to {FEWEST_ACROSS:g} across and {FEWEST_AROUND:g} around; "
                "points per wavelength in the core"
            )
            curves = f"  curved edges: radius / {self.settings.curvature_safety:g} in the core"
            if c.curvature_floor:
                bands = [
                    f"{size * 1e3:.0f} nm" + (f" to {end:.2f} µm" if end is not None else " beyond")
                    for end, size in c.curvature_floor
                ]
                curves += f", no finer than {', '.join(bands)} from its edge"
            lines.append(curves)
        if self.straightened:
            lines.append(f"  straightened: {self.straightened:,} elements that folded when curved (meshing.curve)")
        lines.append(f"  convergence: {self.convergence}")
        return "\n".join(lines)

    def _suggestion(self, m: FeatureMeasurement) -> str:
        """What to type for a feature below target: its group's target raised by one, and, for a feature whose
        target is lower away from the core (Coarsening), the uniform mesh as well."""
        name = self.settings.name
        preset_target = self.settings.target(m.feature)
        new_target = int(np.ceil(preset_target)) + 1
        if m.feature.kind == "perimeter":
            raised = f'mesh("{name}", perimeter={new_target})'
        elif m.feature.group == "pml":
            raised = f'mesh("{name}", pml_layers={new_target})'
        else:
            raised = f'mesh("{name}", across={{"{m.feature.group}": {new_target}}})'
        if self.coarsened and m.target < preset_target:
            return f'{raised}, or uniform: mesh("{name}", coarsening=False)'
        return raised

    # ------------------------------------------------------------------------------------- solve-time check
    def points_per_wavelength_at(
        self, physics: Physics, frequency: float, order: int | None = None
    ) -> dict[str, float]:
        """Points per wavelength at a frequency, for the regions that carry this physics.

        Parameters
        ----------
        physics : {"optics", "mechanics"}
            Whose wavelength in each material.
        frequency : float
            The frequency, in Hz.
        order : int, optional
            The element order of the solve. Default: the one the mesh settings assume.

        Returns
        -------
        dict of str to float
            ``{region: points per wavelength}``: order · wavelength / element size of the region.
        """
        order = order or self.settings.order
        values = {}
        for region, size in self.region_size.items():
            if region in self.carriers[physics]:
                values[region] = order * wavelength(physics, self.materials[region], frequency) / size
        return values

    def check_frequency(
        self, physics: Physics, frequency: float, strict: bool = False, order: int | None = None
    ) -> dict[str, float]:
        """Warn when a region has fewer points per wavelength than the target, at the frequency solved for.

        Parameters
        ----------
        physics : {"optics", "mechanics"}
            The physics that was solved.
        frequency : float
            The frequency that was actually solved for, in Hz.
        strict : bool, default False
            Raise instead of warning.
        order : int, optional
            The element order of that solve. Default: the one the mesh settings assume.

        Returns
        -------
        dict of str to float
            ``{region: points per wavelength}`` at this frequency (`points_per_wavelength_at`).

        Raises
        ------
        ValueError
            With `strict`, if a region has fewer points per wavelength than the target.

        Warns
        -----
        SimulationWarning
            Without `strict`, if a region has fewer points per wavelength than the target.
        """
        values = self.points_per_wavelength_at(physics, frequency, order)
        target = self.settings.points_per_wavelength[physics]
        low = {region: value for region, value in values.items() if value < target}
        if low:
            text = ", ".join(f"{region} {value:.1f}" for region, value in low.items())
            message = (
                f"At {format_frequency(frequency)} the {physics} mesh has fewer points per wavelength than "
                f"the target {target}: {text}. The {physics} result may be inaccurate. Mesh with a finer "
                f"preset, or raise the target: mesh(..., points_per_wavelength={{'{physics}': {target + 2}}})."
            )
            if strict:
                raise ValueError(message)
            warn(message)
        return values


def build_report(mesh: Mesh, structure: Structure, settings: MeshSettings, title: str = "") -> MeshReport:
    """Measure a mesh against its targets, feature by feature (``structure.features``).

    Parameters
    ----------
    mesh : ngsolve.Mesh
        The mesh, curved.
    structure : Structure
        The structure the mesh is of.
    settings : MeshSettings
        The targets to measure against.
    title : str, default ""
        The title of the report. Default: the name of the structure.

    Returns
    -------
    MeshReport
        The measurements, with the points per wavelength at the nominal frequencies of the structure.

    Warns
    -----
    SimulationWarning
        If curved elements fold over: integrals over them, and so g0 and the mode fields there, are wrong.
    """
    geometry = element_geometry(mesh)
    regions = geometry["region"]
    roles = structure.roles()
    elements_per_region = {r: int(np.sum(regions == r)) for r in roles}
    graded = coarsened(structure, settings)
    in_core = structure.core_distance(geometry["centre"]) <= 1e-9 if graded else np.ones(len(regions), bool)
    region_size = {}
    for r in roles:
        if elements_per_region[r]:
            chosen = (regions == r) & in_core
            chosen = chosen if chosen.any() else regions == r
            region_size[r] = float(np.percentile(geometry["size"][chosen], SIZE_PERCENTILE))
    from ..model.symmetry import independent_vectors

    lattice = independent_vectors(list(structure.lattice.values()))
    features = [
        measure(
            mesh,
            feature,
            local_target(structure, settings, feature),
            geometry["size"],
            geometry["height"],
            lattice,
            structure.region_family(feature.region),
        )
        for feature in structure.features
    ]
    folded = getattr(mesh, "folded", None)  # counted by meshing.curve, if it curved this mesh
    # the quality of the tetrahedra; prisms have none (nan), and a film has no tetrahedra
    quality = np.asarray(geometry["quality"], dtype=float)
    tetrahedra = quality[np.isfinite(quality)]
    report = MeshReport(
        title=title or structure.name,
        settings=settings,
        elements=int(mesh.ne),
        elements_per_region=elements_per_region,
        region_size=region_size,
        features=features,
        nominal=dict(structure.nominal),
        carriers={physics: structure.carriers(physics) for physics in PHYSICS},
        materials=dict(structure.materials),
        points_per_wavelength={},
        quality_min=float(tetrahedra.min()) if tetrahedra.size else float("nan"),
        quality_5th_percentile=float(np.percentile(tetrahedra, 5)) if tetrahedra.size else float("nan"),
        folded=folded_elements(mesh) if folded is None else folded,
        coarsened=graded,
        straightened=int(getattr(mesh, "straightened", 0)),
    )
    for physics in PHYSICS:
        if structure.nominal.get(physics):
            report.points_per_wavelength[physics] = report.points_per_wavelength_at(physics, structure.nominal[physics])
    if report.folded:
        warn(
            f"{report.folded} curved elements fold over (their Jacobian changes sign). Integrals over them, and so "
            f"g0 and the mode fields there, are wrong. Lower the curve order, or refine near sharp corners."
        )
    return report
