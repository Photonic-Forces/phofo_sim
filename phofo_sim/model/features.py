"""Features: the critical dimensions of a structure, which the mesh must resolve.

A geometry builder (or the user) declares them, the mesher refines around them, and the mesh report counts how
many elements each one actually got.

Two kinds::

    across(name, segments, ...)     a thickness, web, gap or width. Each segment is a straight line through the
                                    feature, from one side to the other; the report counts the elements along it.
    thickness(name, x, y, t, region)  the across feature of a slab cut in half by the mirror plane z = 0.
    perimeter(name, points, ...)    the outline of a hole. The points follow the outline, just inside the
                                    material; the report counts the elements along it.

Features of the same kind of thing share a `group` ("thickness", "web", "width", "perimeter", "pml"). The mesh
preset gives one target per group, and the report shows the worst feature of each group.

Example, a 220 nm slab cut by the mirror plane z = 0 (so only the upper half is modelled)::

    ps.features.across("slab thickness", [((0, 0, 0), (0, 0, 0.11))], group="thickness", region="si",
                       mirrored=True)

``mirrored=True`` says that the segment runs from a mirror plane to the far side: it is half of the real
feature, so its element count is doubled in the report and its target applies to the whole feature.

``whole_region=True`` says that the dimension holds everywhere in its region, as a slab thickness does: the mesher
then limits the element size in the whole region, not only along the probe line.

A feature is a declaration only, known without a mesh. Counting the elements it got is a measurement of a mesh,
in phofo_sim/mesh (`measure`).

Thin regions that the declarations miss can be looked for in the CAD faces and added (experimental:
phofo_sim/experimental/detect.py, group "auto").
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np

if TYPE_CHECKING:
    from collections.abc import Iterable

    from numpy.typing import ArrayLike

KINDS = ("across", "perimeter")


@dataclass
class Feature:
    """One critical dimension.

    Create it with `across` or `perimeter` rather than directly.

    Parameters
    ----------
    name : str
        Shown in the report, e.g. "web, holes 3-4".
    kind : {"across", "perimeter"}
        The kind of feature.
    group : str
        The target group, e.g. "web"; the preset sets one target per group.
    segments : list
        For "across", a list of (start, end) points (µm); for "perimeter", a list of one array of points, shape
        (n, 3).
    region : str, optional
        The region the feature lies in ("si"); the report checks that the mesh has it there.
    scale : float, default 1.0
        How many times its modelled part the real feature is: 2 when it is cut in half by a mirror plane (across),
        or 1 / fraction of the outline that is modelled (perimeter).
    whole_region : bool, default False
        The dimension holds throughout the region (a slab thickness), so the whole region is refined.

    Raises
    ------
    ValueError
        If `kind` is not "across" or "perimeter".
    """

    name: str
    kind: str
    group: str
    segments: list
    region: str | None = None
    scale: float = 1.0
    whole_region: bool = False

    def __post_init__(self) -> None:
        if self.kind not in KINDS:
            raise ValueError(f"Feature kind must be one of {KINDS}, not {self.kind!r}.")

    @property
    def length(self) -> float:
        """The real size of the feature (µm): the width across, or the full perimeter."""
        if self.kind == "across":
            return min(np.linalg.norm(np.subtract(end, start)) for start, end in self.segments) * self.scale
        points = np.asarray(self.segments[0])
        return float(np.sum(np.linalg.norm(np.diff(points, axis=0), axis=1))) * self.scale

    def sample_lines(self, points_per_segment: int = 200) -> list[np.ndarray]:
        """The points at which the mesh is probed.

        Parameters
        ----------
        points_per_segment : int, default 200
            The number of points along each segment of an "across" feature. A perimeter is probed at its own
            points.

        Returns
        -------
        list of ndarray
            For each segment (or the outline), the points as an array of shape (n, 3), in µm. The points of a
            segment stay a hair inside its ends, which lie on boundaries.
        """
        if self.kind == "perimeter":
            return [np.asarray(self.segments[0], dtype=float)]
        lines = []
        for start, end in self.segments:
            start, end = np.asarray(start, float), np.asarray(end, float)
            # Stay a hair inside the ends, which lie on boundaries where point location is ambiguous.
            s = np.linspace(1e-4, 1 - 1e-4, points_per_segment)
            lines.append(start + s[:, None] * (end - start))
        return lines

    def refinement_points(self, size: float) -> np.ndarray:
        """Points along the feature where the mesher limits the element size.

        Parameters
        ----------
        size : float
            The largest distance between neighbouring points, in µm.

        Returns
        -------
        ndarray of float, shape (n, 3)
            The points, in µm, at most `size` apart.
        """
        lines = []
        if self.kind == "perimeter":
            outline = np.asarray(self.segments[0], dtype=float)
            for a, b in zip(outline[:-1], outline[1:]):
                n = max(1, int(np.ceil(np.linalg.norm(b - a) / size)))
                lines.append(a + np.linspace(0, 1, n, endpoint=False)[:, None] * (b - a))
            lines.append(outline[-1:])
        else:
            for start, end in self.segments:
                start, end = np.asarray(start, float), np.asarray(end, float)
                n = max(2, int(np.ceil(np.linalg.norm(end - start) / size)) + 1)
                lines.append(start + np.linspace(0, 1, n)[:, None] * (end - start))
        return np.concatenate(lines)


def across(
    name: str,
    segments: Iterable[tuple[Iterable[float], Iterable[float]]],
    group: str = "across",
    region: str | None = None,
    mirrored: bool = False,
    whole_region: bool = False,
) -> Feature:
    """A thickness, web, gap or width: `segments` are lines (start, end) straight through it (µm).

    Parameters
    ----------
    name : str
        Shown in the report, e.g. "web, holes 3-4".
    segments : iterable of (start, end)
        One or more lines straight through the feature, from one side to the other, each a pair of points
        (x, y, z) in µm. The report uses the one with the fewest elements.
    group : str, default "across"
        The target group, e.g. "thickness", "web" or "width"; the mesh preset gives one target per group.
    region : str, optional
        The region the feature lies in, e.g. "si".
    mirrored : bool, default False
        Set it when each segment runs from a mirror plane to the far side, so that it is half of the real
        feature: its element count is doubled in the report and its target applies to the whole feature.
    whole_region : bool, default False
        Set it when the dimension holds throughout `region` (a slab thickness): the mesher then limits the
        element size in the whole region, not only along the probe line.

    Returns
    -------
    Feature
        The feature, of kind "across".

    Raises
    ------
    ValueError
        If `whole_region` is set without a `region`, or if there is no segment.
    """
    if whole_region and region is None:
        raise ValueError(f"Feature {name!r}: whole_region=True needs the region it applies to.")
    segments = [(tuple(map(float, start)), tuple(map(float, end))) for start, end in segments]
    if not segments:
        raise ValueError(f"Feature {name!r} needs at least one segment.")
    return Feature(name, "across", group, segments, region, 2.0 if mirrored else 1.0, whole_region)


def thickness(name: str, x: float, y: float, t: float, region: str) -> Feature:
    """The thickness of a slab that the mirror plane z = 0 cuts in half.

    Parameters
    ----------
    name : str
        Shown in the report, e.g. "slab thickness".
    x : float
        Where the thickness is probed: the x of the line, in µm.
    y : float
        The y of the line, in µm.
    t : float
        The full thickness of the slab, in µm.
    region : str
        The region of the slab. The thickness holds throughout it, so the whole region is refined.

    Returns
    -------
    Feature
        The "across" feature of group "thickness": a line at (x, y) from the plane z = 0 to the surface z = t / 2.
    """
    return across(
        name, [((x, y, 0.0), (x, y, t / 2))], group="thickness", region=region, mirrored=True, whole_region=True
    )


def perimeter(
    name: str, points: ArrayLike, group: str = "perimeter", region: str | None = None, fraction: float = 1.0
) -> Feature:
    """The outline of a hole: `points` follow it, just inside the material (µm).

    Parameters
    ----------
    name : str
        Shown in the report.
    points : array_like of float, shape (n, 3)
        Points that follow the outline, just inside the material, in µm; at least three.
    group : str, default "perimeter"
        The target group.
    region : str, optional
        The region the points lie in, e.g. "si".
    fraction : float, default 1.0
        The part of the full outline that the points cover (0.5 for a hole cut in half by a mirror plane, 0.25
        for a quarter). The target applies to the full outline.

    Returns
    -------
    Feature
        The feature, of kind "perimeter".

    Raises
    ------
    ValueError
        If `points` is not an (n, 3) array with n >= 3, or if `fraction` is not in (0, 1].
    """
    points = np.asarray(points, dtype=float)
    if points.ndim != 2 or points.shape[1] != 3 or len(points) < 3:
        raise ValueError(f"Feature {name!r}: points must be an (n, 3) array with n >= 3.")
    if not 0 < fraction <= 1:
        raise ValueError(f"Feature {name!r}: fraction must be in (0, 1], not {fraction}.")
    return Feature(name, "perimeter", group, [points], region, 1.0 / fraction)
