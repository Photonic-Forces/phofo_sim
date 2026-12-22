"""Meshing a Structure: resolution targets and the mesh report. (Pictures of a mesh: plotting/mesh.py.)

The mesh decides the accuracy more than any other setting. So:

* A preset ("smoke", "medium", "fine") is a set of *targets*, not element sizes: elements across each declared
  feature, elements around each hole, points per wavelength in each material, layers in the PML. The mesher
  turns the targets into local element sizes for this particular design.
* After meshing, the mesh report measures what the mesh actually has, feature by feature, and flags what is
  below target. Netgen treats the sizes as guides, so the report measures rather than assumes.
* Each solve checks points per wavelength again at the frequency it actually solved for
  (MeshReport.check_frequency).

"Element size" here is the edge of a regular tetrahedron with the element's volume, (6√2 V)^(1/3): one number
per element that does not depend on how the element is shaped. A prism of a swept PML counts as the three
tetrahedra that fill it. A region's size is the 90th percentile of its elements' sizes.

The target numbers in meshing.py are calibrated from convergence runs on the Chan 2012 and Chen 2026 cavities and a
fabricated snowflake cavity (VALIDATION.md, "The mesh targets, calibrated"): smoke is within 0.1% in the frequencies and
about 0.5% in g0 of finer meshes there.

.. For readers of the code; the site lists these itself.

    Where things are, each file building on the ones above it:

        measurements.py   what a mesh has: element sizes and shapes, the boundaries on its outside, the normal of a
                          flat boundary, the periodic identifications, the elements across each declared feature,
                          the PML's attenuation and how finely its mesh follows the decay
        meshing.py        MeshSettings and the presets; element sizes and the netgen call (generate)
        report.py         MeshReport: the measurements against the targets
        convergence.py    ps.convergence, which refines a structure from a preset and records whether a quantity has
                          converged there; the report of every later mesh of it at that preset shows the state
        film.py           films and stacks meshed in prisms, apart from the rest: an outline in triangles, extruded
                          (extrude_film, extrude_stack, is_film), for Model.from_mesh. Import them from
                          phofo_sim.mesh.film

To mesh your own structure you need none of these files: structure.mesh("medium") and the report it prints are
the whole interface. meshing.py is the one to read to change how a mesh is made.
"""

from __future__ import annotations

from .convergence import convergence
from .measurements import (
    element_geometry,
    folded_elements,
    identification_translations,
    outside_boundaries,
    plane_normal,
    pml_attenuation,
    pml_resolution,
)
from .meshing import PRESETS, Coarsening, MeshSettings, generate, local_target, preset
from .report import build_report
