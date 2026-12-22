"""The contract between geometry and physics: Structure (before meshing) and Model (meshed).

A geometry builder (geom.nanobeam, or your own netgen.occ code) makes a Structure. The physics modules accept
any Model, so they never need to know which builder made it.

The split: a Structure holds everything that is known without a mesh (geometry, materials, mirror planes and
their symmetry classes, lattice, mass factor). A Model is one mesh of it, and holds what needs the mesh. One
Structure gives many Models, e.g. a coarse and a fine mesh in a convergence study, and each result keeps its own.

::

    structure = nanobeam.unit_cell(design, "mirror")      # a Structure: geometry, materials, symmetry, features
    model = structure.mesh("medium")                      # a Model: prints the mesh report
    model.summary()

The rules every Structure follows, so that the physics can rely on them:

* Regions (netgen "materials") are named in `materials`, each with a Material. A region in ``pml.regions`` is a
  perfectly matched layer; the others are solids (with a stiffness) or air.
* Boundaries on the outside of the model have canonical names:

  ``sym_<name>``
      the faces in the mirror plane <name> listed in `mirrors`: sym_x, sym_y, sym_z for the
      planes x = 0, y = 0, z = 0, or any named plane, e.g. sym_m60 (phofo_sim/model/symmetry.py)
  ``periodic_<name>``
      the two faces of a cell that are copies of each other, shifted by the lattice vector
      <name> (`periodic`): periodic_x for a period along x, periodic_a1 for a vector a1
  ``outer``
      everything else on the outside: the outer wall behind the PML, or the lid of
      the air above a unit cell
  ``free``
      optional: the surface of a solid that reaches beyond the air and the optical PML (a
      beam's supports, far from the light)
  ``electrode<anything>``
      optional: a metal surface on the outside of the model, for piezoelectricity
      (physics/piezo): electrode, electrode_top, electrode_left, ...
  ``load<anything>``
      optional: a free surface on the outside that a static load acts on (``piezo.static``)

  Interfaces inside the model may have any name (or none): an electrode between a solid and the air is such an
  interface, and is named as the user likes.
* ``outer`` is a perfect electric conductor for the optics and, where it touches a solid, clamped for the
  mechanics. In a model with a PML it lies behind the PML, where the field has decayed.
* ``free`` is a free surface for the mechanics and, like ``outer``, a perfect electric conductor for the optics: it
  lies beyond the optical PML, where the light has died out.
* ``electrode...`` faces are free surfaces for the mechanics (a thin film of metal, its mass left out) and perfect
  electric conductors for the optics. ``load...`` faces are free surfaces too, with whatever traction a static
  solve puts on them, and conductors for the optics.
* A region in ``held`` does not move: the mesher names the faces where a moving solid touches it ``held``, and
  the mechanics clamps them. A held solid is a dielectric for the optics and has no displacement.

Symmetry classes
----------------
Cutting a model at a mirror plane keeps one symmetry class of modes. `Model.optical_conditions` and
`Model.mechanical_conditions` turn a class into boundary conditions. Give the class of each mirror plane by its
condition, which is unambiguous::

    optics:     "pec" (tangential E = 0 on the plane) or "pmc" (tangential H = 0)
    mechanics:  "symmetric" (normal displacement = 0) or "antisymmetric" (tangential displacement = 0)

or as "even" / "odd": the parity of the vector field (E, or the displacement u) under the mirror. Even means the
field is its own mirror image: E_n and u_n are odd functions across the plane (so zero on it), the tangential
components even. So even = PMC = symmetric, odd = PEC = antisymmetric.

Papers label classes in different ways. The fundamental (TE-like) mode of a nanobeam has E_y even *as a
function* of y, which is PEC on y = 0, or "odd" by the vector convention above. Chan et al. 2012 call that class
"y-symmetric". The mechanical breathing modes are symmetric (even) in both conventions. When comparing with a
paper, use "pec" / "pmc" and check which one the paper means.

.. For readers of the code; the site lists these itself.

    Where things are:

        structure.py   Structure, PMLSpec, Film, the symmetry classes of the mirror planes
        model.py       Model, and the check that a mesh keeps the rules above
        symmetry.py    mirror planes in any direction, lattices, the symmetry group (ps.symmetry, ps.plane)
        features.py    critical dimensions the mesh must resolve (ps.features)
        check.py       check_structure: the builder contract tests on any Structure (ps.check_structure)
"""

from __future__ import annotations

from . import features, symmetry
from .check import StructureError, check_structure
from .model import HELD_BOUNDARY, Model, check_mesh_against_structure
from .structure import MECHANICAL_CLASS, OPTICAL_CLASS, Film, PMLSpec, Structure, symmetry_label
from .symmetry import AXES, plane
