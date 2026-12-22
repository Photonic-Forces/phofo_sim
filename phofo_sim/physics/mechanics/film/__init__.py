r"""Thin films: a stressed film as a two-dimensional plate, for structures too thin for solid elements.

A trampoline, a spiderweb or a patterned membrane of silicon nitride is 20 to 100 nm thick and millimetres across.
Tetrahedra cannot fill that, and need not: across so thin a film nothing varies but the bending. So the film is
its outline, meshed in the plane z = 0, with its thickness h as a number::

    from phofo_sim.physics.mechanics import film

    nitride = Isotropic("SiN", n=2.0, E=250e9, nu=0.23, rho=3100, film_stress=1.07e9)
    sheet = film.from_face(outline, nitride, thickness=0.05)    # a netgen.occ face with named edges; µm
    released = film.release(sheet)                              # the film stress, relaxed in the plane
    modes = film.solve(sheet, near=130e3, prestress=released)   # out-of-plane modes and their dilution
    print(modes)

.. For readers of the code; the site lists these itself.

    model.py
        Plate: the mesh of the outline, the material, the thickness, the mirror lines; ``from_face`` meshes one.
    release.py
        ``film.release``: the plane-stress release of the film stress (the 2D form of ``mechanics.release``),
        geometrically nonlinear; ``nonlinear=False`` for the linear one.
    modes.py
        ``film.solve``: the out-of-plane modes of the plate under that stress, with D_Q and the effective mass; a
        Kirchhoff plate, or ``plate="mindlin"``.

The edges of the outline carry the conditions, with the names of the solid models: "outer" where the film is
held (clamped: no displacement and no slope), "free" for an etched edge, "sym_x" and "sym_y" for mirror lines at
x = 0 and y = 0 (``from_face`` names those two itself, and the edges left without a name "free").

What is solved. In the plane, the release of a film stress σ0 (plane stress, Q the reduced stiffness of the
material, which may be anisotropic):

.. math::

    \int \varepsilon(v) : Q : \varepsilon(u_s) \, dA = -\int \sigma_0 : \varepsilon(v) \, dA, \qquad
    \sigma = \sigma_0 + Q : \varepsilon(u_s)

Out of the plane, for the deflection w (Kirchhoff plate: no shear, a normal stays normal), with κ the curvatures
(w_xx, w_yy, 2 w_xy):

.. math::

    \omega^2 \int \rho h \, w v \, dA
        = {} & \underbrace{\int \kappa(v) \cdot \frac{h^3}{12} Q \cdot \kappa(w) \, dA}_{\text{bending}} \\
        & + \underbrace{\int h \, \sigma_{ab} \, \partial_a w \, \partial_b v \, dA}
            _{\text{geometric stiffness of the released stress}}

and the dissipation dilution of a mode is the ratio of the two energies, D_Q = 1 + W_geometric / W_bending, as
for the solids (mechanics/prestress.py). In a film the stress carries almost all of the energy, so D_Q
is large (10² to 10⁵), and it is set by where the film still bends: within a distance of about
h √(E / 12σ) of a clamped edge, and at sharp turns of the mode. The mesh must resolve that distance at the clamps
(``Plate.boundary_layer``; ``from_face`` refines there).

The bending term has second derivatives, which the usual (H1) elements only have inside each element. The form
used is the C0 interior penalty method: H1 elements of order 3, the jump of the slope across each element edge
penalised and the moment's work on that jump added, which keeps the matrix symmetric and consistent. Clamped
edges and mirror lines of even modes hold the slope at zero in the same way.

The release and the plate (VALIDATION.md, "Stressed films: Mindlin plates and a nonlinear release"):

- ``film.release(sheet)`` measures the strain by Green-Lagrange, ½ (Fᵀ F − I), so that a release which turns beams
  in the plane gets their stress right (``nonlinear=False``: the linear strain). On a web of rings (Shin 2022) the
  optimised mode's D_Q is 31% higher than linear, and within 2% of the paper's; on a trampoline 1% higher, on a
  tree and a string the same.
- ``film.solve(..., plate="mindlin")``, off by default, lets the normal tilt (shear): within 0.6% in D_Q of the
  Kirchhoff plate on every validated film, closer to the solid on a ribbon only a few thicknesses wide; about
  twice the unknowns.

Not in this model: the in-plane modes of the film, a stress that varies through the thickness (a film that
curls), a film that buckles or wrinkles (the mode solve warns when ω² < 0), light, and radiation into the
substrate.
"""

from __future__ import annotations

from .model import Film, Plate, boundary_layer, from_face, name_mirror_edges, plane_stress_stiffness
from .modes import FilmMode, FilmModes, solve
from .release import FilmRelease, release
