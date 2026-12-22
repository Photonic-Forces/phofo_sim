r"""Inverse design: density-based topology optimization on a pixel grid (a start).

.. For readers of the code; the site lists these itself.

    density.py
        PixelGrid, the cone filter (mirrored, solid beyond a wall), projection, DesignField (fixed solid and void
        regions, the chain rule), SIMP and Pedersen interpolations, the filter radius and thresholds for a minimum
        feature size and for an etch, Offset (a geometric etch by a distance).
    elastic2d.py
        PixelModel: plane stress or plane strain of any solid Material on the pixels, its eigenmodes, the
        eigenvalue derivative and the adjoint of any functional of a mode (ModeAdjoint).
    constraints.py
        Connectivity (virtual temperature), GeometricLengthScale (Zhou et al. 2015), fabrication_check (thin solid,
        narrow gaps, sharp void corners), floating_pieces.
    mma.py
        The optimizers: the method of moving asymptotes (MMA) and its globally convergent GCMMA (Svanberg).
    outline.py
        A black-and-white design as smooth closed splines (mirrored, continued through a wall, floating islands
        dropped), its checks against the pixels, a geometric etch, and the OCC face of a window of it, for a
        body-fitted 3D model.

What is here is general: any 2D elastic design whose objective is a functional of one mode. The objective, its
explicit derivative and the run loop belong to the script that uses them, and so do 3D models built on an outline.
Not here yet: 3D pixels, and shape derivatives on a body-fitted mesh.

Practical notes. The code above carries them where it can.

1.  The robust formulation does not enforce a minimum width by itself. A feature thinner than the minimum
    survives in the nominal design when it vanishes in the eroded or dilated design at no cost, such as a small
    hole inside a wide piece. Add the geometric constraints (GeometricLengthScale), and check with
    fabrication_check too: a slot just below the minimum can pass the geometric measure.
2.  Eroded and dilated designs are not an etch at narrow features. etch_thresholds moves a straight edge by the
    etch; across a feature about the filter radius wide the filtered field never reaches 1, and both edges move
    much further: the eroded design can cut a narrow neck, and the dilated one widen it by far more than the
    etch. A piece left floating is held by the void stiffness alone, and Connectivity does not see a small
    island. Check the real tolerance with a geometric offset of the outline (a distance transform), and follow
    floating_pieces of every realization.
3.  The box shapes the design where it ends. Below a free edge that is only the end of the box, not of the
    physics, keep a void band as wide as the minimum void, so that the design hangs free of it.
4.  The frequency of a design with grey edges is low. With SIMP p = 3 a pixel at rho_bar 0.5 has half the mass
    and an eighth of the stiffness, so a design with narrow features lies below its own black-and-white outline.
    Hold a frequency window on black-and-white material, or end the continuation with a linear stiffness.
5.  2D is for comparing designs. A slab lies between plane stress and plane strain, and where depends on the
    width of the design's features. Decide in 3D.
6.  An objective that rewards light material, such as the motion per phonon at a fixed frequency, prefers grey
    over solid until the projection is sharp: only the black-and-white end of a beta continuation counts.
    PedersenMass(exponent < 1) makes grey heavier.
7.  Follow one mode. The nominal design follows its mode by the overlap with the previous one
    (PixelModes.overlaps); the eroded and dilated designs take the mode that overlaps the nominal one most. The
    mode can switch at a step of beta, or when the eroded design loses its connection.
8.  Pixels cost accuracy. Through pixels and back to splines a narrow neck comes back slightly wider (about 1 nm
    on 5 nm pixels, half that on 2.5 nm): smaller differences between designs need smaller pixels.
9.  An optimizer can exploit the eroded and dilated thresholds: with the filtered field just above the eroded
    threshold the nominal design is solid, and the worst of the three is tuned by the level of the filtered field
    rather than by the edges. Offset erodes and dilates by a fixed distance instead.
10. Solve the adjoint of a mode without a border. The bordered matrix [[K - λM, Mq], [qᵀM, 0]], factorized as
    phofo_sim factorizes symmetric matrices, can miss the solve residual (VALIDATION.md, "The pixel model and its
    gradients"). ModeAdjoint uses Nelson's method and refines each solve.
11. Start with MMA. GCMMA's guarantee assumes a smooth problem that does not change; here the followed mode, the
    connections of the eroded design and every step of beta break that. A run is not bitwise reproducible
    (multithreaded round-off), and from a grey start two runs can end in different designs.
12. Stop on the design, not on the step. A few edge pixels can go back and forth at the move limit after the
    design has stopped changing: stop when the objective has settled at the last beta, and keep the best feasible
    design there.
"""

from . import constraints, density, elastic2d, mma, outline
from .constraints import Connectivity, GeometricLengthScale, fabrication_check, floating_pieces
from .density import (
    SIMP,
    ConeFilter,
    DesignField,
    Offset,
    PedersenMass,
    PixelGrid,
    cone_filter,
    etch_thresholds,
    filter_radius,
    greyness,
    minimum_widths,
    project,
    robust_thresholds,
    thresholds_for_radius,
)
from .elastic2d import ModeAdjoint, PixelModel, PixelModes, plane_stiffness
from .mma import GCMMA, MMA
