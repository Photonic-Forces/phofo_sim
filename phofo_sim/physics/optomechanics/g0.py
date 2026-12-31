r"""The optomechanical coupling g0 of optical and mechanical modes: moving-boundary (MB) and photoelastic (PE) terms.

>>> g = om.g0(optical_modes, mechanical_modes)     # ModeSets of the same Model
>>> print(g.table())

Several calls on one Model (the modes of one class after another) can share what does not depend on the modes, the
factorized extension of a displacement into the air above all:

>>> coupling = om.Coupling.for_modes(optical_modes)
>>> tables = [om.g0(optical_modes, modes, coupling=coupling) for modes in classes]
>>> coupling.close()

g0 is the shift of the optical frequency per zero-point amplitude of the mechanical mode,

.. math::

    g_0 = \frac{d\omega}{dx} \, x_\mathrm{zpf}, \qquad x_\mathrm{zpf} = \sqrt{\frac{\hbar}{2 M \Omega}},

with M the effective mass of the mode and Ω its angular frequency. Reported as g0/2π in Hz.

Moving boundary, computed in two ways and reported side by side:

* volume (the value used): the derivative of the discrete optical eigenvalue when the mesh moves with V, the
  displacement of the solid continued harmonically into the air (zero in the PML, on the outer boundary and in the held
  regions of ``Structure.held``, solids that do not move).
  No normals and no field traces at the surface, so sharp edges do no harm. It uses the quadrature rule of the optical
  eigenproblem, and divides by its xᵀ M x (`Coupling.mass_product`), plus the part of dispersive materials (below): the
  derivative of the complex eigenvalue, to 1e-6 against a finite difference (VALIDATION.md, "Complex coupling: the shape
  derivative of the complex eigenvalue").
* surface (a check): Johnson's formula,

  .. math::

      \frac{d\omega}{\omega} = -\frac{1}{2} \,
          \frac{\oint (V \cdot n) \left[ \Delta\varepsilon \, |E_t|^2 - \Delta(1/\varepsilon) \, |D_n|^2 \right] dA}
               {\int \varepsilon \, |E|^2 \, dV},

  in the up/down convention on each element face: down is the element, up its neighbour across the face, n the
  outward normal of the down side, Δε = ε_down - ε_up. Every face is visited from both sides and counted half,
  so no normal from the geometry or the mesh enters; faces between equal materials and outside faces give 0.

Photoelastic: the strain S of the mechanical mode changes the permittivity of each solid region by Δε = -ε² p S
(Voigt notation, S with engineering shears), with that region's ε and its rotated p, and that shifts the optical
mode by

.. math::

    \frac{d\omega}{\omega} = -\frac{1}{2} \,
        \frac{\int E^* \cdot \Delta\varepsilon \cdot E \, dV}{\int \varepsilon \, |E|^2 \, dV}, \qquad
    \Delta\varepsilon = -\varepsilon^2 \, p \, S,

both integrals outside the PML (`permittivity_change`). With ``Material.photoelastic_frame = "cylindrical"`` p is
given in (r, φ, z) about the z axis and turned to each point's azimuth, as for a ring of a cubic crystal in an
axisymmetric model.

Electro-optic (EO), in a piezoelectric crystal: a mechanical mode with a potential (``mode.potential``: from a coupled
solve, ``mechanics.solve(..., piezoelectric=...)``, or from ``piezo.potentials``) carries the field E_m = -∇φ, and
through the linear electro-optic effect

.. math::

    \Delta\varepsilon_\mathrm{EO} = -\varepsilon^2 \, r \, E_m

(r of the clamped crystal at the optical wavelength, ``Material.electro_optic``; ε isotropic, as for PE) shifts the
optical mode by the same formula as PE: g_eo, the third term of g0 (Nelson & Lax; Shao et al., Optica 6, 1498 (2019),
SI eqs. S2-S5). With r for the clamped crystal and p at constant field, the two do not count the same effect twice:
check what a material's photoelastic constants were measured at. Under a mirror plane r turns as e does (both are
polar tensors of rank three that the crystal leaves as they are), so E_m · r has the parity of S · p and the symmetry
factor below holds for it too. The complex coupling (``dissipative=True``) leaves EO out.

The mechanical mode enters complex conjugated, which is a convention: ``|g0|`` does not depend on the phase of either
mode; ``same_sign`` says whether MB and PE add or partly cancel.

Dissipative coupling (``g0(..., dissipative=True)``; the default is the real g0 above). A leaky optical mode has the
complex frequency ω̃ = ω - iκ/2 (time convention e^{-iωt}, κ > 0), and a mechanical mode changes both parts. With
quasinormal-mode perturbation theory (Primo et al., PRL 125, 233601, 2020) every term is written with
unconjugated products over the normalization of the PML eigenproblem,

.. math::

    \frac{d\tilde\omega}{\tilde\omega} = -\frac{1}{2} \,
        \frac{\int E \cdot \Delta\varepsilon \cdot E \, dV}{\int \varepsilon \, E \cdot E \, dV}
    \quad \text{(PE)}, \qquad
    -\frac{1}{2} \, \frac{\oint (V \cdot n) \left[ \Delta\varepsilon \, E_t \cdot E_t
        - \Delta(1/\varepsilon) \, D_n \cdot D_n \right] dA}{\int \varepsilon \, E \cdot E \, dV}
    \quad \text{(MB, surface)},

the denominator over the whole model, PML included; the volume form of MB is already the derivative of the complex
eigenvalue. The phase of E cancels. The mechanical motion must be a real displacement: the mode is multiplied by
the phase c that makes ∫ ρ u·u real and positive (its largest component positive), and its real part w = Re(c u),
scaled to the mass of u, is the motion (the mode at the moment it moves most). Then

.. math::

    \tilde g = \tilde\omega \, \frac{d\tilde\omega}{\tilde\omega} \, x_\mathrm{zpf}, \qquad
    g_\omega = \mathrm{Re} \, \tilde g = \frac{d\omega}{dx} x_\mathrm{zpf}, \qquad
    g_\kappa = -2 \, \mathrm{Im} \, \tilde g = \frac{d\kappa}{dx} x_\mathrm{zpf},

with the complex ω̃, not Re ω: the product's Im ω̃ · Re(dω̃/ω̃) is part of dκ. phofo_sim's g is +dω/dx; Primo's
figures use other signs (BENCHMARK_DATA.md, "Sign conventions for the complex coupling").

Dispersive materials. When the frequency of a mode shifts, so does ε(ω), which takes back part of the shift. A material
with ``Material.dispersion`` = ω ∂ε/∂ω (`Gold` and `Aluminium` have it from their data; a conductor's ε_r + iσ/(ε₀ω)
has -iσ/(ε₀ω)) adds ½ ∫ ω ∂ε/∂ω E·E over its regions to the denominator, the norm of a quasinormal mode of a dispersive
ε, and ½ ∫ Re(ω ∂ε/∂ω) ``|E|²`` to the ∫ ε ``|E|²`` of the real PE, EO and surface terms. In a metal this is not a
small correction: the plasmon of a small gold sphere hardly depends on the sphere's size, and without it g0 of its
breathing mode is 10 to 270 times too large for radii of 60 to 10 nm (VALIDATION.md, "Coupling with a dispersive
metal"). With ``dissipative=True`` each row's ``dispersion_share`` is the term's share of the denominator, so g̃
without it is g̃ / (1 - share). On Primo's ring beside an absorber it is under 0.2% of the norm and moves g_κ of the
photoelastic term by 6 to 8%, which it then matches to 0.5% (VALIDATION.md, "Primo 2020 ring beside an absorber").
Modes of ``optics.solve(..., dispersive=True)`` each bring the ε and ω ∂ε/∂ω at their own frequency
(``Mode.permittivities``), which are used for their pairs. Other modes were solved with the one ε of each material: take a
metal's at the wavelength of the mode (g0 warns where they are far apart). A dielectric's dispersion is left out unless
the modes are such or you give it (silicon at 1.55 µm: ω ∂ε/∂ω = 0.89 beside ε = 12.1, so g0 is up to 3.7% too large).

What a metal's own strain does to its ε is not in g0 unless the material has photoelastic constants: compression raises
the density of the electrons, and with it the plasma frequency, and strain moves the interband transitions. `Gold` and
`Aluminium` have none; g0 then needs ``photoelastic_regions`` without them, and gives their moving boundary only.

A complex ε enters the surface form too: its conjugated version takes ε ε* E_n E_n* for the normal term.

A mechanical mode with loss of its own (a mechanical PML) is not real after the phase is taken out: a quarter period
later its out-of-phase part Im(c u) moves, and shifts ω̃ by a g̃ of its own. Its size against g_κ,
``phase_ambiguity`` = 2 abs(g̃[Im(c u)]) / abs(g_κ), says how much the dissipative coupling depends on the moment
of the cycle; g0 warns above `PHASE_AMBIGUITY_LIMIT`. (Mechanical quasinormal modes, which would settle it, are
not in phofo_sim.)

g_κ needs more of the PML than Q does. The light that reaches the PML's outer wall comes back weakened by R = exp(-A),
A = 2 k₀ Im(α) d (α the optical strength, d the thickness, k₀ the vacuum wavenumber); its phase moves with the mode's
frequency, so dκ/dx takes up the reflection more than κ does. On the Mie sphere (VALIDATION.md, "Complex coupling: what
g_κ needs") the PML's error was 3 to 12 R in Q and 40 to 130 R in dκ/κ, and refining the mesh did not change it. g0
warns, with `dissipative`, when A is below `PML_ATTENUATION_MIN` (12: R = 6e-6) for the lowest optical frequency
(`mesh.measurements.pml_attenuation`): thicken the PML (``PMLSpec(thickness=...)``) and check that g_κ does not move.
Thicken rather than strengthen: the field in the PML decays over 1/(k Im α), and its mesh must follow. g0 warns, with
`dissipative`, when k Im(α) h is above `PML_RESOLUTION_MAX` (1.5; h the mean depth of the PML's elements, k in the PML's
material, at the highest optical frequency: `mesh.measurements.pml_resolution`); on the Mie sphere from 2.4 up it moved
dκ/κ by 4e-3 to 0.6. The default PML, 2j over 0.5 µm, has A = 8.1 at 1550 nm; 0.74 µm reaches 12. Past the PML, at Q of
10⁴ and up, the mesh outside the structure sets g_κ's error: the radiated field there is what κ is made of; the surface
form also needs order 4 there. Q's own error is no guide to either. Where absorption, not radiation, makes κ (Primo's
ring beside an absorber), g_κ's error follows Q's.

Mirror symmetry: the model is one piece of the full structure. The coupling integrand is linear in u and
quadratic in the optical field, so in each mirror image it is the piece's integrand times +1 or -1, as the
mechanical mode is symmetric or antisymmetric about that plane. Summed over the images, the full coupling is the
piece's times a symmetry factor: 1 if the mechanical mode is symmetric about every plane, 0 otherwise (the
normalizations always get the full count of images). Antisymmetric modes therefore give g0 = 0, as they must.
The extension into the air keeps V·n = 0 on every mirror plane; on an oblique one (a wedge of 180°/m, the 3D form
of an axisymmetric model of order m) by the mechanics' exact constraint on the three components together
(`mirror_constraint`).

Lengths in µm inside the integrals, SI outside. All quadrature choices are here: the moving-boundary term cancels
large terms, so it must use the same quadrature rule as the optical eigenproblem.
"""

from __future__ import annotations

import copy
import time
from typing import TYPE_CHECKING

import numpy as np
import scipy.sparse as sp
from ngsolve import (
    CF,
    L2,
    BilinearForm,
    BitArray,
    Conj,
    Grad,
    GridFunction,
    Id,
    TaskManager,
    Trace,
    VectorH1,
    curl,
    dx,
    grad,
    specialcf,
    sqrt,
    x,
    y,
)

from ...linalg import direct
from ...linalg.operators import to_scipy
from ...mesh.measurements import pml_attenuation, pml_resolution
from ...messages import Status, time_left, warn
from ...results.coupling import CouplingTable
from ...solve.eigen.modes import integrate
from ...units import AXES, HBAR, optical_eigenvalue
from ..mechanics.constraints import mirror_constraint
from ..mechanics.forms import displacement_gradient
from ..optics.dispersion import warn_if_metals_off
from ..problem import pml_orientation, pml_set, quadrature_rule

if TYPE_CHECKING:
    from collections.abc import Iterable, Mapping, Sequence
    from typing import Any

    from ngsolve import CoefficientFunction, Mesh
    from ngsolve.comp import SumOfIntegrals

    from ...materials import Material
    from ...model import Model
    from ...results import Mode, ModeSet

PHASE_AMBIGUITY_LIMIT = 0.1  # 2 |g̃ of the out-of-phase motion| / |g_κ|: above it g0 warns (module docstring)
PML_ATTENUATION_MIN = 12.0  # 2 k₀ Im(α) d of the optical PML: below it g0(dissipative=True) warns (module docstring)
PML_RESOLUTION_MAX = 1.5  # k Im(α) h in the optical PML's mesh: above it g0(dissipative=True) warns (module docstring)

# The Voigt maps of the permittivity changes, on 3 x 3 matrices written row after row (entry 3 i + j):
# (S_xx, S_yy, S_zz, 2 S_yz, 2 S_xz, 2 S_xy) from the displacement gradient ∂u_i/∂x_j, and a symmetric 3 x 3
# matrix from its Voigt 6-vector (xx, yy, zz, yz, xz, xy).
GRADIENT_TO_STRAIN = np.zeros((6, 9))
for _row, _entries in enumerate(((0,), (4,), (8,), (5, 7), (2, 6), (1, 3))):
    GRADIENT_TO_STRAIN[_row, list(_entries)] = 1.0
VOIGT_TO_MATRIX = np.zeros((9, 6))
VOIGT_TO_MATRIX[np.arange(9), [0, 5, 4, 5, 1, 3, 4, 3, 2]] = 1.0
del _row, _entries

SHIFTS = ("moving_boundary", "photoelastic", "moving_boundary_surface", "electro_optic")
"""The parts of the shift of an optical mode that `Coupling.shifts` gives (each 0 where the images cancel)."""


def g0(
    optical: ModeSet,
    mechanical: ModeSet,
    quadrature_order: int | None = None,
    quiet: bool = False,
    backend: str = "auto",
    coupling: Coupling | None = None,
    dissipative: bool = False,
    photoelastic_regions: Iterable[str] | None = None,
) -> CouplingTable:
    """The coupling g0 of every pair of an optical and a mechanical mode.

    Parameters
    ----------
    optical : ModeSet
        The optical modes: a ModeSet of the same Model as `mechanical` (a single mode: ``modes[i:i + 1]``).
    mechanical : ModeSet
        The mechanical modes: a ModeSet of the same Model as `optical`.
    quadrature_order : int, optional
        The order of the overlap integrals. Default: exact for the photoelastic integrand on straight elements.
    quiet : bool, default False
        No progress line.
    backend : str, default "auto"
        The direct solver that factorizes the extension of the displacement into the air: ``"auto"`` or one of
        ``linalg.direct.BACKENDS``, as for ``optics.solve`` and ``mechanics.solve``.
    coupling : Coupling, optional
        A Coupling of the same Model to use again, from ``Coupling.for_modes``: what it has factorized and
        integrated for earlier calls is not done again, and it stays open for later ones (`quadrature_order` and
        `backend` are then its own). Default: one made for this call, and closed after it.
    dissipative : bool, default False
        Also the complex coupling of quasinormal-mode perturbation theory (the module): each row gets
        ``g_mb_qnm``, ``g_pe_qnm``, ``g_mb_surface_qnm``, ``g_omega``, ``g_kappa``, ``g_quadrature``,
        ``phase_ambiguity`` and ``mechanical_phase_residual`` (`Coupling.pair`). Every other number of the row is
        the same as without it, to round-off. The complex coupling leaves the electro-optic part out: ``g_eo`` of
        the row is the real one only, and ``g_omega`` and ``g_kappa`` do not contain it.
    photoelastic_regions : iterable of str, optional
        The solids whose photoelastic change counts; each needs photoelastic constants. Default: every solid that
        moves. A solid that is left out still has its moving boundary in g_mb. Leave out solids without photoelastic
        constants: where the light does not reach (metal electrodes, a piezoelectric transducer away from the optical
        cavity) g_pe has no part, and where it does (a plasmonic structure) g0 is without the effect of the strain on
        ε. An empty list leaves out all of them.

    Returns
    -------
    CouplingTable
        One row per pair of modes, with the mesh report of the model.

    Raises
    ------
    ValueError
        If the optical and the mechanical modes are not of the same Model; if `coupling` was made for another
        Model, for other element orders, or before the materials of the Model changed; or if `photoelastic_regions`
        names a region that is not a solid of the Model.

    Warns
    -----
    SimulationWarning
        For a metal whose ε was taken far from the frequency of an optical mode (`optics.dispersion`), unless the mode was
        solved with ``dispersive=True``. With `dissipative`, for pairs whose ``phase_ambiguity`` is above `PHASE_AMBIGUITY_LIMIT`: the mechanical
        mode has loss of its own, and its out-of-phase motion changes κ by more than that share of g_κ. And when
        the optical PML attenuates less than `PML_ATTENUATION_MIN` over a round trip
        (`mesh.measurements.pml_attenuation`): its reflection may be in g_κ; or when its mesh follows the decay
        in it more coarsely than `PML_RESOLUTION_MAX` (`mesh.measurements.pml_resolution`).
    """
    model = optical.model
    if model is None or mechanical.model is not model:
        raise ValueError(
            "g0 needs the optical and the mechanical modes of the same Model (from optics.solve and "
            "mechanics.solve on that Model)."
        )
    started = time.perf_counter()
    own = coupling is None
    if own:
        coupling = Coupling.for_modes(optical, mechanical, quadrature_order, backend)
    else:
        coupling.check(optical, mechanical)
    photoelastic_regions = coupling.checked_regions(photoelastic_regions)
    warn_if_metals_off(model, [o.frequency for o in optical if not o.permittivities], "the optical mode at")
    try:
        # The integrals over the PML (the shape derivative and its denominator) need the optical PML. NGSolve keeps
        # the PML on the mesh, and the last solve left its own there: the mechanical one if mechanics was solved
        # last. What was there is put back after.
        if dissipative:
            _warn_optical_pml(model, optical)  # before the pairs: a long run says so at its start
        with Status(quiet, indent="g0: ") as status, pml_set(model.mesh, model.pml("optics")):
            # Only a mechanical mode that is symmetric about every mirror plane couples (the module): without one,
            # nothing is factorized and no optical mode is integrated.
            if any(symmetry_factor(model, m) for m in mechanical):
                if not coupling.factorized:
                    status("factorizing the extension of the displacement into the air")
                    coupling.extension  # noqa: B018 (made here, under its status line)
                prepared = [coupling.prepared(o) for o in optical]
            else:
                prepared = [None] * len(optical)
            pairs_started = time.perf_counter()
            # The mechanical modes on the outside: the mass and the extension into the air of each are computed
            # once, for its pairs with every optical mode. The pairs are kept by (optical, mechanical) for the table.
            total, pairs = len(optical) * len(mechanical), {}
            for j, m in enumerate(mechanical):
                motion = coupling.prepare_mechanical(m, dissipative=dissipative)
                for i, o in enumerate(optical):
                    left = time_left(pairs_started, len(pairs), total)
                    status(f"pair {len(pairs) + 1}/{total} (optical {o.number}, mechanical {m.number}){left}")
                    pairs[i, j] = coupling.pair(
                        o, prepared[i], m, motion, dissipative=dissipative, photoelastic_regions=photoelastic_regions
                    )
            status.done(f"g0: {total} pairs in {time.perf_counter() - started:.0f} s")
    finally:
        if own:
            coupling.close()
    if dissipative:
        _warn_phase_ambiguity(pairs.values())
    overlap_order, shape_order = coupling.overlap_order, coupling.shape_order
    settings = {
        "overlap_quadrature_order": overlap_order,
        "shape_quadrature_order": shape_order,
        "mass_factor": model.mass_factor,
    }
    if dissipative:
        settings["dissipative"] = True
    return CouplingTable(
        [pairs[i, j] for i in range(len(optical)) for j in range(len(mechanical))],  # optical modes outside
        mesh_report=model.report,
        settings=settings,
    )


def _warn_optical_pml(
    model: Model,
    optical: Iterable[Mode],
    quantity: str = "g_kappa",
    unaffected: str = "g_omega and the real g0 are",
) -> None:
    """Warn when the optical PML is too thin or too coarsely meshed for g_κ (the module, "g_κ needs more...").

    `quantity` names what the PML's error is in (g_kappa, or Im(1/V) of a mode volume) and `unaffected` what is
    not, for the message."""
    frequencies = [float(np.real(o.frequency)) for o in optical]
    if not frequencies:
        return
    attenuation = pml_attenuation(model, "optics", min(frequencies))
    if attenuation is not None and attenuation < PML_ATTENUATION_MIN:
        warn(
            f"{quantity} may carry the optical PML's reflection: it attenuates by 2 k0 Im(alpha) d = "
            f"{attenuation:.1f} over a round trip at the lowest optical frequency, below {PML_ATTENUATION_MIN:g} "
            f"(the reflection exp(-{attenuation:.1f}) = {np.exp(-attenuation):.1g} moved dkappa/kappa by 40 to 130 "
            f"times that on the Mie sphere). Thicken the PML (PMLSpec thickness; a stronger one needs a finer "
            f"mesh in it) and check that {quantity} does not move. {unaffected} not affected."
        )
    resolution = pml_resolution(model, "optics", max(frequencies))
    if resolution is not None and resolution > PML_RESOLUTION_MAX:
        warn(
            f"{quantity} may carry an error of the optical PML's mesh: the field there decays by k Im(alpha) h = "
            f"{resolution:.1f} across an element at the highest optical frequency, above {PML_RESOLUTION_MAX:g} "
            f"(on the Mie sphere 2.4 and up moved dkappa/kappa by 4e-3 to 0.6). Refine the mesh in the PML, or "
            f"make it weaker and thicker, and check that {quantity} does not move. {unaffected} not affected."
        )


def _warn_phase_ambiguity(rows: Iterable[Mapping[str, Any]]) -> None:
    """Warn for the pairs whose g_κ depends on the moment of the mechanical cycle (``phase_ambiguity``)."""
    ambiguous = {
        (row["optical"], row["mechanical"]): row["phase_ambiguity"]
        for row in rows
        if row["phase_ambiguity"] > PHASE_AMBIGUITY_LIMIT
    }
    if ambiguous:
        warn(
            f"g_kappa of the pairs (optical, mechanical) {sorted(ambiguous)} depends on the moment of the mechanical "
            f"cycle: the out-of-phase part of the mechanical mode (a mode with loss of its own, from a mechanical "
            f"PML) changes kappa by up to {max(ambiguous.values()):.2g} times g_kappa (phase_ambiguity, above "
            f"{PHASE_AMBIGUITY_LIMIT:g}). g_omega and the real g0 are not affected."
        )


def _orders(optical: ModeSet, mechanical: ModeSet | None, quadrature_order: int | None) -> tuple[int, int, int]:
    """(order_mechanics, overlap_order, shape_order) of a Coupling for these modes. Without mechanical modes
    (None) the element order of the mechanics is that of the Model's settings; for an empty set it is 2."""
    order_optics = optical[0].field.space.globalorder if len(optical) else 2
    if mechanical is not None and len(mechanical):
        order_mechanics = mechanical[0].field.space.components[0].globalorder
    else:
        order_mechanics = optical.model.settings.order if mechanical is None else 2
    overlap_order = quadrature_order or max(2 * order_optics + order_mechanics, 2 * order_mechanics + 1)
    shape_order = 2 * order_optics + 2  # the rule of the optical eigenproblem (physics/optics/forms.py)
    return order_mechanics, overlap_order, shape_order


def symmetry_factor(model: Model, mechanical: Mode) -> float:
    """The symmetry factor of a mechanical mode, for the mirror images of the model (see the module).

    Parameters
    ----------
    model : Model
        The meshed structure.
    mechanical : Mode
        A mechanical mode of the model.

    Returns
    -------
    float
        The factor: 1 if the mechanical mode is symmetric about every mirror plane of the model, else 0.
    """
    classes = model.structure.parse_symmetry(mechanical.symmetry, "mechanics").values()
    return 1.0 if all(c == "symmetric" for c in classes) else 0.0


def permittivity_change(material: Material, gradient: CoefficientFunction) -> CoefficientFunction:
    """Δε = -ε² p S of a material under a displacement gradient, as a 3 x 3 coefficient function.

    With ``material.photoelastic_frame == "cylindrical"`` p is given in the local frame (r̂, φ̂, ẑ) about the z axis
    and turns with the azimuth, as in an axisymmetric model: the gradient is taken into that frame, G' = Rᵀ G R with
    R = (r̂ φ̂ ẑ) from (x, y) / r, and Δε back out of it, R Δε' Rᵀ.

    Parameters
    ----------
    material : Material
        The material, with photoelastic constants.
    gradient : ngsolve.CoefficientFunction
        The 3 x 3 displacement gradient ∂u_i/∂x_j (``mechanics.forms.displacement_gradient``).

    Returns
    -------
    ngsolve.CoefficientFunction
        Δε, 3 x 3.
    """
    # One constant 9 x 9 matrix on the displacement gradient (its rows one after the other): the Voigt strain of the
    # gradient, p, and the Voigt 6-vector back to a 3 x 3 matrix. One matrix, not a product per component of the
    # 6-vector: each of those would evaluate the whole product again.
    change = -(material.permittivity**2) * (VOIGT_TO_MATRIX @ np.asarray(material.photoelastic) @ GRADIENT_TO_STRAIN)
    matrix = CF(tuple(change.ravel()), dims=(9, 9))
    if material.photoelastic_frame == "cylindrical":
        r = sqrt(x * x + y * y)
        cos, sin = x / r, y / r
        R = CF((cos, -sin, 0, sin, cos, 0, 0, 0, 1), dims=(3, 3))  # columns r̂, φ̂, ẑ
        local = (R.trans * gradient * R).Reshape((9,))
        return R * (matrix * local).Reshape((3, 3)) * R.trans
    return (matrix * gradient.Reshape((9,))).Reshape((3, 3))


def electro_optic_change(material: Material, potential: CoefficientFunction) -> CoefficientFunction:
    """Δε = -ε² r E of a material in the field E = -∇φ of a potential, as a 3 x 3 coefficient function.

    Parameters
    ----------
    material : Material
        The material, with an electro-optic matrix (6 x 3, m/V) and a scalar permittivity.
    potential : ngsolve.CoefficientFunction
        φ in volts, with a gradient (a GridFunction), on a mesh in µm.

    Returns
    -------
    ngsolve.CoefficientFunction
        Δε, 3 x 3.

    Raises
    ------
    ValueError
        If the material's photoelastic frame is cylindrical (not built for the electro-optic matrix).
    """
    if material.photoelastic_frame == "cylindrical":
        raise ValueError(f"{material.name}: the electro-optic part of g0 is not built for a cylindrical frame.")
    # Δε = -ε² r E with E = -∇φ, ∇ per µm (E = -10⁶ ∇φ in V/m): the two minus signs give +ε² r 10⁶ ∇φ
    matrix = material.permittivity**2 * (VOIGT_TO_MATRIX @ np.asarray(material.electro_optic)) * 1e6
    return (CF(tuple(matrix.ravel()), dims=(9, 3)) * grad(potential)).Reshape((3, 3))


class Coupling:
    """The pieces of g0 for one Model: the regions, ε and the extension of displacements into the air.

    One Coupling serves every call of `g0` on its Model (``g0(..., coupling=coupling)``). It keeps what does not
    depend on the modes: the extension, which is factorized when a displacement is first extended (so not at all
    for mechanical modes that do not couple by symmetry), and the integrals of each optical mode it has seen. It
    holds the factorization's memory until ``close()``.

    Parameters
    ----------
    model : Model
        The meshed structure.
    order_mechanics : int
        The element order of the extension of the displacement into the air: that of the mechanical field.
    overlap_order : int
        The quadrature order of the overlap integrals: the norms, the mass and the photoelastic term.
    shape_order : int
        The quadrature order of the shape derivative (the volume form of the moving-boundary term): the rule of
        the optical eigenproblem.
    backend : str, default "auto"
        The direct solver that factorizes the extension, as for `g0`.

    Notes
    -----
    The permittivity and the density are those of the Model's materials when the Coupling was made: make a new one
    after changing them (`g0` refuses an old one). The photoelastic constants are read when a pair is computed.
    """

    def __init__(
        self, model: Model, order_mechanics: int, overlap_order: int, shape_order: int, backend: str = "auto"
    ) -> None:
        self.model, self.mesh = model, model.mesh
        self.order_mechanics, self.backend = order_mechanics, backend
        self.overlap_order, self.shape_order = overlap_order, shape_order
        self.solids = model.moving_regions()
        self.outside_pml = model.regions("solid", "air")
        self._extension = None  # made when first needed (extension)
        self._prepared = {}  # id of an optical mode: (the mode, what prepare_optical gave)
        self._of_modes = {}  # id of a mode with an ε of its own: its Coupling (for_mode)
        self._base = self._mode = None  # of such a Coupling: the one it was made from, and the mode
        self._take_materials()

    def _take_materials(self) -> None:
        """Reads ε, ω ∂ε/∂ω and ρ of the model's materials."""
        materials = self.model.materials
        self.permittivity = self.mesh.MaterialCF({r: m.permittivity for r, m in materials.items()}, default=1)
        # ω ∂ε/∂ω of dispersive materials (Material.dispersion), for the denominator (prepare_optical)
        dispersive = {r: m.dispersion for r, m in materials.items() if m.dispersion and r in self.outside_pml}
        self.dispersive = sorted(dispersive)
        self.dispersion = self.mesh.MaterialCF(dispersive, default=0) if dispersive else None
        self.density = self.mesh.MaterialCF({r: materials[r].density for r in self.solids}, default=0)
        self._made_with = self._material_values()
        self._faces = None  # the fields of the surface integral that depend on the mesh only (_surface_fields)

    @classmethod
    def for_modes(
        cls,
        optical: ModeSet,
        mechanical: ModeSet | None = None,
        quadrature_order: int | None = None,
        backend: str = "auto",
    ) -> Coupling:
        """The Coupling that `g0` makes for these modes: for the Model of `optical`, with g0's orders.

        Parameters
        ----------
        optical : ModeSet
            The optical modes: their Model and their element order are used.
        mechanical : ModeSet, optional
            Mechanical modes of the same Model, whose element order is used. Default (or an empty set): the order
            of the Model's settings, that of ``mechanics.solve`` without ``order=``.
        quadrature_order : int, optional
            The order of the overlap integrals, as for `g0`.
        backend : str, default "auto"
            The direct solver that factorizes the extension, as for `g0`.

        Returns
        -------
        Coupling
            The Coupling, to give to `g0` as ``coupling=``. Nothing is factorized yet.
        """
        return cls(optical.model, *_orders(optical, mechanical, quadrature_order), backend=backend)

    def for_mode(self, mode: Mode) -> Coupling:
        """This Coupling with the ε that an optical mode was solved with (``Model.for_mode``).

        `prepared`, `prepare_optical` and `pair` take it by themselves; `shifts` and `qnm_shifts`, which are given a field
        and not its mode, need to be called on it.

        Parameters
        ----------
        mode : Mode
            An optical mode of the model.

        Returns
        -------
        Coupling
            For a mode of ``optics.solve(..., dispersive=True)`` a Coupling of its own, made once, which shares the
            extension of this one; for any other mode this same object.
        """
        if not getattr(mode, "permittivities", None) or mode is self._mode:
            return self
        if self._base is not None:
            return self._base.for_mode(mode)
        if id(mode) not in self._of_modes:
            own = copy.copy(self)
            own.model, own._base, own._mode = self.model.for_mode(mode), self, mode
            own._prepared, own._of_modes = {}, {}
            own._extension = None  # asked of the base
            own._take_materials()
            self._of_modes[id(mode)] = own
        return self._of_modes[id(mode)]

    @property
    def extension(self) -> Extension:
        """The extension of a displacement into the air, factorized when this is first asked for."""
        if self._base is not None:
            return self._base.extension
        if self._extension is None:
            self._extension = Extension(self.model, self.order_mechanics, backend=self.backend)
        return self._extension

    @property
    def factorized(self) -> bool:
        """Whether the extension has been factorized (and holds its memory)."""
        return (self if self._base is None else self._base)._extension is not None

    def close(self) -> None:
        """Free the memory of the extension's factorizations. It is factorized again if it is needed again."""
        if self._extension is not None:
            self._extension.close()
            self._extension = None

    def check(self, optical: ModeSet, mechanical: ModeSet) -> None:
        """Raise if this Coupling is not the one `g0` would make for these modes.

        Parameters
        ----------
        optical : ModeSet
            The optical modes.
        mechanical : ModeSet
            The mechanical modes.

        Raises
        ------
        ValueError
            If the Coupling was made for another Model, for other element orders, or before the permittivity or
            the density of a material of the Model changed.
        """
        if optical.model is not self.model:
            raise ValueError("This Coupling was made for another Model than the modes'.")
        order_mechanics, _, shape_order = _orders(optical, mechanical, self.overlap_order)
        if len(mechanical) and (order_mechanics, shape_order) != (self.order_mechanics, self.shape_order):
            raise ValueError(
                f"This Coupling was made for element order {self.order_mechanics} of the mechanics and the rule of "
                f"order {self.shape_order} of the optics; these modes need {order_mechanics} and {shape_order}. "
                "Make one for them: Coupling.for_modes(optical, mechanical)."
            )
        if self._material_values() != self._made_with:
            raise ValueError(
                "The permittivity or the density of the Model's materials changed since this Coupling was made: "
                "make a new one (Coupling.for_modes)."
            )

    def _material_values(self) -> dict[str, tuple[Any, Any, Any]]:
        """The permittivity, density and dispersion of each region's material: what the Coupling keeps of them."""
        return {r: (m.permittivity, m.density, m.dispersion) for r, m in self.model.materials.items()}

    def prepared(self, mode: Mode) -> dict[str, complex]:
        """What `prepare_optical` gives for an optical mode, integrated once for each mode.

        Parameters
        ----------
        mode : Mode
            An optical mode of the model.

        Returns
        -------
        dict of str to complex
            As `prepare_optical`.
        """
        if id(mode) not in self._prepared:  # the mode is kept with it: its id then stays its own
            self._prepared[id(mode)] = (mode, self.prepare_optical(mode))
        return self._prepared[id(mode)][1]

    def prepare_optical(self, mode: Mode) -> dict[str, complex]:
        """What depends on the optical mode only: k², its energy norm and the shape-derivative denominator.

        Parameters
        ----------
        mode : Mode
            An optical mode of the model.

        Returns
        -------
        dict of str to complex
            Under ``"k2"`` the eigenvalue k² in µm⁻²; under ``"norm"`` the integral ∫ (ε + ½ ω ∂ε/∂ω) ``|E|²`` outside
            the PML (its real part; ω ∂ε/∂ω is ``Material.dispersion``); under ``"mass_product"`` xᵀ M x, with M the
            mass matrix of the optical eigenproblem (∫ ε E·E over the whole model, PML included, without conjugate;
            `mass_product`); under ``"denominator"`` that plus ½ ∫ ω ∂ε/∂ω E·E over the regions of dispersive materials
            (``Material.dispersion``): the norm of a quasinormal mode in a dispersive material, ∫ (ε + (ω/2) ∂ε/∂ω) E·E
            (Primo 2020; their finite-element model of the absorber), which the shape derivative and the complex
            coupling are divided by; under ``"dispersion_share"`` that added part over the denominator (0 without
            dispersive materials).
        """
        if self.for_mode(mode) is not self:
            return self.for_mode(mode).prepare_optical(mode)
        E = mode.field
        k2 = complex(optical_eigenvalue(mode.frequency))  # µm⁻²
        where = self.mesh.Materials("|".join(self.outside_pml))
        norm = integrate(self.permittivity * (E * Conj(E)), self.mesh, order=self.overlap_order, definedon=where)
        norm, mass_product, added = float(np.real(norm)), self.mass_product(E), 0j
        if self.dispersion is not None:
            dispersive = self.mesh.Materials("|".join(self.dispersive))
            added = 0.5 * complex(
                integrate(self.dispersion * (E * E), self.mesh, order=self.shape_order, definedon=dispersive)
            )
            energy = integrate(
                self.dispersion * (E * Conj(E)), self.mesh, order=self.overlap_order, definedon=dispersive
            )
            norm += 0.5 * float(np.real(energy))
        denominator = mass_product + added
        return {
            "k2": k2,
            "norm": norm,
            "mass_product": mass_product,
            "denominator": denominator,
            "dispersion_share": added / denominator,
        }

    def mass_product(self, E: GridFunction) -> complex:
        """The product xᵀ M x of an optical field: M the mass matrix of the optical eigenproblem, with its PML.

        The denominator of the shape derivative, which is the derivative of the eigenvalue of A x = k² M x only over
        this. Outside the optical PML it is the integral ∫ ε E·E. In the PML neither NGSolve's ``Integrate`` nor a form
        applied without its matrix (``nonassemble``) applies the PML as the assembled matrix does: on a mode of Q 31
        with xᵀ M x = 1 they gave 0.986 - 0.0096i and 0.985 + 0.0065i (VALIDATION.md, "Complex coupling: the shape
        derivative of the complex eigenvalue"). So the mass form is assembled there, on the PML elements only, as
        `physics.optics.forms` assembles it, and dropped after the product.

        Parameters
        ----------
        E : ngsolve.GridFunction
            The field of an optical mode of the model.

        Returns
        -------
        complex
            The product xᵀ M x: 1 for a mode as ``optics.solve`` normalizes it.
        """
        pml = self.model.pml("optics") or {}
        rule = quadrature_rule(self.shape_order)
        others = [r for r in self.mesh.GetMaterials() if r not in pml]
        with pml_set(self.mesh, None):
            value = complex(
                integrate(
                    self.permittivity * (E * E),
                    self.mesh,
                    order=self.shape_order,
                    definedon=self.mesh.Materials("|".join(others)),
                )
            )
        if pml:
            with pml_set(self.mesh, pml):
                orientation = pml_orientation(self.mesh, pml)  # as forms(): -1 on mirrored PML prisms
                sign = 1 if orientation is None else orientation
                trial, test = E.space.TnT()
                mass = BilinearForm(E.space)
                where = self.mesh.Materials("|".join(pml))
                mass += sign * self.permittivity * trial * test * dx(definedon=where, intrules=rule)
                with TaskManager():
                    mass.Assemble()
                    product = E.vec.CreateVector()
                    product.data = mass.mat * E.vec
            value += complex(np.dot(E.vec.FV().NumPy(), product.FV().NumPy()))
        return value

    def prepare_mechanical(self, mode: Mode, dissipative: bool = False) -> dict[str, Any]:
        """What depends on the mechanical mode only: its mass, its largest displacement and its extension.

        Parameters
        ----------
        mode : Mode
            A mechanical mode of the model.
        dissipative : bool, default False
            Also the phase that turns the mode real, for the complex coupling (`g0`).

        Returns
        -------
        dict
            Under ``"mass_integral"`` the integral ∫ ρ ``|u|²`` over the solids; under ``"largest"`` the largest
            ``|u|``; under ``"symmetry_factor"`` the symmetry factor; under ``"extended"`` the displacement
            continued into the air (None with symmetry factor 0, where nothing is integrated). With `dissipative`
            also ``"phase"``, the unit complex number c of `real_phase`; ``"phase_residual"``, ‖Im(c u)‖ / ‖u‖
            weighted by ρ; and under ``"parts"`` the in-phase and the out-of-phase motion Re(c u) and Im(c u), each
            as (its components, its extension into the air), or None with symmetry factor 0.
        """
        u = mode.vector()
        solids = self.mesh.Materials("|".join(self.solids))
        # The mass in real space: without the optical PML, which stays on the mesh for the shape derivative and
        # would count a solid inside it (a beam through the PML) more than once.
        with pml_set(self.mesh, None):
            mass_integral = integrate(
                self.density * (u * Conj(u)), self.mesh, order=self.overlap_order, definedon=solids
            )
            if dissipative:
                square = complex(
                    integrate(self.density * (u * u), self.mesh, order=self.overlap_order, definedon=solids)
                )
        factor = symmetry_factor(self.model, mode)  # the mirror images (module docstring)
        motion = {
            "mass_integral": float(np.real(mass_integral)),
            "largest": largest_displacement(self.mesh, mode.field),
            "symmetry_factor": factor,
            "extended": self.extension.extend(u) if factor else None,
        }
        if dissipative:
            motion["phase"], motion["phase_residual"] = real_phase(
                self.mesh, mode.field, square, motion["mass_integral"]
            )
            motion["parts"] = None
            if factor:
                # The extension is linear with a real matrix: the extension of Re(c u) is Re(c V), with no solve.
                parts = []
                for take in (np.real, np.imag):
                    components = GridFunction(mode.field.space)
                    components.vec.FV().NumPy()[:] = take(motion["phase"] * mode.field.vec.FV().NumPy())
                    extended = GridFunction(motion["extended"].space)
                    extended.vec.FV().NumPy()[:] = take(motion["phase"] * motion["extended"].vec.FV().NumPy())
                    parts.append((components, extended))
                motion["parts"] = tuple(parts)
        return motion

    def pair(
        self,
        optical: Mode,
        prepared: Mapping[str, complex],
        mechanical: Mode,
        motion: Mapping[str, Any],
        dissipative: bool = False,
        photoelastic_regions: Iterable[str] | None = None,
    ) -> dict[str, Any]:
        """The row of one pair.

        Parameters
        ----------
        optical : Mode
            The optical mode.
        prepared : dict
            What ``prepare_optical(optical)`` gave.
        mechanical : Mode
            The mechanical mode.
        motion : dict
            What ``prepare_mechanical(mechanical)`` gave (with ``dissipative=True`` if `dissipative`).
        dissipative : bool, default False
            Also the complex coupling (`g0`).
        photoelastic_regions : iterable of str, optional
            The solids whose photoelastic change counts (`g0`). Default: all.

        Returns
        -------
        dict
            The row of the pair in the CouplingTable: the numbers and the frequencies of the two modes, the
            symmetry factor, ``g_mb``, ``g_pe``, ``g_mb_surface`` and ``g_eo`` (rad/s per zero-point amplitude),
            ``effective_mass`` (kg, for ``max |u| = 1``) and ``x_zpf`` (m, of the point that moves most). With
            `dissipative` also ``g_mb_qnm``, ``g_pe_qnm``, ``g_mb_surface_qnm`` (complex g̃ in rad/s, for the
            in-phase motion Re(c u) scaled to the mass of u), ``g_omega`` and ``g_kappa`` (Re g̃ and -2 Im g̃ of MB
            plus PE, rad/s), ``g_quadrature`` (g̃ of MB plus PE for the out-of-phase motion Im(c u), same scale),
            ``phase_ambiguity`` (2 ``|g_quadrature|`` / ``|g_kappa|``; 0 where both are 0),
            ``mechanical_phase_residual`` (‖Im(c u)‖ / ‖u‖) and ``dispersion_share`` (the share s of the
            denominator that dispersive materials add, `prepare_optical`; g̃ without it is g̃ / (1 - s)).
        """
        mass_integral, largest, factor = motion["mass_integral"], motion["largest"], motion["symmetry_factor"]
        mass = self.model.mass_factor * mass_integral * 1e-18  # kg per (unit of u)²; µm³ -> m³
        mechanical_omega = 2 * np.pi * mechanical.frequency.real
        x_zpf = np.sqrt(HBAR / (2 * mass * mechanical_omega))  # m per unit of u
        optical_omega = 2 * np.pi * optical.frequency.real
        scale = optical_omega * 1e6 * x_zpf  # dω/ω per µm of u -> rad/s per zero-point amplitude
        photoelastic_regions = self.checked_regions(photoelastic_regions)
        if factor:
            shifts = self.for_mode(optical).shifts(
                optical.field,
                prepared,
                mechanical.field.components,
                motion["extended"],
                potential=mechanical.potential,
                photoelastic_regions=photoelastic_regions,
            )
        else:  # the images cancel: no need to integrate
            shifts = dict.fromkeys(SHIFTS, 0.0)
        row = {
            "optical": optical.number,
            "mechanical": mechanical.number,
            "optical_frequency": optical.frequency,
            "mechanical_frequency": mechanical.frequency,
            "symmetry_factor": factor,
            "g_mb": complex(scale * shifts["moving_boundary"]),
            "g_pe": complex(scale * shifts["photoelastic"]),
            "g_mb_surface": complex(scale * shifts["moving_boundary_surface"]),
            "g_eo": complex(scale * shifts["electro_optic"]),
            "effective_mass": mass / largest**2,  # kg, for max |u| = 1
            "x_zpf": x_zpf * largest,  # m, of the point that moves most
        }
        if dissipative:
            row.update(self._complex_coupling(optical, prepared, motion, x_zpf, photoelastic_regions))
        return row

    def _complex_coupling(
        self,
        optical: Mode,
        prepared: Mapping[str, complex],
        motion: Mapping[str, Any],
        x_zpf: float,
        photoelastic_regions: Iterable[str] | None = None,
    ) -> dict[str, Any]:
        """The fields that ``dissipative=True`` adds to a row (`pair`)."""
        keys = ("moving_boundary_qnm", "photoelastic_qnm", "moving_boundary_surface_qnm")
        if motion["parts"] is None:  # the images cancel (symmetry factor 0)
            in_phase, out_of_phase = dict.fromkeys(keys, 0.0), dict.fromkeys(keys, 0.0)
        else:
            in_phase, out_of_phase = (
                self.for_mode(optical).qnm_shifts(
                    optical.field, prepared, components.components, extended, photoelastic_regions
                )
                for components, extended in motion["parts"]
            )
        # The complex ω̃, not Re ω: Im ω̃ · Re(dω̃/ω̃) is part of dκ. Re(c u) has the mass ∫ ρ |u|² (1 - r²), r the
        # phase residual; it is scaled to the mass of u, whose x_zpf is used.
        residual = motion["phase_residual"]
        scale = 2 * np.pi * complex(optical.frequency) * 1e6 * x_zpf / np.sqrt(1 - residual**2)
        g_mb, g_pe = scale * in_phase["moving_boundary_qnm"], scale * in_phase["photoelastic_qnm"]
        quadrature = complex(scale * (out_of_phase["moving_boundary_qnm"] + out_of_phase["photoelastic_qnm"]))
        g_kappa = float(-2 * (g_mb + g_pe).imag)
        if g_kappa:
            ambiguity = 2 * abs(quadrature) / abs(g_kappa)
        else:
            ambiguity = 0.0 if quadrature == 0 else np.inf
        return {
            "g_mb_qnm": complex(g_mb),
            "g_pe_qnm": complex(g_pe),
            "g_mb_surface_qnm": complex(scale * in_phase["moving_boundary_surface_qnm"]),
            "g_omega": float((g_mb + g_pe).real),
            "g_kappa": g_kappa,
            "g_quadrature": quadrature,
            "phase_ambiguity": float(ambiguity),
            "mechanical_phase_residual": residual,
            "dispersion_share": complex(prepared["dispersion_share"]),
        }

    def shifts(
        self,
        E: GridFunction,
        prepared: Mapping[str, complex],
        components: Sequence[CoefficientFunction],
        V: GridFunction,
        photoelastic_regions: Iterable[str] | None = None,
        dissipative: bool = False,
        potential: CoefficientFunction | None = None,
    ) -> dict[str, complex]:
        """The shift dω/ω of an optical mode per µm of a displacement of the solids, part by part.

        Parameters
        ----------
        E : ngsolve.GridFunction
            The field of the optical mode.
        prepared : dict
            What ``prepare_optical(mode)`` gave for that mode.
        components : sequence of ngsolve.CoefficientFunction
            The components u_x, u_y, u_z of the displacement: functions with a gradient.
        V : ngsolve.GridFunction
            The displacement continued into the air, ``self.extension.extend(CF(tuple(components)))``.
        photoelastic_regions : iterable of str, optional
            The solids whose photoelastic change counts. Default: all. Each needs photoelastic constants.
        dissipative : bool, default False
            Also the terms of the complex coupling (`qnm_shifts`), sharing the shape-derivative integral.
        potential : ngsolve.CoefficientFunction, optional
            The electric potential of the displacement (V per µm of it), for the electro-optic term.

        Returns
        -------
        dict of str to complex
            The shift dω/ω per µm, complex, under ``"moving_boundary"`` (the derivative of the discrete eigenvalue, over
            xᵀ M x and the dispersive materials' part), ``"moving_boundary_surface"``, ``"photoelastic"`` and
            ``"electro_optic"`` (0 without a potential or an electro-optic material); with `dissipative` also what
            `qnm_shifts` gives.
        """
        regions = self._photoelastic_regions(photoelastic_regions)
        volume = self._volume(E, prepared, V)
        # Without the PML: .Other() on an element next to the PML would evaluate in it, at complex points. The
        # faces outside the PML do not depend on it; the optical PML goes back on afterwards.
        with pml_set(self.mesh, None):
            surface = complex(integrate(self._surface_integrand(E, V), self.mesh))
        shifts = {  # the keys of SHIFTS
            "moving_boundary": volume / prepared["denominator"] / (2 * prepared["k2"]),
            "moving_boundary_surface": -0.5 * surface / prepared["norm"],
            "photoelastic": -0.5 * self._photoelastic(E, components, regions, conjugate=True) / prepared["norm"],
            "electro_optic": -0.5 * self._electro_optic(E, potential) / prepared["norm"],
        }
        if dissipative:
            shifts.update(self.qnm_shifts(E, prepared, components, V, photoelastic_regions, volume=volume))
        return shifts

    def qnm_shifts(
        self,
        E: GridFunction,
        prepared: Mapping[str, complex],
        components: Sequence[CoefficientFunction],
        V: GridFunction,
        photoelastic_regions: Iterable[str] | None = None,
        volume: complex | None = None,
    ) -> dict[str, complex]:
        """The complex shift dω̃/ω̃ of an optical mode per µm of a displacement of the solids, part by part.

        The terms of quasinormal-mode perturbation theory (the module): unconjugated, over the denominator of the
        PML eigenproblem with the dispersive materials' part (``prepared["denominator"]``).

        Parameters
        ----------
        E : ngsolve.GridFunction
            The field of the optical mode.
        prepared : dict
            What ``prepare_optical(mode)`` gave for that mode.
        components : sequence of ngsolve.CoefficientFunction
            The components u_x, u_y, u_z of the displacement: functions with a gradient.
        V : ngsolve.GridFunction
            The displacement continued into the air, ``self.extension.extend(CF(tuple(components)))``.
        photoelastic_regions : iterable of str, optional
            The solids whose photoelastic change counts. Default: all. Each needs photoelastic constants.
        volume : complex, optional
            The shape-derivative integral of E and V, if `shifts` has it already. Default: integrated here.

        Returns
        -------
        dict of str to complex
            The shift dω̃/ω̃ per µm under ``"moving_boundary_qnm"`` (the volume form: ``"moving_boundary"`` of
            `shifts`), ``"moving_boundary_surface_qnm"`` and
            ``"photoelastic_qnm"``.
        """
        regions = self._photoelastic_regions(photoelastic_regions)
        if volume is None:
            volume = self._volume(E, prepared, V)
        with pml_set(self.mesh, None):  # as in shifts
            surface = complex(integrate(self._surface_integrand(E, V, conjugate=False), self.mesh))
        # The photoelastic term outside the optical PML as the real one (a localized mode has no strain in it).
        denominator = prepared["denominator"]
        return {
            "moving_boundary_qnm": volume / denominator / (2 * prepared["k2"]),
            "moving_boundary_surface_qnm": -0.5 * surface / denominator,
            "photoelastic_qnm": -0.5 * self._photoelastic(E, components, regions, conjugate=False) / denominator,
        }

    def checked_regions(self, regions: Iterable[str] | None) -> tuple[str, ...] | None:
        """`photoelastic_regions` as given to `g0`, as a tuple (a generator would be used up by the first pair).

        Parameters
        ----------
        regions : iterable of str or None
            Names of solid regions, or None for every one that moves.

        Returns
        -------
        tuple of str or None
            The names.

        Raises
        ------
        ValueError
            If a name is not a solid region of the Model.
        """
        if regions is None:
            return None
        regions = (regions,) if isinstance(regions, str) else tuple(regions)
        solids = self.model.structure.solid_regions(held=True)
        unknown = [r for r in regions if r not in solids]
        if unknown:
            raise ValueError(f"photoelastic_regions: {unknown} are not solid regions of the model; these are {solids}.")
        return regions

    def _photoelastic_regions(self, regions: Iterable[str] | None) -> list[str]:
        """The solids whose photoelastic change counts (default: all), outside the optical PML: there the field is
        the absorber's, not light in the material (and NGSolve would weight it by det J of the stretch)."""
        return [r for r in (self.solids if regions is None else regions) if r in self.outside_pml]

    def _volume(self, E: GridFunction, prepared: Mapping[str, complex], V: GridFunction) -> complex:
        """The shape-derivative integral of an optical field under the mesh motion V (`_shape_integrand`)."""
        integrand = self._shape_integrand(E, prepared["k2"], Conj(Grad(V)))
        return complex(integrate(integrand, self.mesh, order=self.shape_order))

    def _photoelastic(
        self, E: GridFunction, components: Sequence[CoefficientFunction], regions: Sequence[str], conjugate: bool
    ) -> complex:
        """The photoelastic overlap ∫ E* · Δε · E over the regions (``conjugate``), or ∫ E · Δε · E."""
        left = Conj(E) if conjugate else E
        return sum(
            complex(
                integrate(
                    left * (self._of_conjugate_motion(r, self._permittivity_change(r, components)) * E),
                    self.mesh,
                    order=self.overlap_order,
                    definedon=self.mesh.Materials(r),
                )
            )
            for r in regions
        )

    def _electro_optic(self, E: GridFunction, potential: CoefficientFunction | None) -> complex:
        """The electro-optic overlap ∫ E* · Δε_EO* · E over the electro-optic solids outside the optical PML."""
        if potential is None:
            return 0j
        regions = [r for r in self.outside_pml if self.model.materials[r].electro_optic is not None]
        return sum(
            complex(
                integrate(
                    Conj(E)
                    * (self._of_conjugate_motion(r, electro_optic_change(self.model.materials[r], potential)) * E),
                    self.mesh,
                    order=self.overlap_order,
                    definedon=self.mesh.Materials(r),
                )
            )
            for r in regions
        )

    def _of_conjugate_motion(self, region: str, change: CoefficientFunction) -> CoefficientFunction:
        """The Δε of the complex conjugated motion, from the Δε = ε² (...) of the motion, which is linear in it with
        real constants: conj(Δε) would conjugate the ε² of a lossy material too."""
        square = complex(self.model.materials[region].permittivity) ** 2
        return Conj(change) if square.imag == 0 else square / square.conjugate() * Conj(change)

    def _permittivity_change(self, region: str, components: Sequence[CoefficientFunction]) -> CoefficientFunction:
        """Δε = -ε² p S of one solid region, as a 3 x 3 coefficient function (`permittivity_change`)."""
        material = self.model.materials[region]
        if material.photoelastic is None:
            raise ValueError(
                f"The material of region {region!r} has no photoelastic constants: give it some, or leave it out of "
                f"photoelastic_regions (g0). Its moving boundary then still counts, but not what its strain does to ε."
            )
        return permittivity_change(material, displacement_gradient(tuple(components)))

    def _shape_integrand(self, E: GridFunction, k2: complex, G: CoefficientFunction) -> CoefficientFunction:
        """Numerator of the shape derivative of k² under the mesh motion with gradient G (see the module)."""
        C = curl(E)
        # da = -div (C·C) + 2 C·(G C) and dm = ε (div (E·E) - 2 E·(G E)) with div = Trace(G), as da - k² dm. With
        # A = 2 G - div, da = C·(A C) and dm = -ε E·(A E): two terms for four. Written with matrix-vector products
        # (* of two vectors: the unconjugated dot product), not per component: the time goes with the number of
        # terms, since each evaluates its fields again.
        A = 2 * G - Trace(G) * Id(3)
        return C * (A * C) + k2 * self.permittivity * (E * (A * E))

    def _surface_integrand(self, E: GridFunction, V: GridFunction, conjugate: bool = True) -> SumOfIntegrals:
        """Johnson's MB integrand in the up/down convention, on the faces of every element (see the module): with
        ``|E_t|²`` and ``|D_n|²``, or unconjugated (``conjugate=False``), with E_t·E_t and D_n·D_n."""
        eps_real, eps_imag, one, at_interface = self._surface_fields()
        inside = one.Other()  # 1 on faces with a neighbour, 0 on outside faces
        n = specialcf.normal(3)  # outward normal of the element: the down side
        E_n = E * n
        E_t = E - E_n * n
        eps, other = eps_real, eps_real.Other()  # ε of the element and of its neighbour
        if eps_imag is not None:
            eps, other = eps + 1j * eps_imag, other + 1j * eps_imag.Other()
        other_nonzero = other + (1 - inside)  # for 1/ε: 1 on outside faces, where Other() is 0
        delta_eps = inside * (eps - other)
        delta_inverse = inside * (1 / eps - 1 / other_nonzero)
        if conjugate:
            bracket = delta_eps * (E_t * Conj(E_t)) - delta_inverse * (eps * Conj(eps)) * (E_n * Conj(E_n))
        else:
            bracket = delta_eps * (E_t * E_t) - delta_inverse * eps**2 * (E_n * E_n)
        where = self.mesh.Materials("|".join(self.outside_pml))
        # bonus order as omc_ngs used for its surface integral
        rule = {"element_boundary": True, "definedon": where, "bonus_intorder": max(self.overlap_order - 5, 0)}
        return 0.5 * bracket * Conj(V * n) * dx(definedonelements=at_interface, **rule)

    def _surface_fields(self) -> tuple[GridFunction, GridFunction | None, GridFunction, BitArray]:
        """For the surface integral, made once: Re ε, Im ε (None if ε is real) and 1 per element, and the elements
        with a face between two materials. Only those are integrated: on every other face Δε and Δ(1/ε) are
        zero."""
        if self._faces is None:
            # ε as its real and imaginary parts, two real fields: NGSolve's Other() does not evaluate a complex
            # GridFunction on the faces. The imaginary part is None without a complex ε (an absorber).
            cells = L2(self.mesh, order=0)
            eps, one = GridFunction(cells), GridFunction(cells)
            eps.Set(self.permittivity.real if self.permittivity.is_complex else self.permittivity)
            eps_imag = None
            if self.permittivity.is_complex:
                eps_imag = GridFunction(cells)
                eps_imag.Set(self.permittivity.imag)
                if not np.any(eps_imag.vec.FV().NumPy()):
                    eps_imag = None
            one.Set(1)
            # netgen keeps a surface element on every face between two regions. An element with three vertices on
            # the faces between regions of different ε has such a face, or (a few) only touches them: more
            # elements than needed, none missed.
            ngmesh = self.mesh.ngmesh
            permittivity = {i + 1: self.model.materials[r].permittivity for i, r in enumerate(self.mesh.GetMaterials())}
            surface = ngmesh.Elements2D().NumPy()
            differs = np.zeros(int(surface["index"].max()) + 1, dtype=bool)
            for index in np.unique(surface["index"]):
                face = ngmesh.FaceDescriptor(int(index))
                differs[index] = permittivity.get(face.domin, 0) != permittivity.get(face.domout, 0)
            on_interface = np.zeros(ngmesh.Coordinates().shape[0] + 1, dtype=bool)
            on_interface[np.asarray(surface["nodes"])[differs[surface["index"]]].ravel()] = True
            on_interface[0] = False  # vertex numbers start at 1; 0 where an element has fewer
            nodes = np.asarray(ngmesh.Elements3D().NumPy()["nodes"])
            at_interface = BitArray([bool(e) for e in on_interface[nodes].sum(axis=1) >= 3])
            self._faces = eps, eps_imag, one, at_interface
        return self._faces


def largest_displacement(mesh: Mesh, displacement: GridFunction) -> float:
    """The largest ``|u|`` at the vertices of the mesh: x_zpf and the effective mass are those of that point.

    Parameters
    ----------
    mesh : ngsolve.Mesh
        The mesh.
    displacement : ngsolve.GridFunction
        The displacement, a GridFunction whose components are H1 fields (``mode.field`` of a mechanical mode).

    Returns
    -------
    float
        The largest ``|u|``, in the units of the displacement.
    """
    # The first unknowns of an H1 field are its values at the vertices, in the order of the vertices (0 at a vertex
    # outside the solids). Evaluating the field at the vertices instead finds each vertex in one of the elements
    # around it, and for a vertex on the surface of a solid that can be an element of the air, where the field is 0:
    # the largest displacement, which usually is on a surface, was then missed (3.7% on a three-hole beam).
    values = np.array([c.vec.FV().NumPy()[: mesh.nv] for c in displacement.components])
    return float(np.sqrt((np.abs(values) ** 2).sum(axis=0)).max())


def real_phase(mesh: Mesh, displacement: GridFunction, square: complex, mass_integral: float) -> tuple[complex, float]:
    """The phase that turns a mechanical mode real, and how far from real it stays.

    A mode without loss is real up to the phase the eigensolver gave it. Multiplied by c = exp(-i arg(S) / 2), with
    S = ∫ ρ u·u (unconjugated), its S becomes real and positive, which for a real mode makes it real. Of the two
    such c (±), the one that makes the largest vertex component positive, so that the sign of g̃ is reproducible.
    With R and I the real and imaginary parts of c u, ∫ ρ (c u)·(c u) = ∫ ρ (R·R - I·I) and
    ∫ ρ u*·u = ∫ ρ (R·R + I·I), so the residual ‖Im(c u)‖ / ‖u‖ (weighted by ρ) is
    sqrt((∫ ρ u*·u - abs(S)) / (2 ∫ ρ u*·u)), with no further integral.

    Parameters
    ----------
    mesh : ngsolve.Mesh
        The mesh.
    displacement : ngsolve.GridFunction
        The displacement, a GridFunction whose components are H1 fields (``mode.field`` of a mechanical mode).
    square : complex
        S = ∫ ρ u·u over the solids, unconjugated.
    mass_integral : float
        ∫ ρ ``|u|²`` over the same solids, with the same quadrature.

    Returns
    -------
    phase : complex
        The unit complex number c.
    residual : float
        ‖Im(c u)‖ / ‖u‖: 0 to round-off for a real mode.
    """
    phase = np.exp(-0.5j * np.angle(square))
    # The vertex values, as largest_displacement reads them (the first unknowns of each H1 component).
    values = phase * np.array([c.vec.FV().NumPy()[: mesh.nv] for c in displacement.components])
    if values.flat[np.argmax(np.abs(values))].real < 0:
        phase = -phase
    residual = float(np.sqrt(max(mass_integral - abs(square), 0.0) / (2 * mass_integral)))
    return complex(phase), residual


def effective_mass(model: Model, mode: Mode, order: int = 6) -> tuple[float, float]:
    """The effective mass and x_zpf of a mechanical mode, for the amplitude of the point that moves most.

    As in g0's table: m_eff = N ∫ ρ ``|u|²`` dV / ``max|u|²`` over the model's N mirror images,
    x_zpf = sqrt(ħ / (2 m_eff Ω)). Takes the optical PML off the mesh (the mass is one of real space).

    Parameters
    ----------
    model : Model
        The meshed structure.
    mode : Mode
        A mechanical mode of the model.
    order : int, default 6
        The order of the quadrature.

    Returns
    -------
    m_eff : float
        The effective mass, in kg.
    x_zpf : float
        The zero-point amplitude, in m.
    """
    mesh, u = model.mesh, mode.vector()
    solids = model.moving_regions()
    density = mesh.MaterialCF({r: model.materials[r].density for r in solids}, default=0)
    with pml_set(mesh, None):
        integral = integrate(density * (u * Conj(u)), mesh, order=order, definedon=mesh.Materials("|".join(solids)))
        mass = (
            model.mass_factor * float(np.real(integral)) * 1e-18 / largest_displacement(mesh, mode.field) ** 2
        )  # µm³ -> m³
        return mass, float(np.sqrt(HBAR / (2 * mass * 2 * np.pi * mode.frequency.real)))


class Extension:
    """A displacement of the solid regions continued into the air, harmonically.

    With zero in the PML, on the outer boundary and in the held regions (``Structure.held``: their surfaces do not
    move), and zero normal component on the mirror planes. Factorized once for every mechanical mode.

    The three components do not couple: each is a scalar Laplace problem on the same elements, with its own fixed
    faces (a mirror plane fixes only the component normal to it). So one scalar matrix is assembled, a ninth of the
    entries of the matrix of the vector space (which stores a 3 x 3 block, six of them zero, for every pair of
    nodes), and it is factorized on the free DOF of each component; components with the same free DOF share a
    factorization. The Laplacian is real: MKL PARDISO factorizes it in real arithmetic (``direct.real_symmetry``).

    An oblique mirror plane (a wedge of 180°/m) holds u · n = 0, which mixes the components: then the three are
    solved together, on the unknowns left by the exact constraint of the mechanics (``mechanics.constraints``:
    n · U_j = 0 for each shape function j on the plane), Pᵀ L P with L the Laplacian of each component; one
    factorization, still real.

    The same extension moves the mesh to a released shape (``mechanics.shape``), with `outside` the outside faces
    of the mesh and `periodic` for a periodic cell.

    Parameters
    ----------
    model : Model
        The meshed structure.
    order : int
        The element order of the extended displacement.
    backend : str, default "auto"
        The direct solver of the factorization (``"auto"`` or one of ``linalg.direct.BACKENDS``).
    outside : sequence of str, default ("outer",)
        The faces where the extension is zero (besides the PML and the held regions).
    periodic : bool, default False
        Periodic across the model's periodic faces (``Model.periodic_boundaries``): the space is then three
        periodic scalar spaces (``extend`` gives a field with three components, not a vector field). Not with an
        oblique mirror plane.

    Attributes
    ----------
    factorizations : list of linalg.direct.Factorization
        The factorizations, one for each distinct set of free DOF among the three components.
    """

    def __init__(
        self,
        model: Model,
        order: int,
        backend: str = "auto",
        *,
        outside: Sequence[str] = ("outer",),
        periodic: bool = False,
    ) -> None:
        mesh = model.mesh
        fixed = {axis: list(outside) for axis in AXES}
        oblique = []
        for name, plane in model.mirrors.items():
            if plane.axis is None:
                oblique.append((f"sym_{name}", plane.normal, "symmetric"))
            else:
                fixed[plane.axis].append(f"sym_{name}")
        if periodic and oblique:
            raise NotImplementedError("A periodic extension does not take an oblique mirror plane.")
        self.periodic = periodic
        if periodic:  # Periodic(VectorH1) has no components: three periodic scalar spaces
            from ngsolve import H1, FESpace, Periodic

            self.space = FESpace(
                [Periodic(H1(mesh, order=order, complex=True, dirichlet="|".join(fixed[axis]))) for axis in AXES]
            )
        else:
            options = {f"dirichlet{axis}": "|".join(fixed[axis]) for axis in AXES}
            self.space = VectorH1(mesh, order=order, complex=True, **options)
        air = mesh.Materials("|".join(model.regions("air")))
        still = set(model.regions("solid", "pml_solid", "pml_air")) | set(model.structure.held)
        others = mesh.Materials("|".join(sorted(still)))
        self.solids = mesh.Materials("|".join(model.moving_regions()))
        # One component's space: the three share their elements and the numbering of their DOF, and differ only in
        # the faces that hold them. Complex, as the displacement is; its matrix has no imaginary part.
        scalar = self.space.components[0]
        u, v = scalar.TnT()
        form = BilinearForm(scalar)
        form += grad(u) * grad(v) * dx(definedon=air)
        with TaskManager():
            form.Assemble()
        self.matrix = form.mat
        in_air = np.array(list(scalar.GetDofs(air)), dtype=bool) & ~np.array(list(scalar.GetDofs(others)), dtype=bool)
        self.factorizations, self._parts, self._coupled = [], [], None
        if oblique:
            self._factorize_coupled(mesh, oblique, in_air, backend)
            return
        # The free DOF of each component: in the air only, and not held. Components with the same ones (all three
        # without mirror planes) share a factorization, which then solves them at once.
        shared: dict[bytes, list] = {}
        for index, component in enumerate(self.space.components):
            free = np.flatnonzero(np.array(list(component.FreeDofs()), dtype=bool) & in_air)
            shared.setdefault(free.tobytes(), [free, []])[1].append(index)
        symmetry = direct.real_symmetry(self.matrix)
        for free, components in shared.values():
            # The complex-symmetric path of linalg/direct.py in real arithmetic (half the storage, the package's
            # PARDISO settings, ps.limit_memory checked): several times faster than NGSolve's own Inverse.
            factorization = direct.factorize(self.matrix, symmetry, free_dofs=free, backend=backend)
            self.factorizations.append(factorization)
            self._parts.append((free, components, factorization))

    def _factorize_coupled(self, mesh: Mesh, oblique: list, in_air: np.ndarray, backend: str) -> None:
        """Factorize the three components together, under the constraint of the oblique planes (the class)."""
        components = self.space.components
        size = components[0].ndof
        free = np.concatenate(
            [
                index * size + np.flatnonzero(np.array(list(component.FreeDofs()), dtype=bool) & in_air)
                for index, component in enumerate(components)
            ]
        )
        constraint = mirror_constraint(mesh, components, self.space, oblique, free=free)
        laplacian = sp.block_diag([to_scipy(self.matrix).real] * 3, format="csr")
        reduced = (constraint.T @ laplacian[free][:, free] @ constraint).tocsr()
        factorization = direct.factorize(reduced, "real_symmetric", backend=backend)
        self.factorizations.append(factorization)
        self._coupled = (laplacian, free, constraint, factorization)

    def extend(self, displacement: CoefficientFunction) -> GridFunction:
        """The displacement on the whole mesh: as given in the solids, harmonic in the air.

        Parameters
        ----------
        displacement : ngsolve.CoefficientFunction
            The displacement of the solids, a vector coefficient function.

        Returns
        -------
        ngsolve.GridFunction
            The extended displacement, on the whole mesh.
        """
        field = GridFunction(self.space)
        residual = self.matrix.CreateColVector()
        with TaskManager():  # Set runs on one thread outside it
            if self.periodic:  # a product space has no vector evaluator: one component at a time
                for index, component in enumerate(field.components):
                    component.Set(displacement[index], definedon=self.solids)
            else:
                field.Set(displacement, definedon=self.solids)
        if self._coupled is not None:  # oblique mirror planes: the components together
            laplacian, free, constraint, factorization = self._coupled
            values = field.vec.FV().NumPy()
            load = constraint.T @ (laplacian @ values)[free]
            values[free] -= constraint @ np.asarray(factorization.solve(load))
            return field
        for free, components, factorization in self._parts:
            loads = np.empty((len(free), len(components)), dtype=complex)
            for column, index in enumerate(components):
                with TaskManager():
                    residual.data = self.matrix * field.components[index].vec
                loads[:, column] = residual.FV().NumPy()[free]
            solutions = np.asarray(factorization.solve(loads if len(components) > 1 else loads[:, 0]))
            for column, index in enumerate(components):
                values = field.components[index].vec.FV().NumPy()
                values[free] -= solutions[:, column] if len(components) > 1 else solutions
        return field

    def close(self) -> None:
        """Free the memory of the factorizations. The extension cannot be used after this."""
        for factorization in self.factorizations:
            factorization.close()
