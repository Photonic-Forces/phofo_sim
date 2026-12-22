r"""The complex mode volume of an optical mode, and the shift of its complex frequency by a small particle.

>>> volume = optics.ModeVolume(model, modes[0])
>>> volume.volume((0, 0, 0.11), polarization=(0, 1, 0))      # Ṽ in µm³ at a point, for a dipole along y
>>> volume.cubic_wavelengths((0, 0, 0.11), (0, 1, 0))       # the same in (λ/n)³
>>> volume.shift((0, 0.3, 0.11), optics.sphere_polarizability(0.02, 2.1))  # Δω̃ of a small sphere there

A leaky (quasinormal) mode has the complex frequency ω̃ = ω - iκ/2 (time convention e^{-iωt}, κ > 0), and its
field grows far from the resonator, so ∫ ε ``|E|²`` has no finite value. Wu, Gurioli & Lalanne (ACS Photonics 8, 1522,
2021, eq 3) define its mode volume at a point r, for a dipole along the unit vector u, with unconjugated products:

.. math::

    \tilde V(\mathbf r, \mathbf u) = \frac{\int (\varepsilon \, \mathbf E \cdot \mathbf E
        - \mu \, \mathbf H \cdot \mathbf H) \, d^3 r}{2 \, \varepsilon(\mathbf r) \, [\mathbf E(\mathbf r) \cdot
        \mathbf u]^2},

the integral over all space with the PML that makes it finite. It is complex: Re Ṽ measures how strongly the mode
acts on a dipole at r, as the usual V does, and Im Ṽ the phase of E² there, which radiation gives the mode (a
high-Q mode: Re Ṽ → V_E, the energy-based ∫ ε ``|E|²`` / (ε(r) ``|E(r)·u|²``), and Im Ṽ → 0 near the cavity).
1/Ṽ is what maps well: it is finite everywhere and is what a perturber's shift is proportional to.

The norm. The eigenproblem curl curl E = k² ε E with its PML gives -∫ μ H·H = ε₀ ∫ ε E·E, so the numerator is
2 ε₀ ∫ ε E·E, and with a dispersive material (``Material.dispersion`` = ω ∂ε/∂ω) 2 ε₀ (∫ ε E·E + ½ ∫ ω ∂ε/∂ω E·E).
The bracket is what the complex coupling of `optomechanics.g0` divides by, xᵀ M x with M the mass matrix of the
optical eigenproblem assembled with its PML, plus the dispersive term (``Coupling.prepared(mode)["denominator"]``):
the same number, taken from there. With ε relative,

.. math::

    \tilde V(\mathbf r, \mathbf u) = \frac{N}{\varepsilon_r(\mathbf r) \, [\mathbf E(\mathbf r) \cdot
        \mathbf u]^2}, \qquad N = \int (\varepsilon_r + \tfrac{\omega}{2} \partial_\omega \varepsilon_r) \,
        \mathbf E \cdot \mathbf E \, d^3 r,

in µm³, N over the full structure: the model's integral times its number of mirror images (``Model.mass_factor``;
∫ E·E is the same over each). ``N = mass_factor`` for a mode as ``optics.solve`` normalizes it, without dispersive
materials. On the Mie sphere Ṽ matches the exact one to 0.1 to 0.6% (VALIDATION.md, "Complex mode volume").

A small particle at r (eq 4 of the paper), of polarizability α along u, shifts the complex frequency by

.. math::

    \Delta\tilde\omega = -\frac{\tilde\omega \, \alpha}{2 \, \tilde V(\mathbf r, \mathbf u)}, \qquad
    \Delta\omega = \mathrm{Re} \, \Delta\tilde\omega, \qquad
    \Delta\kappa = -2 \, \mathrm{Im} \, \Delta\tilde\omega
        = \omega \alpha \left[ \mathrm{Im} \frac{1}{\tilde V} - \frac{1}{2Q} \mathrm{Re} \frac{1}{\tilde V}
        \right] \; (\alpha \text{ real}),

first order in α. α is in µm³, normalized to the medium the particle sits in: its dipole moment is
p = ε₀ ε_r(r) α E_local (`sphere_polarizability`). This is first-order perturbation theory of quasinormal modes,
dω̃/ω̃ = -∫ Δε E·E dV / (2N), with ∫ Δε E·E dV → ε_r(r) α (E·u)² for a particle much smaller than the
wavelength and than the distance over which E changes. A dielectric particle (α > 0) always lowers ω where Re(1/Ṽ)
> 0, but κ can go either way: Q rises where Im(1/Ṽ) < Re(1/Ṽ) / (2Q), which in the far field of the mode happens
where the phase of E² turns. A remote particle perturbs a quasinormal mode strongly: eq 4 holds near the resonator.
Eq 4 leaves out the particle's coupling to every other mode; with it Cognée et al. (Optica 6, 269, 2019) find that Δκ
is predicted at best as accurately as Δω, and less well as Q rises (Im(1/Ṽ) / Re(1/Ṽ) shrinks): for a high-Q mode
keep α smaller for Δκ than for Δω.

What it needs. Im(1/Ṽ) is a small part of 1/Ṽ for a high-Q mode, and like g_κ of `optomechanics.g0` it takes up the
PML's reflection more than Q does: `ModeVolume` warns, as ``g0(..., dissipative=True)`` does, when the PML
attenuates by less than ``PML_ATTENUATION_MIN`` over a round trip or its mesh follows the decay in it more coarsely
than ``PML_RESOLUTION_MAX`` (`optomechanics.g0`). Ṽ is a point value of the field, so its error is that of E at the
point, larger than that of an integral: refine the mesh where the particle sits. ε(r) jumps across an interface and
so does the normal E: put the point inside a region, not on its boundary.

Lengths in µm, frequencies in Hz, angular frequencies and linewidths in rad/s.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np

from ...units import quality_factor, wavelength_um

if TYPE_CHECKING:
    from numpy.typing import ArrayLike, NDArray

    from ...model import Model
    from ...results import Mode
    from ..optomechanics.g0 import Coupling


@dataclass(frozen=True)
class PerturberShift:
    """The shift of an optical mode's complex frequency by a small particle (`ModeVolume.shift`).

    Each field is a number for one point, an array for several.

    Parameters
    ----------
    complex_shift : complex or ndarray
        Δω̃ = -ω̃ α / (2 Ṽ), in rad/s, with ω̃ = ω - iκ/2.
    frequency_shift : float or ndarray
        Δf = Re Δω̃ / 2π, in Hz.
    linewidth_shift : float or ndarray
        Δκ = -2 Im Δω̃, in rad/s: positive where the particle broadens the resonance.
    frequency : complex or ndarray
        The perturbed complex frequency f + Δω̃ / 2π, in Hz (phofo_sim's convention, Im f < 0).
    quality_factor : float or ndarray
        The perturbed Q, ``Re f / (2 |Im f|)`` of `frequency`.
    """

    complex_shift: complex | NDArray[np.complexfloating]
    frequency_shift: float | NDArray[np.floating]
    linewidth_shift: float | NDArray[np.floating]
    frequency: complex | NDArray[np.complexfloating]
    quality_factor: float | NDArray[np.floating]


def sphere_polarizability(radius: float, permittivity: complex, background: complex = 1.0) -> complex:
    """The quasi-static polarizability of a small sphere, 4π a³ (ε - ε_b) / (ε + 2 ε_b), in µm³.

    Normalized as `ModeVolume.shift` takes it: the sphere's dipole moment is p = ε₀ ε_b α E in a uniform field E.
    It holds for a sphere much smaller than the wavelength inside it; the next terms are of order (k a)², k the
    wavenumber inside, and radiation adds -i k_b³ α² / (6π) to 1/α (k_b in the background), both left out.

    Parameters
    ----------
    radius : float
        The radius a, in µm.
    permittivity : complex
        The relative permittivity ε of the sphere.
    background : complex, default 1.0
        The relative permittivity ε_b around it: that at the point where it sits in the model (ε(r) of Ṽ).

    Returns
    -------
    complex
        The polarizability α, in µm³.
    """
    return complex(4 * np.pi * radius**3 * (permittivity - background) / (permittivity + 2 * background))


class ModeVolume:
    """The complex mode volume Ṽ of one optical mode, at any point and for any polarization (the module).

    The norm N is integrated once, when the ModeVolume is made; Ṽ at a point is then a field evaluation.

    Parameters
    ----------
    model : Model
        The Model the mode was solved on (``modes.model``).
    mode : Mode
        The optical mode, as ``optics.solve`` gives it: a mode of a finite structure, with a PML around it if it
        leaks.
    coupling : optomechanics.Coupling, optional
        A Coupling of the same Model, to take the mode's norm from if it has it already (`g0` with ``coupling=``):
        the same integral. Default: one made here for the norm alone (nothing is factorized).

    Attributes
    ----------
    norm : complex
        N, over the full structure (all mirror images), in µm³ times the square of the field's unit:
        ``model.mass_factor`` for a mode as ``optics.solve`` normalizes it, without dispersive materials.
    energy : float
        ∫ ε ``|E|²`` over the full structure outside the PML, the numerator of the energy-based volume V_E.
    dispersion_share : complex
        The share of N that dispersive materials add (0 without them).
    frequency : complex
        The mode's complex frequency, in Hz.
    wavelength : float
        Its vacuum wavelength λ, of Re f, in µm.

    Raises
    ------
    ValueError
        If the mode is not optical; if the model is periodic (a Bloch mode's field does not decay, and its norm
        over a cell is not the norm of a quasinormal mode); or if `coupling` is of another Model or another
        element order.

    Warns
    -----
    SimulationWarning
        When the optical PML attenuates by less than ``PML_ATTENUATION_MIN`` over a round trip, or its mesh is
        coarser than ``PML_RESOLUTION_MAX`` for the decay in it (`optomechanics.g0`): Im(1/Ṽ) and Δκ may carry
        its error.
    """

    def __init__(self, model: Model, mode: Mode, coupling: Coupling | None = None) -> None:
        from ..optomechanics.g0 import Coupling, _warn_optical_pml
        from ..problem import pml_set

        if mode.physics != "optics":
            raise ValueError(f"A mode volume is of an optical mode, not of a {mode.physics} one.")
        if model.structure.lattice:
            raise ValueError(
                "A mode volume needs a mode of a finite structure, with a PML where it leaks: this Model is "
                "periodic, and the norm of a Bloch mode over its cell is not that of a quasinormal mode."
            )
        order = mode.field.space.globalorder
        shape_order = 2 * order + 2  # the rule of the optical eigenproblem (physics/optics/forms.py), as g0's
        if coupling is None:
            coupling = Coupling(model, model.settings.order, shape_order, shape_order)
        elif coupling.model is not model or coupling.shape_order != shape_order:
            raise ValueError(
                f"This Coupling is of another Model, or of the rule of order {coupling.shape_order} where the mode "
                f"(element order {order}) needs {shape_order}: make one with Coupling.for_modes(modes)."
            )
        _warn_optical_pml(
            model, [mode], quantity="Im(1/V) (so the linewidth shift of a perturber)", unaffected="Re(1/V) is"
        )
        with pml_set(model.mesh, model.pml("optics")):
            prepared = coupling.prepared(mode)
        images = model.mass_factor
        self.model, self.mode = model, mode
        self.norm = complex(images * prepared["denominator"])
        self.energy = float(images * prepared["norm"])
        self.dispersion_share = complex(prepared["dispersion_share"])
        self.frequency = complex(mode.frequency)
        self.wavelength = float(wavelength_um(self.frequency.real))
        self._permittivity = coupling.permittivity
        self._pml = set(model.pml("optics") or {})

    def inverse(
        self, points: ArrayLike, polarization: ArrayLike | None = None
    ) -> complex | NDArray[np.complexfloating]:
        """1/Ṽ at points, in µm⁻³: ε(r) [E(r)·u]² / N.

        Parameters
        ----------
        points : array_like of float, shape (3,) or (n, 3)
            The points, in µm: in the model, or in one of its mirror images (Ṽ(g r, g u) = Ṽ(r, u) for a
            reflection g of the structure). Not in the PML.
        polarization : array_like of float, shape (3,), optional
            The direction u of the dipole, scaled to unit length. Default: an isotropic particle, [E·u]² → E·E.

        Returns
        -------
        complex or ndarray of complex
            1/Ṽ at each point: a number for one point, shape (n,) for several.

        Raises
        ------
        ValueError
            If a point is outside the model and its mirror images, or in the PML; or if `polarization` is 0.
        """
        located, directions, single = self._locate(points, polarization)
        field = np.asarray(self.mode.field(located), dtype=complex).reshape(-1, 3)
        permittivity = np.asarray(self._permittivity(located), dtype=complex).reshape(-1)
        if directions is None:
            square = np.sum(field * field, axis=1)
        else:
            square = np.sum(field * directions, axis=1) ** 2
        inverse = permittivity * square / self.norm
        return complex(inverse[0]) if single else inverse

    def volume(self, points: ArrayLike, polarization: ArrayLike | None = None) -> complex | NDArray[np.complexfloating]:
        """Ṽ at points, in µm³ (eq 3 of Wu, Gurioli & Lalanne 2021; the module).

        Parameters
        ----------
        points : array_like of float, shape (3,) or (n, 3)
            The points, in µm, as for `inverse`.
        polarization : array_like of float, shape (3,), optional
            The direction u of the dipole. Default: isotropic, as for `inverse`.

        Returns
        -------
        complex or ndarray of complex
            Ṽ at each point; infinite where the field (along u) is 0.

        Raises
        ------
        ValueError
            As `inverse`.
        """
        with np.errstate(divide="ignore", invalid="ignore"):
            return 1 / self.inverse(points, polarization)

    def energy_volume(self, points: ArrayLike, polarization: ArrayLike | None = None) -> float | NDArray[np.floating]:
        """The energy-based volume V_E = ∫ ε ``|E|²`` / (ε(r) ``|E(r)·u|²``) at points, in µm³.

        The Hermitian definition, with the integral outside the PML (twice the electric energy for the electric
        and magnetic energy together, as they are equal for a mode of high Q). It depends on how much air the model
        holds as soon as the mode leaks; for a high-Q mode near the resonator it is Re Ṽ.

        Parameters
        ----------
        points : array_like of float, shape (3,) or (n, 3)
            The points, in µm, as for `inverse`.
        polarization : array_like of float, shape (3,), optional
            The direction u of the dipole. Default: ``|E|²``.

        Returns
        -------
        float or ndarray of float
            V_E at each point.

        Raises
        ------
        ValueError
            As `inverse`.
        """
        located, directions, single = self._locate(points, polarization)
        field = np.asarray(self.mode.field(located), dtype=complex).reshape(-1, 3)
        permittivity = np.real(np.asarray(self._permittivity(located), dtype=complex).reshape(-1))
        if directions is None:
            square = np.sum(np.abs(field) ** 2, axis=1)
        else:
            square = np.abs(np.sum(field * directions, axis=1)) ** 2
        with np.errstate(divide="ignore"):
            volume = self.energy / (permittivity * square)
        return float(volume[0]) if single else volume

    def cubic_wavelengths(
        self, points: ArrayLike, polarization: ArrayLike | None = None, index: float | None = None
    ) -> complex | NDArray[np.complexfloating]:
        """Ṽ at points in units of (λ/n)³, λ the vacuum wavelength of the mode.

        Parameters
        ----------
        points : array_like of float, shape (3,) or (n, 3)
            The points, in µm, as for `inverse`.
        polarization : array_like of float, shape (3,), optional
            The direction u of the dipole. Default: isotropic, as for `inverse`.
        index : float, optional
            The refractive index n. Default: that of the material at each point, sqrt(Re ε(r)).

        Returns
        -------
        complex or ndarray of complex
            Ṽ / (λ/n)³ at each point.

        Raises
        ------
        ValueError
            As `inverse`.
        """
        volume = self.volume(points, polarization)
        if index is None:
            located, _, _ = self._locate(points, None)
            permittivity = np.asarray(self._permittivity(located), dtype=complex).reshape(-1)
            index = np.sqrt(np.real(permittivity))
            if np.ndim(volume) == 0:
                index = float(index[0])
        return volume / (self.wavelength / index) ** 3

    def shift(
        self, points: ArrayLike, polarizability: complex, polarization: ArrayLike | None = None
    ) -> PerturberShift:
        """The shift of the mode's complex frequency by a small particle at points (eq 4; the module).

        One particle, in the full structure: a particle placed in a model with mirror planes stands, in the solve
        of that model, for itself and its mirror images, which shift the mode by this times their number (fewer on
        a mirror plane) to first order.

        Parameters
        ----------
        points : array_like of float, shape (3,) or (n, 3)
            Where the particle is, in µm, as for `inverse`: one point, or several for one particle at each in turn.
        polarizability : complex
            The polarizability α in µm³, normalized to the medium at the point: p = ε₀ ε_r(r) α E
            (`sphere_polarizability`).
            Complex for an absorbing particle (Im α > 0 broadens the resonance).
        polarization : array_like of float, shape (3,), optional
            The direction u along which the particle is polarized. Default: an isotropic particle.

        Returns
        -------
        PerturberShift
            Δω̃, Δf, Δκ and the perturbed frequency and Q.

        Raises
        ------
        ValueError
            As `inverse`.
        """
        omega = 2 * np.pi * self.frequency
        complex_shift = -omega * polarizability * self.inverse(points, polarization) / 2
        frequency = self.frequency + complex_shift / (2 * np.pi)
        quality = quality_factor(frequency)
        return PerturberShift(
            complex_shift=complex_shift,
            frequency_shift=np.real(complex_shift) / (2 * np.pi),
            linewidth_shift=-2 * np.imag(complex_shift),
            frequency=frequency,
            quality_factor=float(quality) if np.ndim(quality) == 0 else quality,
        )

    def cut(
        self,
        plane: tuple[str, float],
        polarization: ArrayLike | None = None,
        points: int = 400,
        unfold: bool = True,
    ) -> tuple[NDArray[np.floating], NDArray[np.integer], NDArray[np.complexfloating]]:
        """1/Ṽ in a plane, on the slice of the mesh itself (as ``plotting.field_cut``), without the PML.

        Parameters
        ----------
        plane : (str, float)
            (axis, value in µm), e.g. ``("z", 0.11)``.
        polarization : array_like of float, shape (3,), optional
            The direction u of the dipole. Default: isotropic, as for `inverse`.
        points : int, default 400
            Resolution, as for ``field_cut``.
        unfold : bool, default True
            Mirror the cut across the model's mirror planes x = 0, y = 0, z = 0 that cross it, as ``field_cut``:
            the full structure.

        Returns
        -------
        xy : ndarray of float, shape (n, 2)
            The points (µm) along the plane's other two axes, in xyz order.
        triangles : ndarray of int, shape (m, 3)
            The triangles, as indices into ``xy``.
        inverse : ndarray of complex, shape (n,)
            1/Ṽ at the points, in µm⁻³.

        Raises
        ------
        ValueError
            If the plane does not cut the mesh outside the PML, or `polarization` is 0.
        """
        from ...mesh.measurements import _element_regions
        from ...plotting.modes import _as_solved, _cut_points, _unfold
        from ...units import other_axes

        model, mode = self.model, self.mode
        xy, triangles, meshpoints, numbers, ends = _cut_points(model, mode, plane, points)
        with _as_solved(model, mode):
            field = np.asarray(mode.field(meshpoints), dtype=complex).reshape(-1, 3)
        permittivity = np.asarray(self._permittivity(meshpoints), dtype=complex).reshape(-1)
        outside = ~np.isin(_element_regions(model.mesh)[numbers], sorted(self._pml))
        if unfold:
            scalars = np.column_stack([permittivity, outside])
            xy, triangles, field, scalars = _unfold(
                model.structure, mode, other_axes(plane[0]), ends, xy, triangles, field, scalars
            )
            permittivity, outside = scalars[:, 0], np.real(scalars[:, 1]).astype(bool)
        direction = _direction(polarization)
        square = np.sum(field * field, axis=1) if direction is None else (field @ direction) ** 2
        inverse = permittivity * square / self.norm
        # only the triangles outside the PML, and their points, renumbered
        triangles = triangles[outside[triangles].all(axis=1)]
        if not len(triangles):
            raise ValueError(f"The plane {plane[0]} = {plane[1]:g} µm cuts the mesh only in the PML.")
        used = np.unique(triangles)
        renumbered = np.full(len(xy), -1)
        renumbered[used] = np.arange(len(used))
        return xy[used], renumbered[triangles], inverse[used]

    def _locate(
        self, points: ArrayLike, polarization: ArrayLike | None
    ) -> tuple[np.ndarray, NDArray[np.floating] | None, bool]:
        """NGSolve's meshpoints of points, moved into the model by a reflection of the structure where they are
        outside it, and u reflected with each (None for isotropic); and whether one point was given."""
        from ...mesh.measurements import _element_regions

        array = np.asarray(points, dtype=float)
        single = array.ndim == 1
        array = np.atleast_2d(array)
        if array.shape[1] != 3:
            raise ValueError(f"Points are (x, y, z) in µm, shape (3,) or (n, 3); got shape {np.shape(points)}.")
        direction = _direction(polarization)
        mesh = self.model.mesh
        regions = _element_regions(mesh)
        located = None
        directions = None if direction is None else np.tile(direction, (len(array), 1))
        missing = np.ones(len(array), bool)
        for operation in self.model.structure.symmetry_group:  # the identity first
            if not missing.any():
                break
            moved = array[missing] @ operation.T
            found = mesh(*moved.T)
            hit = np.asarray(found["nr"]) >= 0
            if located is None:
                located = np.repeat(found[:1], len(array))
            indices = np.flatnonzero(missing)[hit]
            located[indices] = found[hit]
            if directions is not None:
                directions[indices] = direction @ operation.T
            missing[indices] = False
        if missing.any():
            raise ValueError(f"The points {array[missing].tolist()} (µm) are outside the model and its mirror images.")
        in_pml = np.isin(regions[np.asarray(located["nr"])], sorted(self._pml))
        if in_pml.any():
            raise ValueError(
                f"The points {array[in_pml].tolist()} (µm) are in the PML, where the field is not that of the mode."
            )
        return located, directions, single


def _direction(polarization: ArrayLike | None) -> NDArray[np.floating] | None:
    """The polarization scaled to unit length (None stays None: isotropic)."""
    if polarization is None:
        return None
    direction = np.asarray(polarization, dtype=float).reshape(3)
    length = np.linalg.norm(direction)
    if length == 0:
        raise ValueError("The polarization u is a direction: it cannot be 0.")
    return direction / length
