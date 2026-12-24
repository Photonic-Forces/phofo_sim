r"""Photothermal forces: the push of absorbed, delayed heat on a mechanical mode, and the backaction it causes.

>>> table = om.photothermal(model, source, mechanical_modes, optical=optical_modes[0], coupling=g0_table)
>>> print(table.table())
>>> ba = om.backaction(table.rows[0], kappa=..., kappa_abs=..., detuning=..., n_photons=1)

The chain: an absorbed power P with the shape q̂ of `source` gives the temperature
T̂(r, Ω) P (``thermal.respond``, per watt); the thermal strain α T pushes on mode u with the generalized force

.. math::

    F(\Omega) &= \int S(u^*) : C : (\alpha \hat{T} I) \, dV \\
              &= \sum_\mathrm{regions} \alpha \int \hat{T} \, \mathrm{tr}\left( C : S(u^*) \right) dV
    \qquad \text{(N per watt absorbed)}

for a displacement U = x u / ``max|u|``, x the amplitude of the point that moves most (the normalization of g0's
x_zpf and effective mass). This is Primo's eq. 1 and Jansen's eq. 2: written as this overlap it holds the volume
load ``-div(C : αT I)`` and the surface traction ``(C : αT I)·n`` together, so the force is right without a surface
integral. The volume part, ``-∫ u*·div(C : αT I) dV``, is reported beside it; the surface part is the rest.

Per intracavity photon the absorbed power is ħω₀ κ_abs, so the photothermal force per photon is

.. math::

    f_\mathrm{pt}(\Omega) = \hbar \omega_0 \, \kappa_\mathrm{abs} \, F(\Omega),

to compare with the radiation-pressure force per photon ħ G_x in the same normalization: their ratio does not
depend on how u is scaled. **Sign convention.** The papers (Jansen SI, after Aspelmeyer et al. RMP 2014) write
G_x = -dω_c/dx, so that ħ G_x is the radiation-pressure force per photon (the energy ħω_c n falls as the cavity
frequency falls). phofo_sim's g0 is the shift +dω_c/dx · x_zpf (g0.py), so G_x = -g0 / x_zpf here, and that is the
G_x that `backaction` takes. κ_abs is never known from a simulation, so the table keeps F (per watt)
and f_pt / κ_abs; τ_eff = Im F / (Ω Re F) (Jansen) and R_th do not depend on κ_abs.

Backaction, per photon (Jansen SI eqs. S25-S30), with Δ = ω_L - ω_c (red detuning Δ < 0), G_x = -dω_c/dx and m the
effective mass:

.. math::

    \Psi &= \frac{1}{\Delta + \Omega + i \kappa / 2} + \frac{1}{\Delta - \Omega - i \kappa / 2} \\
    \Sigma_\mathrm{rp} &= \hbar G_x^2 \, \Psi \, n, \qquad \Sigma_\mathrm{pt} = G_x f_\mathrm{pt} \, \Psi \, n \\
    \delta\Omega &= \frac{\mathrm{Re} \, \Sigma}{2 m \Omega}, \qquad
    \delta\Gamma = -\frac{\mathrm{Im} \, \Sigma}{m \Omega}

For radiation pressure alone this is the usual δΓ = n g0² κ [1/((Δ+Ω)² + κ²/4) - 1/((Δ-Ω)² + κ²/4)], cooling for
Δ < 0. For a slow photothermal force in the unresolved-sideband limit it is δΓ_pt = 2Δ n (dω_c/dx) Im f_pt /
(m Ω (Δ² + κ²/4)), which follows from the photon number n(Δ) directly (tests/test_photothermal.py checks these
limits, and the sign against that derivation).

Mirror symmetry: T is even under every mirror plane, so the overlap with a mechanical mode that is antisymmetric
about any plane vanishes (as for g0); for the others the model's integral times mass_factor is the full one.

**The thermo-optic dressing** (Primo SI §S3 A, Eqs. S48-S50). The heat also shifts the cavity: a change δΔ of the
detuning changes the photons by δn = -n Ψ(Ω, Δ) δΔ (Ψ as above; at Ω = 0 this is dn/dΔ), their absorbed power heats,
and the shift s(Ω) per absorbed watt moves the cavity back: δΔ → δΔ - s(Ω) ħω₀ κ_abs δn. Solved for δn, every
response of the photons to a displacement, and so both self-energies, is divided by 1 + D:

.. math::

    D(\Omega) = -s(\Omega) \, \hbar \omega_0 \, \kappa_\mathrm{abs} \, n \, \Psi(\Omega, \Delta),
    \qquad s(\Omega) = \sum_k \frac{s_k}{1 - i \Omega \tau_k},

with s_k the static shift per watt of thermal mode k (``thermal.thermo_optic.mode_couplings``; one mode: the
static shift and τ). ``dressing`` gives D, ``backaction(..., dressing=D)`` divides by 1 + D. At Ω = 0, 1 + D is
the slope by which ``thermal.thermo_optic.steady_states`` calls a state stable: dressing and bistability are the same
loop. Where Ωτ ≫ 1 the heat cannot follow the vibration and D vanishes as 1/(Ωτ): Primo's disk.

Not here yet: two-photon and free-carrier absorption. Lengths in µm inside the integrals, SI outside.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np
from ngsolve import CF, Conj, LinearForm, TaskManager, dx, grad

from ...messages import ShowsTable
from ...solve.eigen.modes import integrate
from ...units import HBAR
from ..mechanics.forms import ENGINEERING_SHEAR, voigt_strain
from ..problem import pml_set, quadrature_rule
from .g0 import largest_displacement

if TYPE_CHECKING:
    from collections.abc import Collection, Iterable, Mapping, Sequence
    from typing import Any

    from ngsolve import CoefficientFunction, FESpace
    from numpy.typing import NDArray

    from ...materials import Material
    from ...mesh.report import MeshReport
    from ...model import Model
    from ...results import CouplingTable, Mode, ModeSet
    from ..thermal.solve import Heating, ThermalModes
    from ..thermal.sources import HeatSource


UNIT = np.array([1, 1, 1, 0, 0, 0.0])
"""The unit tensor in Voigt notation."""


def _expansion_stress(material: Material, expansion: NDArray[np.floating], region: str) -> NDArray[np.floating]:
    """C : α of a material, Voigt, in Pa/K: its expansion's stress when held. Raises unless it is a pressure, the same
    along x, y and z without shear, which the volume part of `thermal_force` needs."""
    stress = np.asarray(material.stiffness) @ (expansion * ENGINEERING_SHEAR)
    if not np.allclose(stress, stress[0] * UNIT, rtol=1e-5, atol=1e-5 * abs(stress[0])):
        raise NotImplementedError(f"The volume part needs a cubic or isotropic material (region {region!r}).")
    return stress


def thermal_force(
    model: Model,
    temperature: CoefficientFunction,
    mechanical: Mode,
    order: int | None = None,
    odd_planes: Collection[str] = (),
    around: Heating | None = None,
) -> tuple[complex, complex]:
    """The generalized force of a temperature field on a mechanical mode: the total, and its volume part.

    In N per unit of the largest displacement (m) per kelvin of `temperature` (per watt for a response's field,
    giving N/W). Uses the complex conjugate of u (as g0).

    Parameters
    ----------
    model : Model
        The meshed structure.
    temperature : ngsolve.CoefficientFunction
        The temperature, a coefficient function in K whose gradient can be taken, such as the field of a thermal
        response (then per watt).
    mechanical : Mode
        The mechanical mode.
    order : int, optional
        The quadrature order. Default: twice the element order of the mode, plus 2.
    odd_planes : collection of str, default ()
        Mirror planes about which the temperature is odd (T = 0 there; thermoelastic damping of a bending mode).
        The overlap vanishes unless the mode is antisymmetric about exactly these planes.
    around : Heating, optional
        A Heating (``thermal.heat``): `temperature` is a small signal on top of it, so α is at the local
        temperature of the heating where the material follows a curve (physics/thermal/curves.py).

    Returns
    -------
    total : complex
        The force, in N per m of the largest displacement, per kelvin of `temperature`.
    volume : complex
        The volume part of the force (module docstring); the surface part is the rest.

    Raises
    ------
    ValueError
        If the expansion of a heated solid is not known (``Material.heating_expansion``).
    NotImplementedError
        If a solid that expands is neither cubic nor isotropic: the volume part needs such a material.
    """
    mesh = model.mesh
    with pml_set(mesh, None):
        components = mechanical.field.components
        order = order or 2 * components[0].space.globalorder + 2
        strain = Conj(voigt_strain(tuple(components)))  # S(u*) = S(u)*: NGSolve cannot take the gradient of Conj(u)
        classes = model.structure.parse_symmetry(mechanical.symmetry, "mechanics")
        if any((c == "antisymmetric") != (plane in odd_planes) for plane, c in classes.items()):
            return 0j, 0j  # the mirror images cancel (module docstring)
        total = volume = 0j
        state = None if around is None else around.state
        u_conj = CF(tuple(Conj(c) for c in components))
        for region in model.moving_regions():
            material = model.materials[region]
            follows = state is not None and state.follows(region)
            if material.thermal is None:
                continue
            tensor = UNIT if follows else material.heating_expansion()  # along a curve α is isotropic, and below
            if not np.any(tensor):
                continue
            stress = _expansion_stress(material, tensor, region)
            trace = CF(tuple(float(c) for c in stress)) * strain  # tr(C : S) in Voigt, times α without a curve
            where = mesh.Materials(region)
            alpha = state.expansion(region) if follows else 1.0
            gradient = alpha * grad(temperature)
            if follows:  # grad(α(T_s) T) = α grad T + T α'(T_s) grad T_s
                gradient = gradient + temperature * state.curves[region].dalpha(state.absolute(region)) * grad(
                    state.rise
                )
            total += complex(integrate(alpha * temperature * trace, mesh, order=order, definedon=where))
            # the volume part, -∫ u*·div(C : αT I) = -(C11 + 2 C12) ∫ u*·grad(αT)
            volume += complex(-integrate(stress[0] * (u_conj * gradient), mesh, order=order, definedon=where))
        scale = model.mass_factor * 1e-12 / largest_displacement(mesh, mechanical.field)  # µm³ / µm -> m², per x
        return total * scale, volume * scale


@dataclass
class PhotothermalRow:
    """The photothermal force on one mechanical mode (from one heat source), in SI units.

    Parameters
    ----------
    optical : int or None
        The number of the optical mode, or None.
    mechanical : int
        The number of the mechanical mode.
    omega : float
        The mechanical angular frequency Ω (rad/s).
    force_per_watt : complex
        The force F(Ω), in N per watt absorbed, per metre of the largest displacement.
    volume_per_watt : complex
        Its volume part (the surface part is ``force_per_watt - volume_per_watt``).
    static_per_watt : complex
        The static force F(0).
    thermal_resistance : float
        The thermal resistance R_th, the source-weighted static temperature per watt (K/W).
    optical_frequency : float, optional
        The frequency ω₀/2π of the optical mode (Hz), or None.
    thermo_optic : float, optional
        The static shift dω/dP of the optical mode (rad/s per W absorbed), or None.
    g0 : complex, optional
        The coupling g0 = g_MB + g_PE in rad/s, from the CouplingTable row of the pair (or None).
    x_zpf : float, optional
        The zero-point amplitude, from the CouplingTable row of the pair (or None).
    effective_mass : float, optional
        The effective mass, from the CouplingTable row of the pair (or None).
    """

    optical: int | None
    mechanical: int
    omega: float
    force_per_watt: complex
    volume_per_watt: complex
    static_per_watt: complex
    thermal_resistance: float
    optical_frequency: float | None = None
    thermo_optic: float | None = None
    g0: complex | None = None
    x_zpf: float | None = None
    effective_mass: float | None = None

    @property
    def omega_tau_eff(self) -> float:
        """Ω τ_eff = Im F / Re F (Jansen 2026): about Ωτ of the slow thermal modes, ≫ 1 when the heat is slow."""
        return self.force_per_watt.imag / self.force_per_watt.real

    @property
    def tau_eff(self) -> float:
        """The effective thermal time τ_eff = Im F / (Ω Re F), in s."""
        return self.omega_tau_eff / self.omega

    def f_pt(self, kappa_abs: float) -> complex:
        """The photothermal force per intracavity photon (N) for an absorption rate κ_abs (1/s): ħ ω₀ κ_abs F(Ω).

        Parameters
        ----------
        kappa_abs : float
            The absorption rate κ_abs, in 1/s.

        Returns
        -------
        complex
            The force per photon, in N per metre of the largest displacement.

        Raises
        ------
        ValueError
            If the row has no optical frequency: give ``optical=`` to `photothermal`.
        """
        if self.optical_frequency is None:
            raise ValueError("f_pt needs the optical mode's frequency: give optical= to photothermal.")
        return HBAR * 2 * np.pi * self.optical_frequency * kappa_abs * self.force_per_watt

    @property
    def g_x(self) -> complex:
        """G_x = -dω_c/dx = -g0 / x_zpf (rad/s per m), in the papers' convention (module docstring).

        Needs g0: without ``coupling=`` (a CouplingTable) given to `photothermal`, a ValueError says so.
        """
        if self.g0 is None:
            raise ValueError("G_x needs g0: give coupling= (a CouplingTable) to photothermal.")
        return -self.g0 / self.x_zpf

    def ratio_to_radiation_pressure(self, kappa_abs: float) -> complex:
        """The ratio f_pt / ħG_x for an absorption rate κ_abs, ħG_x being the radiation-pressure force per photon.

        Independent of the normalization of the mode.

        Parameters
        ----------
        kappa_abs : float
            The absorption rate κ_abs, in 1/s.

        Returns
        -------
        complex
            The ratio f_pt / ħG_x.
        """
        return self.f_pt(kappa_abs) / (HBAR * self.g_x)


class PhotothermalTable(ShowsTable):
    """The photothermal force of one heat source on mechanical modes: rows of PhotothermalRow.

    Parameters
    ----------
    rows : iterable of PhotothermalRow
        The rows, one per mechanical mode.
    source : HeatSource
        The heat source.
    mesh_report : MeshReport, optional
        The mesh report of the model, whose status is the first line of the table.
    settings : dict, optional
        How the force was computed: ``order``, the element order of the thermal solve.
    """

    def __init__(
        self,
        rows: Iterable[PhotothermalRow],
        source: HeatSource,
        mesh_report: MeshReport | None = None,
        settings: Mapping[str, Any] | None = None,
    ) -> None:
        self.rows, self.source, self.mesh_report, self.settings = list(rows), source, mesh_report, dict(settings or {})

    def __len__(self) -> int:
        return len(self.rows)

    def __getitem__(self, index: int | slice) -> PhotothermalRow | list[PhotothermalRow]:
        return self.rows[index]

    def table(self, kappa_abs: float | None = None) -> str:
        """The rows as text.

        Parameters
        ----------
        kappa_abs : float, optional
            An absorption rate κ_abs (1/s): also f_pt per photon and f_pt / ħG_x for it.

        Returns
        -------
        str
            The table, one line per mechanical mode.
        """
        lines = [self.mesh_report.status_line()] if self.mesh_report is not None else []
        lines.append(f"photothermal force of {self.source.label}, per watt absorbed, per m of the largest displacement")
        header = f"  {'opt':>3} {'mech':>4} {'Ω/2π (Hz)':>11} {'F (N/W)':>23} {'Ωτ_eff':>8} {'R_th (K/W)':>11}"
        if kappa_abs:
            header += f" {'f_pt / ħG_x':>21}"
        lines.append(header)
        for r in self.rows:
            line = (
                f"  {r.optical if r.optical is not None else '-':>3} {r.mechanical:>4} {r.omega / 2 / np.pi:>11.5g} "
                f"{r.force_per_watt.real:>11.4g}{r.force_per_watt.imag:+11.4g}i {r.omega_tau_eff:>8.3g} "
                f"{r.thermal_resistance:>11.4g}"
            )
            if kappa_abs and r.g0 is not None:
                q = r.ratio_to_radiation_pressure(kappa_abs)
                line += f" {q.real:>10.4g}{q.imag:+10.4g}i"
            lines.append(line)
        return "\n".join(lines)


def photothermal(
    model: Model,
    source: HeatSource,
    mechanical: ModeSet,
    optical: Mode | None = None,
    coupling: CouplingTable | None = None,
    order: int | None = None,
    fixed: Sequence[str] | None = None,
    convective: Mapping[str, float] | None = None,
    quiet: bool = True,
    around: Heating | None = None,
) -> PhotothermalTable:
    """The photothermal force of a heat source on each mechanical mode, at the mode's frequency.

    Parameters
    ----------
    model : Model
        The meshed structure.
    source : HeatSource
        A HeatSource (``thermal.absorption(model, optical_mode)`` for the papers' volume absorption).
    mechanical : ModeSet
        A ModeSet of mechanical modes of the same model.
    optical : Mode, optional
        The optical Mode (for ω₀ and the thermo-optic shift).
    coupling : CouplingTable, optional
        A CouplingTable of g0 with this optical mode, for ħG_x and f_pt / ħG_x.
    order : int, optional
        Element order, as for ``thermal.respond``.
    fixed : sequence of str, optional
        Boundaries with T = 0, as for ``thermal.respond``.
    convective : dict of str to float, optional
        The convective boundaries, as for ``thermal.respond``.
    quiet : bool, default True
        No progress line of the thermal solve.
    around : Heating, optional
        A Heating (``thermal.heat``, the same source at the operating power): the force per watt of a small
        signal on top of that steady state, with every constant at its local temperature (k, ρ c_p, α, dn/dT
        along their curves). Default: around the bath.

    Returns
    -------
    PhotothermalTable
        One row per mechanical mode.
    """
    from ..thermal import respond

    omegas = sorted({0.0} | {2 * np.pi * m.frequency.real for m in mechanical})
    response = respond(
        model, source, omegas=omegas, order=order, fixed=fixed, convective=convective, quiet=quiet, around=around
    )
    index = {omega: i for i, omega in enumerate(response.omegas)}
    static = response.temperature(0)
    r_th = response.thermal_resistance(0).real
    thermo_optic = None if optical is None else response.thermo_optic_shift(optical, static).real
    number = getattr(optical, "number", None)
    frequency = None if optical is None else optical.frequency.real
    pairs = {} if coupling is None else {(row["optical"], row["mechanical"]): row for row in coupling.rows}
    rows = []
    for mode in mechanical:
        omega = 2 * np.pi * mode.frequency.real
        total, volume = thermal_force(model, response.temperature(index[omega]), mode, around=around)
        static_force, _ = thermal_force(model, static, mode, around=around)
        row = PhotothermalRow(number, mode.number, omega, total, volume, static_force, r_th, frequency, thermo_optic)
        pair = pairs.get((number, mode.number))
        if pair is not None:  # g0 of this pair, for ħG_x
            row.g0, row.x_zpf, row.effective_mass = pair["g_mb"] + pair["g_pe"], pair["x_zpf"], pair["effective_mass"]
        rows.append(row)
    return PhotothermalTable(rows, source, model.report, {"order": response.problem.order})


def thermal_mode_forces(
    model: Model, modes: ThermalModes, mechanical: Mode, omega: float | None = None
) -> tuple[NDArray[np.complexfloating], NDArray[np.complexfloating]]:
    """The force of each thermal mode on a mechanical mode, F_k = F[T_k] b_k / (1/τ_k - iΩ) (N/W per m).

    Their sum converges to the direct force (tests/test_photothermal.py); the terms show which thermal modes matter
    (Jansen SI Fig. S5, Primo Fig. 2b).

    Parameters
    ----------
    model : Model
        The meshed structure.
    modes : ThermalModes
        The thermal modes, from ``thermal.modes(..., source=...)``.
    mechanical : Mode
        The mechanical mode.
    omega : float, optional
        The angular frequency Ω, in rad/s. Default: that of the mechanical mode.

    Returns
    -------
    totals : ndarray of complex
        The force F_k of each thermal mode.
    volumes : ndarray of complex
        The volume part of each force.
    """
    omega = 2 * np.pi * mechanical.frequency.real if omega is None else omega
    coefficients = modes.coefficients(omega)
    # The force is linear in T: its integrals once, as functionals on the thermal space, and a dot product for
    # each thermal mode. They leave out thermal_force's normalization (the largest displacement, the mirror images
    # and the units), which is taken from thermal_force itself on one mode, so that the two cannot differ.
    total_form, volume_form = _force_functionals(model, modes.problem.space, mechanical)
    totals, volumes = total_form @ modes.vectors, volume_form @ modes.vectors
    reference = int(np.argmax(np.abs(totals)))
    if totals[reference] != 0:
        scale = np.real(thermal_force(model, modes.field(reference), mechanical)[0] / totals[reference])
        return totals * scale * coefficients, volumes * scale * coefficients
    totals, volumes = [], []  # nothing to scale by: each mode on its own
    for k in range(len(modes)):
        total, volume = thermal_force(model, modes.field(k), mechanical)
        totals.append(total * coefficients[k])
        volumes.append(volume * coefficients[k])
    return np.array(totals), np.array(volumes)


def _force_functionals(
    model: Model, space: FESpace, mechanical: Mode
) -> tuple[NDArray[np.complexfloating], NDArray[np.complexfloating]]:
    """The integrals of `thermal_force` (the total and its volume part, at the default order and around the bath)
    as functionals of the temperature's DOF vector on `space`, the thermal space: (f_total, f_volume) with
    ``f @ values`` the integral for the field with those values, before thermal_force's normalization and without
    its test of the mirror symmetry."""
    mesh = model.mesh
    with pml_set(mesh, None):
        components = mechanical.field.components
        rule = quadrature_rule(2 * components[0].space.globalorder + 2)
        strain = Conj(voigt_strain(tuple(components)))
        u_conj = CF(tuple(Conj(c) for c in components))
        v = space.TestFunction()
        total, volume = LinearForm(space), LinearForm(space)
        for region in model.moving_regions():
            material = model.materials[region]
            if material.thermal is None or not np.any(tensor := material.heating_expansion()):
                continue
            stress = _expansion_stress(material, tensor, region)
            trace = CF(tuple(float(c) for c in stress)) * strain
            within = dx(definedon=mesh.Materials(region), intrules=rule)
            total += v * trace * within
            volume += -float(stress[0]) * (u_conj * grad(v)) * within
        with TaskManager():
            total.Assemble()
            volume.Assemble()
        return total.vec.FV().NumPy().copy(), volume.vec.FV().NumPy().copy()


def susceptibility(omega: float, kappa: float, detuning: float) -> complex:
    """Ψ(Ω, Δ) = 1/(Δ + Ω + iκ/2) + 1/(Δ - Ω - iκ/2), all in rad/s, Δ = ω_L - ω_c.

    Parameters
    ----------
    omega : float
        The mechanical angular frequency Ω, in rad/s.
    kappa : float
        The total optical decay rate κ, in rad/s.
    detuning : float
        The detuning Δ = ω_L - ω_c, in rad/s.

    Returns
    -------
    complex
        The value Ψ(Ω, Δ).
    """
    return 1 / (detuning + omega + 0.5j * kappa) + 1 / (detuning - omega - 0.5j * kappa)


def dressing(
    omega: float,
    kappa: float,
    detuning: float,
    n_photons: float,
    omega0: float,
    kappa_abs: float,
    shift: complex,
) -> complex:
    """The thermo-optic dressing D(Ω): both self-energies are divided by 1 + D (module docstring).

    All SI, angular (rad/s).

    Parameters
    ----------
    omega : float
        The mechanical angular frequency Ω.
    kappa : float
        The total optical decay rate κ.
    detuning : float
        The detuning Δ = ω_L - ω_c from the heated cavity (red < 0).
    n_photons : float
        The intracavity photon number.
    omega0 : float
        The optical angular frequency ω₀.
    kappa_abs : float
        The absorption rate κ_abs.
    shift : complex
        The thermo-optic shift of the cavity per absorbed watt at Ω, s(Ω) in rad/s per W: s₀ / (1 - iΩτ) for one
        thermal time, Σ_k s_k / (1 - iΩτ_k) for several. Negative where heat lowers the frequency.

    Returns
    -------
    complex
        D(Ω). At Ω = 0, 1 + D > 0 for a stable steady state.
    """
    return -complex(shift) * HBAR * omega0 * kappa_abs * n_photons * susceptibility(omega, kappa, detuning)


def backaction(
    omega: float,
    effective_mass: float,
    g_x: complex,
    kappa: float,
    detuning: float,
    n_photons: float = 1.0,
    f_pt: complex = 0.0,
    dressing: complex = 0.0,
) -> dict[str, tuple[float, float]]:
    """The dynamical backaction on a mechanical mode (module docstring).

    All SI, angular (rad/s).

    Parameters
    ----------
    omega : float
        The angular frequency Ω of the mode.
    effective_mass : float
        The effective mass m (kg), for the same amplitude as `g_x` and `f_pt`.
    g_x : complex
        G_x = -dω_c/dx (rad/s per m), as a PhotothermalRow gives it: ``row.g_x``.
    kappa : float
        The total optical decay rate κ.
    detuning : float
        The detuning Δ = ω_L - ω_c (red < 0).
    n_photons : float, default 1.0
        The intracavity photon number.
    f_pt : complex, default 0.0
        The photothermal force per photon (N), as a PhotothermalRow gives it: ``row.f_pt(κ_abs)``.
    dressing : complex, default 0.0
        The thermo-optic dressing D(Ω) (`dressing`): both self-energies are divided by 1 + D. 0: the cavity's
        heating does not shift it.

    Returns
    -------
    dict of str to (float, float)
        ``{"radiation_pressure": (δΩ, δΓ), "photothermal": (δΩ, δΓ)}`` in rad/s.
    """
    psi = susceptibility(omega, kappa, detuning) / (1 + complex(dressing))
    # g_x and f_pt both carry the arbitrary phase of the mode u (each is an overlap with u*): G_x* f_pt and |G_x|²
    # are free of it.
    g_x, f_pt = complex(g_x), complex(f_pt)
    self_energies = {"radiation_pressure": HBAR * abs(g_x) ** 2 * psi, "photothermal": np.conj(g_x) * f_pt * psi}
    return {
        name: (
            n_photons * sigma.real / (2 * effective_mass * omega),
            -n_photons * sigma.imag / (effective_mass * omega),
        )
        for name, sigma in self_energies.items()
    }
