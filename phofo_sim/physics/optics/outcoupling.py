r"""Where an optical mode's light goes: its decay rate split by where its power enters the PML or is absorbed.

A mode of a model with a PML has a complex frequency f. Its energy decays at

.. math::

    \kappa = 4 \pi |\mathrm{Im}\, f| = \omega / Q \quad (\text{rad/s}),

and the power it loses leaves through the surface where the PML starts. Splitting that power by where it crosses the
surface splits κ: the part that enters the end of a waveguide is the coupling rate κ_ex into it, the rest is the
intrinsic loss (radiation, and leakage along the beam through its mirrors). The direct way is a surface
integral of the Poynting vector over the inner PML boundary, split into a disc around the waveguide and the rest.

The method. The time-averaged Poynting vector S = ½ Re(E × H*), with H = ∇ × E / (iωμ₀), and the energy density
w = ¼(ε₀ε|E|² + μ₀|H|²). For a mode of complex ω in a lossless material, Poynting's theorem reads ∇·S = κ w (the
power flows outward and grows on its way, as the field it left behind decays). Multiply by a weight χ that is 1 in
the model and falls smoothly to 0 just before the PML, and integrate: since χ = 0 where the PML starts,

.. math::

    \kappa \int \chi w \, dV = -\int S \cdot \nabla \chi \, dV .

The right-hand side is the power crossing the band where χ falls, and it can be split by where that band lies: each
wall of the box (±x, ±y, +z) and, on a wall, a disc around a waveguide's axis (a `Channel`). Each part divided by
∫χw is that part's κ. A volume integral over a band of elements is more accurate for finite elements than that
surface integral (the Poynting vector of a Nédélec field is discontinuous across element faces), and
the sum of the parts against κ from the eigenfrequency checks the mesh: both are the same number for an exact field.

**Absorption and dispersion.** In a material with a complex ε(ω) Poynting's theorem at a complex ω reads

.. math::

    \nabla \cdot S = \kappa \, \tfrac{1}{4} \mu_0 |H|^2 - \tfrac{1}{2} \varepsilon_0 \, \mathrm{Im}[\omega \varepsilon(\omega)] |E|^2
                    = \kappa \, w - p,

with the stored energy w and the absorbed power p per volume (ω = ω' + iω'', κ = -2ω'')

.. math::

    w = \tfrac{1}{4} \Big( \varepsilon_0 \, \mathrm{Re}\Big[\varepsilon + \omega \frac{\partial \varepsilon}{\partial \omega}\Big] |E|^2
        + \mu_0 |H|^2 \Big), \qquad
    p = \tfrac{1}{2} \varepsilon_0 \, \omega' \, \mathrm{Im}\Big[\varepsilon
        - i \frac{\omega''}{\omega'} \, \omega \frac{\partial \varepsilon}{\partial \omega}\Big] |E|^2 .

The bracket of p is ε at the real frequency ω', to first order in ω''/ω'. The sum κ w - p is exact; how it divides into
the two is defined to that order. κ is then the power out plus the power absorbed, over the energy, and each region that
absorbs is a part of its own (``"absorbed in particle"``). In a metal the ω ∂ε/∂ω is most of the energy, which without it
is negative.

ω ∂ε/∂ω is that of the mode (``Mode.permittivities``, of ``optics.solve(..., dispersive=True)``). A mode of an ordinary solve
has the κ of a material whose ε stays the same at every frequency, and its energy here is that of such a material, so that
its parts add up to that κ. Of a mode with much of its field in a metal that κ is not the decay rate: solve it with
``dispersive=True``.

Rates are in rad/s; tables show κ/2π in Hz, the full width at half maximum of the resonance. Loss tables
that report P/(4πW) give κ/4π = f/2Q, half of that.

>>> rates = optics.outcoupling.loss_rates(model, mode, {"waveguide": Channel("-x", (-1.2, 0.0), 0.6)})
>>> rates                                   # the table: κ/2π of each part, its share, its Q
>>> rates["waveguide"] / (2 * np.pi)        # κ_ex/2π in Hz
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import TYPE_CHECKING

import numpy as np

from ...messages import ShowsTable, mesh_status_line
from ...units import AXES, VACUUM_PERMEABILITY, VACUUM_PERMITTIVITY, format_frequency, quality_factor

if TYPE_CHECKING:
    from collections.abc import Mapping, Sequence

    from ngsolve import CoefficientFunction

    from ...mesh.report import MeshReport
    from ...model import Model
    from ...results import Mode

WALLS = ("-x", "+x", "-y", "+y", "-z", "+z")  # the walls of a box PML a Channel can be on (not geom.slab.SIDES)
ROUND_OFF = 1e-12  # an Im ε below this share of ε is no absorption
ABSORBED = "absorbed in "  # and the region: the name of its part
DEFAULT_RAMP = 0.3  # µm: how wide the band is in which the weight falls from 1 to 0, before the PML


@dataclass(frozen=True)
class Channel:
    """A disc on one wall of the box, around the axis of a waveguide that runs into the PML there.

    Parameters
    ----------
    side : {"-x", "+x", "-y", "+y", "-z", "+z"}
        The wall: ``"-x"`` for the wall at the low end of x.
    centre : (float, float)
        Where the waveguide's axis crosses the wall: the other two coordinates in the order x, y, z (y and z for a
        wall in x), µm.
    radius : float
        The disc's radius, µm: for example 0.6 around a waveguide 0.32 µm wide.

    Raises
    ------
    ValueError
        If `side` is not one of `WALLS`, or `radius` is not positive.
    """

    side: str
    centre: tuple[float, float]
    radius: float

    def __post_init__(self) -> None:
        if self.side not in WALLS:
            raise ValueError(f"side must be one of {WALLS}, not {self.side!r}.")
        if self.radius <= 0:
            raise ValueError(f"The channel's radius must be positive, not {self.radius} µm.")


@dataclass
class LossRates(ShowsTable):
    """The decay rate of one mode, and how it splits over where its light leaves or is absorbed (`loss_rates`).

    Parameters
    ----------
    frequency : complex
        The mode's complex frequency, Hz.
    parts : dict of str to float
        The κ of each part, rad/s: each channel by its name, what is left of each wall (``"-x"``, ``"+y"``, ...), and each
        region that absorbs (``"absorbed in particle"``).
    mesh_report : MeshReport, optional
        The mesh the mode was solved on, for the table's first line.

    Notes
    -----
    ``rates[name]`` is the κ of one part in rad/s; ``rates.kappa`` the total from the eigenfrequency.
    """

    frequency: complex
    parts: dict[str, float]
    mesh_report: MeshReport | None = field(default=None, repr=False)

    @property
    def kappa(self) -> float:
        """The energy decay rate from the eigenfrequency, 4π|Im f|, in rad/s."""
        return float(4 * np.pi * abs(self.frequency.imag))

    @property
    def kappa_flux(self) -> float:
        """The sum of the parts, in rad/s: equals `kappa` for an exact field; their ratio checks the mesh."""
        return float(sum(self.parts.values()))

    @property
    def Q(self) -> float:
        """The mode's quality factor, Re f / (2|Im f|)."""
        return float(quality_factor(self.frequency))

    def __getitem__(self, name: str) -> float:
        return self.parts[name]

    def share(self, name: str) -> float:
        """The share of the lost power that leaves through one part, or is absorbed there.

        Parameters
        ----------
        name : str
            A channel's name, a wall (``"-x"``, ...) or ``"absorbed in <region>"``.

        Returns
        -------
        float
            Its κ over the sum of all parts.
        """
        return self.parts[name] / self.kappa_flux if self.kappa_flux else 0.0

    def without(self, *names: str) -> float:
        """The κ less some parts, in rad/s: the intrinsic loss rate, e.g. ``rates.without("waveguide")``.

        Scaled to the eigenfrequency's κ: the parts left, as a share of all of them, times `kappa`.

        Parameters
        ----------
        *names : str
            The parts to leave out.

        Returns
        -------
        float
            The rate, rad/s.
        """
        unknown = sorted(set(names) - set(self.parts))
        if unknown:
            raise ValueError(f"No part {unknown}; the parts are {list(self.parts)}.")
        return self.kappa * (1 - sum(self.share(name) for name in names))

    def table(self) -> str:
        """The rates as text: κ/2π of each part, its share and the Q it alone would give.

        Returns
        -------
        str
            The mesh status line, the mode's frequency and Q, κ/2π from the eigenfrequency and from the flux, and a
            line per part.
        """
        f = self.frequency.real
        powers = "outgoing and absorbed" if any(name.startswith(ABSORBED) for name in self.parts) else "outgoing"
        lines = [
            mesh_status_line(self.mesh_report),
            f"f = {f / 1e12:.4f} THz, Q = {self.Q:.4g}: κ/2π = {_hz(self.kappa / (2 * np.pi))} from the "
            f"eigenfrequency, {_hz(self.kappa_flux / (2 * np.pi))} from the {powers} power "
            f"({self.kappa_flux / self.kappa:.1%})"
            if self.kappa
            else f"f = {f / 1e12:.4f} THz, lossless",
            f"  {'where':<22} {'κ/2π':>11} {'share':>7} {'Q alone':>10}",
        ]
        for name, kappa in self.parts.items():
            q_alone = 2 * np.pi * f / kappa if kappa > 0 else np.inf
            lines.append(f"  {name:<22} {_hz(kappa / (2 * np.pi)):>11} {self.share(name):>7.1%} {q_alone:>10.4g}")
        return "\n".join(lines)


def _hz(value: float) -> str:
    """A rate in Hz with a unit that suits it, GHz at most: a κ/2π past 1 THz is shown in GHz too."""
    return format_frequency(value, "GHz" if abs(value) >= 1e9 else None)


def walls(model: Model) -> dict[str, float]:
    """Where the PML starts on each side of a box PML, by side (``"+x"``: the start beyond which x is stretched).

    Parameters
    ----------
    model : Model
        A meshed structure with a box PML (``PMLSpec.start`` and ``start_low``).

    Returns
    -------
    dict of str to float
        ``{side: coordinate}`` in µm, for the sides that have a PML (none on a mirror plane).

    Raises
    ------
    ValueError
        If the model has no PML, or a radial or cylindrical one (``PMLSpec.radius``).
    """
    spec = model.structure.pml
    if spec is None:
        raise ValueError("The model has no PML: its modes do not decay.")
    if spec.radius is not None:
        raise ValueError("loss_rates needs a box PML (PMLSpec.start), not a radial or cylindrical one.")
    found = {}
    for a, axis in enumerate(AXES):
        if spec.start[a] is not None:
            found[f"+{axis}"] = float(spec.start[a])
        if spec.start_low[a] is not None:
            found[f"-{axis}"] = float(spec.start_low[a])
    return found


def loss_rates(
    model: Model,
    mode: Mode,
    channels: Mapping[str, Channel] | None = None,
    ramp: float = DEFAULT_RAMP,
) -> LossRates:
    """The decay rate of an optical mode split by where its power enters the PML or is absorbed (the module docstring).

    Parameters
    ----------
    model : Model
        The meshed structure the mode was solved on; its PML must be a box (``PMLSpec.start``).
    mode : Mode
        An optical mode of it.
    channels : dict of str to Channel, optional
        Discs on the walls to count apart, e.g. ``{"waveguide": Channel("-x", (y_wg, 0.0), 0.6)}``. A point in
        several counts for the first. Default: none, the walls only.
    ramp : float, default 0.3
        Width (µm) of the band before the PML in which the weight falls from 1 to 0. It must fit in the air between
        the device and the PML; a few elements across.

    Returns
    -------
    LossRates
        The κ of each channel, of what is left of each wall and of the absorption in each region with a complex ε, rad/s, and
        the mode's frequency.

    Raises
    ------
    ValueError
        If the mode is not optical; if the model has no box PML; if a channel's wall has no PML; or if `ramp` is not
        positive.
    """
    from ngsolve import CF, Conj, Cross, IfPos, curl, x, y, z

    from ...solve.driven.scattered import integrate_outside_pml

    if mode.physics != "optics":
        raise ValueError("loss_rates is for optical modes.")
    if ramp <= 0:
        raise ValueError(f"ramp must be positive, not {ramp} µm.")
    starts = walls(model)
    channels = dict(channels or {})
    for name, channel in channels.items():
        if channel.side not in starts:
            raise ValueError(f"Channel {name!r} is on the wall {channel.side}, which has no PML ({sorted(starts)}).")

    coordinates = (x, y, z)
    weights, slopes = {}, {}  # per side: the weight (1 inside, 0 at the PML) and its derivative along the axis
    for side, start in starts.items():
        sign = 1.0 if side[0] == "+" else -1.0
        u = sign * (coordinates[AXES.index(side[1])] - start) / ramp + 1  # 0 a ramp before the wall, 1 on it
        in_band = IfPos(u, IfPos(1 - u, 1.0, 0.0), 0.0)
        weights[side] = 1 - IfPos(u, IfPos(1 - u, 3 * u * u - 2 * u * u * u, 1.0), 0.0)
        slopes[side] = -in_band * 6 * u * (1 - u) * sign / ramp
    chi = CF(1.0)
    for weight in weights.values():
        chi = chi * weight

    omega = 2 * np.pi * complex(mode.frequency)
    # H from Faraday's law, in the time convention of the eigenfrequency: a decaying mode has Im ω < 0 with
    # e^{-iωt} and Im ω > 0 with e^{+iωt}; the two give the same S. 1e6: the curl is per µm.
    convention = 1.0 if omega.imag <= 0 else -1.0
    E = mode.field
    H = curl(E) * (convention * 1e6 / (1j * omega * VACUUM_PERMEABILITY))
    S = 0.5 * Cross(E, Conj(H)).real  # W/m², for E in V/m
    regions = model.regions("solid", "air")
    stored, absorbing = _permittivities(model, mode, regions, convention)
    permittivity = model.mesh.MaterialCF(stored, default=1)
    density = 0.25 * (
        VACUUM_PERMITTIVITY * permittivity * _norm2(E) + VACUUM_PERMEABILITY * _norm2(H)
    )  # J/m³, time-averaged

    # the power through each side's band: -S·∇χ, ∇χ along that side's axis only (the other weights multiply it)
    through = {}
    for side, slope in slopes.items():
        others = CF(1.0)
        for other, weight in weights.items():
            if other != side:
                others = others * weight
        a = AXES.index(side[1])
        through[side] = -S[a] * slope * 1e6 * others  # 1e6: the slope is per µm
    pieces = {}  # name: (side, indicator)
    taken = {side: CF(0.0) for side in starts}
    for name, channel in channels.items():
        a = AXES.index(channel.side[1])
        (p, q), (cp, cq) = [coordinates[b] for b in range(3) if b != a], channel.centre
        inside = IfPos(channel.radius**2 - (p - cp) ** 2 - (q - cq) ** 2, 1.0, 0.0)
        mine = inside * (1 - taken[channel.side])  # a point in several channels counts for the first
        taken[channel.side] = taken[channel.side] + mine
        pieces[name] = (channel.side, mine)
    for side in starts:
        pieces[side] = (side, 1 - taken[side])

    names = list(pieces) + [ABSORBED + region for region in absorbing]
    heating = 0.5 * VACUUM_PERMITTIVITY * omega.real * _norm2(E)  # W/m³, times Im ε
    absorbed = [chi * heating * model.mesh.MaterialCF({r: loss}, default=0) for r, loss in absorbing.items()]
    integrand = CF(tuple([chi * density] + [through[side] * mine for side, mine in pieces.values()] + absorbed))
    order = 2 * E.space.globalorder + 4
    values = np.real(integrate_outside_pml(integrand, model, regions, order))
    energy, powers = values[0], values[1:]
    parts = {name: float(power / energy) for name, power in zip(names, powers)}
    return LossRates(frequency=complex(mode.frequency), parts=parts, mesh_report=model.report)


def _permittivities(
    model: Model, mode: Mode, regions: Sequence[str], convention: float
) -> tuple[dict[str, float], dict[str, float]]:
    """By region, Re[ε + ω ∂ε/∂ω] of the stored energy, and of those that absorb Im ε at the real frequency (the module)."""
    frequency = complex(mode.frequency)
    of_mode = getattr(mode, "permittivities", None) or {}
    stored, absorbing = {}, {}
    for region in regions:
        value, slope = of_mode.get(region, (model.materials[region].permittivity, 0.0))
        value, slope = complex(value), complex(slope)
        stored[region] = (value + slope).real
        loss = convention * (value - 1j * frequency.imag / frequency.real * slope).imag
        if abs(loss) > ROUND_OFF * abs(value):
            absorbing[region] = loss
    return stored, absorbing


def _norm2(vector: CoefficientFunction) -> CoefficientFunction:
    """|v|² of a complex vector field, component by component (no reliance on how InnerProduct conjugates)."""
    from ngsolve import Conj

    return sum((vector[i] * Conj(vector[i])).real for i in range(3))


__all__ = ["ABSORBED", "Channel", "DEFAULT_RAMP", "LossRates", "WALLS", "loss_rates", "walls"]
