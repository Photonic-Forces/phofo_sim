r"""A plane wave on planar layers: the background field of a periodic cell, by the transfer-matrix method.

A periodic cell (a grating, a metasurface, a photonic-crystal slab) is planar layers along z, with a pattern in
some of them. Without the pattern the layers are a `Stack`, and a plane wave falling on it at any angle has a field
that is known exactly: in each layer j an upward and a downward plane wave,

.. math::

    E(r) = \left( a_j \, e^{i k_{z,j} (z - z^\mathrm{b}_j)} + b_j \, e^{-i k_{z,j} (z - z^\mathrm{t}_j)} \right)
    e^{i k_\parallel \cdot r},
    \qquad k_{z,j}^2 = \varepsilon_j k_0^2 - |k_\parallel|^2,

with the same k∥ in every layer (Snell's law) and Im k_z ≥ 0, each wave referred to the side of the layer it
leaves from (the bottom for the upward wave, the top for the downward one) so that an evanescent wave never grows
inside its layer. The two polarizations decouple:

* s (TE): E along ŝ = ẑ × k̂∥, a scalar u = E·ŝ with u and du/dz continuous at each interface;
* p (TM): Z₀H along ŝ, a scalar u with u and (1/ε) du/dz continuous; E = (i / k₀ε) ∇ × (Z₀H).

ŝ = (−sin φ, cos φ, 0) for the azimuth φ of k∥ (also when k∥ = 0, where the azimuth picks the plane), and
p̂ = k̂ × ŝ, so that (ŝ, p̂, k̂) is right-handed for every wave. At normal incidence from above with φ = 0, ŝ = ŷ
and p̂ = x̂.

The incident wave comes from the top half-space (``side="above"``) or the bottom one; nothing comes in from the
other. The medium it comes from must be lossless; the layers, and the half-space on the other side, may absorb.
Lengths in µm, k in µm⁻¹, fields in V/m, time dependence exp(−iωt).
"""

from __future__ import annotations

from dataclasses import dataclass, field, replace
from typing import TYPE_CHECKING

import numpy as np

if TYPE_CHECKING:
    from collections.abc import Sequence

    from ngsolve import CoefficientFunction
    from numpy.typing import ArrayLike, NDArray

    from ...materials import OpticalData

GRAZING_LIMIT = 1e-6
"""|k_z| / (n k₀) below which a wave in an outer medium counts as grazing: its power flux through z vanishes and
it cannot be launched."""


@dataclass(frozen=True)
class Stack:
    """Planar layers along z: what a plane wave sees of a periodic cell without its pattern.

    Parameters
    ----------
    interfaces : tuple of float
        The z of each interface, in µm, increasing.
    permittivities : tuple of complex
        One per medium, from the bottom half-space (the substrate) up to the top one (the superstrate):
        ``len(interfaces) + 1`` values.
    below_region : str, default "substrate"
        The region of the model in the bottom half-space between the pattern and the PML: where the transmitted (or,
        lit from below, the reflected) orders are measured.
    above_region : str, default "superstrate"
        The same in the top half-space.
    optical_data : tuple of (OpticalData or None), default ()
        The ε against the frequency of each medium (``Material.optical_data``), None for one that is the same at every
        frequency; empty: all of them are. For `at`.

    Raises
    ------
    ValueError
        If the interfaces do not increase, or the number of permittivities, or of optical data, is not one more.
    """

    interfaces: tuple[float, ...]
    permittivities: tuple[complex, ...]
    below_region: str = "substrate"
    above_region: str = "superstrate"
    optical_data: tuple[OpticalData | None, ...] = ()

    def __post_init__(self) -> None:
        object.__setattr__(self, "interfaces", tuple(float(z) for z in self.interfaces))
        object.__setattr__(self, "permittivities", tuple(complex(e) for e in self.permittivities))
        if len(self.interfaces) < 1:
            raise ValueError("A stack has at least one interface.")
        if np.any(np.diff(self.interfaces) <= 0):
            raise ValueError(f"The interfaces must increase along z, not {self.interfaces}.")
        if len(self.permittivities) != len(self.interfaces) + 1:
            raise ValueError(
                f"{len(self.interfaces)} interfaces need {len(self.interfaces) + 1} permittivities (the media from "
                f"the bottom up), not {len(self.permittivities)}."
            )
        if self.optical_data and len(self.optical_data) != len(self.permittivities):
            raise ValueError(f"{len(self.permittivities)} media, but the optical data of {len(self.optical_data)}.")

    def at(self, frequency: complex) -> Stack:
        """The stack with the ε of its optical data at a frequency.

        Parameters
        ----------
        frequency : complex
            The frequency, in Hz.

        Returns
        -------
        Stack
            The same layers; this same object without optical data.
        """
        if not any(self.optical_data):
            return self
        moved = [e if d is None else d.at(frequency)[0] for e, d in zip(self.permittivities, self.optical_data)]
        return replace(self, permittivities=tuple(moved))

    def transparent(self, side: str) -> bool:
        """Whether a half-space is lossless with ε > 0: light travels in it, and orders are measured there.

        A half-space that absorbs (a metal substrate) takes no orders: what enters it is lost, and the energy balance
        of a cell on it does not close.

        Parameters
        ----------
        side : {"above", "below"}
            Which half-space.

        Returns
        -------
        bool
            True if light travels in it.
        """
        value = self.permittivity_of(side)
        return value.imag == 0 and value.real > 0

    def index_of(self, side: str) -> float:
        """The refractive index of one half-space.

        Parameters
        ----------
        side : {"above", "below"}
            Which half-space.

        Returns
        -------
        float
            The index n of that half-space; nan if it is not transparent.
        """
        if not self.transparent(side):
            return float("nan")
        return float(np.sqrt(self.permittivity_of(side).real))

    def permittivity_of(self, side: str) -> complex:
        """The permittivity of one half-space.

        Parameters
        ----------
        side : {"above", "below"}
            Which half-space.

        Returns
        -------
        complex
            Its ε: the superstrate's above, the substrate's below.
        """
        return self.permittivities[-1] if checked_side(side) == "above" else self.permittivities[0]

    def field(
        self,
        k0: float,
        k_parallel: ArrayLike,
        amplitudes: tuple[complex, complex],
        side: str = "above",
        azimuth: float = 0.0,
    ) -> StackField:
        """The field of a plane wave falling on the stack.

        Parameters
        ----------
        k0 : float
            The vacuum wavenumber, in µm⁻¹.
        k_parallel : array_like of float, shape (2,)
            (k_x, k_y) of the wave, in µm⁻¹, the same in every layer.
        amplitudes : (complex, complex)
            The incident wave's E along ŝ and along p̂, in V/m.
        side : {"above", "below"}, default "above"
            Where the wave comes from.
        azimuth : float, default 0.0
            The azimuth φ of the plane of incidence, in radians: it sets ŝ when k∥ = 0; otherwise it is the direction
            of k∥.

        Returns
        -------
        StackField
            The upward and downward waves in every layer.

        Raises
        ------
        ValueError
            If the wave is evanescent or grazing in the medium it comes from.
        """
        side = checked_side(side)
        k_par = np.asarray(k_parallel, dtype=float).reshape(2)
        s_hat = s_direction(k_par, azimuth)
        eps = np.array(self.permittivities)
        kz = np.array([z_wavenumber(e * k0**2 - k_par @ k_par) for e in eps])
        incident_layer = len(eps) - 1 if side == "above" else 0
        if not self.transparent(side):
            raise ValueError(
                f"The wave comes from {side}, but that half-space is not transparent (ε = {eps[incident_layer]:g})."
            )
        n_in = np.sqrt(eps[incident_layer].real)
        if abs(kz[incident_layer]) < GRAZING_LIMIT * n_in * k0 or kz[incident_layer].imag > 0:
            raise ValueError(
                f"The wave does not travel in the medium it comes from (n = {n_in:g}): |k∥| = {np.hypot(*k_par):g} "
                f"µm⁻¹ is not below n k₀ = {n_in * k0:g} µm⁻¹."
            )
        up = np.zeros((len(eps), 3), dtype=complex)
        down = np.zeros((len(eps), 3), dtype=complex)
        for polarization, amplitude in zip(("s", "p"), amplitudes):
            if amplitude == 0:
                continue
            # p: u is Z₀H·ŝ; the incident E is amplitude·p̂ when u's incident amplitude is -n·amplitude
            incoming = amplitude if polarization == "s" else -n_in * amplitude
            a, b = _scalar_amplitudes(self.interfaces, eps, kz, polarization, incoming, side)
            for j in range(len(eps)):
                if polarization == "s":
                    up[j] += a[j] * s_hat
                    down[j] += b[j] * s_hat
                else:
                    k_up = np.array([k_par[0], k_par[1], kz[j]])
                    k_down = np.array([k_par[0], k_par[1], -kz[j]])
                    up[j] += -np.cross(k_up, s_hat) * a[j] / (k0 * eps[j])
                    down[j] += -np.cross(k_down, s_hat) * b[j] / (k0 * eps[j])
        amplitudes = tuple(complex(a) for a in amplitudes)
        return StackField(self, float(k0), k_par, s_hat, kz, up, down, side, amplitudes, float(azimuth))


def checked_side(side: str) -> str:
    """The side, checked.

    Parameters
    ----------
    side : str
        ``"above"`` or ``"below"``.

    Returns
    -------
    str
        The side.

    Raises
    ------
    ValueError
        If it is neither.
    """
    if side not in ("above", "below"):
        raise ValueError(f'side must be "above" or "below", not {side!r}.')
    return side


def reference_planes(interfaces: Sequence[float]) -> tuple[NDArray[np.floating], NDArray[np.floating]]:
    """The height each medium's waves are referred to: the bottom for the upward wave, the top for the downward one.

    Parameters
    ----------
    interfaces : sequence of float
        The interfaces of the stack, in µm, increasing.

    Returns
    -------
    bottom, top : ndarray of float
        One height per medium, in µm; a half-space's is its interface.
    """
    z = np.asarray(interfaces, dtype=float)
    return np.concatenate([[z[0]], z]), np.concatenate([z, [z[-1]]])


def z_wavenumber(kz_squared: complex) -> complex:
    """The wavenumber along z, k_z = √(ε k₀² − k∥²), on the branch Im k_z ≥ 0, and Re k_z ≥ 0 where it is real.

    Parameters
    ----------
    kz_squared : complex
        The value ε k₀² − k∥², in µm⁻².

    Returns
    -------
    complex
        The wavenumber k_z in µm⁻¹: an outgoing or decaying wave for exp(+i k_z z) going up.
    """
    value = complex(kz_squared)
    value = complex(value.real, 0.0) if value.imag == 0 else value  # -0.0j would take the other branch
    root = np.sqrt(value)
    return -root if root.imag < 0 else root


def s_direction(k_parallel: ArrayLike, azimuth: float = 0.0) -> NDArray[np.floating]:
    """The direction ŝ = ẑ × k̂∥ of E of an s-polarized wave (module docstring).

    Parameters
    ----------
    k_parallel : array_like of float, shape (2,)
        (k_x, k_y), in µm⁻¹.
    azimuth : float, default 0.0
        The azimuth in radians, used when k∥ = 0.

    Returns
    -------
    ndarray of float, shape (3,)
        The unit vector ŝ.
    """
    k_par = np.asarray(k_parallel, dtype=float).reshape(2)
    norm = np.hypot(*k_par)
    phi = np.arctan2(k_par[1], k_par[0]) if norm > 1e-12 else azimuth
    return np.array([-np.sin(phi), np.cos(phi), 0.0])


def p_direction(k_vector: ArrayLike, s_hat: ArrayLike) -> NDArray[np.complexfloating]:
    """The direction p̂ = k̂ × ŝ of E of a p-polarized wave of wavevector k (real for a travelling wave).

    Parameters
    ----------
    k_vector : array_like, shape (3,)
        The wavevector, in µm⁻¹.
    s_hat : array_like of float, shape (3,)
        The direction ŝ of the wave.

    Returns
    -------
    ndarray, shape (3,)
        The vector p̂, of unit length for a real k.
    """
    k_vector = np.asarray(k_vector)
    return np.cross(k_vector / np.sqrt(k_vector @ k_vector), np.asarray(s_hat))


def _scalar_amplitudes(
    interfaces: Sequence[float],
    eps: NDArray[np.complexfloating],
    kz: NDArray[np.complexfloating],
    polarization: str,
    incoming: complex,
    side: str,
) -> tuple[NDArray[np.complexfloating], NDArray[np.complexfloating]]:
    """The amplitudes a_j (up) and b_j (down) of the scalar u in each medium (module docstring).

    Two unknowns per medium; two conditions per interface, the incoming amplitude, and no wave coming in from the
    other side.
    """
    n = len(eps)
    z = np.asarray(interfaces)
    bottom, top = reference_planes(interfaces)
    weight = np.ones(n, dtype=complex) if polarization == "s" else eps
    matrix = np.zeros((2 * n, 2 * n), dtype=complex)
    rhs = np.zeros(2 * n, dtype=complex)
    for i, zi in enumerate(z):  # between medium i (below) and i + 1 (above)
        for j, sign in ((i, 1.0), (i + 1, -1.0)):
            e_up = np.exp(1j * kz[j] * (zi - bottom[j]))
            e_down = np.exp(-1j * kz[j] * (zi - top[j]))
            matrix[2 * i, 2 * j] += sign * e_up
            matrix[2 * i, 2 * j + 1] += sign * e_down
            matrix[2 * i + 1, 2 * j] += sign * 1j * kz[j] / weight[j] * e_up
            matrix[2 * i + 1, 2 * j + 1] -= sign * 1j * kz[j] / weight[j] * e_down
    row = 2 * len(z)
    if side == "above":
        matrix[row, 2 * (n - 1) + 1], rhs[row] = 1.0, incoming  # b of the top medium
        matrix[row + 1, 0] = 1.0  # a of the bottom medium: nothing comes up from below
    else:
        matrix[row, 0], rhs[row] = 1.0, incoming
        matrix[row + 1, 2 * (n - 1) + 1] = 1.0
    solution = np.linalg.solve(matrix, rhs)
    return solution[0::2], solution[1::2]


@dataclass
class StackField:
    """The field of a plane wave on a `Stack`: an upward and a downward plane wave in each medium.

    Made by `Stack.field`. Medium j runs from ``interfaces[j - 1]`` to ``interfaces[j]`` (the outer ones are
    half-spaces); its upward wave is referred to its bottom, its downward wave to its top (the outer ones to their
    interface).

    Parameters
    ----------
    stack : Stack
        The layers.
    k0 : float
        The vacuum wavenumber, in µm⁻¹.
    k_parallel : ndarray of float, shape (2,)
        (k_x, k_y), in µm⁻¹.
    s_hat : ndarray of float, shape (3,)
        The direction ŝ.
    kz : ndarray of complex
        The wavenumber k_z in each medium, in µm⁻¹.
    up : ndarray of complex, shape (media, 3)
        E of the upward wave in each medium at its reference plane, in V/m.
    down : ndarray of complex, shape (media, 3)
        E of the downward wave in each medium at its reference plane, in V/m.
    side : str
        Where the wave comes from.
    amplitudes : (complex, complex)
        The incident wave's E along ŝ and p̂, in V/m.
    azimuth : float, default 0.0
        The azimuth φ that set ŝ, in radians (``Stack.field``).
    """

    stack: Stack
    k0: float
    k_parallel: NDArray[np.floating]
    s_hat: NDArray[np.floating]
    kz: NDArray[np.complexfloating]
    up: NDArray[np.complexfloating]
    down: NDArray[np.complexfloating]
    side: str
    amplitudes: tuple[complex, complex]
    azimuth: float = 0.0
    references: tuple[NDArray[np.floating], NDArray[np.floating]] = field(init=False)

    def __post_init__(self) -> None:
        self.references = reference_planes(self.stack.interfaces)

    @property
    def incident(self) -> NDArray[np.complexfloating]:
        """E of the incident wave at its reference plane (the outer interface on its side), in V/m."""
        return self.down[-1] if self.side == "above" else self.up[0]

    @property
    def incident_kz(self) -> float:
        """``|k_z|`` of the incident wave, in µm⁻¹."""
        return float(abs(self.kz[-1] if self.side == "above" else self.kz[0]))

    def medium_at(self, z: ArrayLike) -> NDArray[np.integer]:
        """The index of the medium at each height.

        Parameters
        ----------
        z : array_like of float
            Heights, in µm.

        Returns
        -------
        ndarray of int
            0 for the bottom half-space up to ``len(interfaces)`` for the top one.
        """
        return np.searchsorted(np.asarray(self.stack.interfaces), np.asarray(z, dtype=float), side="right")

    def at(self, points: ArrayLike) -> NDArray[np.complexfloating]:
        """E at points, in V/m.

        Parameters
        ----------
        points : array_like of float, shape (n, 3)
            The points, in µm.

        Returns
        -------
        ndarray of complex, shape (n, 3)
            E.
        """
        points = np.atleast_2d(np.asarray(points, dtype=float))
        j = self.medium_at(points[:, 2])
        bottom, top = self.references
        lateral = np.exp(1j * (points[:, :2] @ self.k_parallel))
        e_up = np.exp(1j * self.kz[j] * (points[:, 2] - bottom[j]))
        e_down = np.exp(-1j * self.kz[j] * (points[:, 2] - top[j]))
        return (self.up[j] * e_up[:, None] + self.down[j] * e_down[:, None]) * lateral[:, None]

    def coefficient(self) -> CoefficientFunction:
        """E as an NGSolve coefficient function of position (µm), in V/m.

        Returns
        -------
        ngsolve.CoefficientFunction
            E, a 3-vector, piecewise in z by medium.
        """
        from ngsolve import CF, IfPos, exp, x, y, z

        bottom, top = self.references
        lateral = exp(1j * (float(self.k_parallel[0]) * x + float(self.k_parallel[1]) * y))
        pieces = []
        for j in range(len(self.kz)):
            e_up = exp(1j * complex(self.kz[j]) * (z - float(bottom[j])))
            e_down = exp(-1j * complex(self.kz[j]) * (z - float(top[j])))
            pieces.append(CF(tuple(complex(u) * e_up + complex(d) * e_down for u, d in zip(self.up[j], self.down[j]))))
        result = pieces[0]
        for j, zi in enumerate(self.stack.interfaces):
            result = IfPos(z - zi, pieces[j + 1], result)
        return result * lateral

    def permittivity(self) -> CoefficientFunction:
        """The stack's ε as a coefficient function of position (µm).

        Returns
        -------
        ngsolve.CoefficientFunction
            The permittivity, piecewise in z.
        """
        from ngsolve import CF, IfPos, z

        result = CF(self.stack.permittivities[0])
        for j, zi in enumerate(self.stack.interfaces):
            result = IfPos(z - zi, CF(self.stack.permittivities[j + 1]), result)
        return result

    def specular(self) -> dict[str, tuple[complex, complex]]:
        """The reflected and transmitted waves of the stack alone, as (s, p) amplitudes over the incident ones'.

        Returns
        -------
        dict
            ``{"r": (r_s, r_p), "t": (t_s, t_p)}``: E along ŝ and p̂ of each wave at its interface, over the
            incident E along the same polarization (``nan`` for a polarization not sent). p̂ of each wave is its
            own, k̂ × ŝ.
        """
        out = {}
        for key, (vector, j, sign) in {
            "r": (self.up[-1], -1, 1.0) if self.side == "above" else (self.down[0], 0, -1.0),
            "t": (self.down[0], 0, -1.0) if self.side == "above" else (self.up[-1], -1, 1.0),
        }.items():
            k_vec = np.array([*self.k_parallel, sign * self.kz[j]])
            p_hat = p_direction(k_vec, self.s_hat)
            s_part, p_part = vector @ self.s_hat, vector @ p_hat
            out[key] = tuple(
                part / a if a != 0 else complex("nan") for part, a in zip((s_part, p_part), self.amplitudes)
            )
        return out

    def efficiencies(self) -> dict[str, float]:
        """The reflectance and transmittance of the stack alone.

        Returns
        -------
        dict of str to float
            ``{"R": R, "T": T}``: the power flux through z of each wave over the incident one's; T is nan when the
            half-space beyond absorbs.
        """
        incident = np.vdot(self.incident, self.incident).real * self.incident_kz
        reflected, transmitted = (self.up[-1], self.down[0]) if self.side == "above" else (self.down[0], self.up[-1])
        kz_r, kz_t = (self.kz[-1], self.kz[0]) if self.side == "above" else (self.kz[0], self.kz[-1])
        other = "below" if self.side == "above" else "above"
        return {
            "R": float(np.vdot(reflected, reflected).real * kz_r.real / incident),
            "T": float(np.vdot(transmitted, transmitted).real * kz_t.real / incident)
            if self.stack.transparent(other)
            else float("nan"),
        }
