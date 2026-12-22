r"""Primo et al., PRL 125, 233601 (2020): the two models the complex g0 is checked against.

Their quasinormal-mode perturbation theory gives the dissipative coupling beside the dispersive one, and their
finite-element models (Zenodo 3981647 and 4066676, read 11 and 12 December 2026) give both for two devices. Here are the
materials of those models, the structures as phofo_sim builds them, the symmetry classes and how each device's two
modes are picked. The sweeps against the published curves are run by validation/qnm_g0/run_split_beam.py and
run_ring_absorber.py, not from here. What they found: VALIDATION.md, "Primo 2020 split beam" and "Primo 2020
ring beside an absorber"; the published numbers and the sign conventions: BENCHMARK_DATA.md, Part 7.

Fig. 2, the ring beside an absorber (`ring_structure`, `ring_modes`): a GaAs ring whose whispering-gallery mode
(m = 35, 200 THz) leaks into a ring of doped GaAs around it; the ring's breathing mode (4.09 GHz) changes the
gap, and with it the absorption. Dissipative coupling by absorption: the model has no PML.

Fig. 3, the split beam (`split_structure`, `split_modes`): a silicon nanobeam cut across at its centre, its halves
offset along z; the cantilever mode of one half (7.16 MHz) changes the offset, and with it the radiation.

>>> model = primo2020.ring_structure(gap=0.05, frequency=201.8e12).mesh("smoke")
>>> light, sound = primo2020.ring_modes(model, near=201.8e12)
>>> row = om.g0(light, sound, dissipative=True)[0]

Lengths in µm, frequencies in Hz.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np
from scipy.constants import epsilon_0

from ..materials import Isotropic, Material, isotropic_stiffness
from ..materials.tensors import cubic_voigt_matrix, rotate_voigt_about_z

if TYPE_CHECKING:
    from typing import Any

    from ..model import Model, Structure
    from ..results import ModeSet

GAAS_PERMITTIVITY = 3.46**2
CONDUCTIVITY = 5e4  # S/m: the doped GaAs of the absorber
RING_OPTICAL_NEAR = 200e12  # the whispering-gallery mode of m = 35: 199.99 THz at a 20 nm gap, 202.68 at 150 nm
RING_MECHANICAL_NEAR = 4.094e9  # the ring's breathing mode
WHISPERING = {"a": "pmc", "b": "pmc", "z": "pmc"}  # E_r ∝ cos(mφ), even in z: the TE whispering-gallery mode
BREATHING = {"a": "symmetric", "b": "symmetric", "z": "symmetric"}

SPLIT_OPTICAL_NEAR = 196e12  # the cavity mode: 195.90 THz at no offset, 196.06 at 100 nm (`split_optical_guess`)
SPLIT_MECHANICAL_NEAR = 7.164e6  # the moving half's first cantilever mode in their model (linear elements)
SPLIT_OPTICS = {"y": "pec"}
CANTILEVER = {"y": "symmetric"}
SPLIT_WINDOW = 0.02  # the cavity mode is looked for within this share of the frequency asked for


def gaas(rotation: float | None = None) -> Material:
    """The GaAs of the ring model.

    ε = 3.46², isotropic mechanics (E = 84.62 GPa, ν = 0.312, ρ = 5317.6 kg/m³) and the photoelastic constants
    p11 = -0.165, p12 = -0.140, p44 = -0.072 (cubic: p44 is not (p11 - p12) / 2), in their axisymmetric frame
    (r, φ, z).

    Parameters
    ----------
    rotation : float, optional
        Default: the photoelastic tensor in the local frame (r̂, φ̂, ẑ), turning with the azimuth, as Primo's
        (``Material.photoelastic_frame = "cylindrical"``). A number: the tensor fixed, its first axis that many
        degrees from x, for comparison: at the middle of the wedge of 180°/35, g_ω,PE is 0.51% above the turning
        tensor's, at its edge 0.94% (12 December 2026, smoke, 20 nm; the turning tensor gives Primo's to 1e-4).

    Returns
    -------
    Material
        The GaAs.
    """
    cubic = cubic_voigt_matrix(-0.165, -0.140, -0.072)
    return Material(
        "GaAs (Primo 2020)",
        permittivity=GAAS_PERMITTIVITY,
        density=5317.6,
        stiffness=isotropic_stiffness(84.62e9, 0.312),
        photoelastic=cubic if rotation is None else rotate_voigt_about_z(cubic, rotation),
        photoelastic_frame="cylindrical" if rotation is None else "fixed",
    )


def doped_gaas(frequency: float = RING_OPTICAL_NEAR, conductivity: float = CONDUCTIVITY) -> Material:
    """The doped GaAs of the absorber: the GaAs of `gaas` with a conductivity, and no photoelastic constants.

    ε = 3.46² + iσ / (ε₀ ω) (time convention e^{-iωt}: Im ε > 0 is loss). phofo_sim's eigenproblem takes ε at one
    frequency, so ω must be the mode's: their model solves with σ itself, and an ε taken at 200 THz for a mode at
    202.7 THz has 1.3% too much loss (at a 150 nm gap Q then came out 0.49% lower, at 52 nm 0.35%; 13 December
    2026, medium, order 3). Its ω ∂ε/∂ω = -iσ / (ε₀ ω) is the material's ``dispersion``, which the norm of the
    complex g0 takes, as Primo's does.

    Parameters
    ----------
    frequency : float, default RING_OPTICAL_NEAR
        The frequency (Hz) at which iσ / (ε₀ ω) is taken: the optical mode's.
    conductivity : float, default CONDUCTIVITY
        The conductivity σ, in S/m.

    Returns
    -------
    Material
        The doped GaAs.
    """
    loss = conductivity / (epsilon_0 * 2 * np.pi * frequency)
    return Material(
        f"doped GaAs (Primo 2020, σ = {conductivity:g} S/m at {frequency / 1e12:g} THz)",
        permittivity=GAAS_PERMITTIVITY + 1j * loss,
        dispersion=-1j * loss,
        density=5317.6,
        stiffness=isotropic_stiffness(84.62e9, 0.312),
    )


def silicon() -> Material:
    """The silicon of the split-beam model.

    Isotropic, E = 170 GPa, ν = 0.28, ρ = 2329 kg/m³, ε = 11.7 (the optics uses the relative permittivity, not the
    index 3.48 the material also lists), p11 = -0.101 and p12 = 0.0094 (their p44, -0.051, is close to
    (p11 - p12) / 2 = -0.055, which Isotropic implies).

    Returns
    -------
    Material
        The silicon.
    """
    return Isotropic("Si (Primo 2020)", E=170e9, nu=0.28, rho=2329, permittivity=11.7, photoelastic=(-0.101, 0.0094))


def ring_structure(gap: float, frequency: float = RING_OPTICAL_NEAR) -> Structure:
    """The ring beside its absorber at one gap: the wedge of ``geom.ring.absorber_wedge`` with Primo's materials.

    Parameters
    ----------
    gap : float
        The gap between the ring and the absorber, in µm.
    frequency : float, default RING_OPTICAL_NEAR
        The optical mode's frequency (Hz), at which the absorber's ε is taken (`doped_gaas`) and the mesh is sized.
        It moves by 1.3% over Primo's gaps: give each gap its own (their f_opt, or a first solve's).

    Returns
    -------
    Structure
        The wedge of 180°/35, the half z >= 0: regions "ring" (moving), "absorber" (held) and "air".
    """
    from ..geom import ring

    return ring.absorber_wedge(
        ring.design("Primo2020"),
        gap=gap,
        material=gaas(),
        absorber=doped_gaas(frequency),
        nominal={"optics": frequency},
    )


def ring_modes(
    model: Model, near: float = RING_OPTICAL_NEAR, order: int | None = None, quiet: bool = True
) -> tuple[ModeSet, ModeSet]:
    """The whispering-gallery mode and the breathing mode of a ring model.

    Of the optical modes near `near`, the one with the largest share of its energy in the ring: the others sit
    in the absorber.

    Parameters
    ----------
    model : Model
        A mesh of `ring_structure`.
    near : float, default RING_OPTICAL_NEAR
        The optical frequency to look around, in Hz.
    order : int, optional
        The element order of both solves; default the package's.
    quiet : bool, default True
        No progress lines, and no line per optical mode found.

    Returns
    -------
    light : ModeSet
        The whispering-gallery mode, a set of one.
    sound : ModeSet
        The breathing mode, a set of one.
    """
    from .. import mechanics, optics
    from ..solve.eigen.modes import energy_share

    options: dict[str, Any] = {"quiet": True} if order is None else {"quiet": True, "order": order}
    light = optics.solve(model, near=near, n_modes=6, symmetry=WHISPERING, q_min=0, **options)
    inside = model.mesh.MaterialCF({"ring": 1.0}, default=-1.0)
    shares = [energy_share(model, "optics", mode.vector(), inside) for mode in light]
    chosen = int(np.argmax(shares))
    if not quiet:
        for i, mode in enumerate(light):
            mark = " <" if i == chosen else ""
            print(f"  optical {mode.frequency.real / 1e12:.4f} THz, Q {mode.Q:.4g}, ring {shares[i]:.3f}{mark}")
    sound = mechanics.solve(model, near=RING_MECHANICAL_NEAR, n_modes=1, symmetry=BREATHING, **options)
    return light[chosen : chosen + 1], sound


def split_structure(offset: float = 0.0, **options: Any) -> Structure:
    """The split beam at one offset of its halves: ``geom.split_beam.cavity`` with Primo's design and silicon.

    Parameters
    ----------
    offset : float, default 0
        How far apart the halves are along z, in µm.
    **options
        Passed to ``split_beam.cavity``: the air round the beams, the PML and its element size.

    Returns
    -------
    Structure
        The half y >= 0: regions "si" (the moving half), "si_held", "anchor", "air" and "pml".
    """
    from ..geom import split_beam

    return split_beam.cavity(split_beam.design("Primo2020"), offset=offset, material=silicon(), **options)


def split_optical_guess(offset: float) -> float:
    """Primo's own guess for the cavity mode's frequency at an offset (their parameter freq_opt_guess).

    Parameters
    ----------
    offset : float
        How far apart the halves are along z, in µm.

    Returns
    -------
    float
        The frequency, in Hz: 195.9 THz + 0.0958 GHz/nm · offset + 0.01513 GHz/nm² · offset².
    """
    nm = offset * 1e3
    return (1.513e-5 * nm**2 + 9.5796e-5 * nm + 195.9) * 1e12


def split_modes(
    model: Model, near: float = SPLIT_OPTICAL_NEAR, order: int | None = None, n_modes: int = 4, quiet: bool = True
) -> tuple[ModeSet, ModeSet]:
    """The cavity mode and the moving half's first cantilever mode of a split-beam model.

    Of the optical modes within `SPLIT_WINDOW` of `near`, the one with the highest Q. If none is that close (on a
    coarse mesh the cavity mode can be further off), it stops rather than take the best of modes far from it.

    Parameters
    ----------
    model : Model
        A mesh of `split_structure`.
    near : float, default SPLIT_OPTICAL_NEAR
        The optical frequency to look around, in Hz (`split_optical_guess` for an offset).
    order : int, optional
        The element order of both solves; default the package's.
    n_modes : int, default 4
        How many optical modes to find.
    quiet : bool, default True
        No progress lines, and no line per optical mode found.

    Returns
    -------
    light : ModeSet
        The cavity mode, a set of one.
    sound : ModeSet
        The cantilever mode, a set of one.

    Raises
    ------
    RuntimeError
        If no optical mode is within `SPLIT_WINDOW` of `near`, with the table of those found.
    """
    from .. import mechanics, optics

    options: dict[str, Any] = {"quiet": True} if order is None else {"quiet": True, "order": order}
    light = optics.solve(model, near=near, n_modes=n_modes, symmetry=SPLIT_OPTICS, q_min=0, **options)
    close = [i for i, mode in enumerate(light) if abs(mode.frequency.real / near - 1) < SPLIT_WINDOW]
    if not close:
        raise RuntimeError(
            f"No optical mode within {SPLIT_WINDOW:.0%} of {near / 1e12:.3f} THz: give a better `near`, or more "
            "n_modes.\n" + light.table()
        )
    chosen = max(close, key=lambda i: light[i].Q)
    if not quiet:
        for i, mode in enumerate(light):
            print(f"  optical {mode.frequency.real / 1e12:.4f} THz, Q {mode.Q:.0f}{' <' if i == chosen else ''}")
    sound = mechanics.solve(model, near=SPLIT_MECHANICAL_NEAR, n_modes=1, symmetry=CANTILEVER, **options)
    return light[chosen : chosen + 1], sound


__all__ = [
    "BREATHING",
    "CANTILEVER",
    "CONDUCTIVITY",
    "RING_MECHANICAL_NEAR",
    "RING_OPTICAL_NEAR",
    "SPLIT_MECHANICAL_NEAR",
    "SPLIT_OPTICAL_NEAR",
    "SPLIT_OPTICS",
    "WHISPERING",
    "doped_gaas",
    "gaas",
    "ring_modes",
    "ring_structure",
    "silicon",
    "split_modes",
    "split_optical_guess",
    "split_structure",
]
