r"""A sphere heated in an infinite medium, its exact temperature and its mesh; what the particle benchmarks share.

No case of its own. ``heat_interfaces``, ``baffou2011`` and ``ekici2008`` compare with `sphere_temperature`
and mesh with `build_sphere`; ``ekici2008``'s rod is meshed by the same `build_in_medium`; ``baffou2011`` and
``zograf2017`` check a steady rise against the monopole with `monopole_integrals`; and the materials made up for a
test come from `thermal_material`.

**Units.** The exact solutions (`sphere_temperature`, `sphere_steady`) are in SI: radii and `r` in m, times in s, G
in W/(m² K), powers in W, the rise in K. The builders (`build_sphere`, `build_in_medium`) take µm, as every mesh of
the package; `monopole_integrals` integrates over the mesh, so its two numbers are in K µm³/W.

**The exact solution.** A sphere of radius R heated uniformly in an infinite medium, through an interface
conductance G or in perfect contact. For any G and any power P(t), in the Laplace domain: inside
T = W + A sinh(pr)/r, outside B e^{-q(r - R)}/r, with W = P(s)/(ρc_p V s), p² = sρc_p/k inside and q² = sρc_m/k_m
outside, A and B from the flux and the jump at r = R. It has one branch cut, from q, along s < 0, so for t > 0

.. math::

    T(t) = \frac{1}{\pi} \int_0^\infty g_u(t) \, \operatorname{Im} H(u e^{-i\pi}) \, du,

H the transform of the response to 1 J at t = 0 and g_u(t) = ∫ P(t') e^{-u(t - t')} dt' the pulse's own
response (``Pulse.response``); on the cut sinh and e^{-qr} oscillate instead of growing, so the integral is
taken in double precision (Gauss-Legendre in ln u, in short pieces), with the part that follows the power,
P(t)/u at large u, taken out and added as P(t) times the steady state. Checked: it tends to the steady closed
forms of `sphere_steady`, and in the limit of a particle that conducts without limit it is Juvé et al. (PRB 80,
195406 (2009), Eq. 6; ``heat_interfaces.juve_cooling``) to 1e-6 (the flash that stands for their initial
temperature lasts 1e-6 of the cooling).

**The mesh.** An octant of the particle in a sphere of the medium FAR times larger (mirrors x, y and z), with the
Robin condition h = k/R_far on its outside, which holds the steady 1/r tail exactly. In time it holds while the heat
has not reached R_far: √(κt) well below it.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from ..materials import Isotropic, ThermalConstants

if TYPE_CHECKING:
    from collections.abc import Callable, Mapping, Sequence

    from netgen.occ import TopoDS_Shape
    from ngsolve import CoefficientFunction
    from numpy.typing import ArrayLike, NDArray

    from ..materials import Material
    from ..model import Model
    from ..physics.thermal.pulses import Pulse

FAR = 20.0  # the medium's outer radius over the particle's


def thermal_material(
    name: str,
    conductivity: float,
    heat_capacity: float,
    density: float,
    temperature: float | None = 300.0,
    label: str | None = None,
    source: str = "given by the user",
) -> Isotropic:
    """A thermal-only material (no mechanics, ε = 1) from its constants: the materials made up for a test.

    Parameters
    ----------
    name : str
        The material's name.
    conductivity : float
        The conductivity k, in W/(m K).
    heat_capacity : float
        The specific heat c_p, in J/(kg K).
    density : float
        The density ρ, in kg/m³.
    temperature : float, optional
        The bath temperature the constants are at, in K (what radiating faces radiate to). None: not stated.
    label : str, optional
        The name of the set of constants (``ThermalConstants.name``). Default: `name`.
    source : str, default "given by the user"
        Where the constants come from.

    Returns
    -------
    Isotropic
        The material, with these thermal constants and no curve.
    """
    constants = ThermalConstants(
        conductivity, heat_capacity, density=density, temperature=temperature, name=label or name, source=source
    )
    return Isotropic(name, thermal=constants)


def _constants(m: Material) -> tuple[float, float]:
    return m.thermal.conductivity, m.volumetric_heat_capacity


def _sphere_cut(u, radius, particle, medium, conductance, where, r):
    """H(s) on the cut s = -u - i0 (u an array): the transform of the rise for 1 J absorbed at t = 0, uniformly in
    the sphere.

    Inside, W + A sinh(pr)/r has a real part that grows as 1/u and cancels between its terms: written so, it
    drowns the imaginary part below u ≈ 1e-8 /s. So the mean comes from the energy balance, ρc_p V s T̄ = 1 - F,
    F = 4πk_m B (1 + qR) the heat that has left (B the amplitude outside, `b`), with 1 - F written without its
    cancellation: with x = pR (`pr`), S = x cosh x - sinh x (`shape`), α = -k_m(1 + qR)/(k_p S) (`alpha`),
    D₀ = 1 - α sinh x and E = D₀ - 4πk_m(1 + qR)WR = 1 + k_m(1 + qR)/k_p · N/(x² S),
    N = x² sinh x - 3x cosh x + 3 sinh x = x⁵/15 (1 + x²/14 + x⁴/504 + x⁶/33264 + ...),
    T̄ = W [k_m(1 + qR)/R² + (G/R) E] / [k_m(1 + qR)/R² + (G/R) D₀] (W E / D₀ when G → ∞). The rise inside at r is
    (W D + T̄ x³/3 Y) / S with Y = sinh(pr)/(pr) and D = S - x³/3 Y, from their series where x is small.

    SI throughout: u in 1/s, `radius` and `r` in m, `conductance` in W/(m² K); H in K/J.
    """
    kp, cp = _constants(particle)
    km, cm = _constants(medium)
    volume = 4 * np.pi * radius**3 / 3
    w = -1 / (volume * cp * u)
    pr = 1j * np.sqrt(u * cp / kp) * radius  # sinh and cosh of pR enter evenly: either root
    q = -1j * np.sqrt(u * cm / km)  # the lower side of the cut, the limit of Re q > 0
    x2 = pr**2  # x cosh x - sinh x = x³/3 (1 + x²/10 + x⁴/280 + ...), without the cancellation at small x
    small = np.abs(pr) < 0.1
    series = pr**3 / 3 * (1 + x2 / 10 + x2**2 / 280 + x2**3 / 15120 + x2**4 / 1330560)
    with np.errstate(over="ignore", invalid="ignore"):
        shape = np.where(small, series, pr * np.cosh(pr) - np.sinh(pr))
    alpha = -km * (1 + q * radius) / (kp * shape)
    d0 = 1 - alpha * np.sinh(pr)
    medium_side = km * (1 + q * radius) / radius**2
    if np.isinf(conductance):
        b = w * radius / d0
    else:
        b = conductance * w / (medium_side + conductance * d0 / radius)
    if where == "out":
        return b * np.exp(-q * (r - radius)) / r
    with np.errstate(over="ignore", invalid="ignore"):
        n = np.where(
            small,
            pr**5 / 15 * (1 + x2 / 14 + x2**2 / 504 + x2**3 / 33264 + x2**4 / 3459456),
            x2 * np.sinh(pr) - 3 * pr * np.cosh(pr) + 3 * np.sinh(pr),
        )
    e = 1 + km * (1 + q * radius) / kp * n / (x2 * shape)
    if np.isinf(conductance):
        mean = w * e / d0
    else:
        mean = w * (medium_side + conductance * e / radius) / (medium_side + conductance * d0 / radius)
    if where == "mean":
        return mean
    y = pr * (0.0 if where == "centre" else r / radius)
    y2 = y**2
    with np.errstate(over="ignore", invalid="ignore"):
        sinc = np.where(np.abs(y) < 0.1, 1 + y2 / 6 + y2**2 / 120 + y2**3 / 5040 + y2**4 / 362880, np.sinh(y) / y)
    # D = S - (pR)³/3 Y = (pR)³/3 [(x²/10 - y²/6) + (x⁴/280 - y⁴/120) + ...]
    terms = (x2 / 10 - y2 / 6) + (x2**2 / 280 - y2**2 / 120) + (x2**3 / 15120 - y2**3 / 5040)
    terms = terms + (x2**4 / 1330560 - y2**4 / 362880)
    difference = np.where(small, pr**3 / 3 * terms, shape - pr**3 / 3 * sinc)
    return (w * difference + mean * pr**3 / 3 * sinc) / shape


PIECES, NODES = 400, 24
"""The integral along the cut: Gauss-Legendre of NODES points on each of PIECES pieces of ln u (more where the range
is wider), from the smaller of 1e-10/t and 1e-24/τ_R (τ_R = R²ρc/k of the slower material; the second, for any t
below 1e14 τ_R) to 60/t. Against 800 pieces of 32 points: below 1e-10 (``heat_interfaces``'s sphere, at the centre,
outside and the mean). The lower end follows τ_R because P(t) times the steady state is taken out and added back
in closed form: below u the cut's part of it goes as √(u τ_R), which during a pulse much shorter than τ_R is many
times the rise itself (10⁴ times at 0.3 ps into a 1.7 ps pulse on a 50 nm sphere in water: a lower end of 1e-10/t
leaves an error of 17 times the rise there)."""


def sphere_temperature(
    times: ArrayLike,
    pulse: Pulse,
    radius: float,
    particle: Material,
    medium: Material,
    conductance: float = np.inf,
    where: str = "mean",
    r: float | None = None,
) -> NDArray[np.floating]:
    """The exact rise of a sphere heated uniformly by a pulse in an infinite medium (module docstring).

    The part of the response that follows the power, P(t)/u at large u (for a step, its steady state), is taken out
    of the integral and added in closed form (`sphere_steady`): what is left falls as e^{-ut} under a constant
    power and as 1/u² while the power changes. Every length in m (the meshes of `build_sphere` are in µm).

    Parameters
    ----------
    times : array_like of float
        The times, in s (above 0).
    pulse : Pulse
        The power absorbed by the sphere.
    radius : float
        R, in m.
    particle, medium : Material
        The sphere's material and the medium's.
    conductance : float, default inf
        The interface conductance G, in W/(m² K); inf for perfect contact.
    where : {"mean", "centre", "in", "out"}, default "mean"
        The particle's mean temperature, its centre, the particle at `r`, or the medium at `r`.
    r : float, optional
        The radius, in m (with ``where="in"`` or ``"out"``).

    Returns
    -------
    ndarray of float
        The rise, in K.
    """
    x, weights = np.polynomial.legendre.leggauss(NODES)
    steady = sphere_steady(1.0, radius, particle, medium, conductance, "in" if where == "centre" else where, r or 0.0)
    slowest = radius**2 * max(c / k for k, c in (_constants(particle), _constants(medium)))
    values = []
    for t in np.atleast_1d(np.asarray(times, dtype=float)):
        low, high = np.log(min(1e-10 / t, 1e-24 / slowest)), np.log(60 / t)
        pieces = int(np.ceil(PIECES * (high - low) / np.log(60 / 1e-10)))
        edges = np.linspace(low, high, pieces + 1)
        middle, half = (edges[1:] + edges[:-1]) / 2, (edges[1:] - edges[:-1]) / 2
        u = np.exp((middle[:, None] + half[:, None] * x[None, :]).ravel())
        weight = (half[:, None] * weights[None, :]).ravel()
        power = float(pulse.at([t])[0])
        g = pulse.response(u, [t])[:, 0] - power / u
        cut = _sphere_cut(u, radius, particle, medium, conductance, where, r).imag
        values.append(power * steady + np.sum(weight * u * g * cut) / np.pi)
    return np.array(values)


def sphere_steady(
    power: float,
    radius: float,
    particle: Material,
    medium: Material,
    conductance: float = np.inf,
    where: str = "mean",
    r: float = 0.0,
) -> float:
    """The steady rise of a sphere heated uniformly in an infinite medium, closed form.

    Inside A(R² - r²)/(6K₁) + AR²/(3K₂) + P/(4πR²G), its mean A R²/(15K₁) + AR²/(3K₂) + P/(4πR²G), outside
    AR³/(3K₂r), with A = P/V.

    Parameters
    ----------
    power : float
        P, in W.
    radius : float
        R, in m.
    particle, medium : Material
        The sphere's material and the medium's.
    conductance : float, default inf
        G, in W/(m² K).
    where : {"mean", "in", "out"}, default "mean"
        The mean, inside at `r`, or outside at `r`.
    r : float, default 0
        The radius, in m.

    Returns
    -------
    float
        The rise, in K.
    """
    k1, k2 = particle.thermal.conductivity, medium.thermal.conductivity
    a = power / (4 * np.pi * radius**3 / 3)
    jump = power / (4 * np.pi * radius**2 * conductance)
    if where == "out":
        return a * radius**3 / (3 * k2 * r)
    inside = a * radius**2 / (15 * k1) if where == "mean" else a * (radius**2 - r**2) / (6 * k1)
    return inside + a * radius**2 / (3 * k2) + jump


def build_in_medium(
    particle: Callable[[], TopoDS_Shape],
    far: float,
    size: float,
    materials: Mapping[str, Material],
    order: int,
    name: str,
) -> Model:
    """An octant of a particle ("particle") in a sphere of medium ("medium") of radius `far`, mirrors x, y and z.

    Faces: "surface" between the two, "outer" the medium's outside, ``sym_x``, ``sym_y``, ``sym_z``.

    Parameters
    ----------
    particle : callable
        Makes the whole particle as an OCC shape, centred at the origin. A callable and not the shape: it is called
        after the octant's box is made, so that the OCC calls keep the order `build_sphere` and
        ``ekici2008.build_rod`` had when each built its own.
    far : float
        The medium's outer radius, in µm.
    size : float
        The element size in the particle, in µm.
    materials : dict of str to Material
        ``{"particle": ..., "medium": ...}``.
    order : int
        The order of the curved elements.
    name : str
        The model's name.

    Returns
    -------
    Model
        The model.
    """
    from netgen.occ import Box, Glue, OCCGeometry, Pnt, Sphere, X, Y, Z
    from ngsolve import Mesh

    from ..mesh.meshing import preset
    from ..model import Model

    octant = Box(Pnt(0, 0, 0), Pnt(far, far, far))
    inner = particle() * octant
    outer = (Sphere(Pnt(0, 0, 0), far) * octant) - inner
    inner.mat("particle")
    outer.mat("medium")
    mirrors = ("sym_x", "sym_y", "sym_z")
    for shape in (inner, outer):
        shape.faces.Min(X).name, shape.faces.Min(Y).name, shape.faces.Min(Z).name = mirrors
    for face in inner.faces:
        if face.name not in mirrors:
            face.name = "surface"
    for face in outer.faces:
        if face.name not in (*mirrors, "surface"):
            face.name = "outer"
    inner.maxh = size
    mesh = Mesh(OCCGeometry(Glue([inner, outer])).GenerateMesh(maxh=far / 4, grading=0.25))
    mesh.Curve(order)
    return Model.from_mesh(mesh, materials, mirrors=("x", "y", "z"), name=name, settings=preset("medium", order=order))


def build_sphere(radius: float, particle: Material, medium: Material, size: float, order: int) -> Model:
    """An octant of a sphere ("particle") in a sphere of medium ("medium") FAR times larger, mirrors x, y and z.

    Faces: "surface" between the two, "outer" the medium's outside, ``sym_x``, ``sym_y``, ``sym_z``.

    Parameters
    ----------
    radius : float
        R, in µm.
    particle, medium : Material
        The materials.
    size : float
        The element size in the particle over R.
    order : int
        The order of the curved elements.

    Returns
    -------
    Model
        The model.
    """
    from netgen.occ import Pnt, Sphere

    return build_in_medium(
        lambda: Sphere(Pnt(0, 0, 0), radius),
        FAR * radius,
        size * radius,
        {"particle": particle, "medium": medium},
        order,
        f"sphere of {particle.name} in {medium.name}",
    )


def monopole_integrals(
    model: Model, field: CoefficientFunction, regions: Sequence[str], conductivity: float, order: int
) -> tuple[float, float]:
    """A steady rise per watt integrated over the medium around a source, and the monopole 1/(4πkr) likewise.

    The two are equal whatever the source's shape when the regions make whole shells about the origin: the higher
    multipoles average to zero over a shell, and so does what a Robin condition k/r on the outside (exact for the
    monopole only) sends back.

    Parameters
    ----------
    model : Model
        The meshed structure, the source about its origin.
    field : ngsolve.CoefficientFunction
        The steady rise per watt, such as ``response.temperature(0)``, in K/W.
    regions : sequence of str
        The regions around the source, all of one conductivity.
    conductivity : float
        Their conductivity k, in W/(m K).
    order : int
        The element order of the field (the integration orders follow it).

    Returns
    -------
    tuple of float
        ∫ Re T dV and ∫ dV / (4πkr) over the regions of the meshed part, in K µm³/W (r in m).
    """
    from ngsolve import Integrate, sqrt, x, y, z

    around = [model.mesh.Materials(region) for region in regions]
    r = sqrt(x * x + y * y + z * z) * 1e-6
    ours = sum(float(np.real(Integrate(field, model.mesh, definedon=a, order=2 * order + 2))) for a in around)
    exact = sum(
        Integrate(1 / (4 * np.pi * conductivity * r), model.mesh, definedon=a, order=2 * order + 6) for a in around
    )
    return ours, exact
