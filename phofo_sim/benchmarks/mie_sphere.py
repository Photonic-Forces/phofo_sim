"""Benchmark: optical resonances of a silicon sphere in air, against the exact Mie solution.

A dielectric sphere of radius R and refractive index n has resonances (whispering-gallery modes) labelled by the
angular number L. Each is (2L + 1)-fold degenerate, and its complex wavenumber k is a root of an exact equation
with spherical Bessel functions. Its imaginary part is the radiation loss, so Q is exact too.

What this tests: the optical weak form, the radial PML, the eigensolver and the frequency units, all against an
exact answer. TE modes have no field normal to the surface; TM modes test the normal (D-field) jump as well.

Model: silicon sphere (R = 0.5 µm), air out to 1.0 µm, a radial PML from 1.0 to 2.0 µm with strength α = 1j
(NGSolve's pml.Radial: r becomes r + α (r - 1.0) in the PML), PEC on the outside. That PML is what Q needs: the
sweep of its strength, thickness and mesh is in VALIDATION.md, "Mie sphere Q: what sets its error".

`run_g0` solves one eighth of the same sphere, cut by the mirror planes x = 0, y = 0 and z = 0, in one symmetry
class, with a thinner PML (to 1.3 µm): it compares no Q.

`run_g0_complex` and `run_g0_coated` check the complex coupling of quasinormal modes (``g0(..., dissipative=True)``;
VALIDATION.md, "Complex coupling: exact answers on spheres") on the octant with the PML of `run`, 1.0 µm thick, since
the dissipative part needs Q (an `OctantSettings` gives them another PML or mesh). The first is the dilation of the
sphere, whose shift dω̃/ω̃ = -1 is real, so that dκ/κ = -1. The second is a coated sphere (a silicon core, a shell of ε
= 2.1) with one face moving: its exact shift, from the layered Mie condition, is complex.

`run_mode_volume` checks the complex mode volume (``optics.ModeVolume``) of a TE resonance on the z axis against the
exact one (`exact_inverse_volume`, from the Mie field and the derivative of the root in ε), on the octant.
`run_perturber` puts small beads beside and in the sphere (`bead_octant_model`, a PML of 2 µm for κ) and compares
the full solve's shift with eq 4 of Wu, Gurioli & Lalanne (2021) from that Ṽ.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from typing import TYPE_CHECKING, Any

import numpy as np
from scipy.optimize import root
from scipy.special import spherical_jn, spherical_yn

from .. import units
from ..geom import primitives as P
from ..materials import Silicon, Vacuum
from . import BenchmarkReport, Comparison, references

if TYPE_CHECKING:
    from collections.abc import Mapping, Sequence

    from netgen.occ import TopoDS_Shape
    from ngsolve import CoefficientFunction, GridFunction, Mesh
    from numpy.typing import ArrayLike, NDArray

    from ..materials import Material
    from ..model import Model, Structure
    from ..results import ModeSet

SPHERE_RADIUS = 0.5  # µm
AIR_RADIUS = 1.0  # µm: the PML starts here
PML_OUTER_RADIUS = 2.0  # µm: 1.0 µm of PML with alpha = 1j, for an accurate Q (VALIDATION.md, "what sets its error")
OCTANT_PML_OUTER_RADIUS = 1.3  # µm: run_g0 compares no Q, and a thin PML keeps it fast

LEVELS = {
    #         element order, element size in the sphere (µm), elsewhere (µm)
    "smoke": dict(order=3, size_in_sphere=0.12, size_elsewhere=0.25),  # about 250k unknowns, 2 minutes
    "full": dict(order=3, size_in_sphere=0.08, size_elsewhere=0.25),  # about 400k unknowns: not for an office PC
}
MESH_PRESET = {"smoke": "smoke", "full": "medium"}  # the mesh preset of the octant of run_g0 and of OctantSettings

SEARCH_START = 2.0  # µm⁻¹: lowest_resonance and coated_resonance look for a resonance with Re k from here ...
SEARCH_END = 8.0  # µm⁻¹: ... to here, for the sphere
ROOT_RESIDUAL = 1e-9  # a search has reached a root where the two sides of the condition differ by less, relatively
DERIVATIVE_STEP = 1e-6  # relative step of the central differences of the exact roots


class RootNotFound(RuntimeError):
    """A search for a Mie resonance ended where the resonance condition does not hold."""


def _radial(kind: str, order: int, x: complex) -> tuple[complex, complex]:
    """z(x) and (x z)' = z + x z' of a spherical Bessel function z of the given order.

    `kind` is "j" for j_L, "y" for y_L and "h" for the outgoing h_L⁽¹⁾ = j_L + i y_L. At x = n k r the second is
    the derivative (r z)' in r, which is continuous across a face of the sphere.
    """
    j, dj = spherical_jn(order, x), spherical_jn(order, x, derivative=True)
    if kind == "j":
        z, dz = j, dj
    else:
        y, dy = spherical_yn(order, x), spherical_yn(order, x, derivative=True)
        z, dz = (y, dy) if kind == "y" else (j + 1j * y, dj + 1j * dy)
    return z, z + x * dz


def _condition_sides(
    k: complex, angular_number: int, polarization: str, permittivities: Sequence[float], radii: Sequence[float]
) -> tuple[complex, complex]:
    """The two sides of the resonance condition of a layered sphere in vacuum, which are equal at a resonance.

    The layers have the `permittivities` from the core outwards and reach to the `radii` (µm). In a layer of index
    n the radial function is z(r) = A j_L(n k r) + B y_L(n k r): j_L alone in the core, the outgoing h_L⁽¹⁾ outside.
    Across a face p z and (r z)' are continuous, with p = 1 (TE) or ε (TM). That gives A and B of a layer from the
    two at its inner face, a 2 x 2 system whose determinant is p / (n k r), by j y' - j' y = 1/x². So A and B are
    written out and no system is solved: far from the real axis its matrix is singular to rounding. The condition at
    the outer face, of radius b, is

        [p z](b) (r h)'(b) = h(b) (r z)'(b)

    and its two sides are returned. One layer gives the condition of `exact_wavenumber`.
    """
    L = angular_number
    weights = [1.0 if polarization == "TE" else permittivity for permittivity in permittivities]
    indices = [np.sqrt(permittivity) for permittivity in permittivities]
    j, rj = _radial("j", L, indices[0] * (k * radii[0]))
    value, slope = weights[0] * j, rj  # p z and (r z)' at the outer face of the layers passed
    for p, n, inner, outer in zip(weights[1:], indices[1:], radii, radii[1:]):
        x = n * (k * inner)
        (j, rj), (y, ry) = _radial("j", L, x), _radial("y", L, x)
        amplitude_j = (value * ry - p * y * slope) * x / p  # A
        amplitude_y = (p * j * slope - value * rj) * x / p  # B
        x = n * (k * outer)
        (j, rj), (y, ry) = _radial("j", L, x), _radial("y", L, x)
        value, slope = p * (amplitude_j * j + amplitude_y * y), amplitude_j * rj + amplitude_y * ry
    h, rh = _radial("h", L, k * radii[-1])
    return value * rh, slope * h


def _resonance_near(
    guess: complex, angular_number: int, polarization: str, permittivities: Sequence[float], radii: Sequence[float]
) -> complex:
    """The root k (µm⁻¹) of the resonance condition (`_condition_sides`) that a search from `guess` reaches.

    The search (scipy's ``root``) returns where it ended, root or not, and what it ended at is often its start.
    So the condition is evaluated there: a root is where its two sides differ by less than ROOT_RESIDUAL of their
    sizes (below 1e-12 at the roots of the benchmark, 0.9 and up where a search failed). RootNotFound otherwise.
    """

    def sides(k):
        return _condition_sides(k, angular_number, polarization, permittivities, radii)

    def condition(real_and_imaginary):
        left, right = sides(real_and_imaginary[0] + 1j * real_and_imaginary[1])
        value = left - right
        return [value.real, value.imag]

    with np.errstate(all="ignore"):  # far from the real axis the Bessel functions overflow: that search fails below
        solution = root(condition, [guess.real, guess.imag], tol=1e-13)
        k = solution.x[0] + 1j * solution.x[1]
        left, right = sides(k)
        residual = abs(left - right) / (abs(left) + abs(right))
    if not residual < ROOT_RESIDUAL:  # written so that a residual that is not a number fails too
        raise RootNotFound(
            f"The search for a {polarization} resonance of angular number {angular_number} from k = {guess:.4g} µm⁻¹ "
            f"ended at {k:.4g} µm⁻¹, which is no root: the two sides of the resonance condition differ by "
            f"{residual:.1e} of their sizes there. Start closer to the resonance."
        )
    return k


@lru_cache(maxsize=None)
def _lowest_resonance(
    permittivities: tuple[float, ...],
    radii: tuple[float, ...],
    angular_number: int,
    polarization: str,
    end: float,
    largest_loss: float,
    lowest_quality: float,
) -> complex | None:
    """The resonance of lowest Re k that searches from Re k = SEARCH_START to `end`, 0.05 µm⁻¹ apart, reach.

    Counted are the roots with SEARCH_START < Re k < end, 0 < -Im k < largest_loss (µm⁻¹) and
    Q = Re k / (2 ``|Im k|``) > lowest_quality; a search that reaches no root is left out. None when no root is left.
    Kept, since a run asks for the same resonance more than once.
    """
    found = []
    for start in np.arange(SEARCH_START, end, 0.05):
        try:
            k = _resonance_near(start - 0.01j, angular_number, polarization, permittivities, radii)
        except RootNotFound:
            continue
        sharp = -largest_loss < k.imag < 0 and k.real / (2 * abs(k.imag)) > lowest_quality
        if SEARCH_START < k.real < end and sharp:
            found.append(k)
    return min(found, key=lambda k: k.real) if found else None


def exact_wavenumber(permittivity: float, angular_number: int, polarization: str, guess: complex) -> complex:
    """Complex wavenumber k (µm⁻¹) of the Mie resonance nearest `guess`, for a sphere of radius SPHERE_RADIUS.

    The resonance condition, with x = k R, j = j_L and h = h_L⁽¹⁾ = j_L + i y_L (outgoing waves)::

        TE:     j(n x) [h(x) + x h'(x)]  -  [j(n x) + n x j'(n x)] h(x) = 0
        TM:   ε j(n x) [h(x) + x h'(x)]  -  [j(n x) + n x j'(n x)] h(x) = 0

    Parameters
    ----------
    permittivity : float
        The relative permittivity ε of the sphere; n = √ε.
    angular_number : int
        The angular number L.
    polarization : {"TE", "TM"}
        The polarization.
    guess : complex
        Where the search for the root starts, in µm⁻¹.

    Returns
    -------
    complex
        The wavenumber k, in µm⁻¹.

    Raises
    ------
    RootNotFound
        If the search ends where the condition does not hold (its two sides differ by more than ROOT_RESIDUAL of
        their sizes).
    """
    return _resonance_near(guess, angular_number, polarization, (permittivity,), (SPHERE_RADIUS,))


def lowest_resonance(permittivity: float, angular_number: int, polarization: str) -> complex:
    """The lowest-frequency, reasonably sharp (``|Im k| < 0.05`` µm⁻¹) resonance with 2 < Re k < 8 µm⁻¹.

    Parameters
    ----------
    permittivity : float
        The relative permittivity ε of the sphere.
    angular_number : int
        The angular number L.
    polarization : {"TE", "TM"}
        The polarization.

    Returns
    -------
    complex
        Its wavenumber k, in µm⁻¹.

    Raises
    ------
    RuntimeError
        If no such resonance is found: the searches that reach no root do not count.
    """
    k = _lowest_resonance((permittivity,), (SPHERE_RADIUS,), angular_number, polarization, SEARCH_END, 0.05, 0.0)
    if k is None:
        raise RuntimeError(
            f"No {polarization} resonance of angular number {angular_number} with {SEARCH_START:g} < Re k < "
            f"{SEARCH_END:g} µm⁻¹ and |Im k| < 0.05 µm⁻¹ for a sphere of ε = {permittivity:g}: it is outside that "
            f"range (the resonances rise with the angular number) or too lossy."
        )
    return k


def geometry(
    size_in_sphere: float,
    size_in_pml: float | None = None,
    pml_outer_radius: float = PML_OUTER_RADIUS,
    octant: bool = False,
    core_radius: float | None = None,
    air_radius: float = AIR_RADIUS,
) -> TopoDS_Shape:
    """Sphere, air shell and PML shell, with regions "si", "air", "pml" and the outer boundary "outer".

    With `core_radius` the sphere is a coated one: "si" is its core, and "shell" the rest of it.

    Parameters
    ----------
    size_in_sphere : float
        The element size (µm) set on the sphere.
    size_in_pml : float, optional
        The element size (µm) set on the PML shell; none is set if not given.
    pml_outer_radius : float, default PML_OUTER_RADIUS
        The outer radius of the PML shell, in µm.
    octant : bool, default False
        Only the part with x, y, z >= 0, cut by the planes ``sym_x``, ``sym_y``, ``sym_z``.
    core_radius : float, optional
        The radius of the core of a coated sphere, in µm (below SPHERE_RADIUS).
    air_radius : float, default AIR_RADIUS
        The outer radius of the air shell, where the PML starts, in µm.

    Returns
    -------
    netgen.occ.TopoDS_Shape
        The solids glued together, their outside faces named.
    """
    from netgen.occ import Box, Glue, Pnt, Sphere

    center = Pnt(0, 0, 0)
    corner = Box(center, Pnt(2 * pml_outer_radius, 2 * pml_outer_radius, 2 * pml_outer_radius))

    def cut(shape):
        return shape * corner if octant else shape

    if core_radius is None:
        spheres = [cut(Sphere(center, SPHERE_RADIUS)).mat("si")]
    else:
        spheres = [
            cut(Sphere(center, core_radius)).mat("si"),
            cut(Sphere(center, SPHERE_RADIUS) - Sphere(center, core_radius)).mat("shell"),
        ]
    for sphere in spheres:
        sphere.maxh = size_in_sphere
    air = cut(Sphere(center, air_radius) - Sphere(center, SPHERE_RADIUS)).mat("air")
    outside = Sphere(center, pml_outer_radius)
    outside.faces.name = "outer"  # the name stays on this face through the cut
    pml_shell = cut(outside - Sphere(center, air_radius)).mat("pml")
    if size_in_pml is not None:
        pml_shell.maxh = size_in_pml
    return P.name_outside_faces(Glue([*spheres, air, pml_shell]), mirrors=("x", "y", "z") if octant else ())


def build_mesh(size_in_sphere: float, size_elsewhere: float, curve_order: int) -> Mesh:
    """The mesh of the whole sphere (`geometry`), with elements of at most size_elsewhere outside the sphere.

    Parameters
    ----------
    size_in_sphere : float
        The element size in the sphere, in µm.
    size_elsewhere : float
        The largest element size outside the sphere, in µm.
    curve_order : int
        The order of the curved elements, which follow the sphere's surface.

    Returns
    -------
    ngsolve.Mesh
        The mesh of sphere, air and PML.
    """
    from netgen.occ import OCCGeometry
    from ngsolve import Mesh

    # The size is set on the PML shell itself as well as overall: the meshes of VALIDATION.md were made so, and
    # netgen gives a slightly different mesh (0.5% fewer elements) with the overall size alone.
    shape = geometry(size_in_sphere, size_in_pml=size_elsewhere)
    mesh = Mesh(OCCGeometry(shape).GenerateMesh(maxh=size_elsewhere))
    mesh.Curve(curve_order)  # curved elements follow the sphere's surface
    return mesh


@dataclass(frozen=True)
class OctantSettings:
    """The PML and the mesh of the octant (`octant_structure`), where they are not those of a level.

    The convergence study of the complex coupling (VALIDATION.md, "Complex coupling: what g_κ needs") varies them one at
    a time; None keeps the level's value (`LEVELS`, the PML of `run`: 1.0 µm from AIR_RADIUS, strength 1j).

    Parameters
    ----------
    air_radius : float, optional
        Where the PML starts, in µm (default AIR_RADIUS).
    pml_thickness : float, optional
        The thickness of the PML, in µm (default PML_OUTER_RADIUS - AIR_RADIUS).
    pml_strength : complex, optional
        Its strength α (default 1j).
    order : int, optional
        The element order.
    size_in_sphere, size_in_air, size_in_pml : float, optional
        The largest element in the sphere (core and shell), the air and the PML, in µm.
    mesh_preset : {"smoke", "medium", "fine"}, optional
        The mesh preset (default MESH_PRESET: "smoke" at the level "smoke", "medium" at "full"): its targets per
        wavelength apply on top of the sizes.
    """

    air_radius: float | None = None
    pml_thickness: float | None = None
    pml_strength: complex | None = None
    order: int | None = None
    size_in_sphere: float | None = None
    size_in_air: float | None = None
    size_in_pml: float | None = None
    mesh_preset: str | None = None

    def resolved(self, level: str) -> dict[str, Any]:
        """Every setting, with the level's where this has None.

        Parameters
        ----------
        level : {"smoke", "full"}
            The level.

        Returns
        -------
        dict
            The value of each setting, by its name.
        """
        settings = LEVELS[level]
        defaults = dict(
            air_radius=AIR_RADIUS,
            pml_thickness=PML_OUTER_RADIUS - AIR_RADIUS,
            pml_strength=1j,
            order=settings["order"],
            size_in_sphere=settings["size_in_sphere"],
            size_in_air=settings["size_elsewhere"],
            size_in_pml=settings["size_elsewhere"],
            mesh_preset=MESH_PRESET[level],
        )
        return {key: default if getattr(self, key) is None else getattr(self, key) for key, default in defaults.items()}

    def changed(self) -> dict[str, Any]:
        """The settings given here (those that are not None), which a run uses in place of the level's.

        Returns
        -------
        dict
            Their values, by name; a value equal to the level's is in it too.
        """
        return {key: value for key, value in self.__dict__.items() if value is not None}


def octant_structure(
    level: str,
    sphere_material: Material,
    frequency: float,
    shell_material: Material | None = None,
    core_radius: float | None = None,
    octant_settings: OctantSettings | None = None,
) -> Structure:
    """One octant of the sphere (`geometry`) with its PML, as a Structure.

    The PML is that of `run` (1.0 µm thick from AIR_RADIUS, strength 1j) and the element sizes those of the level,
    unless `octant_settings` gives others.

    Parameters
    ----------
    level : {"smoke", "full"}
        The element sizes, as for `run`.
    sphere_material : Material
        The material of the sphere.
    frequency : float
        The nominal optical frequency of the structure, in Hz.
    shell_material : Material, optional
        For a coated sphere: the material of its shell, with `core_radius`.
    core_radius : float, optional
        For a coated sphere: the radius of its core, in µm; the core is of `sphere_material`.
    octant_settings : OctantSettings, optional
        The PML and the element sizes that replace the level's.

    Returns
    -------
    Structure
        The octant, with its three mirror planes.
    """
    from ..model import PMLSpec, Structure

    settings = (octant_settings or OctantSettings()).resolved(level)
    air_radius, thickness = settings["air_radius"], settings["pml_thickness"]
    materials = {"si": sphere_material, "air": Vacuum(), "pml": Vacuum()}
    zones = {"si": settings["size_in_sphere"], "air": settings["size_in_air"], "pml": settings["size_in_pml"]}
    if core_radius is not None:
        materials["shell"] = shell_material
        zones["shell"] = settings["size_in_sphere"]
    shape = geometry(
        settings["size_in_sphere"],
        pml_outer_radius=air_radius + thickness,
        octant=True,
        core_radius=core_radius,
        air_radius=air_radius,
    )
    return Structure(
        shape,
        materials,
        mirrors=("x", "y", "z"),
        pml=PMLSpec(
            regions=("pml",), radius=air_radius, thickness=thickness, optical_strength=settings["pml_strength"]
        ),
        nominal={"optics": frequency},
        zones=zones,
        name="Mie sphere octant" if core_radius is None else "coated Mie sphere octant",
    )


def exact_resonance(angular_number: int, polarization: str) -> tuple[Silicon, complex, complex]:
    """The lowest sharp Mie resonance of the model's sphere: its silicon, wavenumber and frequency.

    Parameters
    ----------
    angular_number : int
        The angular number L.
    polarization : {"TE", "TM"}
        The polarization.

    Returns
    -------
    silicon : Silicon
        The ``Silicon()`` of the model (295 K, 1550 nm: ε = 12.10).
    k : complex
        The complex wavenumber of the resonance, in µm⁻¹.
    frequency : complex
        Its complex frequency, in Hz.
    """
    silicon = Silicon()
    k = lowest_resonance(silicon.permittivity, angular_number, polarization)
    return silicon, k, units.optical_frequency(k**2)


def _relative_derivative(function, value: float, k: complex) -> complex:
    """value · (dk/dvalue) / k by a central difference of the exact root `function(value)`."""
    step = DERIVATIVE_STEP * value
    return (function(value + step) - function(value - step)) / (2 * step) * value / k


def photoelastic_shift(angular_number: int, polarization: str) -> complex:
    """The exact photoelastic shift dω̃/ω̃ of the sphere's resonance (`exact_resonance`) per unit of a dilation u = r.

    The uniform strain of the dilation changes ε by Δε = -ε² (p11 + 2 p12), which shifts the resonance by
    Δε (dk/dε) / k: the derivative of the exact root (`exact_wavenumber`), by a central difference.

    Parameters
    ----------
    angular_number : int
        The angular number L.
    polarization : {"TE", "TM"}
        The polarization.

    Returns
    -------
    complex
        The shift dω̃/ω̃ per unit of the dilation, complex: the loss changes too.
    """
    silicon, k, _ = exact_resonance(angular_number, polarization)
    p = silicon.photoelastic_set
    change = -(silicon.permittivity**2) * (p.p11 + 2 * p.p12)  # Δε per unit dilation
    return (
        change
        / silicon.permittivity
        * _relative_derivative(
            lambda eps: exact_wavenumber(eps, angular_number, polarization, k), silicon.permittivity, k
        )
    )


def run(
    level: str = "smoke", angular_number: int = 5, polarization: str = "TE", backend: str = "auto"
) -> BenchmarkReport:
    """Solve the sphere and compare with the exact Mie resonance.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        The mesh: order 3 and elements of 0.25 µm outside the sphere, with 0.12 µm in the sphere at ``"smoke"`` (about
        250k unknowns, 2 minutes) and 0.08 µm at ``"full"`` (about 400k unknowns: not for an office PC). Also the
        tolerances.
    angular_number : int, default 5
        The angular number L of the resonance.
    polarization : {"TE", "TM"}, default "TE"
        Its polarization.
    backend : str, default "auto"
        The direct solver: ``"auto"`` or one of ``linalg.direct.BACKENDS``.

    Returns
    -------
    BenchmarkReport
        The frequency and the quality factor, as the mean of the 2L + 1 modes closest to the exact resonance, against
        the exact Mie root.
    """
    from ngsolve import pml

    from ..physics import optics

    settings = LEVELS[level]
    tolerances = references("mie_sphere")[level]
    silicon, _, exact_frequency = exact_resonance(angular_number, polarization)

    mesh = build_mesh(settings["size_in_sphere"], settings["size_elsewhere"], max(settings["order"], 2))
    radial_pml = pml.Radial(origin=(0, 0, 0), rad=AIR_RADIUS, alpha=1j)
    problem = optics.forms(
        mesh,
        {"si": silicon, "air": Vacuum(), "pml": Vacuum()},
        order=settings["order"],
        pec=["outer"],
        pml={"pml": radial_pml},
    )
    degeneracy = 2 * angular_number + 1
    modes = problem.solve(near=exact_frequency.real, n_modes=degeneracy + 4, backend=backend)

    # The 2L+1 modes closest to the exact resonance form the (slightly split) degenerate multiplet.
    closest = np.argsort(np.abs(modes.frequencies - exact_frequency))[:degeneracy]
    multiplet = modes.frequencies[closest]
    mean_frequency = multiplet.mean()

    name = f"{polarization}_{angular_number}"
    report = BenchmarkReport("mie_sphere", level)
    report.comparisons = [
        Comparison(
            f"{name} frequency (Hz), mean of {degeneracy}",
            mean_frequency.real,
            exact_frequency.real,
            tolerances["frequency_rel_tol"],
            "exact Mie root",
        ),
        Comparison(
            f"{name} quality factor",
            float(units.quality_factor(mean_frequency)),
            float(units.quality_factor(exact_frequency)),
            tolerances["quality_factor_rel_tol"],
            "exact Mie root",
        ),
    ]
    report.notes = {
        "free DOF": problem.free_dofs,
        "spread of the multiplet (relative)": f"{np.ptp(multiplet.real) / exact_frequency.real:.1e}",
        "largest residual in the multiplet": f"{modes.residuals[closest].max():.1e}",
        "solver": modes.info["factorization"]["backend"],
        "symmetry test": f"{modes.info['factorization'].get('symmetry_error', float('nan')):.1e}",
        "factor memory (GB)": modes.info["factorization"].get("factor_gb"),
        "settings": settings,
    }
    return report


# A symmetry class of the octant that holds modes of the multiplet (3 of the 11 for L = 5).
G0_CLASS = {"TE": {"x": "pmc", "y": "pec", "z": "pec"}, "TM": {"x": "pmc", "y": "pmc", "z": "pec"}}


def run_g0(
    level: str = "smoke", angular_number: int = 5, polarization: str = "TM", backend: str = "auto"
) -> BenchmarkReport:
    """The g0 overlaps against exact answers, for a uniform dilation u = r of the sphere.

    The Mie condition depends only on k R and ε, so the dilation shifts every mode of the multiplet by exactly
    dω/ω = -1 per unit of u (moving boundary), and the uniform strain changes ε by -ε² (p11 + 2 p12) per unit,
    whose shift follows from the derivative of the exact root in ε (photoelastic). TM modes test the normal-D
    term of the moving boundary as well, TE modes only the tangential-E term.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        The element order and sizes, as for `run`, and the mesh preset of the octant: "smoke", or "medium" at
        ``"full"``. Also the tolerance.
    angular_number : int, default 5
        The angular number L of the resonance.
    polarization : {"TE", "TM"}, default "TM"
        Its polarization.
    backend : str, default "auto"
        The direct solver: ``"auto"`` or one of ``linalg.direct.BACKENDS``.

    Returns
    -------
    BenchmarkReport
        The number of modes found in the class, and the moving-boundary shift (in its volume and its surface form)
        and the photoelastic shift against the exact ones.
    """
    from ngsolve import CF, H1, FESpace, GridFunction, x, y, z

    from ..model import PMLSpec, Structure
    from ..physics import optics
    from ..physics.optomechanics.g0 import Coupling

    settings = LEVELS[level]
    tolerance = references("mie_sphere")[level]["g0_rel_tol"]
    silicon, _, exact_frequency = exact_resonance(angular_number, polarization)
    exact_frequency = exact_frequency.real
    photoelastic_exact = float(photoelastic_shift(angular_number, polarization).real)

    structure = Structure(
        geometry(settings["size_in_sphere"], pml_outer_radius=OCTANT_PML_OUTER_RADIUS, octant=True),
        {"si": silicon, "air": Vacuum(), "pml": Vacuum()},
        mirrors=("x", "y", "z"),
        # thickness stays PMLSpec's 0.5 µm (the shell is 0.3 µm), only to keep the test fast: the mesher makes PML
        # elements thickness / pml_layers, so the real 0.3 µm gives 3 times the elements (44 s instead of 12) and
        # changes the g0 terms by at most 2e-4 (VALIDATION.md, g0 against exact answers).
        pml=PMLSpec(regions=("pml",), radius=AIR_RADIUS, optical_strength=1j),
        nominal={"optics": exact_frequency},
        zones={"si": settings["size_in_sphere"], "air": settings["size_elsewhere"], "pml": settings["size_elsewhere"]},
        name="Mie sphere octant",
    )
    model = structure.mesh(MESH_PRESET[level], quiet=True)
    order = settings["order"]
    modes = optics.solve(
        model,
        near=exact_frequency,
        n_modes=6,
        symmetry=G0_CLASS[polarization],
        order=order,
        quiet=True,
        backend=backend,
    ).select(window=(0.995 * exact_frequency, 1.005 * exact_frequency))

    solid = model.mesh.Materials("si")
    dilation = GridFunction(FESpace([H1(model.mesh, order=order, complex=True, definedon=solid)] * 3))
    for component, value in zip(dilation.components, (x, y, z)):
        component.Set(value, definedon=solid)
    coupling = Coupling(model, order, max(3 * order, 2 * order + 1), 2 * order + 2, backend=backend)
    extended = coupling.extension.extend(CF(tuple(dilation.components)))  # the dilation continued into the air
    shifts = [coupling.shifts(m.field, coupling.prepare_optical(m), dilation.components, extended) for m in modes]
    mean = {name: float(np.mean([s[name].real for s in shifts])) for name in shifts[0]} if shifts else {}

    name = f"{polarization}_{angular_number}"
    report = BenchmarkReport("mie_sphere g0", level)
    report.comparisons = [
        Comparison(f"{name} modes found", len(modes), 3, 0.0, "3 of the 2L + 1 in this class"),
        Comparison(
            f"{name} moving boundary, volume (dω/ω)",
            mean.get("moving_boundary", np.nan),
            -1.0,
            tolerance,
            "exact: dilation",
        ),
        Comparison(
            f"{name} moving boundary, surface (dω/ω)",
            mean.get("moving_boundary_surface", np.nan),
            -1.0,
            tolerance,
            "exact: dilation",
        ),
        Comparison(
            f"{name} photoelastic (dω/ω)",
            mean.get("photoelastic", np.nan),
            photoelastic_exact,
            tolerance,
            "exact: d(Mie root)/dε",
        ),
    ]
    report.notes = {"elements": model.mesh.ne, "symmetry class": G0_CLASS[polarization]}
    return report


# ------------------------------------------------------------------------- the complex coupling against exact answers

CORE_RADIUS = 0.35  # µm: the silicon core of the coated sphere of run_g0_coated
# The shell of the coated sphere: silica-like, ε = 2.1, with fused silica's photoelastic constants (p11, p12) as an
# isotropic test input; only the optics and these two constants enter the checks.
SHELL_PERMITTIVITY = 2.1
SHELL_PHOTOELASTIC = (0.121, 0.270)
COATED_SEARCH_END = 12.0  # µm⁻¹: coated_resonance looks for a resonance with Re k from SEARCH_START to here


def modes_in_class(angular_number: int) -> int:
    """How many of the 2L + 1 modes of a multiplet the octant's class G0_CLASS holds: (L + 1) // 2, for an odd L.

    Parameters
    ----------
    angular_number : int
        The angular number L.

    Returns
    -------
    int
        The number of modes that `run_g0_complex` and `run_g0_coated` must find: 2, 3 and 4 for L = 3, 5 and 7
        (their solves).

    Raises
    ------
    ValueError
        For an even L, or one below 1: the count holds for an odd L, and the complex-coupling runs have no class
        set up for an even one.
    """
    if angular_number < 1 or angular_number % 2 == 0:
        raise ValueError(
            f"The complex-coupling runs of the Mie sphere take an odd angular number (3, 5, 7, ...), not "
            f"{angular_number}: the octant's symmetry class (G0_CLASS) and the number of modes to find in it are "
            f"those of an odd one."
        )
    return (angular_number + 1) // 2


def shell_material() -> Material:
    """The material of the coated sphere's shell (SHELL_PERMITTIVITY, SHELL_PHOTOELASTIC, silica's E, ν, ρ).

    Returns
    -------
    Material
        An isotropic material.
    """
    from ..materials import Isotropic

    return Isotropic(
        "silica-like shell",
        permittivity=SHELL_PERMITTIVITY,
        E=73e9,
        nu=0.17,
        rho=2200.0,
        photoelastic=SHELL_PHOTOELASTIC,
    )


def coated_wavenumber(
    core_permittivity: float,
    shell_permittivity: float,
    angular_number: int,
    polarization: str,
    guess: complex,
    core_radius: float = CORE_RADIUS,
    radius: float = SPHERE_RADIUS,
) -> complex:
    """Complex wavenumber k (µm⁻¹) of the resonance nearest `guess` of a coated sphere in vacuum.

    The core has the radius a, and the shell reaches from a to b. In a layer of index n the radial function is
    z(r) = A j_L(n k r) + B y_L(n k r): j_L alone in the core, the outgoing h = h_L⁽¹⁾ outside. Across a face z and
    (r z)' are continuous for TE, ε z and (r z)' for TM. With the shell's A and B from its face with the core, the
    condition at the outer face is::

        p z(b) (r h)'(b) - h(b) (r z)'(b) = 0,    z the shell's,  p = 1 (TE) or the shell's ε (TM)

    With the shell's ε equal to the core's it is the condition of `exact_wavenumber` for a sphere of radius b, and
    the two roots agree to 1e-15.

    Parameters
    ----------
    core_permittivity, shell_permittivity : float
        The relative permittivities of the core and the shell.
    angular_number : int
        The angular number L.
    polarization : {"TE", "TM"}
        The polarization.
    guess : complex
        Where the search for the root starts, in µm⁻¹.
    core_radius : float, default CORE_RADIUS
        The radius a of the core, in µm.
    radius : float, default SPHERE_RADIUS
        The outer radius b of the shell, in µm.

    Returns
    -------
    complex
        The wavenumber k, in µm⁻¹.

    Raises
    ------
    RootNotFound
        If the search ends where the condition does not hold (its two sides differ by more than ROOT_RESIDUAL of
        their sizes).
    """
    return _resonance_near(
        guess, angular_number, polarization, (core_permittivity, shell_permittivity), (core_radius, radius)
    )


def coated_resonance(angular_number: int, polarization: str) -> complex:
    """The lowest-frequency resonance of the coated sphere with 2 < Re k < 12 µm⁻¹ and Q > 20.

    Parameters
    ----------
    angular_number : int
        The angular number L.
    polarization : {"TE", "TM"}
        The polarization.

    Returns
    -------
    complex
        Its wavenumber k, in µm⁻¹.

    Raises
    ------
    RuntimeError
        If no such resonance is found: the searches that reach no root do not count. TM_10 has none below
        12 µm⁻¹, nor has any L from 11 on.
    """
    k = _lowest_resonance(
        (Silicon().permittivity, SHELL_PERMITTIVITY),
        (CORE_RADIUS, SPHERE_RADIUS),
        angular_number,
        polarization,
        COATED_SEARCH_END,
        np.inf,
        20.0,
    )
    if k is None:
        raise RuntimeError(
            f"No {polarization} resonance of angular number {angular_number} of the coated sphere with "
            f"{SEARCH_START:g} < Re k < {COATED_SEARCH_END:g} µm⁻¹ and Q > 20: it is outside that range (the "
            f"resonances rise with the angular number: TM_10 and every L from 11 on are above it) or too lossy."
        )
    return k


def coated_shifts(angular_number: int, polarization: str) -> dict[str, complex]:
    """The exact shifts dω̃/ω̃ of the coated sphere's resonance (`coated_resonance`) that `run_g0_coated` compares.

    Each is a derivative of the exact root k (`coated_wavenumber`), by a central difference, over k. The core has
    the radius a = CORE_RADIUS, the shell reaches to b = SPHERE_RADIUS.

    Parameters
    ----------
    angular_number : int
        The angular number L.
    polarization : {"TE", "TM"}
        The polarization.

    Returns
    -------
    dict of str to complex
        Under ``"outer"`` b (dk/db) / k, the outer face moving out by b; under ``"interface"`` a (dk/da) / k, the
        face between core and shell moving out by a (the two add up to the dilation's -1); under ``"pe_shell"``
        and ``"pe_core"`` Δε (dk/dε) / k of that layer, with its Δε = -ε² (p11 + 2 p12) of a dilation u = r.
    """
    silicon = Silicon()
    eps_core, eps_shell = silicon.permittivity, SHELL_PERMITTIVITY
    a, b = CORE_RADIUS, SPHERE_RADIUS
    k = coated_resonance(angular_number, polarization)

    def root_with(core_permittivity=eps_core, shell_permittivity=eps_shell, core_radius=a, radius=b):
        return coated_wavenumber(
            core_permittivity,
            shell_permittivity,
            angular_number,
            polarization,
            k,
            core_radius=core_radius,
            radius=radius,
        )

    p = silicon.photoelastic_set
    core_change = -(eps_core**2) * (p.p11 + 2 * p.p12)
    shell_change = -(eps_shell**2) * (SHELL_PHOTOELASTIC[0] + 2 * SHELL_PHOTOELASTIC[1])
    return {
        "outer": _relative_derivative(lambda v: root_with(radius=v), b, k),
        "interface": _relative_derivative(lambda v: root_with(core_radius=v), a, k),
        "pe_shell": shell_change
        / eps_shell
        * _relative_derivative(lambda v: root_with(shell_permittivity=v), eps_shell, k),
        "pe_core": core_change / eps_core * _relative_derivative(lambda v: root_with(core_permittivity=v), eps_core, k),
    }


def octant_model(
    level: str = "smoke",
    angular_number: int = 5,
    polarization: str = "TM",
    octant_settings: OctantSettings | None = None,
) -> Model:
    """The meshed octant of the sphere that `run_g0_complex` solves: also what its memory is predicted from.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        The element sizes and the mesh preset, as for `run_g0_complex`.
    angular_number : int, default 5
        The angular number L of the resonance (odd), whose exact frequency is the structure's nominal one.
    polarization : {"TE", "TM"}, default "TM"
        Its polarization.
    octant_settings : OctantSettings, optional
        The PML and the mesh that replace the level's.

    Returns
    -------
    Model
        The octant, meshed.

    Raises
    ------
    ValueError
        For an even L (`modes_in_class`), before anything is meshed.
    """
    modes_in_class(angular_number)
    octant_settings = octant_settings or OctantSettings()
    silicon, _, frequency = exact_resonance(angular_number, polarization)
    structure = octant_structure(level, silicon, frequency.real, octant_settings=octant_settings)
    return structure.mesh(octant_settings.resolved(level)["mesh_preset"], quiet=True)


def coated_octant_model(
    level: str = "smoke",
    angular_number: int = 5,
    polarization: str = "TM",
    octant_settings: OctantSettings | None = None,
) -> Model:
    """The meshed octant of the coated sphere that `run_g0_coated` solves: also what its memory is predicted from.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        The element sizes and the mesh preset, as for `run_g0_complex`.
    angular_number : int, default 5
        The angular number L of the resonance (odd), whose exact frequency is the structure's nominal one.
    polarization : {"TE", "TM"}, default "TM"
        Its polarization.
    octant_settings : OctantSettings, optional
        The PML and the mesh that replace the level's.

    Returns
    -------
    Model
        The octant, meshed: a silicon core of radius CORE_RADIUS in the shell of `shell_material`.

    Raises
    ------
    ValueError
        For an even L (`modes_in_class`), before anything is meshed.
    """
    modes_in_class(angular_number)
    octant_settings = octant_settings or OctantSettings()
    frequency = units.optical_frequency(coated_resonance(angular_number, polarization) ** 2)
    structure = octant_structure(
        level,
        Silicon(),
        frequency.real,
        shell_material=shell_material(),
        core_radius=CORE_RADIUS,
        octant_settings=octant_settings,
    )
    return structure.mesh(octant_settings.resolved(level)["mesh_preset"], quiet=True)


def _kappa_ratio(omega: complex, shift: complex) -> float:
    """dκ/κ of a complex shift dω̃/ω̃ = `shift` of a mode of complex angular frequency ω̃ = `omega` (κ = -2 Im ω̃)."""
    return float((omega * shift).imag / omega.imag)


def _octant_modes(model: Model, frequency: float, polarization: str, order: int, backend: str) -> ModeSet:
    """The modes of the octant's class G0_CLASS within 0.5% of `frequency`."""
    from ..physics import optics

    # q_min=0: the window alone selects (the coated TM_3 has Q 47, below the default's DEFAULT_Q_MIN)
    return optics.solve(
        model,
        near=frequency,
        n_modes=6,
        symmetry=G0_CLASS[polarization],
        order=order,
        q_min=0,
        quiet=True,
        backend=backend,
    ).select(window=(0.995 * frequency, 1.005 * frequency))


def _displacement(model: Model, order: int, values: Mapping[str, Sequence[CoefficientFunction]]) -> GridFunction:
    """A displacement of the solids: an H1 field per component, from `values` region by region.

    Set in one go through a MaterialCF: ``Set(..., definedon=region)`` region after region would zero the regions
    set before (NGSolve's Set writes every unknown of the field).
    """
    from ngsolve import H1, FESpace, GridFunction

    mesh = model.mesh
    solids = mesh.Materials("|".join(values))
    field = GridFunction(FESpace([H1(mesh, order=order, complex=True, definedon=solids)] * 3))
    for index, component in enumerate(field.components):
        component.Set(mesh.MaterialCF({r: v[index] for r, v in values.items()}, default=0), definedon=solids)
    return field


def _complex_shifts(
    model: Model,
    order: int,
    modes: ModeSet,
    displacements: Mapping[str, GridFunction],
    motions: Mapping[str, tuple[str, Sequence[str] | None]],
    backend: str,
) -> dict[str, list[tuple[complex, dict[str, complex]]]]:
    """For each motion: (ω̃, the complex shifts of `Coupling.qnm_shifts`) of every mode.

    `displacements` are the displacements of the solids (`_displacement`) by name; each is continued into the air
    once. `motions` maps a name to (the name of its displacement, the photoelastic regions or None for all), so
    two motions can count the photoelastic term of one displacement in different regions. The second of them takes
    the shape-derivative integral of the first, which does not depend on the regions; its surface integral is
    done again (`Coupling.qnm_shifts` has no call for the photoelastic term alone).
    """
    from ngsolve import CF

    from ..physics.optomechanics.g0 import Coupling
    from ..physics.problem import pml_set

    coupling = Coupling(model, order, max(3 * order, 2 * order + 1), 2 * order + 2, backend=backend)
    try:
        result = {name: [] for name in motions}
        volumes = {}  # (displacement, mode): the shape-derivative integral
        with pml_set(model.mesh, model.pml("optics")):
            extended = {
                name: coupling.extension.extend(CF(tuple(displacement.components)))
                for name, displacement in displacements.items()
            }
            for name, (displacement, regions) in motions.items():
                for index, mode in enumerate(modes):
                    prepared = coupling.prepared(mode)
                    shifts = coupling.qnm_shifts(
                        mode.field,
                        prepared,
                        displacements[displacement].components,
                        extended[displacement],
                        photoelastic_regions=regions,
                        volume=volumes.get((displacement, index)),
                    )
                    # qnm_shifts gives the integral only in its volume term, integral / denominator / (2 k²)
                    volumes[displacement, index] = (
                        shifts["moving_boundary_qnm"] * prepared["denominator"] * (2 * prepared["k2"])
                    )
                    result[name].append((2 * np.pi * complex(mode.frequency), shifts))
    finally:
        coupling.close()
    return result


def _complex_report(
    case: str,
    level: str,
    name: str,
    angular_number: int,
    model: Model,
    modes: ModeSet,
    exact_frequency: complex,
    quality_source: str,
    rows: Mapping[str, list[tuple[complex, dict[str, complex]]]],
    compared: Sequence[tuple[str, str, str, complex, str]],
) -> BenchmarkReport:
    """The report of a complex-coupling run: the modes found, Q, and Re dω̃/ω̃ and dκ/κ of each compared term.

    `compared` lists (label, motion in `rows`, term of `Coupling.qnm_shifts`, exact dω̃/ω̃, its source). Each term is
    the
    mean over the modes, against the exact value; dκ/κ with the mode's own κ, the exact one with the exact κ.

    Re dω̃/ω̃ is compared by its absolute error per unit of the motion (a dilation's is -1), within the tolerance
    g0_shift_abs_tol: moving one face of the coated sphere shifts it by a few percent of that only, which a relative
    tolerance would make too strict. dκ/κ is compared by its relative error.

    ``report.results`` holds the compared numbers by name (the Returns of `run_g0_complex`).
    """
    from ..mesh.measurements import pml_attenuation

    tolerances = references("mie_sphere")[level]
    exact_omega = 2 * np.pi * complex(exact_frequency)
    quality = float(np.mean([m.Q for m in modes]))
    exact_quality = float(units.quality_factor(exact_frequency))
    report = BenchmarkReport(case, level)
    report.comparisons = [
        Comparison(f"{name} modes found", len(modes), modes_in_class(angular_number), 0.0, "in this class"),
        Comparison(f"{name} Q", quality, exact_quality, tolerances["quality_factor_rel_tol"], quality_source),
    ]
    terms = {}
    for label, motion, key, exact_shift, source in compared:
        shift = np.mean([shifts[key] for _, shifts in rows[motion]])
        kappa = float(np.mean([_kappa_ratio(omega, shifts[key]) for omega, shifts in rows[motion]]))
        exact_kappa = _kappa_ratio(exact_omega, exact_shift)
        surface = key == "moving_boundary_surface_qnm"
        report.comparisons += [
            Comparison(
                f"{name} {label}, Re dω̃/ω̃ - exact ({exact_shift.real:+.5f})",
                float(shift.real - exact_shift.real),
                0.0,
                tolerances["g0_shift_abs_tol"],
                source,
            ),
            Comparison(
                f"{name} {label}, dκ/κ",
                kappa,
                exact_kappa,
                tolerances["g0_kappa_surface_rel_tol" if surface else "g0_kappa_rel_tol"],
                source,
            ),
        ]
        terms[motion, key] = dict(
            shift=complex(shift), exact_shift=complex(exact_shift), kappa_ratio=kappa, exact_kappa_ratio=exact_kappa
        )
    report.results = dict(
        modes_found=len(modes),
        quality_factor=quality,
        exact_quality_factor=exact_quality,
        pml_attenuation=pml_attenuation(model, "optics", float(exact_frequency.real)),
        terms=terms,
    )
    return report


def run_g0_complex(
    level: str = "smoke",
    angular_number: int = 5,
    polarization: str = "TM",
    backend: str = "auto",
    octant_settings: OctantSettings | None = None,
) -> BenchmarkReport:
    """The complex coupling of the sphere under a dilation u = r, against exact answers.

    The dilation shifts every mode by exactly dω̃/ω̃ = -1, a real number, so its κ changes as its frequency:
    dκ/κ = -1. This checks the imaginary part of the moving-boundary term (both forms), which on the mesh is not 0,
    and its scaling by the complex ω̃. The photoelastic term in its unconjugated form, over xᵀ M x, against the
    derivative of the exact root in ε (`photoelastic_shift`), a complex number. dκ/κ is measured with the mode's own
    κ, the exact one with the exact κ, and Q is compared too. The octant (`octant_model`) with the PML of `run`,
    1.0 µm thick, unless `octant_settings` gives another.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        The element order and sizes, as for `run`, and the mesh preset of the octant ("smoke", or "medium" at
        "full"). Also the tolerances.
    angular_number : int, default 5
        The angular number L, odd: the class G0_CLASS holds (L + 1) // 2 of the 2L + 1 modes (`modes_in_class`).
    polarization : {"TE", "TM"}, default "TM"
        Its polarization.
    backend : str, default "auto"
        The direct solver: ``"auto"`` or one of ``linalg.direct.BACKENDS``.
    octant_settings : OctantSettings, optional
        The PML and the mesh that replace the level's (the convergence study of g_κ); the tolerances stay the
        level's.

    Returns
    -------
    BenchmarkReport
        Q, and for the moving boundary (volume and surface form) and the photoelastic term Re dω̃/ω̃ (its absolute
        error) and dκ/κ, the means over the modes found, against the exact values. Its ``results`` hold the same
        numbers by name: ``"modes_found"``, ``"quality_factor"`` and ``"exact_quality_factor"``,
        ``"pml_attenuation"`` (2 k Im(α) d of the PML, ``mesh.measurements.pml_attenuation``) and ``"terms"``, which
        maps (motion, term of ``Coupling.qnm_shifts``), here ``("dilation", "moving_boundary_qnm")``,
        ``("dilation", "moving_boundary_surface_qnm")`` and ``("dilation", "photoelastic_qnm")``, to a dict with
        ``"shift"`` and ``"exact_shift"`` (dω̃/ω̃, complex), ``"kappa_ratio"`` and ``"exact_kappa_ratio"`` (dκ/κ).

    Raises
    ------
    ValueError
        For an even L (`modes_in_class`), before anything is meshed.
    """
    from ngsolve import x, y, z

    modes_in_class(angular_number)
    octant_settings = octant_settings or OctantSettings()
    _, _, exact_frequency = exact_resonance(angular_number, polarization)
    photoelastic = photoelastic_shift(angular_number, polarization)

    model = octant_model(level, angular_number, polarization, octant_settings)
    order = octant_settings.resolved(level)["order"]
    modes = _octant_modes(model, exact_frequency.real, polarization, order, backend)
    dilation = _displacement(model, order, {"si": (x, y, z)})
    rows = _complex_shifts(model, order, modes, {"dilation": dilation}, {"dilation": ("dilation", None)}, backend)

    source = "exact: dilation"
    report = _complex_report(
        "mie_sphere g0, complex",
        level,
        f"{polarization}_{angular_number}",
        angular_number,
        model,
        modes,
        exact_frequency,
        "exact Mie root",
        rows,
        [
            ("MB volume", "dilation", "moving_boundary_qnm", -1.0 + 0j, source),
            ("MB surface (E·E)", "dilation", "moving_boundary_surface_qnm", -1.0 + 0j, source),
            ("PE (E·E)", "dilation", "photoelastic_qnm", photoelastic, "exact: d(Mie root)/dε"),
        ],
    )
    report.notes = {
        "elements": model.mesh.ne,
        "symmetry class": G0_CLASS[polarization],
        "exact Q": f"{float(units.quality_factor(exact_frequency)):.1f}",
        "exact PE dω̃/ω̃": f"{photoelastic:.6f}",
        **octant_settings.changed(),
    }
    return report


def run_g0_coated(
    level: str = "smoke",
    angular_number: int = 5,
    polarization: str = "TM",
    backend: str = "auto",
    octant_settings: OctantSettings | None = None,
) -> BenchmarkReport:
    """The complex coupling of a coated sphere, one face moving, against exact answers.

    A silicon core of radius a = CORE_RADIUS in a shell of ε = SHELL_PERMITTIVITY out to b = SPHERE_RADIUS. Unlike the
    dilation (`run_g0_complex`), moving one face changes the shape, and the exact dω̃/ω̃ is complex (`coated_shifts`):

    * outer face: u = r̂ b (r - a)/(b - a) in the shell, 0 in the core; dω̃/ω̃ = b (dk/db) / k.
    * interface: u = r in the core, r̂ a (b - r)/(b - a) in the shell; dω̃/ω̃ = a (dk/da) / k (a face between two
      dielectrics, ε 12.1 and 2.1).
    * photoelastic, under the dilation u = r: of the shell alone and of the core alone, Δε = -ε² (p11 + 2 p12);
      dω̃/ω̃ = Δε (dk/dε) / k.

    The derivatives of the exact root by central differences. The octant (`coated_octant_model`) with the PML of
    `run`, unless `octant_settings` gives another.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        As for `run_g0_complex`.
    angular_number : int, default 5
        The angular number L, odd (`modes_in_class`); 3 to 9 have a resonance in the range of `coated_resonance`.
    polarization : {"TE", "TM"}, default "TM"
        Its polarization.
    backend : str, default "auto"
        The direct solver: ``"auto"`` or one of ``linalg.direct.BACKENDS``.
    octant_settings : OctantSettings, optional
        The PML and the mesh that replace the level's; the tolerances stay the level's.

    Returns
    -------
    BenchmarkReport
        Q, and for each motion Re dω̃/ω̃ (its absolute error) and dκ/κ, the means over the modes found, against the
        exact values. Its ``results`` are those of `run_g0_complex`, the ``"terms"`` by the motions ``"outer"``,
        ``"interface"``, ``"pe_shell"`` and ``"pe_core"``.

    Raises
    ------
    ValueError
        For an even L (`modes_in_class`), before anything is meshed.
    RuntimeError
        If the coated sphere has no resonance of this L and polarization in the range of `coated_resonance`.
    """
    from ngsolve import sqrt, x, y, z

    modes_in_class(angular_number)
    octant_settings = octant_settings or OctantSettings()
    a, b = CORE_RADIUS, SPHERE_RADIUS
    k = coated_resonance(angular_number, polarization)
    exact_frequency = units.optical_frequency(k**2)
    exact = coated_shifts(angular_number, polarization)

    model = coated_octant_model(level, angular_number, polarization, octant_settings)
    order = octant_settings.resolved(level)["order"]
    modes = _octant_modes(model, exact_frequency.real, polarization, order, backend)
    r = sqrt(x * x + y * y + z * z)
    zero = (0, 0, 0)
    displacements = {
        "outer": _displacement(
            model, order, {"si": zero, "shell": tuple(c / r * b * (r - a) / (b - a) for c in (x, y, z))}
        ),
        "interface": _displacement(
            model, order, {"si": (x, y, z), "shell": tuple(c / r * a * (b - r) / (b - a) for c in (x, y, z))}
        ),
        "dilation": _displacement(model, order, {"si": (x, y, z), "shell": (x, y, z)}),
    }
    motions = {
        "outer": ("outer", None),
        "interface": ("interface", None),
        "pe_shell": ("dilation", ["shell"]),
        "pe_core": ("dilation", ["si"]),
    }
    rows = _complex_shifts(model, order, modes, displacements, motions, backend)

    source = "exact: layered Mie root"
    compared = [  # label, motion, term of Coupling.qnm_shifts
        ("MB outer face, volume", "outer", "moving_boundary_qnm"),
        ("MB outer face, surface (E·E)", "outer", "moving_boundary_surface_qnm"),
        ("MB interface, volume", "interface", "moving_boundary_qnm"),
        ("MB interface, surface (E·E)", "interface", "moving_boundary_surface_qnm"),
        ("PE shell (E·E)", "pe_shell", "photoelastic_qnm"),
        ("PE core (E·E)", "pe_core", "photoelastic_qnm"),
    ]
    report = _complex_report(
        "mie_sphere g0, coated, complex",
        level,
        f"coated {polarization}_{angular_number}",
        angular_number,
        model,
        modes,
        exact_frequency,
        source,
        rows,
        [(label, motion, key, exact[motion], source) for label, motion, key in compared],
    )
    report.notes = {
        "elements": model.mesh.ne,
        "symmetry class": G0_CLASS[polarization],
        "exact k (µm⁻¹)": f"{k:.6f}",
        "exact Q": f"{float(units.quality_factor(exact_frequency)):.1f}",
        **{f"exact dω̃/ω̃, {key}": f"{value:.6f}" for key, value in exact.items()},
        **octant_settings.changed(),
    }
    return report


# ------------------------------------------------------------------------------------------- driven problems

DIPOLE_FREQUENCIES = (200e12, 300e12, 400e12)  # Hz: λ = 1.5, 1.0 and 0.75 µm in the air ball of radius 1 µm
DIPOLE_WIDTH = 0.05  # µm: the Gaussian of the current element
DIPOLE_CLASS = {"x": "pmc", "y": "pmc", "z": "pec"}  # E_z even about every plane: a z current at the centre
DRIVEN_SOURCE = dict(position=(0.2, 0.25, 0.3), moment=(0, 1e-12, 0), width=0.05)  # inside the sphere, tangential


def dipole_power(frequency: ArrayLike, moment: complex, width: float) -> float | NDArray[np.floating]:
    """The power a Gaussian current element radiates in free space.

    It is ``Z0 k² |I·l|² / (12π)`` times the Gaussian's form factor exp(-k² w²) (``driven.current_element``).

    Parameters
    ----------
    frequency : float or array_like of float
        The frequency, in Hz.
    moment : complex
        The moment I·l of the element, in A·m.
    width : float
        The width w of the Gaussian, in µm.

    Returns
    -------
    float or ndarray of float
        The power, in W.
    """
    k = 2 * np.pi * np.asarray(frequency) / units.SPEED_OF_LIGHT  # m⁻¹
    return units.VACUUM_IMPEDANCE * k**2 * abs(moment) ** 2 / (12 * np.pi) * np.exp(-((k * width * 1e-6) ** 2))


def run_dipole(level: str = "smoke", backend: str = "auto") -> BenchmarkReport:
    """The driven solve against an exact answer: the power of a current element in free space.

    A current element at the centre of the sphere's model with air in place of silicon radiates the power of a
    dipole in free space (`dipole_power`). Checks the source's units and sign, and that the PML absorbs what is
    radiated.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        The element order and sizes, as for `run` (the mesh preset is "smoke" at both levels), and the tolerance.
    backend : str, default "auto"
        The direct solver: ``"auto"`` or one of ``linalg.direct.BACKENDS``.

    Returns
    -------
    BenchmarkReport
        The radiated power at 200, 300 and 400 THz against the exact one.
    """
    from ..solve import driven

    tolerance = references("mie_sphere")[level]["dipole_power_rel_tol"]
    model = octant_structure(level, Vacuum(), DIPOLE_FREQUENCIES[1]).mesh("smoke", quiet=True)
    moment = 1e-12
    source = driven.current_element((0, 0, 0), (0, 0, moment), DIPOLE_WIDTH)
    response = driven.solve(
        model, source, DIPOLE_FREQUENCIES, DIPOLE_CLASS, LEVELS[level]["order"], quiet=True, backend=backend
    )
    report = BenchmarkReport("mie_sphere dipole", level)
    report.comparisons = [
        Comparison(f"power at {f / 1e12:.0f} THz (W)", p, dipole_power(f, moment, DIPOLE_WIDTH), tolerance, "exact")
        for f, p in zip(DIPOLE_FREQUENCIES, response.power())
    ]
    report.notes = {
        "free DOF": len(response.free_dofs),
        "largest residual": f"{response.residuals.max():.1e}",
        "symmetry class": DIPOLE_CLASS,
    }
    return report


def run_driven(
    level: str = "smoke", angular_number: int = 5, polarization: str = "TE", samples: int = 13, backend: str = "auto"
) -> BenchmarkReport:
    """The driven response of the sphere across a resonance, decomposed by AAA and onto its eigenmodes.

    Its poles and residues are found by AAA (``modal.aaa``), and its coefficients on the eigenmodes by
    ``modal.project``.

    One octant, in the class G0_CLASS of the multiplet (3 of its 2L + 1 modes), driven by a current element inside
    the sphere, at `samples` frequencies within 4 linewidths of the exact resonance. AAA must find each of the 3
    modes as a pole: their mean frequency and Q against the exact Mie root, each against its eigenvalue (the same
    discrete problem: to the solvers' accuracy), and its mode shape against the eigenmode. The coefficients on the
    modes must equal x_nᵀ b / (λ_n - λ) (the identity of phofo_sim/solve/modal).

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        The element order and sizes, as for `run` (the mesh preset is "smoke" at both levels), and the tolerances.
    angular_number : int, default 5
        The angular number L of the resonance.
    polarization : {"TE", "TM"}, default "TE"
        Its polarization.
    samples : int, default 13
        The number of driven frequencies.
    backend : str, default "auto"
        The direct solver of the driven solves: ``"auto"`` or one of ``linalg.direct.BACKENDS``.

    Returns
    -------
    BenchmarkReport
        The comparisons of the poles, the mode shapes and the coefficients, as described above.
    """
    from ..physics import optics
    from ..solve import driven, modal

    tolerances = references("mie_sphere")[level]
    order = LEVELS[level]["order"]
    silicon, _, exact = exact_resonance(angular_number, polarization)
    model = octant_structure(level, silicon, exact.real).mesh("smoke", quiet=True)
    symmetry = G0_CLASS[polarization]
    modes = optics.solve(model, near=exact.real, n_modes=6, symmetry=symmetry, order=order, quiet=True)
    multiplet = modes.select(window=(0.995 * exact.real, 1.005 * exact.real))
    linewidth = exact.real / units.quality_factor(exact)
    frequencies = exact.real + linewidth * np.linspace(-4, 4, samples)
    source = driven.current_element(**DRIVEN_SOURCE)
    response = driven.solve(model, source, frequencies, symmetry, order, quiet=True, backend=backend)
    resonances = modal.aaa(response)
    found = resonances.compare(multiplet)
    poles = resonances.frequencies[[match.pole for match in found]]
    projection = modal.project(response, multiplet)
    # the closest two modes of the multiplet, in linewidths: a pole's error mixes their mode shapes by its ratio to
    # the splitting, and 1 - |x̃ᵀ M x| is half that ratio squared
    f = [complex(mode.frequency) for mode in multiplet]
    closest = min(abs(a - b) * units.quality_factor(a) / abs(a) for i, a in enumerate(f) for b in f[i + 1 :])

    name = f"{polarization}_{angular_number}"
    report = BenchmarkReport("mie_sphere driven", level)
    report.comparisons = [
        Comparison(f"{name} modes in the class", len(multiplet), 3, 0.0, "3 of the 2L + 1"),
        Comparison(f"{name} poles found, one per mode", len({m.pole for m in found}), len(multiplet), 0.0, "AAA"),
        Comparison(
            f"{name} AAA frequency (Hz), mean of the poles",
            float(poles.real.mean()),
            float(exact.real),
            tolerances["frequency_rel_tol"],
            "exact Mie root",
        ),
        Comparison(
            f"{name} AAA quality factor, mean of the poles",
            float(np.mean(units.quality_factor(poles))),
            float(units.quality_factor(exact)),
            tolerances["quality_factor_rel_tol"],
            "exact Mie root",
        ),
        Comparison(
            "AAA poles against the eigenvalues, largest |Δλ| / |λ|",
            max(match.eigenvalue_error for match in found),
            0.0,
            tolerances["aaa_eigenvalue_abs_tol"],
            "eigensolve",
        ),
        Comparison(
            "AAA mode shapes against the eigenmodes, largest 1 - |x̃ᵀ M x|",
            max(abs(match.shape_error) for match in found),
            0.0,
            tolerances["aaa_mode_shape_abs_tol"],
            "eigensolve",
        ),
        Comparison(
            "coefficients against x_nᵀ b / (λ_n - λ), largest relative difference",
            projection.identity_error,
            0.0,
            tolerances["projection_abs_tol"],
            "identity",
        ),
    ]
    report.notes = {
        "free DOF": len(response.free_dofs),
        "AAA support points": len(resonances.fit.support),
        "AAA error": f"{resonances.fit.error:.1e}",
        "closest two modes of the multiplet": f"1/{1 / closest:.0f} of the linewidth apart",
        "largest residual": f"{response.residuals.max():.1e}",
        "energy not in the 3 modes at the resonance": f"{projection.remainder.min():.1e}",
    }
    return report


# ------------------------------------------------------------------------ the complex mode volume (optics.ModeVolume)

MODE_VOLUME_CLASS = G0_CLASS["TE"]  # E_y on the z axis: the class of the TE modes with a field at the pole
MODE_VOLUME_POINTS = (0.3, 0.45, 0.55, 0.7, 0.9)  # µm along z: in the sphere, near its face, in the air


def exact_inverse_volume(angular_number: int, z: float) -> complex:
    """The exact 1/Ṽ of the sphere's TE_L resonance on the z axis, for a dipole along y, in µm⁻³.

    A TE mode is E = f(r) X_Lm(θ, φ), X a vector spherical harmonic (real, so that ∫ X·X dΩ = 1 unconjugated), with
    f = j_L(n k r) in the sphere and j_L(n k R) h_L(k r) / h_L(k R) outside. Its norm N follows from the derivative
    of the exact root in ε (first-order perturbation theory, exact for a derivative):
    ∫_sphere ε E·E / N = -2 (ε / k) dk/dε, with ∫_sphere ε E·E = ε ∫₀ᴿ j_L(n k r)² r² dr (in closed form). At the
    pole only the two harmonics of m = ±1 have a field, along x and y, and of the 2L + 1 modes of the multiplet the
    sum Σ (X·ŷ)² = (2L + 1) / (8π): 1/Ṽ of the one mode that holds that field, or the sum over the modes of a
    symmetry class that the mesh has mixed (`run_mode_volume`). So::

        1/Ṽ(z ẑ, ŷ) = ε(z) f(z)² (2L + 1) / (8π) / N.

    Parameters
    ----------
    angular_number : int
        The angular number L.
    z : float
        The point (0, 0, z), in µm, z > 0.

    Returns
    -------
    complex
        1/Ṽ, in µm⁻³.
    """
    L = angular_number
    silicon, k, _ = exact_resonance(L, "TE")
    eps = silicon.permittivity
    share = -2 * _relative_derivative(lambda e: exact_wavenumber(e, L, "TE", k), eps, k)  # ∫_sphere ε E·E / N
    inside = np.sqrt(eps) * k
    radial = (
        SPHERE_RADIUS**3
        / 2
        * (
            spherical_jn(L, inside * SPHERE_RADIUS) ** 2
            - spherical_jn(L - 1, inside * SPHERE_RADIUS) * spherical_jn(L + 1, inside * SPHERE_RADIUS)
        )
    )  # ∫₀ᴿ j_L(n k r)² r² dr
    norm = eps * radial / share
    if z <= SPHERE_RADIUS:
        field, permittivity = spherical_jn(L, inside * z), eps
    else:
        h = _radial("h", L, k * z)[0] / _radial("h", L, k * SPHERE_RADIUS)[0]
        field, permittivity = spherical_jn(L, inside * SPHERE_RADIUS) * h, 1.0
    return complex(permittivity * field**2 * (2 * L + 1) / (8 * np.pi) / norm)


def run_mode_volume(
    level: str = "smoke",
    angular_number: int = 5,
    backend: str = "auto",
    octant_settings: OctantSettings | None = None,
) -> BenchmarkReport:
    """The complex mode volume Ṽ of the sphere's TE_L resonance against the exact one (`exact_inverse_volume`).

    On the octant (`octant_model`), in the class MODE_VOLUME_CLASS, at MODE_VOLUME_POINTS on the z axis for a
    dipole along y: 1/Ṽ summed over the modes of the multiplet found in the class (the mesh mixes the degenerate
    modes; the sum does not depend on how, `exact_inverse_volume`), its relative error and its phase against the
    exact. And the share of each mode's norm N in the sphere, ∫_sphere ε E·E / N, against -2 (ε/k) dk/dε of the
    exact root.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        The element order and sizes and the mesh preset, as for `run_g0_complex`; also the tolerances.
    angular_number : int, default 5
        The angular number L (odd).
    backend : str, default "auto"
        The direct solver: ``"auto"`` or one of ``linalg.direct.BACKENDS``.
    octant_settings : OctantSettings, optional
        The PML and the mesh that replace the level's (the tolerances stay the level's).

    Returns
    -------
    BenchmarkReport
        The modes found, the share of N in the sphere and, at each point, ``|1/Ṽ / exact - 1|`` and
        ``arg(1/Ṽ / exact)``. Its ``results`` hold ``"inverse"`` and ``"exact_inverse"`` (arrays over the points),
        ``"points"`` and ``"share"`` and ``"exact_share"``.

    Raises
    ------
    ValueError
        For an even L (`modes_in_class`), before anything is meshed.
    """
    from ..physics.optics import ModeVolume
    from ..solve.eigen.modes import integrate

    count = modes_in_class(angular_number)
    octant_settings = octant_settings or OctantSettings()
    tolerances = references("mie_sphere")[level]
    silicon, k, exact_frequency = exact_resonance(angular_number, "TE")
    model = octant_model(level, angular_number, "TE", octant_settings)
    order = octant_settings.resolved(level)["order"]
    modes = _octant_modes(model, exact_frequency.real, "TE", order, backend)
    volumes = [ModeVolume(model, mode) for mode in modes]
    points = np.array([(0.0, 0.0, z) for z in MODE_VOLUME_POINTS])
    inverse = sum(volume.inverse(points, (0, 1, 0)) for volume in volumes)
    exact = np.array([exact_inverse_volume(angular_number, z) for z in MODE_VOLUME_POINTS])
    eps = silicon.permittivity
    exact_share = complex(-2 * _relative_derivative(lambda e: exact_wavenumber(e, angular_number, "TE", k), eps, k))
    sphere = model.mesh.Materials("si")
    shares = [
        model.mass_factor
        * complex(integrate(eps * (m.field * m.field), model.mesh, order=2 * order + 2, definedon=sphere))
        / volume.norm
        for m, volume in zip(modes, volumes)
    ]
    name = f"TE_{angular_number}"
    report = BenchmarkReport("mie_sphere mode volume", level)
    report.comparisons = [
        Comparison(f"{name} modes found", len(modes), count, 0.0, "in this class"),
        Comparison(
            f"{name} N in the sphere, |share / exact - 1|",
            float(np.max(np.abs(np.array(shares) / exact_share - 1))),
            0.0,
            tolerances["mode_volume_share_abs_tol"],
            "exact: -2 (ε/k) dk/dε",
        ),
    ]
    for z, ours, reference in zip(MODE_VOLUME_POINTS, inverse, exact):
        report.comparisons += [
            Comparison(
                f"{name} 1/Ṽ at z = {z:.2f} µm, |ratio - 1|",
                float(abs(ours / reference - 1)),
                0.0,
                tolerances["mode_volume_abs_tol"],
                "exact Mie field and norm",
            ),
            Comparison(
                f"{name} 1/Ṽ at z = {z:.2f} µm, arg ratio",
                float(np.angle(ours / reference)),
                0.0,
                tolerances["mode_volume_phase_abs_tol"],
                "exact Mie field and norm",
            ),
        ]
    report.notes = {
        "elements": model.mesh.ne,
        "symmetry class": MODE_VOLUME_CLASS,
        "exact 1/V (µm^-3)": ", ".join(f"{v:.4g}" for v in exact),
        "exact share in the sphere": f"{exact_share:.5f}",
        **octant_settings.changed(),
    }
    report.results = dict(
        points=points, inverse=inverse, exact_inverse=exact, share=np.array(shares), exact_share=exact_share
    )
    return report


# The beads of run_perturber: (the region around it, the z of its centre in µm, its radius in µm, its permittivity).
# Two silicon beads in the air, where Im(1/Ṽ) > 0 (a dielectric there broadens the resonance), and a denser inclusion
# in the sphere, where Im(1/Ṽ) < 0 (it narrows it: Q rises). On the z axis of the octant each stands for two beads of
# the full structure, at ±z.
BEADS = (("air", 0.6, 0.04, None), ("air", 0.85, 0.04, None), ("si", 0.35, 0.03, 20.0))
BEAD_AIR_RADIUS = 1.1  # µm: the air ball around the sphere and the beads; the PML starts here
BEAD_PML_THICKNESS = 2.0  # µm, strength 1j: 2 k₀ Im(α) d = 13 at TE_3, so that κ is not the PML's reflection
BEAD_PML_SIZE = 0.45  # µm: k₀ Im(α) h = 1.46 at TE_3 (pml_resolution below 1.5)


def bead_octant_model(level: str = "smoke", angular_number: int = 3, bead_radius: float | None = None) -> Model:
    """The octant of the sphere with the beads of BEADS, as `run_perturber` meshes it.

    Each bead is a region "bead<i>" of its own. The beads are of their perturbed material (silicon, or that of BEADS)
    when it is returned.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        The element sizes in the sphere and the air and the mesh preset, as for `run_g0_complex`.
    angular_number : int, default 3
        The TE resonance whose exact frequency is the structure's nominal one.
    bead_radius : float, optional
        The radius of every bead, in µm. Default: those of BEADS.

    Returns
    -------
    Model
        The octant, meshed, with the mirror planes x, y and z = 0.
    """
    from netgen.occ import Box, Glue, Pnt, Sphere

    from ..materials import Material
    from ..model import PMLSpec, Structure

    settings = LEVELS[level]
    silicon, _, frequency = exact_resonance(angular_number, "TE")
    outer = BEAD_AIR_RADIUS + BEAD_PML_THICKNESS
    corner = Box(Pnt(0, 0, 0), Pnt(2 * outer, 2 * outer, 2 * outer))
    centre = Pnt(0, 0, 0)
    balls = [Sphere(Pnt(0, 0, z), bead_radius or radius) for _, z, radius, _ in BEADS]
    sphere = Sphere(centre, SPHERE_RADIUS)
    air = Sphere(centre, BEAD_AIR_RADIUS) - sphere
    beads = []
    for i, ((around, _, radius, _), ball) in enumerate(zip(BEADS, balls)):
        bead = (ball * corner).mat(f"bead{i}")
        bead.maxh = (bead_radius or radius) / 2
        beads.append(bead)
        if around == "si":
            sphere = sphere - ball
        else:
            air = air - ball
    sphere, air = (sphere * corner).mat("si"), (air * corner).mat("air")
    sphere.maxh, air.maxh = settings["size_in_sphere"], settings["size_elsewhere"]
    outside = Sphere(centre, outer)
    outside.faces.name = "outer"
    pml = ((outside - Sphere(centre, BEAD_AIR_RADIUS)) * corner).mat("pml")
    pml.maxh = BEAD_PML_SIZE
    shape = P.name_outside_faces(Glue([sphere, *beads, air, pml]), mirrors=("x", "y", "z"))
    materials = {"si": silicon, "air": Vacuum(), "pml": Vacuum()}
    zones = {"si": settings["size_in_sphere"], "air": settings["size_elsewhere"], "pml": BEAD_PML_SIZE}
    for i, (_, _, radius, permittivity) in enumerate(BEADS):
        materials[f"bead{i}"] = Material(f"bead {i}", permittivity=permittivity or silicon.permittivity)
        zones[f"bead{i}"] = (bead_radius or radius) / 2
    structure = Structure(
        shape,
        materials,
        mirrors=("x", "y", "z"),
        pml=PMLSpec(regions=("pml",), radius=BEAD_AIR_RADIUS, thickness=BEAD_PML_THICKNESS, optical_strength=1j),
        nominal={"optics": frequency.real},
        zones=zones,
        name="Mie sphere octant with beads",
    )
    return structure.mesh(MESH_PRESET[level], quiet=True)


def run_perturber(
    level: str = "smoke", angular_number: int = 3, bead_radius: float | None = None, backend: str = "auto"
) -> BenchmarkReport:
    """Eq 4 of Wu, Gurioli & Lalanne (2021) against full solves: a small bead beside or in the sphere.

    One mesh (`bead_octant_model`) holds every bead of BEADS as a region; a bead is "absent" when its region has the
    permittivity of what is around it, so that the mesh, and with it most of the discretization error, is the same
    with the bead and without. The modes of TE_L in the class MODE_VOLUME_CLASS are solved with every bead absent,
    and with each bead present in turn. The full solve's shift is the sum of the complex frequency shifts of the
    modes found (the mesh mixes the degenerate modes; the sum, the trace of the perturbation in them, does not depend
    on how), against eq 4 summed over the unperturbed modes, with their Ṽ at the bead's centre and
    `optics.sphere_polarizability` of the bead in its surroundings: Δω̃ = -ω̃ α / (2Ṽ) per bead, and the octant's
    bead is two beads of the full structure (at ±z), along y in the class's field at the pole.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        The element sizes and the mesh preset (`bead_octant_model`); also the tolerances.
    angular_number : int, default 3
        The angular number L (odd) of the TE resonance: Q 199 for L = 3.
    bead_radius : float, optional
        The radius of every bead, in µm. Default: those of BEADS.
    backend : str, default "auto"
        The direct solver: ``"auto"`` or one of ``linalg.direct.BACKENDS``.

    Returns
    -------
    BenchmarkReport
        For each bead the full solve's Δω/ω and Δκ/κ (of the mean ω̃ of the modes) against eq 4. Its ``results``
        map each bead's index to ``"solved"`` and ``"predicted"`` (Σ Δω̃, rad/s, complex), ``"omega"`` (the
        unperturbed mean ω̃), ``"inverse"`` (Σ 1/Ṽ at its centre, µm⁻³), ``"exact_inverse"`` (`exact_inverse_volume`)
        and ``"polarizability"`` (µm³).

    Raises
    ------
    ValueError
        For an even L (`modes_in_class`), before anything is meshed.
    """
    from ..materials import Material
    from ..physics.optics import ModeVolume, sphere_polarizability

    count = modes_in_class(angular_number)
    tolerances = references("mie_sphere")[level]
    silicon, _, exact_frequency = exact_resonance(angular_number, "TE")
    model = bead_octant_model(level, angular_number, bead_radius)
    order = LEVELS[level]["order"]
    surroundings = {"air": 1.0, "si": silicon.permittivity}
    present = {f"bead{i}": model.materials[f"bead{i}"] for i in range(len(BEADS))}
    absent = {
        f"bead{i}": Material(f"bead {i}, absent", permittivity=surroundings[around])
        for i, (around, *_) in enumerate(BEADS)
    }
    model.materials.update(absent)
    base = _octant_modes(model, exact_frequency.real, "TE", order, backend)
    volumes = [ModeVolume(model, mode) for mode in base]
    omega = 2 * np.pi * complex(np.mean(base.frequencies))
    report = BenchmarkReport("mie_sphere perturber", level)
    name = f"TE_{angular_number}"
    report.comparisons = [Comparison(f"{name} modes found", len(base), count, 0.0, "in this class")]
    results = {}
    for i, (around, z, radius, _) in enumerate(BEADS):
        background = surroundings[around]
        alpha = sphere_polarizability(bead_radius or radius, present[f"bead{i}"].permittivity, background)
        point = (0.0, 0.0, z)
        predicted = 2 * sum(volume.shift(point, alpha, (0, 1, 0)).complex_shift for volume in volumes)  # ±z
        model.materials[f"bead{i}"] = present[f"bead{i}"]
        perturbed = _octant_modes(model, exact_frequency.real, "TE", order, backend)
        model.materials[f"bead{i}"] = absent[f"bead{i}"]
        if len(perturbed) != len(base):
            raise RuntimeError(f"With bead {i} the class holds {len(perturbed)} modes of {name}, not {len(base)}.")
        solved = 2 * np.pi * complex(np.sum(perturbed.frequencies) - np.sum(base.frequencies))
        where = f"bead at z = {z:.2f} µm in {around}"
        source = "eq 4 with this Ṽ"
        report.comparisons += [
            Comparison(
                f"{name} {where}, Δω/ω",
                solved.real / omega.real,
                predicted.real / omega.real,
                tolerances["perturber_rel_tol"],
                source,
            ),
            Comparison(
                f"{name} {where}, Δκ/κ",
                solved.imag / omega.imag,
                predicted.imag / omega.imag,
                tolerances["perturber_rel_tol"],
                source,
            ),
        ]
        results[i] = dict(
            solved=solved,
            predicted=complex(predicted),
            omega=omega,
            inverse=complex(sum(volume.inverse(point, (0, 1, 0)) for volume in volumes)),
            exact_inverse=exact_inverse_volume(angular_number, z),
            polarizability=alpha,
        )
    report.notes = {
        "elements": model.mesh.ne,
        "symmetry class": MODE_VOLUME_CLASS,
        "beads (around, z, radius, ε)": BEADS if bead_radius is None else f"{BEADS}, every radius {bead_radius}",
        "pml_attenuation": f"{_pml_attenuation(model, exact_frequency.real):.1f}",
    }
    report.results = results
    return report


def _pml_attenuation(model: Model, frequency: float) -> float:
    """2 k₀ Im(α) d of the model's optical PML (`mesh.measurements.pml_attenuation`)."""
    from ..mesh.measurements import pml_attenuation

    return float(pml_attenuation(model, "optics", frequency))
