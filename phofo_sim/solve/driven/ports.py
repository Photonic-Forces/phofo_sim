r"""Ports: a guided mode launched into a waveguide, and the guided modes measured where they leave.

>>> structure = ports.add(structure, positions=(-1.5, 1.5), length=0.6)      # two ports on a waveguide along x
>>> model = structure.mesh("smoke")
>>> response = driven.solve(model, ports.source("port1"), frequencies, symmetry={"y": "pec", "z": "pmc"})
>>> print(ports.measure(response).table())                # reflection and transmission into the guided mode

A port is a short slab of a straight (or periodic) waveguide, cut out of the model with its two faces identified as
periodic. The mesh is then the same on both faces, and a Bloch-periodic space on the slab alone gives the guided
mode on the model's own elements: an exact eigenvector of the discrete waveguide, at the wavevector β where its
frequency is the driving one (found by the secant method). That is what makes the rest exact at the discrete level.

**Launching** (total field / scattered field, discrete). Let χ be 1 on the unknowns beyond a cut across the slab
(at larger x) and 0 before it, and A_λ = A - λM. The source b = d [A_λ, χ] E_in = d (A_λ (χ E_in) - χ (A_λ E_in)),
d = ±1 the port's direction, is nonzero only next to the cut. Both χ E_in and -(1 - χ) E_in solve A_λ x = [A_λ, χ]
E_in in the slab (E_in solves A_λ E_in = 0 there); the radiation condition picks the one whose wave travels into the
model, and d makes its amplitude 1. The solution is the incoming mode E_in on the model's side of the cut, nothing
on the other side, plus whatever the rest of the model sends back: on the far side of the cut only what returns,
the reflection.

**Measuring** (discrete reciprocity). For two fields u, w that solve A_λ x = 0 near a cut, K(w, u) = wᵀ [A_λ, χ] u
does not depend on where the cut is: it is the discrete form of Lorentz reciprocity, ∫ (E_w × H_u - E_u × H_w) · n.
Modes travelling the same way give K = 0, opposite ways K ≠ 0, so the amplitude of the mode leaving a port is
K(E_in, u) / K(E_in, E_out), and that of the mode arriving K(E_out, u) / K(E_out, E_in). The power through the cut
is -Im(ūᵀ [A_λ, χ] u), up to one constant: each port mode is scaled to unit power, so ``|amplitude|²`` is the share
of the incident power, and the total power through each port is measured as well (it counts every mode, guided or
not).

Each mode's phase is set so that its largest field component is real and positive at the middle of the waveguide's
cross-section on the port's cut: two ports on the same straight waveguide, L apart, then give t = exp(iβL).

Optics only, for now. The mechanics follow the same lines (a Bloch slab of an elastic waveguide); its forms do
not yet take a region to restrict the slab to.
"""

from __future__ import annotations

import dataclasses
import warnings
from dataclasses import dataclass, field
from typing import TYPE_CHECKING, NamedTuple

import numpy as np
from ngsolve import CF, VOL, BilinearForm, ElementId, GridFunction, IfPos, TaskManager, dx
from ngsolve import x as x_coordinate

from ...geom import primitives as P
from ...linalg.eigen import RESIDUAL_LIMIT
from ...linalg.operators import matvec_on_free_dofs, shifted_matrix
from ...mesh.measurements import identification_translations
from ...messages import InaccurateFactorizationWarning, ShowsTable, mesh_status_line, warn
from ...model import symmetry_label
from ...physics.optics import forms as optical_forms
from ...physics.problem import BlochCondition, pml_set
from ...units import FREQUENCY_UNITS, frequency_unit
from ..eigen.modes import _normalized, grid_function
from .scattered import wavenumber

if TYPE_CHECKING:
    from collections.abc import Callable, Sequence
    from typing import Any

    from numpy.typing import ArrayLike, NDArray

    from ...linalg.eigen import EigenResult
    from ...model import Model, Structure
    from ...physics.problem import EigenProblem
    from ...typehints import Physics, SymmetryClass
    from .solve import Response

SECANT_TOLERANCE = 1e-9  # |f(k) / f - 1| at which β is found: a phase error of 1e-8 rad over a few µm
SECANT_STEPS = 12
GUIDED_Q_MIN = 1e3  # a slab's guided mode has a high Q; its air and PML modes Q of order 10
EFFECTIVE_INDEX_GUESS = 0.7  # the first guess of n_eff, times the core's index (a silicon strip: 2.4 of 3.48)


@dataclass(frozen=True)
class Port:
    """A port: the slab position ± length / 2 of a waveguide along `axis`, and which way the model lies from it.

    Parameters
    ----------
    name : str
        The name of the port.
    position : float
        The middle of the slab along the axis, in µm.
    length : float
        The length of the slab, in µm.
    direction : int
        +1 when the model lies at larger x (the wave that enters travels along +x), -1 otherwise.
    axis : str, default "x"
        The axis the waveguide runs along.
    """

    name: str
    position: float
    length: float
    direction: int
    axis: str = "x"

    @property
    def slab(self) -> tuple[float, float]:
        """The two ends of the slab along the axis, (low, high), in µm."""
        return self.position - self.length / 2, self.position + self.length / 2

    @property
    def boundary(self) -> str:
        """The name of the periodic boundary of the slab's two faces: ``periodic_<name>``."""
        return f"periodic_{self.name}"

    @property
    def measuring_cut(self) -> float:
        """Where the port measures, in µm along the axis.

        A quarter of the slab from the launching cut, on the side away from the model, so that a launch from this
        port is not in between.
        """
        return self.position - self.direction * self.length / 4

    def regions(self, model: Model) -> list[str]:
        """The regions of a model that lie in the port's slab: those named ``<region>_<port>``.

        Parameters
        ----------
        model : Model
            A model with this port.

        Returns
        -------
        list of str
            The names of the regions.
        """
        return [r for r in model.materials if r.endswith(f"_{self.name}")]


# ------------------------------------------------------------------------------------------------- geometry


def add(
    structure: Structure, positions: Sequence[float], length: float, names: Sequence[str] | None = None
) -> Structure:
    """The structure with ports: a slab around each position, cut out of every region.

    The slab of each port is cut out of every region, as copies of those regions named ``<region>_<port>``, its two
    faces identified as periodic. Every port must lie on a straight piece of waveguide (or a whole number of
    periods of a periodic one) that runs along x through the whole slab, with nothing else in its cross-section.

    The model lies between the ports: the one at the smallest x launches along +x, the others along -x. A single
    port launches towards x = 0 (the model of a mirrored device, `mirror_two_port`).

    Parameters
    ----------
    structure : Structure
        The structure without the ports.
    positions : sequence of float
        The x of the middle of each slab, in µm.
    length : float
        The length of each slab, in µm.
    names : sequence of str, optional
        The names of the ports. Default: port1, port2, ... in the order given.

    Returns
    -------
    Structure
        A copy of the structure with the slabs as regions of their own, and the ports in its ``ports``.

    Raises
    ------
    ValueError
        If the two faces of a port's slab are not copies of each other.
    """
    from netgen.occ import Glue

    positions = [float(p) for p in positions]
    names = list(names or [f"port{n}" for n in range(1, len(positions) + 1)])
    middle = 0.0 if len(positions) == 1 else np.mean(positions)
    new_ports = [Port(name, at, float(length), +1 if at < middle else -1) for name, at in zip(names, positions)]
    slabs = [P.box((p.slab[0], -1e3, -1e3), (p.slab[1], 1e3, 1e3)) for p in new_ports]
    pieces = []
    for solid in structure.geometry.solids:
        rest = solid
        for port, slab in zip(new_ports, slabs):
            inside = solid * slab
            if inside.solids:
                pieces.append(inside.mat(f"{solid.name}_{port.name}"))
            rest = rest - slab
        if rest.solids:
            pieces.append(rest.mat(solid.name))
    shape = Glue(pieces)
    for port in new_ports:
        low, high = port.slab
        lefts = [f for f in shape.faces if P.on_plane(f, 0, low)]
        rights = [f for f in shape.faces if P.on_plane(f, 0, high)]
        used, pairs = set(), []
        for face in lefts:
            for j, other in enumerate(rights):
                if j not in used and P.is_translated_copy(face, other, (port.length, 0, 0)):
                    pairs.append((face, other))
                    used.add(j)
                    break
        if not pairs:
            raise ValueError(f"Port {port.name}: the faces of its slab at x = {low:g} and {high:g} are not copies.")
        P.identify_periodic(pairs, port.name, (port.length, 0, 0))  # names them port.boundary

    present = {s.name for s in shape.solids}

    def copies(regions):
        copied = tuple(f"{r}_{p.name}" for p in new_ports for r in regions)
        return tuple(r for r in tuple(regions) + copied if r in present)

    materials = dict(structure.materials)
    materials.update({f"{r}_{p.name}": m for p in new_ports for r, m in structure.materials.items()})
    zones = dict(structure.zones)
    zones.update({f"{r}_{p.name}": size for p in new_ports for r, size in structure.zones.items()})
    pml = structure.pml and dataclasses.replace(structure.pml, regions=copies(structure.pml.regions))
    return dataclasses.replace(
        structure,
        geometry=shape,
        materials={r: materials[r] for r in sorted(present)},
        zones={r: zones[r] for r in zones if r in present},
        pml=pml,
        mechanics_only=copies(structure.mechanics_only),
        held=copies(structure.held),
        ports=tuple(structure.ports) + tuple(new_ports),
        recipe={**structure.recipe, "ports": [dataclasses.asdict(p) for p in new_ports]} if structure.recipe else {},
    )


def get(model: Model, name: str) -> Port:
    """The Port of a model by its name.

    Parameters
    ----------
    model : Model
        A model with ports.
    name : str
        The name of the port.

    Returns
    -------
    Port
        The port of that name.

    Raises
    ------
    ValueError
        If the model has no port of that name.
    """
    for port in model.structure.ports:
        if port.name == name:
            return port
    raise ValueError(f"The model has no port {name!r}; its ports are {[p.name for p in model.structure.ports]}.")


# ------------------------------------------------------------------------------------------------- the mode


def _identification(model: Model, port: Port) -> tuple[int, NDArray[np.floating]]:
    """The number (0-based, NGSolve's order) of the mesh's periodic identification that belongs to the port."""
    ngmesh = model.mesh.ngmesh
    coordinates = np.array(ngmesh.Coordinates())
    pairs = np.array([(p.nr, q.nr, n) for p, q, n in ngmesh.GetIdentifications()])
    for number, translation in enumerate(identification_translations(model.mesh), start=1):
        first = pairs[pairs[:, 2] == number][0]
        ends = coordinates[[first[0] - 1, first[1] - 1], 0]
        if abs(ends.min() - port.slab[0]) < 1e-6 and abs(ends.max() - port.slab[1]) < 1e-6:
            return number - 1, np.asarray(translation)
    raise ValueError(f"The mesh has no periodic identification for port {port.name}.")


def slab_regions(model: Model, port: Port) -> list[str]:
    """The regions of the port's slab that the light is in.

    Parameters
    ----------
    model : Model
        A model with ports.
    port : Port
        One of its ports.

    Returns
    -------
    list of str
        The regions of the slab, without those that carry only the mechanics.
    """
    return [r for r in port.regions(model) if r not in model.structure.mechanics_only]


def slab_problem(model: Model, port: Port, symmetry: SymmetryClass, order: int, k: float) -> EigenProblem:
    """The Bloch problem of the port's slab at one wavevector, on the model's own mesh.

    Parameters
    ----------
    model : Model
        A model with ports.
    port : Port
        One of its ports.
    symmetry : dict of str to str
        The symmetry class, e.g. ``{"y": "pec", "z": "pmc"}``.
    order : int
        Element order.
    k : float
        The wavevector along x, in µm⁻¹.

    Returns
    -------
    EigenProblem
        The optical eigenproblem of the slab, with its two faces Bloch-periodic.

    Raises
    ------
    ValueError
        If the mesh has no periodic identification for the port.
    """
    number, translation = _identification(model, port)
    phases = [1.0] * len(identification_translations(model.mesh))
    phases[number] = complex(np.exp(1j * k * translation[0]))
    return optical_forms(
        model.mesh,
        model.materials,
        order=order,
        pml=model.pml("optics"),
        bloch=BlochCondition([port.boundary], phases),
        regions=slab_regions(model, port),
        **model.optical_conditions(symmetry),
    )


def _guided(
    model: Model,
    port: Port,
    symmetry: SymmetryClass,
    order: int,
    k: float,
    frequency: complex,
    predicted: float | None = None,
) -> tuple[EigenProblem, EigenResult, int]:
    """(problem, result, index) of the slab's guided mode at k: of the converged modes of high Q found near
    `frequency` (its air and PML modes have Q of order 10), the one nearest `predicted` (default `frequency`)."""
    target = frequency if predicted is None else predicted
    problem = slab_problem(model, port, symmetry, order, k)
    with warnings.catch_warnings():
        # A Bloch problem with a PML is a general complex matrix (at a β whose phase is not ±1), whose factorization
        # tests itself less accurately (5e-7 here); the eigenvector residuals below are what decide.
        warnings.simplefilter("ignore", InaccurateFactorizationWarning)
        warnings.filterwarnings("ignore", message=".*did not converge")
        result = problem.solve(near=target, n_modes=3)
    good = np.flatnonzero((result.quality_factors >= GUIDED_Q_MIN) & (result.residuals < RESIDUAL_LIMIT))
    if not len(good):
        raise RuntimeError(
            f"Port {port.name}: no guided mode near {frequency.real / 1e12:.4g} THz at k = {k:.4g} µm⁻¹ (Q of the "
            f"modes found {np.round(result.quality_factors, 1).tolist()}). Is the waveguide guiding there, and the "
            f"symmetry class one of its guided modes'?"
        )
    return problem, result, int(good[np.argmin(np.abs(result.frequencies[good].real - np.real(target)))])


class BandPoint(NamedTuple):
    """Where the search for β ended (`wavevector`): one point of the slab's guided band.

    Parameters
    ----------
    wavevector : float
        The wavevector β, in µm⁻¹.
    slab_frequency : complex
        The slab mode's complex frequency there, in Hz.
    steps : list of complex
        The slab mode's frequency at each step of the search.
    solve : tuple
        (problem, result, index) of the slab's solve at β.
    slope : float or None
        The slope df/dk of the band at β, in Hz per µm⁻¹.
    """

    wavevector: float  # β (µm⁻¹)
    slab_frequency: complex  # the slab mode's complex frequency there
    steps: list[complex]  # the slab mode's frequency at each step of the search
    solve: tuple[EigenProblem, EigenResult, int]  # (problem, result, index) of the slab's solve at β
    slope: float | None  # df/dk of the band at β (Hz per µm⁻¹)


def wavevector(
    model: Model,
    port: Port,
    frequency: complex,
    symmetry: SymmetryClass,
    order: int,
    guess: float | None = None,
    slope: float | None = None,
) -> BandPoint:
    """The wavevector β of the port's guided mode at one frequency.

    The k at which the slab's guided mode has that real frequency, found by the secant method, following one band:
    at each k the mode nearest the band's linear prediction.

    Parameters
    ----------
    model : Model
        A model with ports.
    port : Port
        One of its ports.
    frequency : complex
        The frequency in Hz; its real part is what the slab's mode is matched to.
    symmetry : dict of str to str
        The symmetry class of the guided mode, e.g. ``{"y": "pec", "z": "pmc"}``.
    order : int
        Element order.
    guess : float, optional
        A first β, in µm⁻¹. Default: `EFFECTIVE_INDEX_GUESS` times the highest refractive index in the slab, times
        k0.
    slope : float, optional
        The slope df/dk of the band (Hz per µm⁻¹), if known from a neighbouring frequency: the first step then
        uses it.

    Returns
    -------
    BandPoint
        The wavevector β in µm⁻¹, with the slab's solve there and the steps of the search.

    Raises
    ------
    RuntimeError
        If the slab has no guided mode near the frequency at one of the steps, or if β is not found in
        `SECANT_STEPS` steps.

    Warns
    -----
    SimulationWarning
        If β·length is near a multiple of π, where the slab's modes travelling either way have nearly the same
        Bloch phase.
    """
    frequency = complex(frequency).real
    k_vacuum = wavenumber(frequency)  # µm⁻¹
    if guess is None:
        guess = EFFECTIVE_INDEX_GUESS * _core_index(model, port) * k_vacuum
    ks, frequencies = [], []
    k, predicted = guess, frequency
    for _ in range(SECANT_STEPS + 2):
        last = _guided(model, port, symmetry, order, k, frequency, predicted)
        _, result, i = last
        ks.append(k)
        frequencies.append(result.frequencies[i])
        if len(ks) > 1:
            slope = (frequencies[-1].real - frequencies[-2].real) / (ks[-1] - ks[-2])
        if abs(frequencies[-1].real / frequency - 1) < SECANT_TOLERANCE:
            _warn_if_directions_alike(port, k)
            return BandPoint(k, frequencies[-1], frequencies, last, slope)
        if slope is None:  # the next on the same band: 3% further, about 3% higher in frequency
            k, predicted = 1.03 * k, 1.03 * frequencies[-1].real
        else:
            k, predicted = k + (frequency - frequencies[-1].real) / slope, frequency
    raise RuntimeError(
        f"Port {port.name}: β not found at {frequency / 1e12:.6g} THz in {SECANT_STEPS} steps; the frequencies "
        f"went {[f'{f.real / 1e12:.6g}' for f in frequencies]} THz."
    )


def _warn_if_directions_alike(port: Port, beta: float) -> None:
    if abs(np.sin(beta * port.length)) < 0.3:
        warn(
            f"Port {port.name}: β·length = {beta * port.length:.2f} is near a multiple of π, where the slab's modes "
            f"travelling either way have nearly the same Bloch phase. Choose a port length near "
            f"{(np.floor(beta * port.length / np.pi) + 0.5) * np.pi / beta:.3f} µm ((m + 1/2) π / β)."
        )


def _core_index(model: Model, port: Port) -> float:
    """The highest refractive index in the port's slab."""
    return max(float(np.sqrt(np.real(model.materials[r].permittivity))) for r in port.regions(model))


def suggested_length(wavelength_um: float, index: float, effective_index: float | None = None) -> float:
    """A port length with β·length = 2.5π for the guess of β.

    That is away from the multiples of π where the slab cannot tell the two directions apart (`wavevector` warns
    there), and long enough for its two cuts.

    Parameters
    ----------
    wavelength_um : float
        The vacuum wavelength, in µm.
    index : float
        The refractive index of the waveguide's core.
    effective_index : float, optional
        The effective index of the guided mode. Default: `EFFECTIVE_INDEX_GUESS` times `index`.

    Returns
    -------
    float
        The length, in µm.
    """
    effective_index = effective_index or EFFECTIVE_INDEX_GUESS * index
    return 1.25 * wavelength_um / effective_index


@dataclass
class PortMode:
    """The guided mode of a port at one frequency, on the free DOF of a driven problem's space.

    Parameters
    ----------
    port : Port
        The port.
    frequency : float
        The frequency, in Hz.
    wavevector : float
        The wavevector β, in µm⁻¹.
    effective_index : float
        The effective index, β / k0.
    incoming : ndarray of complex
        The mode travelling into the model, unit power.
    outgoing : ndarray of complex
        The mode travelling out, unit power.
    slab_frequency : complex
        The slab mode's complex frequency at β: its imaginary part is the loss of the guide (into the PML around
        it).
    steps : list of complex
        The slab mode's frequency at each step of the search for β.
    slope : float, optional
        The slope df/dβ of the band at β (Hz per µm⁻¹): v_g / 2π.
    """

    port: Port
    frequency: float
    wavevector: float
    effective_index: float
    incoming: np.ndarray
    outgoing: np.ndarray
    slab_frequency: complex
    steps: list[complex] = field(default_factory=list)
    slope: float | None = None  # df/dβ of the band at β (Hz per µm⁻¹): v_g / 2π


def commutator(apply: Callable[[np.ndarray], np.ndarray], chi: np.ndarray, u: np.ndarray) -> np.ndarray:
    """The commutator [A_λ, χ] u = A_λ (χ u) - χ (A_λ u).

    Parameters
    ----------
    apply : callable
        The product with A_λ (`PortModes.operator`).
    chi : ndarray of float
        The cut χ, on the free DOF (`PortModes.chi`).
    u : ndarray of complex
        A field, on the free DOF.

    Returns
    -------
    ndarray of complex
        The commutator applied to the field, on the free DOF.
    """
    return apply(chi * u) - chi * apply(u)


class PortModes:
    """The guided modes of the ports of one driven problem, with what launches and measures them.

    The modes are those of the problem's space and matrices, in one symmetry class, each solved once per port and
    frequency. What launches and measures them is χ of a cut across the model and the product with A_λ, on the
    problem's free DOF. ``driven.solve`` makes one, and its Response keeps it.

    Parameters
    ----------
    model : Model
        The model with the ports.
    problem : EigenProblem
        The assembled problem of the driven solve.
    free_dofs : ndarray of int
        The indices of the free DOF of its space.
    symmetry : dict of str to str
        The symmetry class of the driven solve.
    order : int
        Element order.

    Attributes
    ----------
    solved : dict
        ``{(port name, frequency): PortMode}`` of the modes solved so far.
    """

    def __init__(
        self, model: Model, problem: EigenProblem, free_dofs: NDArray[np.integer], symmetry: SymmetryClass, order: int
    ) -> None:
        self.model, self.problem, self.free = model, problem, free_dofs
        self.symmetry, self.order = symmetry, order
        self.solved = {}  # (port name, frequency): PortMode
        self._chi = {}

    def chi(self, x_cut: float) -> NDArray[np.floating]:
        """The cut χ across the model at one x, on the free DOF.

        1 on the free DOF that have no support before x = `x_cut`, 0 on the others: any such split of the unknowns
        is a valid cut, as long as it changes only across the slab.

        Parameters
        ----------
        x_cut : float
            Where the cut is, in µm.

        Returns
        -------
        ndarray of float
            The cut χ: 0 or 1 for each free DOF.
        """
        if x_cut not in self._chi:
            space = self.problem.space
            u, v = space.TnT()
            if self.problem.physics == "mechanics":
                u, v = CF(tuple(u)), CF(tuple(v))
            before = IfPos(x_cut - x_coordinate, 1.0, 0.0)
            with pml_set(self.model.mesh, None):
                form = BilinearForm(space, diagonal=True)
                form += before * u * v * dx(bonus_intorder=2)
                with TaskManager():
                    form.Assemble()
                diagonal = np.abs(form.mat.AsVector().FV().NumPy())
                self._chi[x_cut] = (diagonal[self.free] == 0).astype(float)
        return self._chi[x_cut]

    def operator(self, frequency: complex) -> Callable[[np.ndarray], np.ndarray]:
        """The product v -> A_λ v on the free DOF, at one frequency.

        Parameters
        ----------
        frequency : complex
            The frequency, in Hz.

        Returns
        -------
        callable
            The function v -> A_λ v, for a vector v on the free DOF.
        """
        shifted = shifted_matrix(self.problem.a.mat, self.problem.m.mat, self.problem.eigenvalue_of(frequency))
        return matvec_on_free_dofs(shifted, self.free)

    def mode(self, port: Port | str, frequency: complex, guess: float | None = None) -> PortMode:
        """The PortMode of a port at one frequency: solved the first time, kept after that.

        Without a guess, β starts from that of the nearest frequency already solved (at any port: the guides are
        alike or the guess is only a start), moved to this frequency along the slope of the band.

        Parameters
        ----------
        port : Port or str
            A port of the model, or its name.
        frequency : complex
            The frequency, in Hz.
        guess : float, optional
            A first β, in µm⁻¹.

        Returns
        -------
        PortMode
            The guided mode of the port at that frequency.
        """
        port = get(self.model, port) if isinstance(port, str) else port
        key = (port.name, complex(frequency))
        if key not in self.solved:
            known = list(self.solved.values())
            same = [m for m in known if m.port.name == port.name] or known  # this port's band, else the other port's
            slope = None
            if guess is None and same:
                near = min(same, key=lambda m: abs(m.frequency - np.real(frequency)))
                slope = near.slope
                guess = near.wavevector + (np.real(frequency) - near.frequency) / slope
            self.solved[key] = self._solve(port, frequency, guess, slope)
        return self.solved[key]

    def _solve(self, port: Port, frequency: complex, guess: float | None, slope: float | None) -> PortMode:
        """The PortMode of a port at `frequency`: β, and the mode travelling in and the one travelling out, each
        scaled to unit power and to the phase of the module's convention."""
        model, problem, free = self.model, self.problem, self.free
        found = wavevector(model, port, frequency, self.symmetry, self.order, guess, slope)
        beta = found.wavevector
        apply = self.operator(frequency)
        chi = self.chi(port.position)
        vectors = []
        for k in (port.direction * beta, -port.direction * beta):  # incoming, outgoing
            # the solve at +β is the search's last; the other direction is a solve of its own
            slab, result, i = found.solve if k > 0 else _guided(model, port, self.symmetry, self.order, k, frequency)
            on_slab = grid_function(slab.space, _normalized(slab, result)[:, i], result.free_dofs)
            on_model = GridFunction(problem.space)
            # Without the PML's map: with it, NGSolve 6.2.2608 evaluates an H(curl) field in a PML as 0, and the copy
            # lost the part of the mode in the PML. Both are on the same mesh, so the copy is then exact.
            with pml_set(model.mesh, None), TaskManager():
                on_model.Set(on_slab, definedon=model.mesh.Materials("|".join(slab_regions(model, port))))
            vector = on_model.vec.FV().NumPy()[free].copy()
            power = abs(np.imag(vector.conj() @ commutator(apply, chi, vector)))
            vector /= np.sqrt(power)
            reference = _reference_value(model, problem, free, vector, port)
            vectors.append(vector * abs(reference) / reference)
        f = float(np.real(frequency))
        return PortMode(port, f, beta, beta / wavenumber(f), *vectors, found.slab_frequency, found.steps, found.slope)


def _reference_value(
    model: Model, problem: EigenProblem, free: NDArray[np.integer], vector: np.ndarray, port: Port
) -> complex:
    """The field of `vector` at the middle of the waveguide's cross-section on the port's cut: the component of
    largest magnitude (complex). The middle is the centroid of the slab's solid vertices."""
    mesh = model.mesh
    solids = set(model.structure.solid_regions(held=True)) & set(port.regions(model))
    points = []
    for i, element in enumerate(mesh.Elements(VOL)):
        if element.mat in solids:
            points += [mesh[v].point for v in mesh[ElementId(VOL, i)].vertices]
    points = np.array(points)
    middle = (port.position, float(points[:, 1].mean()), float(points[:, 2].mean()))
    at_middle = grid_function(problem.space, vector, free)(mesh(*middle))
    value = np.atleast_1d(np.asarray(at_middle, dtype=complex))
    return value[int(np.argmax(np.abs(value)))]


# ------------------------------------------------------------------------------------------------- source


@dataclass
class PortSource:
    """The guided mode of a port, launched into the model with unit power (`source`).

    Parameters
    ----------
    port : str
        The name of the port.
    guess : float, optional
        A first β (µm⁻¹) for the search of the port's mode.
    physics : {"optics", "mechanics"}, default "optics"
        The physics solved. Ports are optics only, for now (see the module docstring).
    """

    port: str
    guess: float | None = None
    physics: Physics = "optics"

    @property
    def description(self) -> str:
        """One line that says what the source is, for tables."""
        return f"guided mode launched at {self.port}"

    def factor(self, frequency_hz: complex) -> float:
        """What the right-hand side is multiplied by at one frequency: 1 for a port source.

        Parameters
        ----------
        frequency_hz : complex
            The frequency, in Hz.

        Returns
        -------
        float
            The factor, 1.0.
        """
        return 1.0

    def vector(self, port_modes: PortModes, frequency: complex) -> np.ndarray:
        """The right-hand side b on the free DOF at one frequency.

        Parameters
        ----------
        port_modes : PortModes
            The PortModes of the driven problem.
        frequency : complex
            The frequency, in Hz.

        Returns
        -------
        ndarray of complex
            The vector b that launches the port's incoming mode.
        """
        mode = port_modes.mode(self.port, frequency, self.guess)
        apply = port_modes.operator(frequency)
        chi = port_modes.chi(mode.port.position)
        # [A_λ, χ] E_in has the local solutions χ E_in and -(1 - χ) E_in; the one whose wave travels into the model
        # is realized: χ E_in (amplitude +1) for a port launching along +x, -(1 - χ) E_in along -x
        return mode.port.direction * commutator(apply, chi, mode.incoming)


def source(port: str, guess: float | None = None) -> PortSource:
    """A source that launches the guided mode of a port into the model, with unit power.

    Parameters
    ----------
    port : str
        The name of the port.
    guess : float, optional
        A first β (µm⁻¹) for the search of the port's mode.

    Returns
    -------
    PortSource
        The source, for ``driven.solve``.
    """
    return PortSource(port, guess)


# ------------------------------------------------------------------------------------------------- measurement


class PortMeasurement(ShowsTable):
    """What leaves each port of a driven response (`measure`), per frequency, for unit incident power.

    Parameters
    ----------
    response : Response
        The driven response measured.
    outgoing : dict of str to ndarray of complex
        ``{port: complex amplitudes}``: the guided mode leaving the port (S_port,source).
    incoming : dict of str to ndarray of complex
        ``{port: complex amplitudes}``: the guided mode arriving (only from beyond the port: ~0 with a PML there;
        at the launching port it measures how well the launch goes one way only).
    power : dict of str to ndarray of float
        ``{port: power}``: all the power leaving through the port, every mode guided or not.
    modes : dict of str to list of PortMode
        ``{port: [PortMode per frequency]}``.
    """

    def __init__(
        self,
        response: Response,
        outgoing: dict[str, np.ndarray],
        incoming: dict[str, np.ndarray],
        power: dict[str, np.ndarray],
        modes: dict[str, list[PortMode]],
    ) -> None:
        self.response, self.outgoing, self.incoming, self.power, self.modes = response, outgoing, incoming, power, modes

    def transmission(self, port: str) -> NDArray[np.floating]:
        """The share of the incident power that leaves through a port in its guided mode.

        Parameters
        ----------
        port : str
            The name of the port.

        Returns
        -------
        ndarray of float
            ``|outgoing amplitude|²`` at each frequency.
        """
        return np.abs(self.outgoing[port]) ** 2

    def table(self) -> str:
        """The measurement as text: the mesh status, then what leaves each port at each frequency.

        Returns
        -------
        str
            The table, one line per frequency: for each port ``|S|²`` of its guided mode, the phase of S, and all
            the power.
        """
        response = self.response
        unit = frequency_unit(response.frequencies.real, response.physics)
        scale = FREQUENCY_UNITS[unit]
        names = list(self.outgoing)
        lines = [
            mesh_status_line(response.model.report),
            f"ports of the driven {response.physics} response, {symmetry_label(response.symmetry)}: "
            f"{response.source.description}; per unit incident power",
            f"  {'f (' + unit + ')':>14} "
            + " ".join(f"{'|S ' + n + '|²':>13} {'phase':>7} {'all power':>10}" for n in names),
        ]
        for i, f in enumerate(response.frequencies):
            cells = " ".join(
                f"{abs(self.outgoing[n][i]) ** 2:>13.6f} {np.angle(self.outgoing[n][i]):>7.3f} {self.power[n][i]:>10.6f}"
                for n in names
            )
            lines.append(f"  {f.real / scale:>14.8g} {cells}")
        return "\n".join(lines)


def measure(response: Response) -> PortMeasurement:
    """What leaves and arrives at every port of the model, at every frequency of a driven response.

    The guided modes leaving and arriving at every port, and the power through each (see the module docstring).

    Parameters
    ----------
    response : Response
        A driven response of a model with ports.

    Returns
    -------
    PortMeasurement
        The amplitudes of the guided modes and the power, per port and frequency.

    Raises
    ------
    ValueError
        If the model has no ports.
    """
    port_modes = response.port_modes
    all_ports = response.model.structure.ports
    if not all_ports:
        raise ValueError("The model has no ports (driven.ports.add).")
    outgoing, incoming, power, modes = ({port.name: [] for port in all_ports} for _ in range(4))
    guess = response.source.guess if isinstance(response.source, PortSource) else None
    for i, frequency in enumerate(response.frequencies):
        apply = port_modes.operator(frequency)
        total = response.solutions[:, i] * response.factors[i]  # the field u
        for port in all_ports:
            m = port_modes.mode(port, frequency, guess)
            chi = port_modes.chi(port.measuring_cut)
            # [A_λ, χ] of the field and of the port's two modes: K(w, u) of the module is w · cut(u)
            cut_field, cut_in, cut_out = (commutator(apply, chi, v) for v in (total, m.incoming, m.outgoing))
            outgoing[port.name].append((m.incoming @ cut_field) / (m.incoming @ cut_out))
            incoming[port.name].append((m.outgoing @ cut_field) / (m.outgoing @ cut_in))
            # power along +x through the cut, from the incoming mode's unit power along its direction
            flux = np.imag(total.conj() @ cut_field)
            unit = np.imag(m.incoming.conj() @ cut_in)
            power[port.name].append(-flux / unit)  # leaving the model: against the incoming direction
            modes[port.name].append(m)
    arrays = [{name: np.array(values) for name, values in d.items()} for d in (outgoing, incoming, power)]
    return PortMeasurement(response, *arrays, modes)


def mirror_two_port(even: PortMeasurement, odd: PortMeasurement, port: str = "port1") -> dict[str, np.ndarray]:
    """The transmission and reflection of a device symmetric about x = 0, from its two halves.

    The halves are the PortMeasurements (`measure`) of the half model with one port, solved in the class of the
    plane x = 0 where the port mode's transverse field is even (optics: PMC) and where it is odd (PEC). Incidence
    from both ports in phase is the even solve, against each other the odd one; one port alone is half of each:
    S11 = (r_even + r_odd) / 2 and S21 = (r_even - r_odd) / 2, the port at the other end being the mirror image of
    this one.

    Parameters
    ----------
    even : PortMeasurement
        The measurement of the even solve (optics: PMC on the plane x = 0).
    odd : PortMeasurement
        The measurement of the odd solve (optics: PEC on the plane x = 0).
    port : str, default "port1"
        The name of the port.

    Returns
    -------
    dict of str to ndarray
        ``{"S11", "S21", "T", "R"}``, arrays over the frequencies: the amplitudes S11 and S21, T = ``|S21|²`` and
        R = ``|S11|²``.
    """
    r_even, r_odd = even.outgoing[port], odd.outgoing[port]
    s11, s21 = (r_even + r_odd) / 2, (r_even - r_odd) / 2
    return {"S11": s11, "S21": s21, "T": np.abs(s21) ** 2, "R": np.abs(s11) ** 2}


class MirroredTwoPort(NamedTuple):
    """What `solve_mirrored` returns.

    Parameters
    ----------
    two_port : dict of str to ndarray
        ``{"S11", "S21", "T", "R"}`` of `mirror_two_port`.
    measured : dict of str to PortMeasurement
        ``{"even": PortMeasurement, "odd": PortMeasurement}``.
    responses : dict of str to Response
        ``{"even": Response, "odd": Response}``.
    """

    two_port: dict[str, np.ndarray]  # {"S11", "S21", "T", "R"} of mirror_two_port
    measured: dict[str, PortMeasurement]  # {"even": PortMeasurement, "odd": PortMeasurement}
    responses: dict[str, Response]  # {"even": Response, "odd": Response}


def solve_mirrored(
    model: Model, frequencies: ArrayLike, symmetry: SymmetryClass, port: str = "port1", **options: Any
) -> MirroredTwoPort:
    """The two-port of a device symmetric about x = 0, from its half model with one port.

    ``driven.solve`` with the port's guided mode launched, in the two classes of the plane x = 0, each measured
    and the two combined (`mirror_two_port`).

    Parameters
    ----------
    model : Model
        The half model, with one port.
    frequencies : array_like of complex
        The frequencies, in Hz.
    symmetry : dict of str to str
        The class in the model's other mirror planes, e.g. ``{"y": "pec", "z": "pmc"}``; the plane x = 0 is PMC
        in the even solve (the port mode's transverse E even about it) and PEC in the odd one.
    port : str, default "port1"
        The name of the port.
    **options
        For ``driven.solve`` (``order``, ``quiet``, ``backend``).

    Returns
    -------
    MirroredTwoPort
        The two-port, with the measurement and the response of each of the two solves.
    """
    from .solve import solve  # here: solve.py imports this module

    responses = {
        name: solve(model, source(port), frequencies, {"x": plane, **symmetry}, **options)
        for name, plane in (("even", "pmc"), ("odd", "pec"))
    }
    measured = {name: measure(response) for name, response in responses.items()}
    return MirroredTwoPort(mirror_two_port(measured["even"], measured["odd"], port), measured, responses)
