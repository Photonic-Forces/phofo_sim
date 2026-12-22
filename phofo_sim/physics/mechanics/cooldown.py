r"""Cooldown: the stress of layers that contract by different amounts as a device is cooled.

A film is deposited, grown or annealed at some temperature where it is free of thermal stress (its stress-free
temperature T₀), on a substrate that holds it. Cooled to T₁, it would contract by its own thermal strain; held by
the substrate, it contracts by the substrate's. The difference,

.. math::

    \varepsilon^* = \int_{T_0}^{T_1} (\alpha_\mathrm{layer}(T) - \alpha_\mathrm{substrate}(T)) \, dT,

with α(T) of each material its ``thermal_expansion`` (silicon's: ``silicon_expansions``, the measurements behind
``silicon_expansion``), integrated by the trapezoid rule on a grid even in log T, is an eigenstrain: held at the
substrate's strain the layer would carry σ0 = −C : ε*, tensile for a layer that contracts more (aluminium on
silicon: ε* ≈ −3.9e-3 from 293 to 4 K, σ0 ≈ +400 MPa in plane). α is isotropic (a number at each T) or a tensor
(six values at each T, xx, yy, zz, yz, xz, xy, in the frame of the simulation: a LiNbO3 or sapphire cut, rotated
as its stiffness is); so is ε*. The release relaxes σ0 to equilibrium (release.py), with every boundary as it holds
a film stress: "outer" faces clamped to the substrate, mirror planes symmetric, a periodic cell's period fixed.

The model is solved in the frame of the substrate. The clamped faces (and a periodic cell's period) are where the
device is held by the substrate (the handle wafer), which contracts too; so every strain is measured against the
substrate's own contraction, and a layer of the substrate's material (the silicon device layer on a silicon
handle) has no eigenstrain at all. Its strain from the release is then the strain of its lattice against free
silicon at T₁: what a donor, a defect or a photoelastic coefficient sees (``Release.strain_at``). A substrate block
in the model (a wire on bulk silicon) is the substrate itself, its far faces clamped.

**Layers put down one after another** (an oxide grown at 950 °C, aluminium evaporated on it at 300 °C, ...): each
region has its own T₀, and the release follows the order of the process, in stages (``Cooldown.stages``). The
regions of the substrate's material (the wafer, the device layer) are there from the start; every other region
is put down at its T₀, the layers in order of falling T₀. A stage runs from one T₀ to the next (the last to T₁):
the regions already down carry the increment of their eigenstrain over it, those not yet down are not there (they
are kept in the solve with their stiffness scaled by `UNBORN`, so that they ride along). A layer put down on a
surface that earlier layers have strained is stress-free on that strained surface: its stress counts the strain
of the stages from its own on, not that of the stages before it. Without stages (every layer taken as present
from the start) its stress would carry the strain of the surface at its T₀ as well: a few % of its mismatch
beside the edges of a patterned layer below it, nothing on a uniform stack. One stage, the same as no stages, when
all regions share one T₀.

Patterned geometry needs nothing more: each feature is a region (or several), with its own T₀ if it was put down
at another temperature. A sacrificial layer that is etched away (the oxide under a released beam, the spacer of a
vacuum-gap capacitor) is not in the model: the linear release of what is left does not depend on the stress the
removed layer carried, only on what was put down on it while it was there, which is left out.

What this leaves out:

* the elastic constants are those of the materials as given, at one temperature, while σ0 builds up over the
  whole cooldown; the error is the change of C over the range, a few % for metals between 300 and 4 K;
* plastic flow and creep: a metal film carries no more than its yield stress. Thin aluminium yields near
  100-300 MPa and relaxes with time at room temperature, so the linear-elastic stress of a cooldown from far above
  room temperature is an upper bound. Pla et al. 2018 take their Al stress-free at room temperature, Conti et al.
  2024 at the 300 °C of its evaporation;
* the intrinsic stress of a film (from its growth, not from its temperature): give it as the material's
  ``film_stress``, which the release relaxes with σ0 from the stage the film is put down in;
* a history that is not a cooldown from one T₀ to the next (a layer annealed after others were put on it).
"""

from __future__ import annotations

import numbers
import warnings
from dataclasses import dataclass, field
from functools import cache
from typing import TYPE_CHECKING, NamedTuple

import numpy as np

from .forms import ENGINEERING_SHEAR

if TYPE_CHECKING:
    from collections.abc import Callable, Mapping, Sequence
    from typing import Any

    from numpy.typing import ArrayLike, NDArray

    from ...materials import Material

ROOM = 293.15
"""Room temperature in K: the default stress-free temperature."""
GRID = 4000
"""The number of temperatures the integral of α is taken over, even in log T."""
UNBORN = 1e-8
"""The stiffness of a region not yet put down, as a share of its own, in a stage of a staged release."""
ENGINEERING = ENGINEERING_SHEAR
"""Tensor strain to Voigt (engineering) strain: the shears doubled (``forms.ENGINEERING_SHEAR``)."""

# ------------------------------------------------------------------------------------------- α(T) by name

# The α(T) of the package, by the name a run folder keeps (`expansion_record`): each a function that makes it.
_KNOWN_EXPANSIONS: dict[str, Callable[[], Callable[[NDArray[np.floating]], ArrayLike]]] = {
    "Si": lambda: _silicon("middelmann2015"),
    "Si (lyon1977)": lambda: _silicon("lyon1977"),
    "sapphire": lambda: _sapphire("c-plane"),
    "sapphire (a-plane)": lambda: _sapphire("a-plane"),
    **{
        f"SiO2 ({glass})": (lambda glass=glass: _silica(glass))
        for glass in ("type II, 1300 K", "type II, 1900 K", "SRM 739")
    },  # fmt: skip
    **{metal: (lambda metal=metal: _metal(metal)) for metal in ("Al", "Au", "Nb", "Ti")},
}

SUBSTRATES = ("Si", "sapphire", "sapphire (a-plane)")
"""The substrates a Cooldown knows by name: silicon (``silicon_expansions``), c- and a-plane sapphire
(``sapphire_expansion``); each a name of `known_expansion`."""


def _silicon(source: str) -> Callable[[NDArray[np.floating]], ArrayLike]:
    from ...materials.silicon import silicon_expansions

    return silicon_expansions if source == "middelmann2015" else (lambda T: silicon_expansions(T, source=source))


def _sapphire(cut: str) -> Callable[[NDArray[np.floating]], ArrayLike]:
    from ...materials.oxide import sapphire_expansion

    return sapphire_expansion(cut)


def _silica(glass: str) -> Callable[[NDArray[np.floating]], ArrayLike]:
    from ...materials.oxide import silica_expansion

    return silica_expansion(glass)


def _metal(name: str) -> Callable[[NDArray[np.floating]], ArrayLike]:
    from ...materials.metals import metal_expansion

    return metal_expansion(name)


@cache
def known_expansion(name: str) -> Callable[[NDArray[np.floating]], ArrayLike]:
    """α(T) of the package by its name: "Si" (``silicon_expansions``), "Si (lyon1977)", "sapphire" (c-plane),
    "sapphire (a-plane)", "SiO2 (<glass>)" (``silica_expansion``), "Al", "Au", "Nb", "Ti" (``metal_expansion``).

    Made once for each name, so that the same name gives the same function (and equal cooldowns compare equal).

    Parameters
    ----------
    name : str
        The name.

    Returns
    -------
    callable
        α(T) in 1/K for an array of T in K.

    Raises
    ------
    ValueError
        For another name.
    """
    if name not in _KNOWN_EXPANSIONS:
        raise ValueError(f"No α(T) is known by the name {name!r}; the names are {sorted(_KNOWN_EXPANSIONS)}.")
    return _KNOWN_EXPANSIONS[name]()


def substrate_expansion(name: str) -> Callable[[NDArray[np.floating]], ArrayLike]:
    """α(T) of a substrate of `SUBSTRATES` (`known_expansion`).

    Parameters
    ----------
    name : str
        "Si", "sapphire" (c-plane) or "sapphire (a-plane)".

    Returns
    -------
    callable
        Its α(T) in 1/K.

    Raises
    ------
    ValueError
        For another name.
    """
    if name not in SUBSTRATES:
        raise ValueError(f"substrate must be one of {sorted(SUBSTRATES)} or α(T), not {name!r}.")
    return known_expansion(name)


EXPANSION_PROBE = np.geomspace(1.0, 1500.0, 64)
"""The temperatures (K) where α(T) is compared with the known ones (`expansion_record`): every value equal."""
EXPANSION_SAMPLES = np.geomspace(0.01, 3000.0, 2001)
"""The temperatures (K) where a run folder samples an α(T) it does not know by name (`SampledExpansion`): 0.6 %
apart. Measured on the curves of the package from 293, 573 and 1223 K to 4 K: ε* back to 1e-5 (aluminium's TPRC
curve) and 1e-6 (silicon, sapphire)."""


class SampledExpansion:
    """α(T) given by its values at `EXPANSION_SAMPLES`, between them a monotone cubic (PCHIP) in log T.

    What a run folder keeps of an α(T) it does not know by name (`expansion_record`). Below the first sample α is
    0, above the last its value there. Close to the α it was sampled from, not equal to it: a release made again
    with it is checked against a wider limit (records.py).

    Parameters
    ----------
    temperatures : array_like of float
        The temperatures, in K, rising.
    values : array_like of float, shape (n,) or (n, 6)
        α at each, isotropic or as tensor components.
    """

    def __init__(self, temperatures: ArrayLike, values: ArrayLike) -> None:
        from scipy.interpolate import PchipInterpolator

        self.temperatures = np.asarray(temperatures, dtype=float)
        self.values = np.asarray(values, dtype=float)
        self._curve = PchipInterpolator(np.log(self.temperatures), self.values, axis=0)

    def __call__(self, T: ArrayLike) -> NDArray[np.floating]:
        T = np.asarray(T, dtype=float)
        values = self._curve(np.log(np.clip(T, self.temperatures[0], self.temperatures[-1])))
        below = T < self.temperatures[0]
        return np.where(np.expand_dims(below, -1) if values.ndim > T.ndim else below, 0.0, values)

    def __eq__(self, other: object) -> bool:
        return (
            isinstance(other, SampledExpansion)
            and np.array_equal(self.temperatures, other.temperatures)
            and np.array_equal(self.values, other.values)
        )

    def __hash__(self) -> int:
        return hash((self.temperatures.tobytes(), self.values.tobytes()))


def expansion_record(alpha: Callable[[NDArray[np.floating]], ArrayLike] | None) -> str | dict[str, Any] | None:
    """What a run folder keeps of an α(T): its name if it is one the package knows, else its values.

    Parameters
    ----------
    alpha : callable or None
        α(T).

    Returns
    -------
    str, dict or None
        A name of `known_expansion` when α(T) gives the same values as that one at every temperature of
        `EXPANSION_PROBE`; else ``{"T": EXPANSION_SAMPLES, "alpha": its values there}`` (`SampledExpansion`);
        None for None.
    """
    if alpha is None:
        return None
    if isinstance(alpha, SampledExpansion):
        return {"T": alpha.temperatures.tolist(), "alpha": alpha.values.tolist()}
    with warnings.catch_warnings():  # α past its data (above the end of a table) is still what it is
        warnings.simplefilter("ignore")
        probe = np.asarray(alpha(EXPANSION_PROBE), dtype=float)
        for name in _KNOWN_EXPANSIONS:
            known = np.asarray(known_expansion(name)(EXPANSION_PROBE), dtype=float)
            if known.shape == probe.shape and np.array_equal(known, probe):
                return name
        values = np.asarray(alpha(EXPANSION_SAMPLES), dtype=float)
    return {"T": EXPANSION_SAMPLES.tolist(), "alpha": values.tolist()}


def expansion_from_record(
    record: str | Mapping[str, Any] | None,
) -> Callable[[NDArray[np.floating]], ArrayLike] | None:
    """α(T) again from what `expansion_record` kept.

    Parameters
    ----------
    record : str, dict or None
        A name, a table or None.

    Returns
    -------
    callable or None
        The known α(T) of the name, a `SampledExpansion` of the table, or None.
    """
    if record is None:
        return None
    if isinstance(record, str):
        return known_expansion(record)
    return SampledExpansion(record["T"], record["alpha"])


class Stage(NamedTuple):
    """One stage of a cooldown: from `start` to `end` (K), with the regions `present` (the others not yet put down)
    and `born`, those put down at `start`."""

    start: float
    end: float
    present: tuple[str, ...]
    born: tuple[str, ...]


def expansion_tensor(alpha: Callable[[NDArray[np.floating]], ArrayLike], T: NDArray[np.floating]) -> np.ndarray:
    """α(T) as tensor components (xx, yy, zz, yz, xz, xy) at each T: an isotropic α on the diagonal.

    Parameters
    ----------
    alpha : callable
        α(T) in 1/K: an array of the shape of `T` (isotropic), or of shape (len(T), 6).
    T : ndarray of float
        The temperatures, in K.

    Returns
    -------
    ndarray of float, shape (len(T), 6)
        The tensor components.

    Raises
    ------
    ValueError
        If α(T) has another shape.
    """
    values = np.asarray(alpha(T), dtype=float)
    if values.shape == T.shape:
        return values[:, None] * np.array([1, 1, 1, 0, 0, 0.0])
    if values.shape == (T.size, 6):
        return values
    raise ValueError(f"α(T) must give one value or six at each temperature, not an array of shape {values.shape}.")


@dataclass(frozen=True)
class Cooldown:
    """A device cooled from where each layer was stress-free to `to` (module docstring).

    Pass it to ``mechanics.release(model, cooldown=...)``.

    Parameters
    ----------
    to : float
        The temperature the device is cooled to, in K.
    stress_free : float or dict of str to float, default 293.15
        The stress-free temperature T₀ of the layers, in K: one for every region, or ``{region: T₀}`` for some
        (the others at `default`).
    default : float, default 293.15
        T₀ of the regions not in `stress_free` when it is a dict; not used when it is a number.
    substrate : str or callable, default "Si"
        The substrate that holds the clamped faces: one of `SUBSTRATES` ("Si", "sapphire" for a c-plane wafer,
        "sapphire (a-plane)"), or its α(T) in 1/K (an array in, an array out, one value or six at each T). After
        construction the attribute is always the α(T) (`substrate_expansion` of a name).
    substrate_name : str, optional
        Its name, for tables and records: the name in `SUBSTRATES`, or "custom" by default for a callable. A record
        keeps the substrate's α(T) as well (`expansion_record`), so that `from_record` makes the same cooldown.
    staged : bool, default True
        Put the layers down in order of falling T₀ (module docstring); False: every region present from the
        start, its stress counting the whole strain from its T₀.

    Raises
    ------
    ValueError
        If `to` or a stress-free temperature is not above 0 K, or `substrate` is a name not in `SUBSTRATES`.

    Examples
    --------
    An aluminium wire evaporated at room temperature on silicon, at 20 mK:

    >>> released = mechanics.release(model, cooldown=Cooldown(to=0.02))

    Conti 2024's device: the oxide grown at 950 °C, the aluminium evaporated at 300 °C on it, in three stages
    (1223 → 573 K, 573 → 293 K, 293 → 3 K; the silicon is the substrate, there throughout):

    >>> Cooldown(to=3.0, stress_free={"oxide": 1223.15, "al": 573.15})
    """

    to: float
    stress_free: float | Mapping[str, float] = field(default=ROOM, hash=False)  # a dict is not hashable
    default: float = ROOM
    substrate: str | Callable[[NDArray[np.floating]], ArrayLike] = "Si"
    substrate_name: str | None = None
    staged: bool = True

    def __post_init__(self) -> None:
        if isinstance(self.substrate, str):
            name = self.substrate
            object.__setattr__(self, "substrate", substrate_expansion(name))
            object.__setattr__(self, "substrate_name", self.substrate_name or name)
        elif self.substrate_name is None:
            object.__setattr__(self, "substrate_name", "custom")
        temperatures = {"to": self.to, "default": self.default}
        if isinstance(self.stress_free, numbers.Real):
            temperatures["stress_free"] = self.stress_free
        else:
            temperatures |= {f"stress_free[{region!r}]": value for region, value in self.stress_free.items()}
        for name, value in temperatures.items():
            if not value > 0:
                raise ValueError(f"Cooldown: {name} must be a temperature above 0 K, not {value!r}.")

    def stress_free_of(self, region: str) -> float:
        """The stress-free temperature of a region, in K.

        Parameters
        ----------
        region : str
            The name of a region.

        Returns
        -------
        float
            Its T₀.
        """
        if isinstance(self.stress_free, numbers.Real):  # numpy's numbers too
            return float(self.stress_free)
        return float(self.stress_free.get(region, self.default))

    def strain_between(self, region: str, material: Material, start: float, end: float) -> np.ndarray:
        """The eigenstrain of a region from `start` to `end`: ∫ (α − α_substrate) dT, as tensor components.

        Parameters
        ----------
        region : str
            The name of the region (for the message).
        material : Material
            Its material, with α(T) (`Material.thermal_expansion`).
        start, end : float
            The temperatures, in K.

        Returns
        -------
        ndarray of float, shape (6,)
            (xx, yy, zz, yz, xz, xy), the shears as tensor components; negative for a layer that contracts more
            than the substrate on cooling.

        Raises
        ------
        ValueError
            If the material has no α(T).
        """
        if material.thermal_expansion is None:
            raise ValueError(
                f"A cooldown needs α(T) of every solid; the material of region {region!r} ({material.name}) has "
                "none. Give it one: Material(thermal_expansion=...), a function of T in K that returns α in 1/K."
            )
        if start == end:
            return np.zeros(6)
        T = np.geomspace(start, end, GRID)
        difference = expansion_tensor(material.thermal_expansion, T) - expansion_tensor(self.substrate, T)
        return np.sum(0.5 * (difference[1:] + difference[:-1]) * np.diff(T)[:, None], axis=0)

    def mismatch(self, region: str, material: Material) -> np.ndarray:
        """The eigenstrain ε* of a region over the whole cooldown: from its T₀ to `to` (`strain_between`).

        Parameters
        ----------
        region : str
            The name of the region.
        material : Material
            Its material, with α(T).

        Returns
        -------
        ndarray of float, shape (6,)
            ε* as tensor components.
        """
        return self.strain_between(region, material, self.stress_free_of(region), self.to)

    def eigenstress(
        self, region: str, material: Material, start: float | None = None, end: float | None = None
    ) -> np.ndarray:
        """σ0 = −C : ε* of a region, as six Voigt values in Pa: over the whole cooldown, or from `start` to `end`.

        Parameters
        ----------
        region : str
            The name of the region.
        material : Material
            Its material, with a stiffness and α(T).
        start, end : float, optional
            The temperatures of one stage, in K. Default: the region's T₀ and `to`.

        Returns
        -------
        ndarray of float, shape (6,)
            The stress the region would carry held at the substrate's strain.
        """
        start = self.stress_free_of(region) if start is None else start
        end = self.to if end is None else end
        return -material.stiffness @ (self.strain_between(region, material, start, end) * ENGINEERING)

    def is_substrate(self, material: Material, highest: float | None = None) -> bool:
        """Whether a material contracts as the substrate does (its α(T) the substrate's over the cooldown): the wafer.

        Parameters
        ----------
        material : Material
            A material with α(T).
        highest : float, optional
            The highest temperature of the cooldown, in K. Default: room temperature or `to`, the higher.

        Returns
        -------
        bool
            True for the substrate's material: there from the start in a staged release.
        """
        if material.thermal_expansion is None:
            return False
        highest = max(ROOM, self.to) if highest is None else highest
        T = np.geomspace(self.to, max(highest, self.to * 1.001), 200)
        with warnings.catch_warnings():  # a layer's α(T) past its data (Al to an oxide's T₀) decides nothing here
            warnings.simplefilter("ignore")
            ours, theirs = expansion_tensor(material.thermal_expansion, T), expansion_tensor(self.substrate, T)
        return bool(np.allclose(ours, theirs, rtol=1e-12, atol=1e-15))

    def stages(self, materials: Mapping[str, Material], solids: Sequence[str]) -> list[Stage]:
        """The stages of the cooldown: one from each T₀ of the layers to the next, the last to `to`.

        Parameters
        ----------
        materials : dict of str to Material
            ``{region: Material}``.
        solids : sequence of str
            The solid regions.

        Returns
        -------
        list of Stage
            In order; one stage when `staged` is False or the layers share one T₀ (all regions present).
        """
        highest = max([self.stress_free_of(r) for r in solids] + [self.to])
        always = [r for r in solids if self.is_substrate(materials[r], highest)]
        layers = [r for r in solids if r not in always]
        starts = sorted({self.stress_free_of(r) for r in layers}, reverse=True)
        if not self.staged or len(starts) <= 1:
            begin = starts[0] if starts else self.to
            return [Stage(begin, self.to, tuple(solids), tuple(layers))]
        stages, present = [], list(always)
        for index, start in enumerate(starts):
            end = starts[index + 1] if index + 1 < len(starts) else self.to
            born = [r for r in layers if self.stress_free_of(r) == start]
            present += born
            stages.append(Stage(start, end, tuple(r for r in solids if r in present), tuple(born)))
        return stages

    def table(self, materials: Mapping[str, Material], solids: Sequence[str]) -> str:
        """The stress-free temperature, eigenstrain and eigenstress of each solid region, and the stages, as text.

        Parameters
        ----------
        materials : dict of str to Material
            ``{region: Material}``.
        solids : sequence of str
            The solid regions.

        Returns
        -------
        str
            One line per region, then one per stage.
        """
        lines = [f"cooldown to {self.to:g} K, against {self.substrate_name}:"]
        for region in solids:
            material = materials[region]
            strain = self.mismatch(region, material)
            stress = self.eigenstress(region, material)
            lines.append(
                f"  {region:<12} from {self.stress_free_of(region):7.2f} K: "
                f"ε* xx {strain[0]:+.3e} zz {strain[2]:+.3e}, "
                f"σ0 xx {stress[0] / 1e6:+8.1f} zz {stress[2] / 1e6:+8.1f} MPa"
            )
        stages = self.stages(materials, solids)
        if len(stages) > 1:
            for number, stage in enumerate(stages, 1):
                lines.append(
                    f"  stage {number}: {stage.start:g} → {stage.end:g} K, put down {', '.join(stage.born)}; "
                    f"present {', '.join(stage.present)}"
                )
        return "\n".join(lines)

    def record(self) -> dict[str, Any]:
        """The cooldown as plain values, for a run folder (`from_record` makes it again).

        Returns
        -------
        dict
            ``to``, ``stress_free``, ``default``, ``staged`` and the substrate's name; for a substrate that is not
            the one of that name in `SUBSTRATES`, its α(T) as ``substrate_expansion`` (`expansion_record`).
        """
        if isinstance(self.stress_free, numbers.Real):
            stress_free = float(self.stress_free)
        else:
            stress_free = {region: float(value) for region, value in self.stress_free.items()}
        record = {
            "to": float(self.to), "stress_free": stress_free, "default": float(self.default),
            "substrate": self.substrate_name, "staged": self.staged,
        }  # fmt: skip
        if self.substrate_name not in SUBSTRATES or self.substrate is not substrate_expansion(self.substrate_name):
            record["substrate_expansion"] = expansion_record(self.substrate)
        return record

    @classmethod
    def from_record(cls, record: Mapping[str, Any]) -> Cooldown:
        """The cooldown of a record (`record`).

        Parameters
        ----------
        record : dict
            What `record` gave.

        Returns
        -------
        Cooldown
            The same cooldown; a substrate whose α(T) the record kept as samples close to it (`SampledExpansion`).

        Raises
        ------
        ValueError
            If the record has neither a substrate of `SUBSTRATES` nor its α(T) (a record made before it kept it).
        """
        name = record.get("substrate", "Si")
        if "substrate_expansion" in record:
            substrate = expansion_from_record(record["substrate_expansion"])
        elif name in SUBSTRATES:
            substrate = name
        else:
            raise ValueError(
                f"This cooldown was against a substrate of {name}, whose α(T) the record does not keep: make it "
                "again with its α(T)."
            )
        return cls(record["to"], record["stress_free"], record.get("default", ROOM), substrate=substrate,
                   substrate_name=name, staged=record.get("staged", True))  # fmt: skip
