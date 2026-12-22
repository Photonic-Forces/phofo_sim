"""The geometry builders and design types that a run's recipe can name, and the structure a recipe makes again.

A builder writes its recipe into the Structure it returns (``recipe={"builder": "nanobeam.cavity", "design":
primitives.recipe_of(design), ...}``); ``ps.load`` builds the structure again from it (io/runs.py). Both ends meet
here: a builder is registered under the name its recipe gives (`builder`), a design class under its class name with
the way it is made from its saved fields (`design`). A new builder is then one decorator, in its own module::

    @registry.builder("disk.microdisk")
    def microdisk(design, material=None, ...):
        ...

    @registry.design()
    @dataclass(frozen=True)
    class Disk:
        ...

The registries fill as the builders' modules are imported, which ``import phofo_sim.geom`` does for all of them.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from collections.abc import Callable, Mapping
    from typing import Any, TypeVar

    from ..model import Structure

    T = TypeVar("T")

BUILDERS: dict[str, Callable[..., Structure]] = {}
"""The geometry builders by the name their recipe gives ("nanobeam.cavity")."""
DESIGNS: dict[str, Callable[[dict[str, Any]], Any]] = {}
"""How each design type is made from its saved fields (a recipe's "design" less its "type"), by class name."""


def builder(name: str) -> Callable[[Callable[..., Structure]], Callable[..., Structure]]:
    """Register a geometry builder under the name its recipes give.

    Parameters
    ----------
    name : str
        The recipe's "builder", "<module>.<function>", e.g. ``"nanobeam.cavity"``.

    Returns
    -------
    callable
        A decorator that registers the builder and returns it unchanged.

    Raises
    ------
    ValueError
        If another function is registered under the name already.
    """

    def register(function: Callable[..., Structure]) -> Callable[..., Structure]:
        if BUILDERS.get(name, function) is not function:
            raise ValueError(f"Two geometry builders are registered as {name!r}.")
        BUILDERS[name] = function
        return function

    return register


def design(tuples: bool = False) -> Callable[[type[T]], type[T]]:
    """Register a design class, by its name, with the way it is made from the fields a recipe saved.

    A class with a ``from_dict`` class method is made with it; any other with ``cls(**fields)``.

    Parameters
    ----------
    tuples : bool, default False
        Turn every list among the fields into a tuple first (a design whose fields are tuples, which the JSON of the
        recipe has made lists).

    Returns
    -------
    callable
        A decorator that registers the class and returns it unchanged.
    """

    def register(cls: type[T]) -> type[T]:
        if hasattr(cls, "from_dict"):
            DESIGNS[cls.__name__] = cls.from_dict
        elif tuples:
            DESIGNS[cls.__name__] = lambda fields: cls(
                **{k: tuple(v) if isinstance(v, list) else v for k, v in fields.items()}
            )
        else:
            DESIGNS[cls.__name__] = lambda fields: cls(**fields)
        return cls

    return register


def structure_from(recipe: Mapping[str, Any]) -> Structure:
    """The structure a recipe describes, from its builder.

    Parameters
    ----------
    recipe : mapping
        A Structure's ``recipe``: "builder", "design" (a design's fields and its "type", or None for a builder that
        takes none, such as a straight waveguide) and the builder's other arguments. Ports added afterwards
        (``driven.ports.add``) must have been taken out: no builder takes them.

    Returns
    -------
    Structure
        What the builder makes of it.

    Raises
    ------
    ValueError
        If the builder or the design type is not registered.
    """
    from . import (  # noqa: F401 (they register)
        corrugated_nanobeam,
        disk,
        nanobeam,
        ring,
        slab,
        sliced_nanobeam,
        snowflake,
        split_beam,
    )

    recipe = dict(recipe)
    name = recipe.pop("builder")
    if name not in BUILDERS:
        raise ValueError(f"No geometry builder {name!r} is registered; known: {sorted(BUILDERS)}.")
    build = BUILDERS[name]
    if recipe["design"] is None:
        return build(**recipe)
    fields = dict(recipe.pop("design"))
    kind = fields.pop("type")
    if kind not in DESIGNS:
        raise ValueError(f"Unknown design type {kind!r} in the recipe.")
    return build(DESIGNS[kind](fields), **recipe)
