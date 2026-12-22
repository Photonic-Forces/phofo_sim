"""Names for the types that many signatures share. They are for type hints only: nothing here runs.

::

    Physics         "optics" or "mechanics"
    SymmetryClass   the condition on each mirror plane of a model, e.g. {"y": "pec", "z": "pmc"}
    Window          (f_low, f_high) in Hz
    Measure         a number of one mode, for bloch.solve(measures=...): function(model, field, physics)

Import them for the type checker only, so that no module depends on this one when it runs::

    from __future__ import annotations

    from typing import TYPE_CHECKING

    if TYPE_CHECKING:
        from ..typehints import Physics
"""

from __future__ import annotations

from collections.abc import Callable, Mapping
from typing import TYPE_CHECKING, Literal, TypeAlias

if TYPE_CHECKING:
    from ngsolve import GridFunction

    from .model import Model

Physics: TypeAlias = Literal["optics", "mechanics"]
SymmetryClass: TypeAlias = Mapping[str, str]
Window: TypeAlias = tuple[float, float]
Measure: TypeAlias = "Callable[[Model, GridFunction, str], float]"
