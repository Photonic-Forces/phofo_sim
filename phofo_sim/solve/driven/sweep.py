"""What the frequency sweeps of ``driven.solve`` share: the response's length and table header, the status lines.

`Response` (solve.py) and `PeriodicResponse` (periodic.py) are one solve per frequency each; they differ in what
they solve and measure, and share what is here.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

from ...messages import ShowsTable, mesh_status_line

if TYPE_CHECKING:
    from collections.abc import Sequence

    import numpy as np
    from numpy.typing import NDArray

    from ...model import Model


class SweepResponse(ShowsTable):
    """A response at a list of frequencies: one entry per frequency, and a table that starts with the mesh status.

    Attributes
    ----------
    model : Model
        The model solved.
    frequencies : ndarray
        The frequencies, in Hz.
    dispersive : bool
        Whether each frequency was solved with the ε of the materials at that frequency.
    """

    model: Model
    frequencies: NDArray[np.number]
    dispersive: bool = False

    def model_at(self, i: int) -> Model:
        """The model as it was solved at ``frequencies[i]``.

        Parameters
        ----------
        i : int
            The index of the frequency.

        Returns
        -------
        Model
            With ``dispersive=True`` the model with the ε at that frequency (``Model.at``); else the model itself.
        """
        return self.model.at(self.frequencies[i]) if self.dispersive else self.model

    def __len__(self) -> int:
        return len(self.frequencies)

    def table_header(self, title: str) -> list[str]:
        """The first lines of a table: the mesh status, and a title.

        Parameters
        ----------
        title : str
            What was solved, on one line.

        Returns
        -------
        list of str
            The two lines.
        """
        return [mesh_status_line(self.model.report), title + (", ε at each frequency" if self.dispersive else "")]


def step(i: int, count: int) -> str:
    """The status prefix of the i-th of `count` frequencies: ``"frequency 2/5: "``.

    Parameters
    ----------
    i : int
        The index of the frequency, from 0.
    count : int
        The number of frequencies.

    Returns
    -------
    str
        The prefix.
    """
    return f"frequency {i + 1}/{count}: "


def done_line(what: str, count: int, unknowns: int, residuals: Sequence[float], seconds: float) -> str:
    """The closing status line of a sweep.

    Parameters
    ----------
    what : str
        What was solved, e.g. ``"driven optics, periodic"``.
    count : int
        The number of frequencies.
    unknowns : int
        The number of unknowns of each solve.
    residuals : sequence of float
        The residual of each solve.
    seconds : float
        The time of the sweep.

    Returns
    -------
    str
        The line.
    """
    return f"{what}: {count} frequencies, {unknowns:,} unknowns, largest residual {max(residuals):.0e}, {seconds:.0f} s"
