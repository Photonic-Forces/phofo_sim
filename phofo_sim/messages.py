"""Warnings shown to the user, the status line of long steps, and how a result shows itself as text.

They are written for someone who is not an expert in finite elements: say what went wrong, what it means for
the result, and what to try. All of them use the category SimulationWarning, so a script can silence or
escalate them in one line:

>>> import warnings, phofo_sim
>>> warnings.simplefilter("error", phofo_sim.SimulationWarning)   # turn every warning into an error
"""

from __future__ import annotations

import shutil
import threading
import time
import warnings
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from types import TracebackType
    from typing import Any

    from .mesh.report import MeshReport

CARRIAGE_RETURN = "\r"  # back to the start of the line, so the next text overwrites it


class SimulationWarning(UserWarning):
    """A result may be inaccurate, or a setting was changed for you. Read the message."""


class InaccurateFactorizationWarning(SimulationWarning):
    """A direct solver's test solve came back with a residual above its tolerance (``linalg.direct.factorize``).

    Code that checks the residuals of its own solves, and refines them, filters this category out: by its class,
    not by the words of the message.
    """


class InaccurateSolveWarning(SimulationWarning):
    """A linear solve left a residual above its limit after refinement (``linalg.linear``).

    Code that expects it, such as a benchmark whose material is made extreme on purpose, filters this category
    and reads the residual, rather than the words of the message.

    Parameters
    ----------
    message : str
        The warning's text.
    residual : float, default nan
        The residual ``|A x - b| / |b|`` of the solve.
    """

    def __init__(self, message: str, residual: float = float("nan")) -> None:
        super().__init__(message)
        self.residual = residual


class UnstableStructureWarning(SimulationWarning):
    """A prestressed structure has a mechanical mode of negative eigenvalue: under its stress it buckles."""


def warn(message: str | SimulationWarning, category: type[SimulationWarning] = SimulationWarning) -> None:
    """Show a SimulationWarning, pointing at the user's own line of code rather than at phofo_sim internals.

    Parameters
    ----------
    message : str or SimulationWarning
        What went wrong, what it means for the result, and what to try; or a warning made already, which carries
        more than its text (InaccurateSolveWarning's residual) and is of its own category.
    category : type, default SimulationWarning
        SimulationWarning or one of its subclasses (InaccurateFactorizationWarning, UnstableStructureWarning), for
        code that filters a kind of warning.
    """
    warnings.warn(message, category, stacklevel=3)


class Status:
    """What a long step is doing, as one line rewritten in place, with the time it has been running at the end.

    The elapsed time is redrawn every second by a background thread, also while a long library call runs (as far
    as that call lets Python run: PARDISO does). A Status is also the `progress` hook of ``linalg.eigen.solve``.
    Leaving the ``with`` block stops the clock, also when the step raised an error: the line would otherwise be
    redrawn every second for the rest of the session.

    Parameters
    ----------
    quiet : bool, default False
        Show nothing.
    indent : str, default "  "
        The text every line starts with. It is the first to be cut when the line is wider than the terminal.
    tick : float, default 1.0
        The seconds between two redraws of the elapsed time; 0 for no redraws between the texts.

    Attributes
    ----------
    prefix : str
        Kept in front of every text, after the indent.
    started : float
        The ``time.perf_counter()`` at which the Status was made.

    Examples
    --------
    >>> with Status() as status:
    ...     status("factorizing 343,647 unknowns")     # replaces the previous text on the same line
    ...     status.prefix = "class 2 of 2: "           # kept in front of every text
    ...     status.done("3 modes, 52 s")              # keeps this line and starts a new one
    """

    def __init__(self, quiet: bool = False, indent: str = "  ", tick: float = 1.0) -> None:
        self.quiet = quiet
        self.indent = indent
        self.prefix = ""
        self.started = time.perf_counter()
        self._text = ""
        self._width = 0
        self._lock = threading.Lock()
        self._stopped = threading.Event()
        if not quiet and tick:
            threading.Thread(target=self._tick, args=(tick,), daemon=True).start()

    def __enter__(self) -> Status:
        return self

    def __exit__(
        self, error_type: type[BaseException] | None, error: BaseException | None, traceback: TracebackType | None
    ) -> None:
        self._stopped.set()
        if error_type is not None and not self.quiet and self._width:
            print(flush=True)  # end the status line, so that the error starts on a new one

    def __call__(self, text: str) -> None:
        if not self.quiet:
            with self._lock:
                self._text = text
                self._draw()

    def done(self, text: str) -> None:
        """End the status line with a last text: it stays, and what is printed next starts a new line.

        The clock stops.

        Parameters
        ----------
        text : str
            The text that stays on the line, in place of the status.
        """
        self._stopped.set()
        if not self.quiet:
            with self._lock:
                print(CARRIAGE_RETURN + text.ljust(self._width), flush=True)
                self._width = 0

    def elapsed(self) -> float:
        """The time since the Status was made.

        Returns
        -------
        float
            The time, in seconds.
        """
        return time.perf_counter() - self.started

    def _draw(self) -> None:
        # One line only: a line wider than the terminal wraps, and the carriage return then goes back only to the
        # start of its last row, so each redraw would add a row. Cut the text to fit, keeping the clock.
        clock_text = f"  [{clock(self.elapsed())}]"
        room = shutil.get_terminal_size((120, 20)).columns - 1 - len(clock_text)
        text = f"{self.prefix}{self._text}"  # the estimate matters most: the label at the front goes first
        indent = self.indent if len(self.indent) + len(text) <= room else self.indent[: max(room - len(text) - 3, 0)]
        text = (indent + "..." if indent != self.indent and indent else indent) + text
        if len(text) > room:
            text = text[: max(room - 3, 0)] + "..."
        line = text + clock_text
        print(CARRIAGE_RETURN + line.ljust(min(self._width, room + len(clock_text))), end="", flush=True)
        self._width = len(line)

    def _tick(self, interval: float) -> None:
        while not self._stopped.wait(interval):
            with self._lock:
                if self._text and not self._stopped.is_set():
                    self._draw()


class ShowsTable:
    """For a result with a ``table()`` method: printing it, or ending a notebook cell with it, shows that table."""

    def __str__(self) -> str:
        return self.table()

    def _repr_pretty_(self, printer: Any, cycle: bool) -> None:  # IPython / Jupyter
        printer.text(self.table())


def mesh_status_line(report: MeshReport | None) -> str:
    """The first line of every table and plot of a result: the state of the mesh it was computed on.

    No frequency or g0 is shown without it.

    Parameters
    ----------
    report : MeshReport or None
        The result's MeshReport, or None if it is not known.

    Returns
    -------
    str
        The status line of the report, or "mesh: unknown".
    """
    return report.status_line() if report is not None else "mesh: unknown"


def clock(seconds: float) -> str:
    """Elapsed time as m:ss, or h:mm:ss from an hour on.

    Parameters
    ----------
    seconds : float
        The time, in seconds.

    Returns
    -------
    str
        The time as text.
    """
    minutes, seconds = divmod(int(seconds), 60)
    hours, minutes = divmod(minutes, 60)
    return f"{hours}:{minutes:02d}:{seconds:02d}" if hours else f"{minutes}:{seconds:02d}"


def time_left(started: float, done: int, total: int) -> str:
    """The time a loop still needs, as text to add to a status line: ``", about 3 min left"``.

    The steps to come are taken to last as long as those done.

    Parameters
    ----------
    started : float
        The ``time.perf_counter()`` at which the loop started.
    done : int
        The number of steps done.
    total : int
        The number of steps in all.

    Returns
    -------
    str
        The text; "" before the first step is done.
    """
    if not done:
        return ""
    return f", {duration((time.perf_counter() - started) / done * (total - done))} left"


def duration(seconds: float) -> str:
    """A time estimate in words: "about 40 s", "about 3 min", "about 1 h 20 min".

    Parameters
    ----------
    seconds : float
        The time, in seconds.

    Returns
    -------
    str
        The estimate, rounded more coarsely the longer it is.
    """
    if seconds < 10:
        return f"about {max(1, round(seconds))} s"
    if seconds < 90:
        return f"about {round(seconds / 5) * 5} s"
    if seconds < 3600:
        return f"about {round(seconds / 60)} min"
    hours, minutes = divmod(round(seconds / 60), 60)
    return f"about {hours} h {minutes} min"
