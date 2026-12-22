"""Result objects that show themselves: tables, plots, and the mesh status that comes with every number.

.. For readers of the code; the site lists these itself.

    bands.py
        `Bands` (the bands of a periodic cell, per symmetry class), `band_gaps` (the gaps of a table of band
        frequencies), `line_up` (modes lined up into bands from wavevector to wavevector).
    modes.py
        `Mode` and `ModeSet` (the modes of ``optics.solve`` and ``mechanics.solve``).
    coupling.py
        `CouplingTable` (g0 of pairs of modes, from ``optomechanics.g0``).
"""

from .bands import Bands, band_gaps, line_up
from .coupling import CouplingTable
from .modes import Mode, ModeSet
