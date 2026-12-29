"""Eigenvalue solves: the modes of a Model, and the Bloch bands of a periodic cell.

.. For readers of the code; the site lists these itself.

    modes.py
        What ``optics.solve`` and ``mechanics.solve`` run (physics/optics, physics/mechanics).
    dispersive.py
        ``optics.solve(..., dispersive=True)``: each mode with the ε of its own frequency.
    bloch.py
        ``bloch.solve``: the bands of a periodic cell, per symmetry class.
    brillouin_zone.py
        ``bloch.path``: the zone points of each lattice, and how a path becomes wavevectors.
"""
