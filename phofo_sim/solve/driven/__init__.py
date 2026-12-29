"""Driven problems: the response of a Model to a source at given frequencies.

>>> from phofo_sim import driven, modal
>>> source = driven.current_element(position=(0, 0, 0), moment=(0, 0, 1e-12), width=0.05)
>>> response = driven.solve(model, source, frequencies, symmetry={"x": "pmc", "y": "pmc", "z": "pec"})
>>> print(response.table())                  # the power the source gives at each frequency
>>> poles = modal.aaa(response)              # the resonances in the response, without an eigensolve
>>> coefficients = modal.project(response, modes)   # its share in each eigenmode of optics.solve
>>> wave = driven.plane_wave((0, 0, 1), (1, 0, 0), background=Water())   # a particle in a plane wave
>>> sigma = driven.cross_sections(driven.solve(model, wave, frequencies))  # σ_abs, σ_sca, σ_ext in µm²
>>> wave = driven.incidence(theta=20, polarization="s")   # a plane wave on a periodic cell (geom.metasurface)
>>> print(driven.solve(cell, wave, frequencies).table())  # reflectance, transmittance, absorptance, orders

The same weak forms as the eigenproblems (physics/optics/forms.py, physics/mechanics/forms.py), with a
right-hand side: (A - λM) x = b, factorized once per frequency (linalg/linear.py). A driven solve has no
eigenpair residual to fall back on, so the residual ``|(A - λM) x - b| / |b|`` of each solve is its guard, and it
warns above 1e-8.

Materials whose ε follows the frequency. By default ε is each material's one value, taken at the wavelength it was made
with, at every frequency of the solve; a metal for which that is far off gives a warning. With
``driven.solve(..., dispersive=True)`` every material with optical data (``Material.optical_data``: the metals, silicon,
the glasses, `Drude`) has the ε of its data at each frequency, in M, in the background of a plane wave, in the layers of a
periodic cell, in the modes of the ports and in what is measured (``response.model_at(i)`` is the model as it was solved).
A frequency outside the data is refused before the first solve; one with an imaginary part takes ε continued to it
(materials/optical_data.py). Only M is assembled again and the ordering of the factorization is kept, so a sweep takes
little longer. ``modal.project`` and ``modal.aaa`` need one ε for all frequencies and refuse such a response.

``driven.plane_wave`` is the function. The module that defines it, plane_wave.py, has the same name, and the function
hides it as an attribute of this package. The module's public names are here (``driven.PlaneWave``,
``driven.cross_sections``, ``driven.total_field``, ``driven.absorbed_density``, ``driven.heat_source``); its
constants come with ``from phofo_sim.solve.driven.plane_wave import UNIT_TOLERANCE``.
"""

from __future__ import annotations

from . import cross_section, layers, periodic, ports
from .layers import Stack
from .periodic import Incidence, Order, PeriodicResponse, incidence
from .plane_wave import (
    PlaneWave,
    absorbed_density,
    cross_sections,
    heat_source,
    plane_wave,
    total_field,
)
from .solve import Response, solve
from .sources import Source, current_density, current_element, force_density, gaussian, point_force

__all__ = [
    "Incidence",
    "Order",
    "PeriodicResponse",
    "PlaneWave",
    "Response",
    "Source",
    "Stack",
    "incidence",
    "cross_section",
    "layers",
    "periodic",
    "ports",
    "absorbed_density",
    "cross_sections",
    "current_density",
    "current_element",
    "force_density",
    "gaussian",
    "heat_source",
    "plane_wave",
    "point_force",
    "solve",
    "total_field",
]
