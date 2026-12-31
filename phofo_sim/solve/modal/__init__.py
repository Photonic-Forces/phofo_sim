r"""Modal decomposition of a driven response (``driven.solve``): onto eigenmodes, or into resonances found by AAA.

>>> coefficients = modal.project(response, modes)    # modes of optics.solve or mechanics.solve, same class
>>> resonances = modal.aaa(response)                 # poles and residues of the response, no eigensolve

Both rest on one identity of the discrete problem. The matrices are complex symmetric, and the modes are normalized
to x_nᵀ M x_n = 1 (solve/eigen/modes.py). From x_nᵀ A = λ_n x_nᵀ M, the response x = (A - λM)⁻¹ b has on each mode
the coefficient

.. math::

    a_n = x_n^T M x = \frac{x_n^T b}{\lambda_n - \lambda},

for each mode on its own, with or without the others (no completeness needed), and

.. math::

    x(\lambda) = \sum_n \frac{x_n \, (x_n^T b)}{\lambda_n - \lambda} \qquad \text{over every eigenmode,}

so x is a rational function of λ, with poles at the eigenvalues and residues -x_n (x_nᵀ b). `project` computes the
a_n; `aaa` fits a rational function to x sampled at the driven frequencies, and reads the poles (the complex
frequencies, Q) and residues (the mode shapes, times how strongly the source drives them) from the fit.

Both need one M at every λ. A response with ``driven.solve(..., dispersive=True)`` has an M(λ) per frequency: x is then
no such sum, its poles are those of ε(ω) too, and a mode is not orthogonal to another. `project` and `aaa` refuse it; for
the resonances there is ``optics.solve(..., dispersive=True)``.

The fit is in λ, where x is exactly rational; the field E = factor(f) x carries the source's frequency factor
(i k Z0 for the optics), which is not. The fit is to the whole field, through random projections of it (and any
observables given): the poles are those the samples see, accurately those near the samples, and spurious ones
(with residues near zero, or far from the samples) are listed apart.

.. For readers of the code; the site lists these itself.

    project.py
        ``modal.project`` and its Projection; the energy norm both use.
    resonances.py
        ``modal.aaa`` and its Resonances: the poles of a response, beside eigenmodes (``Resonances.compare``).
    aaa.py
        The set-valued AAA algorithm itself, on any sampled functions (``set_valued_aaa``).
"""

from __future__ import annotations

from .aaa import RationalFit, set_valued_aaa
from .project import Projection, project
from .resonances import Match, Resonances, aaa

__all__ = ["Match", "Projection", "RationalFit", "Resonances", "aaa", "project", "set_valued_aaa"]
