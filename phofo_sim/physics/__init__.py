"""The equations, one folder per physics: the weak forms that every kind of solve assembles (solve/).

.. For readers of the code; the site lists these itself.

    problem.py
        EigenProblem: the assembled matrices A and M, and the conversion between λ and frequency.
    optics/
        Maxwell's equations for E (HCurl elements); ``optics.solve``; the complex mode volume and the shift of a
        small particle (mode_volume.py); the warning for a metal's ε taken far from where it is used (dispersion.py).
    mechanics/
        Elasticity of the solid regions (anisotropic C, any crystal orientation), the mirror conditions on oblique
        planes (constraints.py), a static stress (prestress.py, release.py) and thin films as plates (film/);
        ``mechanics.solve``.
    optomechanics/
        g0 of pairs of optical and mechanical modes, moving boundary, photoelastic and electro-optic.
    piezo/
        Piezoelectricity: the electric potential of a strain (electrostatics.py), its effect on the modes (modes.py),
        the coupled equations (coupled.py), electrodes as a circuit (circuit.py) and the admittance (admittance.py).
"""

from .problem import EigenProblem
