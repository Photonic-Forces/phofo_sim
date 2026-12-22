"""Heat: the temperature of absorbed light, its thermal modes, and the heat sources.

>>> source = thermal.absorption(model, optical_modes[0])           # q̂ ∝ ε|E|² in the solids, 1 W absorbed
>>> response = thermal.respond(model, source, omegas=[0, omega_m])  # T̂(r, Ω) per watt: the production route
>>> tm = thermal.modes(model, n_modes=50, source=source)            # τ_k and the share of each mode
>>> heating = thermal.heat(model, source, power=1e-6)               # steady ΔT, constants along their curves
>>> reduced = thermal.reduce(model, source, times=(1e-12, 1e-6))   # in time: a reduced model, any pulse after
>>> reduced.at(point, thermal.pulses.Gaussian(energy=1e-12, fwhm=1e-13, center=1e-12), times)
>>> stepped = thermal.transient(model, source, thermal.pulses.Step(1e-6), times)  # nonlinear: along the curves

.. For readers of the code; the site lists these itself.

    forms.py
        The heat equation (K - iΩC) T = ∫ q̂ v in SI units on the µm mesh, and its boundary conditions.
    parts.py
        Parts: an interface conductance G on named faces between regions, T one H1 space per part between them.
    sources.py
        HeatSource: volume absorption of optical modes, surface absorption, uniform sources.
    solve.py
        ``respond`` (a direct solve per frequency) and ``modes`` (K T = (1/τ) C T), with R_th and the thermo-optic
        shift; ``heat`` (the steady state at a power, by Newton, when constants follow their curves).
    pulses.py
        The absorbed power in time: Step, Rectangle, Gaussian, Exponential, Train, with their responses in closed form.
    reduced.py
        ``reduce``: the heat in time from a reduced model (rational Krylov), for any pulse and pulse train.
    laplace.py
        ``invert``: the heat in time by the inverse Laplace transform on a Talbot contour, the exact check.
    transient.py
        ``transient``: the heat in time by adaptive ESDIRK steps in the enthalpy, for constants along their curves.
    curves.py
        Constants at the local temperature: ThermalCurve (a material's curve as splines), ThermalState.
    thermo_optic.py
        ``thermal.thermo_optic``: the static shift of an optical mode by the heat it deposits (index and deformation,
        along the materials' curves), and the steady states of the cavity it makes nonlinear (bistability, the
        thermal triangle).
    particle.py
        ``thermal.particle``: a particle whose absorption follows its temperature, its steady states and in time.

Heat flows in the regions whose material has thermal constants (``Material.thermal``): Vacuum has none, Air does.
"""

from . import particle, pulses, thermo_optic
from .curves import ThermalCurve, ThermalState
from .forms import ThermalProblem, forms, radiative_coefficient, thermal_regions
from .laplace import LaplaceInversion, invert
from .parts import Parts
from .reduced import ReducedThermal, reduce
from .solve import Heating, ThermalModes, ThermalResponse, heat, modes, respond
from .sources import HeatSource, absorption, energy_density, from_density, surface_absorption, uniform
from .transient import Transient, transient
