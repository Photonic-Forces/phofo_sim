"""Materials: the optical, elastic and photoelastic constants of each region of a model.

One Material object feeds every part of a simulation: the optical eigenproblem, the mechanical eigenproblem and,
later, g0. So these can never use different constants, such as ε = 12.1 in the eigenproblem next to n = √11.7 in
the g0 formulas.

Every constant records where it comes from. Call ``material.summary()`` to see them:

>>> si = Silicon()               # 295 K, 1550 nm, crystal [100] axis along x
>>> si.summary()
>>> si_cold = Silicon(T=0.01)    # dilution-fridge temperature

Units: SI (Pa, kg/m³), wavelengths in µm, temperatures in kelvin, angles in degrees.

Tensors are stored in Voigt notation, 6 x 6 matrices with the index order xx, yy, zz, yz, xz, xy. Strains in
Voigt notation are engineering strains (the shear entries are 2 S_yz, 2 S_xz, 2 S_xy). So::

    stress_I = Σ_J C_IJ strain_J      and      Δ(1/ε)_I = Σ_J p_IJ strain_J.

A piezoelectric crystal has e (3 x 6, C/m²: D_i = e_iJ strain_J + ε_ij E_j), the relative permittivity at the
mechanical frequency (``dielectric``, 3 x 3) and the electro-optic r (6 x 3, m/V: Δ(1/ε)_I = r_Ik E_k).

The tensors are given in the frame of the simulation, already rotated if the crystal is rotated.

The data behind the silicon model, and the checks of every coefficient, are in phofo_sim/benchmarks/BENCHMARK_DATA.md,
section "Silicon material parameters".

.. For readers of the code; the site lists these itself.

    Where things are:

    One file per material, named after it:

    air.py, water.py, glycerol.py
        `Air`, `Water`, `Glycerol`.
    silicon.py
        `Silicon`, with its temperature- and wavelength-dependent data.
    gallium_arsenide.py, gallium_phosphide.py, aluminium_nitride.py, lithium_niobate.py, pzt.py, quartz.py
        `GaAs` (and Primo 2021's AlGaAs), `GaP`, `AluminiumNitride`, `LithiumNiobate`, `PZT`, `Quartz`: the
        piezoelectric ones.
    diamond.py, sapphire.py, calcium_fluoride.py
        `Diamond`, `Sapphire`, `CalciumFluoride`.
    silica.py, silicon_nitride.py
        The amorphous films: `FusedSilica` (and `thermal_oxide`), `SiliconNitride`.
    gold.py, aluminium.py, drude.py
        `Gold`, `Aluminium`, and `Drude`, a metal of the Drude (or Drude-Lorentz) model.
    electrode_metals.py
        The elastic constants and α(T) of Nb, Al, Au, Ti and MoRe in one table, and `electrode_metal`, for an electrode
        that light does not reach.

    What they share:

    base.py
        `Material` (what every material is: give it your own tensors for one that is not here), `Isotropic`, `Vacuum`,
        `ThermalConstants`, `Constant`; the stress of a film before release.
    dispersive.py
        `DispersiveMaterial`: ε at a wavelength from a dispersion, and named thermal sets (a reference, and each
        paper's own).
    optical_data.py
        ε against the frequency (`OpticalData`), at a complex frequency too: the dispersions, with sources
        (refractiveindex.info's data), and the Drude model, with Lorentz terms if given.
    expansion.py
        α(T) from tables of the length against temperature.
    crystal_cuts.py
        `cut`, `crystal_z_at` and `rotated_y_cut`, the rotations of crystal cuts.
    tensors.py
        Voigt matrices and 4th-order tensors: rotation, mirror symmetry.
    waves.py
        Wavelengths and sound speeds in a material (what the mesh needs).
"""

from __future__ import annotations

from .air import AIR_THERMAL, AIR_THERMAL_SETS, Air, air_conductivity, air_density, air_heat_capacity, air_thermal
from .aluminium import ALUMINIUM_ELASTIC_SETS, ALUMINIUM_THERMAL_SETS, Aluminium
from .aluminium_nitride import AluminiumNitride
from .base import (
    EPSILON_0,
    Constant,
    ElasticConstants,
    Isotropic,
    Material,
    ThermalConstants,
    Vacuum,
    film_stress_voigt,
    isotropic_stiffness,
)
from .calcium_fluoride import CALCIUM_FLUORIDE_THERMAL_SETS, CalciumFluoride
from .crystal_cuts import crystal_z_at, cut, rotated_y_cut
from .diamond import DIAMOND_THERMAL, Diamond
from .drude import Drude
from .electrode_metals import ELECTRODE_METALS, electrode_metal, metal_expansion
from .expansion import expansion_from_strain
from .gallium_arsenide import GAAS_THERMAL_SETS, GaAs, algaas_primo2021, lame_to_young
from .gallium_phosphide import GaP
from .glycerol import GLYCEROL_THERMAL_SETS, Glycerol
from .gold import GOLD_ELASTIC_SETS, GOLD_THERMAL_SETS, Gold, gold_surface_damped
from .lithium_niobate import LithiumNiobate
from .optical_data import Dispersion, DrudeModel, OpticalData
from .pzt import PZT
from .quartz import QUARTZ_THERMAL_SETS, Quartz
from .sapphire import SAPPHIRE_THERMAL_SETS, Sapphire, sapphire_crystal, sapphire_expansion
from .silica import (
    FUSED_SILICA_THERMAL_SETS,
    SILICA_ELASTIC_SETS,
    FusedSilica,
    fused_silica_thermal,
    silica_expansion,
    thermal_oxide,
)
from .silicon import (
    PHOTOELASTIC_SETS,
    SILICON_DENSITY,
    PhotoelasticSet,
    Silicon,
    casimir_length,
    silicon_conductivity,
    silicon_dn_dT,
    silicon_duh_index,
    silicon_duh_permittivity,
    silicon_elastic_constants,
    silicon_expansion,
    silicon_expansions,
    silicon_heat_capacity,
    silicon_refractive_index,
    silicon_thermal,
    silicon_visible_permittivity,
)
from .silicon_nitride import SILICON_NITRIDE_ELASTIC_SETS, SILICON_NITRIDE_THERMAL_SETS, SiliconNitride
from .tensors import (
    VOIGT_PAIRS,
    cubic_voigt_matrix,
    hexagonal_piezoelectric,
    hexagonal_voigt_matrix,
    is_mirror_symmetric,
    piezoelectric_mirror_parity,
    proper_rotation,
    rotate_electro_optic,
    rotate_matrix,
    rotate_piezoelectric,
    rotate_voigt,
    rotate_voigt_about_z,
    rotation_about,
    tensor_to_voigt,
    trigonal_piezoelectric,
    trigonal_voigt_matrix,
    uniaxial_matrix,
    voigt_to_tensor,
    zincblende_piezoelectric,
)
from .water import WATER_THERMAL_SETS, Water
from .waves import (
    christoffel_matrix,
    fastest_sound_speed,
    mechanical_wavelength,
    optical_wavelength,
    slowest_sound_speed,
    stiffened_christoffel_matrix,
    wavelength,
)
