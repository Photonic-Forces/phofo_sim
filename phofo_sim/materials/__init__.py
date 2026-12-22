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

    base.py
        `Constant`, `ThermalConstants`, `Material`, `Vacuum`, `Air`, `Isotropic`: what every material has, and the
        stress of a film before release.
    silicon.py
        `Silicon`, with its temperature- and wavelength-dependent data and their sources.
    gaas.py
        `GaAs`, as Balram et al. 2014 simulate it (isotropic or cubic stiffness); Primo 2021 AlGaAs.
    diamond.py
        `Diamond`, single-crystal at room temperature (Burek 2016's angle-etched crystals).
    metals.py
        `electrode_metal`: Nb, Al, Au, Ti, MoRe as isotropic solids, for electrodes on piezoelectric devices.
    oxide.py
        `thermal_oxide`: SiO2 as a solid film, with `silica_expansion`, α(T) for a cooldown; `sapphire_expansion`,
        sapphire's as a cooldown's substrate; `sapphire_crystal`, sapphire as an elastic substrate that moves.
    piezoelectric.py
        `GaP`, `AluminiumNitride`, `LithiumNiobate`, with their piezoelectric and electro-optic constants; `PZT`
        ceramics for the classic piezoelectric checks; quartz's constants (`quartz_mechanics`, in
        photothermal's `Quartz`); `cut`, `crystal_z_at` and `rotated_y_cut`, the rotations of crystal cuts.
    photothermal.py
        The materials of the photothermal cases: `Gold`, `Aluminium`, `Water`, `Glycerol`, `FusedSilica`,
        `Quartz`, `Sapphire`, `CalciumFluoride`, `SiliconNitride`, each with ε at a wavelength and named thermal
        sets (a reference, and each paper's own).
    optical_data.py
        Their dispersions (and silicon's in the visible), with sources: refractiveindex.info's data.
    tensors.py
        Voigt matrices and 4th-order tensors: rotation, mirror symmetry.
    waves.py
        Wavelengths and sound speeds in a material (what the mesh needs).
"""

from __future__ import annotations

from .base import (
    AIR_THERMAL,
    AIR_THERMAL_SETS,
    EPSILON_0,
    Air,
    Constant,
    Isotropic,
    Material,
    ThermalConstants,
    Vacuum,
    air_conductivity,
    air_density,
    air_heat_capacity,
    air_thermal,
    expansion_from_strain,
    film_stress_voigt,
    isotropic_stiffness,
)
from .diamond import DIAMOND_THERMAL, Diamond
from .gaas import GAAS_THERMAL_SETS, GaAs, algaas_primo2021, lame_to_young
from .metals import ELECTRODE_METALS, electrode_metal, metal_expansion
from .optical_data import Dispersion
from .oxide import sapphire_crystal, sapphire_expansion, silica_expansion, thermal_oxide
from .photothermal import (
    ALUMINIUM_THERMAL_SETS,
    CALCIUM_FLUORIDE_THERMAL_SETS,
    FUSED_SILICA_THERMAL_SETS,
    GLYCEROL_THERMAL_SETS,
    GOLD_THERMAL_SETS,
    QUARTZ_THERMAL_SETS,
    SAPPHIRE_THERMAL_SETS,
    SILICON_NITRIDE_THERMAL_SETS,
    WATER_THERMAL_SETS,
    Aluminium,
    CalciumFluoride,
    FusedSilica,
    Glycerol,
    Gold,
    Quartz,
    Sapphire,
    SiliconNitride,
    Water,
    fused_silica_thermal,
    gold_surface_damped,
)
from .piezoelectric import PZT, AluminiumNitride, GaP, LithiumNiobate, crystal_z_at, cut, rotated_y_cut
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
from .waves import (
    christoffel_matrix,
    fastest_sound_speed,
    mechanical_wavelength,
    optical_wavelength,
    slowest_sound_speed,
    stiffened_christoffel_matrix,
    wavelength,
)
