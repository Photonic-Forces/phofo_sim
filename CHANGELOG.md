# Changelog

Only changes that alter computed numbers for the same input are listed here, each marked **changes results**:
runs made before one of them may differ, and `ps.load` warns about runs older than such an entry. Everything
else is in the git history (`git log`), from 0.4.1 on.

An entry starts with `- **changes results**`, and its opening is not reworded afterwards: `ps.load` knows an
entry by its first 100 characters, and would warn about a reworded one again for every run saved before.

Entries marked **speed** are the exception: they change numbers by round-off only, `ps.load` does not warn
about them, and they say what was compared. Their gain is not stated until it is measured on a simulation
computer; the measurements are in
VALIDATION.md, "Faster paths of 7 December 2026".

## 0.5.0, 31 December 2026

- **changes results** (30 December 2026) `outcoupling.loss_rates` counts the light absorbed in a region with a complex ε, as
  a part of its own (``"absorbed in <region>"``). It was left out, so the parts did not add up to κ, `share` was a share of
  the light that leaves only, and `without` took the absorption for a part of every loss. The κ of each channel and wall
  is unchanged. For a mode solved with ``dispersive=True`` the stored energy has ε + ω ∂ε/∂ω: with ε alone the energy in a
  metal is negative. Without an absorbing material nothing changes.

- **changes results** (29 December 2026) The real g0 and the thermo-optic shift take the dispersion of a material into
  account: the energy of the mode they divide by has ε + ½ ω ∂ε/∂ω (``Material.dispersion``), as the complex coupling
  and the mode volume had. `Gold` and `Aluminium` have ω ∂ε/∂ω from their data (was 0), so for them the complex coupling
  and the mode volume change too. For the plasmon of a small metal sphere under a dilation dω/ω is -0.175, as the exact
  answer, where it was -1; for gold spheres of 60 to 10 nm radius it was 10 to 270 times too large. Without a metal or
  a dispersion of your own nothing changes.

- **changes results** (29 December 2026) The surface form of g0's moving boundary (``g_mb_surface``, the check beside the
  volume form) takes 1/ε of a region with a negative ε as it is; seen from its neighbour it was taken as 1, which gave
  the wrong sign for a metal. The volume form, the value used, did not have this.

- **changes results** (29 December 2026) The photoelastic and electro-optic terms of g0 no longer conjugate ε² with the
  mechanical motion. It turned the phase of the terms of a lossy material (complex ε) by 4 Im ε / Re ε, which moves
  g_κ; for a real ε nothing changes.

- **changes results** (29 December 2026) The thermo-optic shift of a material with a real, negative ε (a metal without
  loss) and a dn/dT is a number; it was nan. A complex ε, as that of `Gold` and `Aluminium`, did not have this.

- **changes results** (24 December 2026) `Gold`, `Aluminium`, `FusedSilica`, `Sapphire` and `SiliconNitride` are solids:
  they have E and ν (sapphire its stiffness) beside their light and heat, where only the separate `electrode_metal`,
  `thermal_oxide` and `sapphire_crystal` had them. A region of one now moves in the mechanics, is clamped on its `outer`
  faces, and in the heat equation those faces are held at the bath by default, as silicon's are (they were insulated
  unless named in `fixed=`). `mechanics=None` gives the material as it was. g0 raises for such a region if it moves, as
  for any solid without photoelastic constants: leave it out with `photoelastic_regions`. They expand when heated, by
  their α(T); `SiliconNitride` by 1.36e-6 1/K. One density each, for heat and for mechanics: silica 2201 kg/m³ in the
  heat equation (was 2200), sapphire 3986 (3980), quartz 2648 in both (2649; its waves are 1.9e-4 faster).
  `electrode_metal`, `thermal_oxide` and `sapphire_crystal` keep their numbers.

- **changes results** (24 December 2026) A heated solid whose thermal set gives no expansion α is no longer taken not to
  expand. `ThermalConstants.expansion` is None by default (was 0.0). `mechanics.release(temperature=...)`, the
  deformation part of the thermo-optic shift and the photothermal force then take α from the material's α(T)
  (`Material.thermal_expansion`) at the bath temperature, or along the material's curve; with neither they raise, where
  they gave no stress without a word: quartz heated by 10 K beside silicon, both clamped, carried 0 MPa. Give
  `expansion=0.0` for a material that does not expand. A set that gives α is unchanged, to round-off. An α(T) that
  depends on the direction is taken as such.

- **changes results** (23 December 2026) `driven.ports`: a port's mode keeps its part in the PML. NGSolve 6.2.2608
  evaluates an H(curl) field in a PML as 0 while the PML is set, and the mode was copied onto the model that way. It
  matters where the mode reaches into the PML: a lossless straight guide of 300 x 220 nm silicon (n_eff 1.39 at
  194 THz, smoke) transmits 1.0008 for 0.9943. The benchmark's guide, 529 nm wide, moves by 1e-6. Cuts, animations and
  3D views of optical modes show the field in the PML, where they showed 0.

## 0.4.1, 22 December 2026

- **changes results** (22 December 2026) The photoelastic set `"biegelsen1975_1.15um"` of silicon has p12 = 0.0093, as
  printed in Biegelsen 1975, Table I (was 0.0094). The default set, `"biegelsen1974"`, is unchanged. Of the
  benchmarks only `jansen2026` uses the set: its g0 moves by 2e-6 or less (relative), as it is nearly all
  moving-boundary. The photoelastic part of other modes moves more: p11 + 2 p12 changes by 0.24%.

## 0.4.0, 22 December 2026

- **changes results** (21 December 2026) Air's thermal constants come from the literature, not a software library:
  k along Lemmon & Jacobsen 2004 (`materials.air_conductivity`, already the k of `"lemmon2004"`), c_p as the ideal-gas
  mixture of N2, O2 and Ar along NIST-JANAF (`materials.air_heat_capacity`), ρ the ideal gas with M = 28.9586 g/mol
  and R = 8.314462618 J/(mol K) (`materials.air_density`). The default `Air()` (`"air_1atm_293K"`, 293.15 K): k +0.41%
  (0.02587 W/(m K)), c_p −0.07%, ρ −0.05%. Along `"lemmon2004"` only c_p and ρ change: −0.1% or less up to 800 K,
  −0.5% at 1000 K, −2.1% at 1600 K.

- **changes results** (21 December 2026) Jiang 2019 and 2020, the unit cells: beside each band deviation a row with
  our number of bands against theirs, which must be equal (the deviation takes each of their bands to our nearest
  one, so a missing or an extra band cost nothing). At smoke three counts differ, each by bands of ours just above
  their highest: Jiang 2019, y-symmetric at X 10 for 9 and y-antisymmetric at Γ 8 for 6, so `jiang2019.run_unit_cell`
  fails; Jiang 2020 at X 13 for 12. `jiang2020.WINDOW` ends at 4.0 GHz (was 3.6): their highest band at X, 3.43 GHz,
  was outside it and compared with our band at 3.10; the deviation at X is 1.3% for 2.1%. VALIDATION.md, "Review of
  the package code merged on 21 December", for this entry and the next four.

- **changes results** (21 December 2026) `experimental.phonon_conductivity`: ħ and k_B are those of `units` (ħ was
  rounded: 6e-10), so its conductivities move by 2e-9 or less (`accumulation` at 1 K by 1.4e-7); a negative
  `roughness` raises (it counted as diffuse), as do lengths that are not positive and temperatures outside 1-600 K,
  now in `model_conductivity` and `accumulation` too; `fuchs_sondheimer` takes the thin-film series below δ =
  1e-5 (1 − p), where its quadrature lost accuracy (31% at δ = 1e-9; no film of the benchmark is that thin).

- **changes results** (21 December 2026) A Bloch cell with a lossy material and no PML (a complex permittivity or
  stiffness) is declared complex symmetric at phases ±1 and general elsewhere, not Hermitian
  (`physics.problem.symmetry_of`, `has_loss`). Its modes are scaled to xᵀMx = 1 (was the real part of xᴴMx); the
  frequencies are the same. The factorization found such a cell not Hermitian and fell back to the general solver
  with a warning of a mistake in a form; that warning is gone. No built-in cell is one.

- **speed** (21 December 2026) A Bloch problem with a PML whose phases are all ±1 (Γ, the zone edge, a periodic cell
  lit at k∥ = 0) is declared complex symmetric, not general (`physics.problem.symmetry_of`, `real_phases`): the
  LDLᵀ factor is about half the LU one (the film cell at smoke 0.38 for 0.71 GB, the disks 0.86 for 1.65), and a
  sweep at normal incidence keeps one ordering. Compared at smoke, old against new: R, T, A and the order amplitudes
  of a film and of lossy disks to 5e-14, the optical and mechanical bands of cells with a PML at Γ and X to 3e-11 (a
  nearly degenerate pair; two runs of the old code 2e-10) and 1e-15. At full (a workstation, the C-hole mirror cell at
  X): the same band edges, the factor 12.9 GB for 24.4 at 763 thousand unknowns. Not timed.

- **changes results** (21 December 2026) `piezo.transduction` with an odd mirror plane gives its rows per terminal
  volt, the volt of C_ii, `piezo.admittance` and `lumped_circuit`: C_m is 2 Γ²/k per odd plane (was Γ²/k, the
  port's) and L_m, R_m half of what they were, so k² = C_m / (C0 + C_m) and `lumped_circuit` are about twice as
  strong there (free block, z odd: k² 0.033 → 0.064) and agree with the coupled admittance.
  `Capacitance.port_capacitance` and `port_factor` give the port's values, `TransductionTable.coupling(...,
  port=True)` takes them. Without an odd plane nothing changes. VALIDATION.md, "Review of the code merged from 15 to
  18 December", for this entry and the next ten.

- **changes results** (21 December 2026) `piezo.static` and `PotentialSolver.solve` apply every driven voltage: with
  more than one, only the last was applied (the others were 0 V). `piezo.static` scales a traction by the reference
  density of all materials, as the matrix: with a held solid of another density beside the moving one, its
  displacements, charges and sensor voltages were off by the ratio of the densities.

- **changes results** (21 December 2026) `piezo.potentials` leaves a coupled mode's potential as solved (it replaced
  it by the first-order potential of the electrodes given). The mode's kinetic energy in `electric_energy_share` is
  integrated at order 2p + 2 (was 6: the same to 1e-13 up to order 3).

- **changes results** (21 December 2026) One ε₀, scipy's CODATA 2022 value, also for the dielectric constants
  tabulated in F/m (LiNbO3 of Warner, PZT-4, quartz: 6.8e-10 relative, they used the 2018 value).
  `thermal_oxide` has the static dielectric constant 3.9: the electrostatics on SiO2 used n² = 2.09 with a warning.

- **changes results** (21 December 2026) `released.shape()` holds the outside faces of the model, the PML and held
  regions only (it is g0's extension): it held every named face, so the deformation was zero on named faces inside
  the air (a `model.Film`'s layer, a far vacuum, a named face between air and PML). Models without such a face are
  unchanged (18 frequencies on a released block to 11 digits).

- **changes results** (21 December 2026) `g0(photoelastic_regions=...)` given as a generator gave g_pe = 0 for every
  pair after the first, and a name that is not a solid region was dropped without a word: the regions are a tuple
  now, and an unknown name raises.

- **changes results** (21 December 2026) `chain.unit_cell` and `layered.cell`: `vacuum_maxh` holds when the model has
  an optical nominal frequency (the mesher overwrote it with the vacuum's wavelength size), so such a cell has a finer
  vacuum (5,692 → 8,135 elements for 0.05 µm on the test cell). Mechanics-only cells, and every benchmark, mesh as
  before.

- **changes results** (21 December 2026) Periodic cells: `travelling_orders` finds every travelling order on a skewed
  or hexagonal lattice (it bounded the indices by the reciprocal vectors' lengths, and missed orders of lattices wider
  than about 20 wavelengths: ΣR and ΣT came out low); `PeriodicResponse.transmittance` is nan below an absorbing
  half-space (was 0); `amplitude()` without a polarization takes the incident wave's (was "s", so about 0 for p) and
  raises for a mix. The warning for an order near grazing is replaced by one for an order of the scattered field that
  comes back through the PML with more than 1e-3 of the incident amplitude (`pml_returns`, `PML_RETURN_WARNING`). No
  computed field changes.

- **changes results** (21 December 2026) `weaver2024`: −30° (`ANGLE`) is the default angle of `block`, `beam`,
  `mesh_beam`, `run_beam` and the first of `run_block`, which is what the 15 nm wall film was fitted at: `run_block`
  at smoke compares 4.933 GHz (2.2%; it compared the +30° block's 3.071 GHz, 39% off) and marks the comparison as one
  by construction. The modes shorted and open are paired by their ρ-weighted overlap (`piezo.shorted_and_open`), and
  `run_beam`'s g0 rows are matched by mode number.

- **changes results** (21 December 2026) `chiappina2023`: with `half="y"` the niobium fingers keep the mirror
  condition on y = 0 (their cut faces were renamed to electrode faces, so they were free there): `run_piezo_box` with
  `half="y"` and `run_transducer` change. The transducer's cavity is centred on hole 13 (`OMC_CENTRE`; it was hole 14),
  with the light out to `LIGHT` = 5.10 µm (was 4.69). Both have since run at full (VALIDATION.md, "Review of
  the code merged from 15 to 18 December"). The box with `half="x"` is unchanged.

- **changes results** (21 December 2026) Benchmarks: a `BenchmarkReport` without comparisons fails (it passed), so
  `bulk_waves` compares its count of waves and `pzt_disks.run` refuses a ratio without a reference; a comparison that
  agrees by construction is marked (`Comparison.by_construction`, left out of `BenchmarkReport.checked`: Chu 2017's
  formula g and two offsets, Shao 2019's mode frequency, Weaver's block frequency, Jiang 2019's p'₂₂). The HBAR free
  spectral range is the median spacing of the longitudinal modes (was the mean: Han 9,143,237 → 9,143,218 Hz, Chu
  13,284,883 → 13,284,898 Hz at smoke), and the NIST drums take Peterson's families from their symmetry classes (the
  same to 7e-12). Labels changed: piezo_statics and pzt_cube name their source, plate_waves "K² (abs.)", nist_drums
  "σ_xx = σ_rr", Sarabalis' k² without the reference value in the name.

- **speed** (21 December 2026) `driven.solve` on a periodic cell assembles once and keeps one solver when k∥ does not
  change with the frequency (normal incidence, or a given `k_parallel`). Compared: R, T, A, the order amplitudes and
  the field of nine solves at smoke, the same to 2.8e-14 and 8.5e-14 (two runs of the old code: 1.6e-14, 1.0e-13).
  `piezo.admittance` and `piezo.static` read the charges from the assembled matrix instead of integrating them: 268
  quantities the same to 1e-13.

## 0.3.0, 18 December 2026

- **changes results** (17 December 2026) `bochmann2013`: the Al films are 150 nm each (`METAL`, was 100 nm), so the
  extensional modes fit at L_e = 50 µm (was 60; Fig. 1a shows ≈52) and C is 14.4 fF (was 17.3, against 12). The static
  tuning scales η by the cavity's 196 THz (`F_CAVITY`, Fig. 1d), not the centre cell's band edge at 209 THz: 429 MHz/V
  at 50 µm at smoke (was 577 at 60 µm).

- **changes results** (17 December 2026) `stockill2022.run_coupling` compares k² against 4.2e-7, the k² of a lossy BVD
  fitted to Stockill's Fig. S1 curve (`k2_eff`; was 1.59e-6, their quoted extrema number, now `k2_quoted`). The FE
  numbers are unchanged; the reference, the relative errors and the notes change: `lossy_bvd` (their curve's k² and Q
  from its Δf and depth, in closed form) replaces `matching_loss`, and the notes give our circuit swept with their Q in
  place of the two old BVD-extrema readings.

- **changes results** (17 December 2026) `arrangoiz_arriola2018.run_cavity` compares g at their mode's share of energy
  in the defect, g √(share_mode2 / share) with share_mode2 = 0.37 read off Fig. 7(a), in place of g itself; g and the
  share are in the notes. The comparison is renamed ("localized mode, largest g, at their share: ..."). At smoke it is
  2.53 MHz (was 3.67) and passes.

- **changes results** (17 December 2026) `mirhosseini2020.run_unit_cells` compares the cells as ED Fig. 3 was computed
  (`CELLS`): the original cell is Chan 2012's mirror cell, 366 × 165 nm, in isotropic Si (E 170 GPa, ν 0.28, ρ 2329;
  `isotropic_silicon`), and the modified cell ED Fig. 2d's 189 × 320 nm in Chan's Si. The printed hole sets (`PRINTED`)
  are reported in the notes, not compared. `run_omc` compares √Σ g0² over the confined breathing modes in 4.7-5.6 GHz
  against 1.09 MHz (was the largest single g0) and reports the largest; it takes a `taper` (`TAPERS`: "chiappina", the
  default and the old beam, "smoothstep 350", "quadratic 327").

- **changes results** (17 December 2026) `lagala2022.run` compares a/b at each notch with the paper's Fig. 5(c), three
  devices averaged (`fig5c_ratio`, tolerance `ratio_rel_tol` 3%), and the 10 µm common mode and its a/b only as notes
  (`UNMATCHED_COMMON`). The
  computed frequencies are unchanged. `lagala2022.structure` and `lagala_oxide.structure` take `notch_width` (default
  `NOTCH_WIDTH`, the layout's 1/3 of the width, as before).

- **changes results** (17 December 2026) `jiang2020.run_unit_cell` compares our frequencies times 0.93
  (`simulation_scale` in references.toml): Jiang 2019's Fig. 4 shades the mirror cell's simulated gap 0.93 times its
  Fig. 1(d)'s, and Jiang 2020's Supp. Fig. 1 fits our coupled bands divided by 1.07-1.08. The factor is fixed, not
  fitted; the best-fitting scale and our unscaled window are among the notes. Smoke, coupled: window at X 1.489-1.841
  GHz (was 1.601-1.980), mean band deviations 1.4 % and 2.1 % (were 5.5 % and 4.3 %).

- **changes results** (17 December 2026) `burek2016`: the heating beside Ortiz's Fig. 7 is solved on a model of its own,
  Burek's design clamped 3.41 mirror periods past its last hole as Ortiz's silicon beam (`heating_design`,
  `ortiz_end_periods`; 1.979 µm, was half a period). The deformation per kelvin of peak temperature falls from 15.38 to
  10.88 pm/K (a lean smoke level). The shift is compared per unit frequency with the tangent of Ortiz's points at 293.15
  K (`ortiz_shift_per_K_tangent`), and the ratio to their uniform estimate is gone. `run` now solves the optics twice,
  and its results add "heating_cavity"; `heating_notes` takes the level, not a model.

- **changes results** (16 December 2026) `weaver2024`: the MoRe on the block's walls is 15 nm thick (`WALL_METAL`,
  fitted; was 45 nm, as on the flat, which `METAL` keeps for the tracks). The block alone's most strongly coupled
  mode at −30° moves from 4.180 to 4.933 GHz (k² 0.060 to 0.067), and `run_block` passes against 5.043 GHz.

- **changes results** (16 December 2026) `weaver2024.beam` drills Chan 2012's taper (`weaver2024.taper`, a
  `ChanDesign`: 7 tapering holes, η = 1.0, centre cell 368 nm, 14 holes a side), fitted to Weaver's Fig. 1d and van
  Thiel 2025's SEM, in place of 2 defect spacings, a 3-step linear transition and 15 holes a side; no hole is cut
  by the far clamp any more. `hole_list` returns each hole's cell length (was its spacing), and the light reaches 4
  waveguide holes past the taper at smoke and 5 at full (was 6 and 7 past the transition; x_pml 5.208 µm at smoke,
  was 5.222).

- **changes results** (16 December 2026) `weaver2024`: the geometry checked against the SEMs:
  the first hole on either side of the block 0.13 µm
  from its base (`FIRST_HOLE`, was 0.21, read from the top face); 4 waveguide holes on the resonator side between
  the tracks (`RESONATOR_HOLES`, was none), and on `block`'s stub the 3 that fit; the tracks 160 nm wide (`TRACK`,
  was Table S1's 130). The cavity's centre is 6.563 µm from the block's base (was 7.147 before the Chan taper).
  `run_block` takes the mode with the largest k² in 3-6 GHz (`BLOCK_WINDOW`, was 4.5-5.5, which held only weakly
  coupled stub modes), and `run_beam` solves 3.6-5.9 GHz (`MECHANICAL_WINDOW`, was 4.4-5.9) to keep the block's
  strongly coupled modes.

- **changes results** (16 December 2026) `jiang2019.run_g0` has the air and PML of `geom.surroundings`, 0.75 and 0.5
  µm, at both levels (was 0.4 and 0.4 at smoke, 0.6 and 0.5 at full), and keeps only modes with at least half their
  energy in the taper. At smoke the thin PML had ranked a 191.8 THz optical mode (Q 834) above the 199.8 THz one (Q
  677); with 0.75/0.5 the latter has Q 2920 and is picked: g0 at X-cut 135° 93.5 → 163.8 kHz (theirs 222), g_MB 2.0
  → 6.6 kHz, the breathing mode 2.229 → 2.165 GHz. The full result (225 kHz) was at 0.6 µm of air.

- **changes results** (16 December 2026) `burek2016` smoke has 0.75 µm of air (was 0.5): 195.115 → 195.124 THz,
  x_zpf 3.048 → 3.007 fm (flapping) and 2.122 → 2.091 fm (swelling); all comparisons still pass.

- **changes results** (16 December 2026) The shield cells of `jiang2019` and `chiappina2023` are built by
  `geom.chain.unit_cell`: the same solids and face names, but the mesh differs (the tether's width probe in group
  "width", at the first layer's mid-height). At smoke the shield's complete gap moves by 5e-4 (Jiang 1.8749 →
  1.8739 and 2.5515 → 2.5509 GHz) and 5e-5 (Chiappina 4.5739 → 4.5741 and 5.4602 → 5.4602 GHz); passes and fails
  are unchanged. Arrangoiz-Arriola's cell and cavity beam, also by `geom.chain`, mesh exactly as before.

- **speed** (16 December 2026; gain not yet measured on a simulation computer) `direct.real_symmetry` takes a real
  Hermitian matrix as real symmetric too, so a release with a Bloch condition at Γ is factorized in real arithmetic (MKL
  PARDISO type -2), as one without a Bloch condition already was. Bloch phases within 1e-12 of ±1 or ±i are taken as
  exactly that (`problem.exact_phase`; exp(iπ) left imaginary parts of 1e-17 in the matrices). New, off by default:
  `eigen.solve(..., real_arithmetic=True)` (through `EigenProblem.solve`, and `predict_memory`) factorizes A - σM in
  real arithmetic when A, M and the shift are real: no PML or losses, no Bloch condition or one at Γ or the zone edge;
  `info["factorized_as"]` says which was used. It trades time for memory: on a 3D mechanical supercell at k = 0
  (391k unknowns, a workstation) the factor took 0.65 of the memory, but a mode solve 10% longer, as each of ARPACK's complex
  solves reads the real factor twice (VALIDATION.md, "Faster paths of 7 December 2026"). On a beam octant and on a Bloch
  channel at Γ and at the zone edge the eigenvalues agree with the default to 1e-10 and the modes up to a phase
  (`test_eigenvalue_forms.py`, `test_eigenvalue_bloch.py`); on the supercell all 17 frequencies to 7e-16.
- **changes results** (9 December 2026) The adjoint of a complex mode of the pixel model (an absorber's
  quasi-normal mode, `design.elastic2d.Adjoint.solve`) projects all of q·g out of the right-hand side, not its
  real part: `float(q @ g)` dropped the imaginary part, with a `ComplexWarning` at every gradient, and left that
  part along M q in a system singular along q. Real modes are unchanged.

## 0.2.1, 15 December 2026

- **changes results** (11 December 2026) g0's moving-boundary term (volume form, the value used) divides by xᵀ M x
  of the optical eigenproblem: ∫ ε E·E over the model with the mass form assembled on the optical PML, where NGSolve's
  `Integrate` had not applied the PML as the eigenproblem does (0.986 - 0.0096i for xᵀ M x = 1 on a mode of Q 31). The
  term is now the derivative of the complex eigenvalue, to 1e-6 against a finite difference (VALIDATION.md, "Complex
  coupling: the shape derivative of the complex eigenvalue"). g_MB changes by about the mode's share in the PML: 1.4% to
  42% on the leaky modes (Q 2 to 31) of the three-hole test beam, 4.7e-4 on the Mie sphere's TE₅ and TM₅ (Q 4200; the
  dilation's volume form −1.00015 → −1.00039 and −0.99986 → −1.00032 at smoke, exact −1); g_PE and the surface form do
  not change. New, off by default: `g0(..., dissipative=True)`, the complex coupling (g_ω, g_κ).

## 0.2.0, 15 December 2026

- **changes results** (14 December 2026) Zograf 2017 (B3, `zograf2017`) compares its Fig. 6b peaks and gold with
  their model's curve, read at 600 dpi (150 K at 159.5 nm, 543 K at 229.6 nm, gold 135 K), where it compared with the
  text's "about 100 K" and "about 600 K", which are the measured circles, and "about 130 K" for gold; gold is now
  swept over D = 100-350 nm, their axis, not to 400 nm. Ours is unchanged (smoke 127.6, 494.4 K; gold 127 K at 350
  nm); its error against the paper turns from +28% and -18% to -15% and -9%. VALIDATION.md, "Fig. 6b: the curve,
  not the circles".

- **changes results** (14 December 2026) A material on a thermal curve whose temperature leaves the curve's data
  (`ThermalConstants.limits`) somewhere is held at the data's ends there, with one warning per region: k, ρc_p, α
  and dn/dT constant at the end's values, the enthalpy and its integrals on along that constant. Before, a range
  beyond the data raised a ValueError, and above the top of the data the splines ran on along their last slope; a
  curve is still refused if the region's mean temperature leaves its data. The ringing of a projected warm start
  (`thermal.transient(..., initial=...)`) below 1 K no longer makes every stage sample the curves again (the stall
  that kept a block on fused quartz below 0.1 ns after 20 minutes): coverage is now checked on the clipped range.
  Runs whose temperatures stayed inside the data are unchanged. VALIDATION.md, "A silicon nanoblock cooling on
  quartz", "Held at the data's ends".
- **changes results** (14 December 2026) Duh 2020 (B4: `duh2020`, `duh2020_steady`) reads Table 1 as curves in T:
  the quartz is fused quartz along NSRDS-8 (`duh2020.table1_quartz`) and the air along Lemmon & Jacobsen 2004
  (`AIR_THERMAL_SETS["lemmon2004"]`), where the quartz was crystalline at 8.7 W/(m K) in the cooling and 1.29 or 8.7
  under light, and the air at 0.0262. Crystalline quartz is kept as `quartz("crystalline")`, the variant their Fig.
  4b cools as; `cooling` no longer steps the first 2 ps at the bath (`HANDOVER` is gone). VALIDATION.md, "A silicon
  nanoblock cooling on quartz", "On Table 1's curves".

- **changes results** (13 December 2026) `thermal.transient` measures a step's error against the largest |ΔT| at
  its start or end, or against a floor where that is smaller: 1e-6 (`transient.NEGLIGIBLE`) of the rise the pulse's
  whole energy would give the model's heat capacity. Before, the error was relative to the rise alone, and the time
  before a late pulse, where the rise is the far tail of a Gaussian, was resolved to the tolerance of nothing: a
  Gaussian centred 24σ after t = 0 took 1,324 steps, 1,228 of them before -5σ. It now takes 129, and agrees with the
  reduced model to 7.6e-5, as centres at 5, 12 and 45σ do. A pulse that starts at t = 0 is stepped as before or a
  little less often (the slab's Gaussian: 492 steps for 662, the printed digits the same). VALIDATION.md, "Review
  of the heat-in-time and nanoparticle code".
- **changes results** (12 December 2026) The curves of a material (`ThermalState.cover` and `fit`, and the
  stepper's check that a rise is still within them) follow the range of ΔT in their own region, not over the whole
  mesh. Before, a region that heated more or cooled below the bath (the oil next to a warm silicon block, by -545 K
  while a warm start rings) counted against silicon's curve: it widened its sampling, or stopped the run as outside
  silicon's data. Where the region with the curve is the hottest, nothing changes; elsewhere a curve is now sampled
  over a narrower range, finer, and the numbers move by the sampling's error ((ΔT_s)² k''/8). VALIDATION.md, "A
  silicon nanoblock cooling on quartz".
- **changes results** (12 December 2026) `thermal.reduce` makes its space orthonormal in C by Gram-Schmidt (twice),
  keeping a solve whose new direction is more than 1e-10 of it. Before, it cut the eigenvalues of the Gram matrix at
  1e-12 of the largest, a direction of 1e-6 in norm, as large as the default tolerance: a refinement that missed by
  about 1e-6 added nothing, and the model refined the same checks until `max_solves` (80) and warned. The heated
  bar at order 4 now finishes in 33 solves, its energy balance 5e-12 (was 5.2e-7), its error against the series
  3.6e-6 (was 5.2e-5). Models that finished before move by about their tolerance. VALIDATION.md, "Heat in time
  against exact answers".
- **changes results** (11 December 2026) `thermal.transient` factorizes C + γhK of the linear heat equation by
  Cholesky (MKL PARDISO type 2, `linalg.ShiftedSolver(..., positive_definite=True)`), with interfaces too, in
  place of the symmetric indefinite (type -2) or, through interfaces, the general factorization. The indefinite one
  perturbed pivots when the mass diagonal spans many decades (order 4: 1.2e-8) and left solves inaccurate to 1e-5
  to 1e-2, which slowed the step control to a crawl; where refinement had repaired it (order 3), the numbers move by
  round-off. The Newton path is unchanged. VALIDATION.md, "Heat in time against exact answers".
- **changes results** (11 December 2026) A material's curves are looked up in the rise above the bath, not in the
  absolute temperature (`ThermalCurve.lookup`, read by `thermal.heat`'s Newton and `thermal.transient` along the
  curves), on samples placed at offsets from the bath, with ∫ ρc_p dT zero at offset 0. In T₀ + ΔT a rise of 1e-6 K
  at 30 K kept 1e-9 of its digits, and the stored heat with it: the stepper's Newton could not reach its tolerance
  and a heating of 1 mK or 0.1 K at 30 K stopped at t = 0. Those now run (to `thermal.heat`'s steady state within
  1.6e-7); otherwise the numbers move by round-off (the Hauer claw stepped: Kirchhoff to 5.74e-5 before and after).
  VALIDATION.md, "Heat across interfaces".
- **changes results** (11 December 2026) A material's curves (`physics/thermal/curves.py`, `ThermalCurve`) go on
  below their lowest sampled temperature: k, ρc_p, α and dn/dT as constants, their integrals (∫ α dT, ∫ dn/dT dT)
  along them. Before, an NGSolve BSpline gave 0 there, so a high-order field that dipped below the sampled range
  between the vertices (where `ThermalState.range` does not look) saw k = ρc_p = α = 0 at those quadrature points.
  Inside the sampled range nothing changes. Found when stepping the Hauer claw from 4.2 K, where it stalled Newton
  (VALIDATION.md, "Heat in time against exact answers").
- **speed** (11 December 2026; gain not yet measured on a simulation computer) `thermal.heat`'s Newton factorizes
  its tangent in real numbers (the heat equation is real), keeps the factorization while its steps
  shrink by more than 4 times each (`RENEW_ABOVE`), solves the stages of a power ramp before the last to 1e-4
  (`RAMP_TOLERANCE`; the last one, and the polish, to the tolerance as before), and starts each stage from the
  last one plus the tangent's J⁻¹ b ΔP. On the Hauer claw at smoke (`hauer2019.run`, 6 µW) T_f is the same to 8
  digits at the three points compared; 90 Newton steps and 91 factorizations became 71 and 16.
  `linalg.ShiftedSolver` no longer factorizes again for the λ it factorized last (the same numbers).
- **speed** (11 December 2026; on a workstation 27% faster at smoke and 31% at full, VALIDATION.md, "Heat in time against
  exact answers") `thermal.heat`'s Newton reads k and
  k' at the quadrature points from values it updates once per state (`curves.AtPoints`), instead of evaluating
  NGSolve BSplines in every assembly, and assembles K(ΔT) ΔT as one vector. The `ThermalProblem` it hands out
  (`Heating.problem`, which `respond(around=)` and `modes(around=)` build on) is still assembled with the splines, at
  the same state as before. On the Hauer claw at smoke the rise is the same to 3e-13, with the same 71 Newton
  steps; on the heated bar to 8e-15. The heating took 1.8 s against 4.6 s (office desktop, same day).
- **speed** (11 December 2026; on a workstation the claw's stepping 2 to 3 times faster at smoke and 30% at full,
  VALIDATION.md, "Heat in time against exact answers") `thermal.transient` along the curves
  reads k, k', ρc_p and H at the quadrature points from values it updates once per state (`ThermalCurve.lookup`,
  the same pieces as the splines) instead of evaluating NGSolve BSplines in every assembly, and assembles its
  residual as one vector. The forms equal those with the splines to 1e-12 (`test_thermal_time.py`). On the Hauer
  claw at smoke (T7, office desktop) the stepping took 15 s for the same 1,015 Newton steps; on the workstation it was 116 s.
- **speed** (7 December 2026; gain in VALIDATION.md) `benchmarks.ortiz2024.run` meshes the cavity and solves
  its optical mode once, not once in conducting air and once in vacuum: to the light that air is vacuum, so the
  two were the same mesh and the same optical problem. The model in vacuum is made on the mesh of the one in air
  (`ortiz2024.in_vacuum`). At smoke with the light at order 1 (the benchmark's order needs 13 GB): the two meshes
  are the same to the last bit of every vertex, the mode is the same (186.776489556 THz), and the deformation,
  shift, peak temperature and thermal resistance in vacuum agree with those on its own mesh and mode to 5e-15.
- **speed** (7 December 2026; memory, not time; measured at 0.4 million unknowns, VALIDATION.md) A mode solve
  holds two copies of its matrix less while PARDISO factorizes, and the memory limit counts the eigensolver's vectors.
  `linalg.eigen.solve` gives `direct.factorize` a function that makes A - σM; `factorize` drops that matrix and
  its scipy copy once PARDISO has the upper triangle, before the analysis and the factorization (both were held
  until the factorization was done), and takes the products for its symmetry test and solve residual from A
  and M. Every other `factorize` drops its scipy copy the same way. ARPACK's vectors (40 for up to 10 modes,
  and 4 of work: 6.5 GB at 9.3 million unknowns) were not counted anywhere: they are now in the check of
  `ps.limit_memory` (`reserve_gb`), in the solve's `info["krylov_gb"]`, and in the `predicted_gb` of
  `ps.predict_memory`, which is larger by that much and takes `n_modes`. The size of the Krylov space is
  unchanged. A solve that passed the limit by less than its vectors is now refused. At smoke (three-hole beam,
  optics, 131,424 unknowns) the process holds 1.29 GB instead of 2.04 GB when PARDISO starts on a factorization
  predicted at 1.95 GB, with the same factor (76,500,641 nonzeros); the frequencies, g0 and release numbers of
  the smoke models are the same bit for bit.
- **speed** (7 December 2026; gain in VALIDATION.md) The sums over thermal modes integrate the mesh once, not
  once for each mode: `om.thermal_mode_forces` and `thermo_optic.mode_couplings` assemble the force and the
  thermo-optic shift, which are linear in the temperature, as functionals on the thermal space
  (`ThermalModes.thermo_optic_functional`) and take a dot product with each mode. The force's normalization is
  taken from `om.thermal_force` on one mode. On the heated bar at smoke the 149 forces and 200 couplings agree
  with the integrals of each mode's field to the round-off of the largest (1e-12;
  tests/test_thermal_functionals.py).
- **speed** (7 December 2026; gain in VALIDATION.md) `thermal.heat` makes the space and the forms of its Newton
  steps once for each sampling of the curves and assembles only K again as the temperature moves (C once, for
  the problem it returns); it built the space, K, C and the clamped unknowns anew three or more times in every
  step. `thermo_optic.shift_curve` makes one `Coupling` for all its powers (`static_shift(..., coupling=)`,
  `static_shift_coupling`): the extension into the air is factorized once and the optical mode integrated once.
  The release is still assembled and factorized for each power. At smoke: three heatings (5, 20 and 36 Newton
  steps, the last with the power ramped up at a bath of 10 K) give the same steps and temperatures bit for bit;
  the curve's three powers give `static_shift` of each power alone to 12 digits.
- **speed** (7 December 2026; gain in VALIDATION.md) `driven.solve` keeps PARDISO's ordering across its
  frequencies (`linalg.linear.ShiftedSolver`): A and M are taken from NGSolve once, as their stored halves on
  one sparsity pattern; the analysis runs for the first frequency, with `ps.limit_memory` checked before its
  factorization; every further frequency is the numeric factorization alone
  (`MklPardiso.refactorize_values`). The factorization's test solve, whose result was dropped, is gone; each
  solution's own residual is measured and refined as before. Other backends, and a problem that fails the
  symmetry test, solve each frequency on its own as before. At smoke: the box's 16 solutions agree to 3e-14 and
  the three-hole beam's 9 (within 3 linewidths of its resonance) to 1e-12, residuals as before; the straight
  waveguide between two ports gives the table of 20 November in every digit but the last of one.
  `thermal.respond` (a general matrix, analysed with its values) and the wavevectors of `bloch.solve` are as
  before.
- **speed** (7 December 2026; gain in VALIDATION.md) `optomechanics.g0(..., coupling=)` takes a `Coupling`
  (`om.Coupling.for_modes(optical)`) to use for several calls on one Model: the extension into the air is then
  factorized once for all of them, and the integrals of an optical mode are done once. With or without one, the
  extension is factorized only when a mechanical mode that couples by symmetry needs it, and no optical mode is
  integrated for a call whose mechanical modes all have symmetry factor 0. `g0` closes the Coupling it makes
  itself. The zipper and snowflake scripts (`validation/prestress/`, `validation/snowflake_cavities/`) share one. The rows are those of
  separate calls to 1e-12 (tests/test_g0_coupling.py); the Chan 2009 zipper's coupling table at smoke (19
  labels, 14 of them 0 by symmetry) is the one of 17 November in every printed digit.
- **speed** (7 December 2026; gain in VALIDATION.md) `optomechanics.g0` continues the displacement into the air
  with one scalar Laplace matrix, factorized in real arithmetic on the free DOF of each component (one
  factorization for each distinct set: three with three mirror planes, one without any), in place of the matrix
  of the vector space, which stored a 3 x 3 block with six zeros for every pair of nodes and was factorized
  complex. On the three-hole beam at smoke: 114,263 stored entries for 1,028,367, and factors of 0.82 million
  real entries for 2.39 million complex ones. The extended displacement of its four mechanical modes agrees to
  6e-15 and the 16 rows of its g0 table (g_MB, g_PE, the surface form) to 1e-15, old against new on the same
  modes. `Extension.factorization` is now the list `Extension.factorizations`.
- **speed** (7 December 2026; gain in VALIDATION.md) Real matrices are factorized in real arithmetic by MKL
  PARDISO (matrix type -2 instead of the complex symmetric type 6: half the memory of the factor): the linear
  release of `mechanics.release` and `film.release` when its matrix has no imaginary part
  (`linalg.direct.real_symmetry`), the Newton tangents, the buckling onset and the arc-length tangents of the
  nonlinear releases, and the pixel model's modes and adjoint (`design.elastic2d`). `linalg.linear.solve` keeps a
  real right-hand side real for a `"real_symmetric"` matrix. Other backends factorize as before. Compared at
  smoke size before and after: the beam-column past buckling takes the same 26 Newton steps through the same 3
  load steps, with no perturbed pivots, and its displacement agrees to 1e-15; the other releases, the film and
  the pixel model's adjoint agree to the run-to-run noise of the old code (1e-10 or better).
- **changes results** `film.release` is geometrically nonlinear by default (30 November 2026): the strain of the
  film's in-plane displacement is the Green-Lagrange strain ½ (Fᵀ F − I), solved by Newton's method from the
  linear release, and the released stress its second Piola-Kirchhoff stress. The linear release measured strain as
  if nothing turned in the plane, which gets the stress wrong where a release turns beams (a ring pulled sideways
  at its junctions), and the dilution of the modes that bend there with it. On the validated films: the Shin 2022
  spiderweb's optimised mode D_Q 3.81×10⁵ → 4.99×10⁵ (0.75 → 0.98 of the paper's) and its fundamental +2.7%; the
  Reinhardt 2016 trampoline's seven modes D_Q +0.8 to +1.0%; frequencies by 0.1% at most; the Bereyhi 2022 tree, a
  clamped string and a film free to shrink as before, to 1e-3 (VALIDATION.md, "Stressed films: Mindlin plates and
  a nonlinear release"). `film.release(sheet, nonlinear=False)` is the old release. Also new, off by default and
  changing nothing: `film.solve(..., plate="mindlin")`, the Mindlin plate.
- **changes results** The effective mass and x_zpf of a mechanical mode are those of the point that really moves
  most (7 December 2026): `largest_displacement` reads the displacement at the vertices from the unknowns of the
  field. It evaluated the field at each vertex, which finds the vertex in one of the elements around it; for a
  vertex on the surface of a solid that can be an element of the air, where the displacement is 0, and the largest
  displacement, which usually is on a surface, was then missed. On the three-hole beam of the tests (smoke mesh),
  3 of 10 modes: max |u| 0.9 to 3.7% larger, so m_eff up to 7.8% smaller and x_zpf up to 3.7% larger. Changes
  `effective_mass` and `x_zpf` in the g0 table, `optomechanics.effective_mass`, and the photothermal force per
  metre (`thermal_force`); g0 itself and the backaction ratios do not depend on it. The validated cases have not
  been rerun. `largest_displacement(mesh, mode.field)` takes the field now, not `mode.vector()`.
- **changes results** The share in the PML of the modes of a prestressed mechanics solve with a mechanical PML is
  measured with the PML on the mesh for every mode (7 December 2026). The dilution of a mode is integrated without
  it and left the mesh that way, so in each symmetry class only the first mode had its `pml_share` measured as in a
  solve without prestress; the others came out lower (a three-hole beam with a mechanical PML, smoke mesh: 0.021
  against 0.059, 0.32 against 0.58), which also changes what `select(pml_share_max=...)` keeps. The nanobeam
  builders have no mechanical PML (`mechanical_strength=0`) and are not affected.
- **changes results** The thermal expansion of `Silicon` below 18 K is Lyon 1977 with White's T³ (7 December
  2026), also with the default `expansion="middelmann2015"`. Middelmann's fit was used down to 0 K, where it is
  negative and nearly zero; below 18 K the uncertainty of that measurement is larger than α, and Lyon measured
  α > 0 below 17.8 K. α at 4 K: -5.2e-25 → +3.07e-11 1/K; at 14 K: -1.27e-10 → +1.33e-9; from 18 K up as before.
  Changes the thermal strain, the release under a temperature and the photothermal force of silicon with the
  default expansion where it is colder than 18 K. `expansion="lyon1977"` (the Jansen 2026 zipper) is as before.
- **changes results** dn/dT of `Silicon` below 40 K is the measurement of Komma et al. 2012 (7 December 2026):
  the points of their Fig. 4 at 1550 nm, down to 1e-8 1/K at 5 K. The slope of the Frey fit at 30 K was kept
  below 30 K, and that slope is off near the lower end of the fit's range. dn/dT at 35 K: 9.60e-6 → 1.05e-5 1/K;
  at 30 K: 3.52e-6 → 7.02e-6; at 20 K: 3.52e-6 → 1.53e-6; at 5 K: 3.52e-6 → 1.0e-8; from 40 K up as before.
  Changes `Silicon(T=...).thermal.dn_dT` below 40 K and the thermo-optic shifts and shift curves that use it. The
  Jansen 2026 zipper (30 K) compares its thermo-optic shift scaled to the group's earlier models' dn/dT and is not
  affected.
- **changes results** The refractive index of `Silicon` below 40 K follows the dn/dT of Komma et al. 2012 (7
  December 2026): the Frey fit's value at 40 K less the integral of dn/dT, so that n and dn/dT agree. The Frey
  fit was used down to 20 K, where its slope is off (n fell with T between 20 and 28 K), and n was held below.
  n at 1550 nm: at 30 K 3.44894 → 3.44893; at 25 K 3.44894 → 3.44890; at 20 K and below 3.44896 → 3.44889 (7e-5
  lower, inside the 1e-4 of Frey's absolute index), 3.44888 at 4 K; from 40 K up as before. Optical modes of
  silicon colder than 40 K move up by up to 2.3e-5 (4.5 GHz at 194 THz). The fit also has a pole at 21.384 K
  (its third resonance wavelength passes through zero): within 0.01 K of it n was off by up to 0.3, and no longer
  is. A `Silicon(permittivity=...)`, as in the Jansen 2026 zipper, is not affected.
- **changes results** The thermal expansion of `Silicon` above 340 K is Okada & Tokumaru 1984 (7 December 2026),
  their formula for 120-1500 K joined to Lyon 1977 at 340 K (it lies 4.1e-8 1/K below Lyon there, within its
  ±2e-7, and that difference is added). Lyon's table stops at 340 K, and α was extrapolated from its last two
  points in a straight line, which grows too fast: 3.32e-6 → 3.25e-6 1/K at 400 K, 4.68e-6 → 3.87e-6 at 600 K,
  7.40e-6 → 4.30e-6 at 1000 K. It changes the thermal stress and the photothermal force of silicon that is heated
  above 340 K (`Silicon(T)` itself, and `thermal.heat` where its temperature curves reach there); up to 340 K
  nothing changes. The warning above 340 K is now above 1500 K.
- **changes results** The heat capacity of `Silicon` above 300 K is Desai 1986's high-temperature table (7
  December 2026): Table 5, the solid up to the melting point (1687 K). The low-temperature table stops at 300 K,
  and its last slope was continued, which grows too fast: 725.1 → 723.3 J/(kg K) at 309.5 K (0.25%), 768.9 → 759.3
  at 350 K, 819.3 → 792.5 at 400 K, 993.8 → 869.5 at 600 K, 1267 → 946 at 1000 K. It changes the thermal response
  in time of silicon heated above 300 K, and its conductivity with a boundary limit there by less (0.2% at 400 K
  for a 0.5 µm by 220 nm beam); a static temperature rise does not use c_p. Up to 300 K every value is the same
  to the last bit (2399 temperatures compared). The warning above 300 K is now above 1687 K.
- **changes results** The refractive index and dn/dT of `Silicon` above 300 K follow Li 1980 (8 December 2026):
  the Frey fit's value at 300 K plus the rise of Li's fit (J. Phys. Chem. Ref. Data 9, 561; 100-750 K), times the
  ratio of the two slopes at 300 K (0.966 at 1.55 µm) so that dn/dT is continuous there. The Frey fit was
  continued above its range, where it has poles: one of its resonance wavelengths passes 1.55 µm at 319 K and at
  601 K. dn/dT at 1.55 µm: at 310 K 1.828e-4 → 1.802e-4 1/K; at 315 K 2.42e-4 → 1.815e-4; at 320 K -1.07e-2 →
  1.828e-4; at 400 K 1.899e-4 → 2.008e-4; at 600 K 0.83 → 2.262e-4. n: at 320 K 3.48634 → 3.48328; at 400 K 3.49819
  → 3.49865; at 600 K 4.045 → 3.54182. It changes the optical modes of silicon hotter than 300 K and the
  thermo-optic shift where `thermal.heat` takes silicon above 300 K: by 0.1% of the rise of n for a cavity at
  295 K heated to 310 K, 2% at 315 K, and without bound near 319 K before. Up to 300 K every value is the same to
  the last bit (2400 temperatures at 1.55, 1.31 and 3 µm). The warning above 300 K is now above 750 K, and above
  300 K for wavelengths below 1.2 µm.
- **changes results** The bulk thermal conductivity of `Silicon` is continuous at 50 K (8 December 2026): the
  digitized TPRC curve is used to its point at 45.51 K and joined to Glassbrenner & Slack's value at 50 K. Its
  last point, at 50.22 K, is 2.4% above Glassbrenner & Slack, so k fell by 2.5% in a step at 50 K. Bulk k between
  45.51 and 50 K: 2896.5 → 2872.2 W/(m K) at 47 K, 2738.3 → 2685.9 at 49 K, 2665.4 → 2600.8 at 49.99 K. With a
  boundary limit the change is 0.1% at most (a 335 x 220 nm beam at 49.99 K: 101.87 → 101.77), and that step is
  gone too. Below 45.51 K and from 50 K up nothing changes.

## 26 November 2026

- **changes results** `phofo_sim.design.fabrication_check` counts a neck into a narrow pocket (a keyhole) as a gap:
  in a dead end of the void's centre line, a pixel with the void behind it wider by more than 0.1 min_void. A neck
  between two wider voids was a gap already; with a pocket behind it narrower than min_void, the neck's walls,
  diverging fast from a convex corner, read as the tip of a wedge. VALIDATION.md, "Necks into narrow pockets".
- **changes results** Band gaps count a band as passing through every frequency between its values at
  neighbouring wavevectors: `Bands.gaps`, `gap_containing`, `free_interval`, the gaps in `Bands.table()` and those
  `plot` shades, and `band_gaps`. They took the j-th lowest mode at every wavevector as one band, which is wrong
  for a window that does not start at 0: a band that comes in through its bottom shifts the numbering, and a band
  that steps across a range between two wavevectors left a false gap there.
  `free_interval` only looked at the modes found, so it gave that interval too; it now gives None. The modes are
  now lined up into bands from wavevector to wavevector (`results.line_up`: the n-th lowest mode is continuous in
  k, and of the ways to line up two wavevectors, with bands coming in or going out at the window's edges, the one
  in which the modes move least is taken), and a band that leaves the window passes through everything up to its
  edge (for guided optical modes, up to the lower of the light line at the two wavevectors). Gaps can only shrink
  or close. Unchanged on the benchmarks' bands at smoke: Chan 2012's cell (mechanical gap 3.059-5.672 GHz, optical
  at X 173.7-206.3 THz) and the Safavi-Naeini 2014 crystal (7.524-9.664 GHz, 181.2-230.9 THz). `gap_at`, at one
  wavevector, is unchanged.
- **changes results** `Air()` is now air at atmospheric pressure: refractive index 1.000268 (Ciddor 1996, 1550
  nm) and heat conduction at 1 atm and 293.15 K (was ε = 1 and nothing else). What it was is now `Vacuum()`, which
  every geometry builder, test, benchmark and example uses around a device since 23 November 2026, so their numbers
  are unchanged. A model of one's own with `Air()` around the device now has ε = 1.000536 there, which lowers an
  optical frequency by up to 2.7e-4 times the share of the mode's electric energy in the air; `Air(thermal=None,
  n=1.0)` is the old one. The heat equation, its sources, the photothermal force and the thermo-optic shift are new
  (VALIDATION.md, "Heat" and "Photothermal forces and thermo-optics") and change no earlier number.
- **changes results** `thermal.thermo_optic.Scan.jumps` finds a jump that a slow scan spreads over many points: more
  than half the transmission's range crossed within 5 thermal times (`JUMP_WINDOW`), with the resonance moving at
  least twice as far as the laser meanwhile, reported at the steepest step. It looked for half the range in one
  step, which only a scan fast against τ makes: the 1 mW scan of notebook 11, 2000 τ long, found no jumps, and now
  finds them at −6.11 and −1.95 κ, where its window of bistability ends (−6.09 and −2.01 κ). A scan crossing a
  resonance's flank within a few τ without bistability gives none, as before. Carmon 2004's jump is unchanged
  (+0.6465 Å).
- **changes results** `phofo_sim.design.fabrication_check` finds gaps on a connected centre line of the void
  (`centre_line`, distance-ordered thinning), no longer on the 3x3 maxima of the distance to the solid. Those fell
  apart into lone pixels on pixel walls, each trivially "parallel", so a 40-45 nm pocket 10 nm deep under an
  overhang read as a gap. A narrow stretch that joins wider void at two places (a slot through, a neck between two
  pieces) or at none (a hole) is now a gap whatever its walls. A dead end is one where the walls are near-parallel
  and it is about as deep as it is wide. Necks that the maxima never saw are now found (VALIDATION.md,
  "The gap rule on a connected centre line"). 13 ms slower per check at 2.5 nm (50 ms).

## 14 November 2026

- **changes results** `published("Chen2026")`: the C-hole's convex fillet is 32.5 nm (was 40 nm, r1 of the
  paper's SI, as the script of the group's earlier models reads it; Fig. S1a does not give the C-hole corners). 32.5
  nm was fitted to the paper's f_o and f_m on the defect cell; on the cavity it gives the paper's 1537.24 nm,
  10.18 GHz and 997 kHz to +0.41 nm, −2.8 MHz and +0.35%, where 40 nm gave +8.1 nm, +35 MHz and −1.2% on the same
  mesh (VALIDATION.md, "Chen 2026 on the default mesh"). g0 was not fitted. The snowflakes' tip
  fillet stays r1 = 40 nm. The validation scripts that use Chen 2026 keep 40 nm for their recorded runs and their
  comparisons with the group's earlier models, which have 40 nm (`FILLET_AS_BEFORE`).
- **changes results** `snowflake.cavity` meshes its rounded corners at radius / 3 in the core (the C-hole strip
  and the nearest row) and no finer than 40, 50 and 100 nm beyond it, at netgen's grading 0.6 (was
  radius / 2 everywhere, grading 0.3). On the Chen 2026 cavity at smoke this is within 1.1 MHz in f_m, 0.09% in g0
  and 1.4e-4 in f_o of radius / 4, at 0.35 times its elements; radius / 2 had f_m 8.9 MHz high (VALIDATION.md,
  "Where the Chen 2026 cavity needs its fine fillets"). Its uniform mesh (`coarsening=False`) is at
  radius / 3 everywhere. `structure.mesh(..., curvature_safety=2.0, grading=0.3, coarsening=ps.Coarsening())`
  gives the mesh as before.
- **changes results** Elements that fold when curved are straightened on every mesh, not only on coarsened ones
  (`meshing.curve`): the uniform Chen 2026 cavity at smoke and grading 0.6 kept 4 folded elements, over which g0's
  integrals are wrong, where graded against uniform is judged to 0.1% in g0. Meshes with no folded element are
  unchanged; uniform meshes that had some (the report said "FOLDED") now have them straight, and the report counts
  them under "straightened".
- **changes results** Thin-feature detection is experimental and off by default (`MeshSettings.detect`;
  `structure.mesh(preset, detect=True)` turns it on). `Structure.mesh` and the mesh report use the declared features
  only, so a mesh no longer gets a second pass for detected features the declarations miss. On a snowflake cavity
  octant detection took 12 of 18 minutes of meshing at smoke. The meshes hardly change: the shorter Chen 2026 cavity
  of notebook 5 (smoke, graded) has 450,138 elements without it and 454,688 with it, every declared feature on
  target either way. Meshes of structures whose declarations cover their thin parts are unchanged; reloading a run
  (`ps.load`) no longer runs detection.
- **changes results** Every mesh of a structure is now the same, whatever was meshed before: the geometry is
  triangulated (OpenCASCADE) before netgen meshes it. netgen reuses such a triangulation if the shape has one,
  and the first mesh leaves one behind, so the first mesh of a new structure differed from every later one
  (Chan 2012 cell, smoke: 1,746 elements first, then 1,693 each time; the cavity 23,636 then 23,470). Meshes now
  equal the later ones, so first meshes, and the numbers computed on them, change a little (VALIDATION.md).
- **changes results** `snowflake.unit_cell` declares the width of all six arms (it had one): detection showed the
  other five with 0.9 to 1.4 elements across against a target of 2 at smoke level. The smoke mesh has 3,105
  elements instead of 2,055.
- **changes results** A C-hole line cell's slab runs on past the snowflake rows into silicon in a PML
  (`unit_cell(design, which, side="pml")`, the default; `"free"` with an air trench as in the group's earlier models, or
  `"clamped"`), as a device's snowflake region joins the device layer. A cell cut off there holds edge modes in its
  outermost row that are artefacts of its width; with the PML they leak away (Q 8-10,
  against 4e5 and more for the modes of the line), and `bloch.solve(q_min=...)` drops them: by default 1000 for a
  cell with a PML, 0 without. `snowflake.edge_share(design)` measures the share in the outermost row, and
  `Bands.free_interval(..., ignore=(measure, threshold))` and `crossings(..., ignore=...)` leave such modes out.
- **changes results** Thin-feature detection is much faster and finds thin regions it used to miss.
  - Faster, with the same pairs.
  - More robust: on the reference structures every pair found before is still found, and 2 to 17 more (the
    100 nm snowflake webs of a C-hole cell, the 110 and 177 nm webs of a C-hole cavity, a nanobeam cell's 81.5 nm
    beam beside the hole), so a mesh can get a little more refinement there.
- **changes results** Thin-feature detection finds the webs between rounded snowflake tips, and no longer
  reports cuts as features.
  - The webs: the C-hole cell found 1 of its 100 nm webs, now those of every row; notebook 5's shortened Chen
    cavity 5 segments, now 352.
  - The cuts: a pair whose closest point lies where a periodic face cuts its face, while the face runs on beyond
    the cut and comes nearer, is no feature. 64 such pairs went from the C-hole cell.
- **changes results** Graded meshes, the default for `snowflake.cavity`: `structure.mesh(preset,
  coarsening=True)` (or `ps.Coarsening(length, max_factor, across, perimeter)`, or a dict of those) keeps the
  preset's resolution in `Structure.core`, boxes a builder declares where the modes live, and lets the elements
  grow away from it. `snowflake.cavity` declares the C-hole strip and the nearest snowflake row as its core and
  grades by default; `mesh(preset, coarsening=False)` gives the uniform mesh. Chen 2026, smoke: 2.23 million
  elements uniform, 0.97 million graded. Other structures mesh as before. Notebook 5 shows how to use it.

## 10 November 2026

- **changes results** The Mie sphere benchmark (`mie_sphere.run`) has a PML 1.0 µm thick instead of 0.3 µm (still
  α = 1j), so its Q is right: within 0.8% at smoke level and 0.04% at full, instead of 2.5% to 4.5% low. Smoke
  now has 249k unknowns instead of 106k. The Q tolerances are tightened to 2% (smoke) and 0.5% (full).
  `run_octant` and `run_g0` keep the thin PML, as they compare no Q.
- **changes results** `nanobeam.cavity` defaults to a cylindrical PML in swept layers with 0.75 µm of air
  (`pml_shape="cylinder", pml_mesh="swept", air=0.75`) instead of a tetrahedral box with 1.0 µm: Q within 2.5%
  with 3 times fewer unknowns and a quarter of the memory (VALIDATION.md, PML study). The old defaults:
  `pml_shape="box", pml_mesh="tetrahedra", air=1.0`.
- **changes results** (fine preset, and the mesh report): a swept PML gets more layers than `PMLSpec.layers` when
  the preset's PML element size asks for thinner ones (`meshing.swept_layers`); fine now has 6 instead of 5,
  smoke and medium keep 5. The report sizes a prism as the three tetrahedra that fill it, not as one tetrahedron
  of its volume, which made it look 1.44 times coarser: the cavity's si_pml at medium has 10.7 points per
  wavelength, not 7.4.
- **changes results** (g_MB, by about 1e-6): `optomechanics.g0` sets the optical PML on the mesh before it
  integrates. NGSolve keeps one PML on the mesh, and the solve before g0 left its own: when mechanics was solved
  last, the first pair's shape derivative and its denominator used the mechanical PML in the PML regions (g_MB of
  the Chan cavity 7.8e-7 off). Found by the g0 check of a reloaded run.
- **changes results** (every mesh with declared features): the mesher asks for 0.5 instead of 0.7 times the size a
  feature's target implies (`mesh.FEATURE_SIZE_FACTOR`; the regions keep `MESHER_SIZE_FACTOR` = 0.7). Netgen's
  elements around a size given at points come out 1.6 to 1.9 times that size, against 1.4 for a region's size, so
  hole outlines, narrow widths and the zipper gap fell 10 to 25% short of their targets. Now every feature group
  meets its target at smoke and medium level on the Chan cavity and a tethered zipper, with 11 to 32% more elements
  (VALIDATION.md, "Mesh targets").
- **changes results** (g0 and m_eff of mechanical modes that move inside the optical PML): `optomechanics.g0`
  integrates the mode's mass without the optical PML. With it, NGSolve weights the integral by |det J| of the PML
  stretch (√5 for the strength 2j), so a solid inside the optical PML counted √5 times its mass: the tethered
  zipper's MHz bowing modes came out up to 4.5% low in g0 (8 optical holes), less with more holes, unchanged
  with all of them. Confined GHz modes are not affected. `tests/test_optomechanics.py` checks the mass on a beam
  through the optical PML (VALIDATION.md, "g0's mass with a solid in the optical PML"). The photoelastic overlap is
  integrated outside the optical PML too, like the optical norm it is divided by (changes g_PE by the field's
  small share in a solid inside the PML: 2e-3 at most in the Ren2020 migration test).

## 6 November 2026

- **changes results**: PARDISO now uses Bunch-Kaufman (1×1 and 2×2) pivoting for the symmetric and Hermitian
  matrix types (`iparm[20] = 1`, MKL's default). Before, every unset setting was 0, which meant 1×1 pivots only;
  that factorized indefinite Hermitian matrices wrongly, with no error (a Bloch solve gave a solve residual of
  12; the solve-residual check caught it). The complex symmetric cases computed before were not affected measurably.
- **changes results** (residuals only): an eigenpair's residual is now |Ax − λMx| / max(|Ax|, |λ_ref| |Mx|), with
  λ_ref the size of the eigenvalues searched for. It is unchanged for ordinary modes, and meaningful for a mode
  at λ ≈ 0 (the rigid translation of a cell at k = 0), which the old |Ax| normalization flagged as unconverged.
- **changes results**: the mechanics assembles A and M with an explicit quadrature rule of order 2p + 2, like the
  optics (`quadrature_order`, recorded in the EigenProblem), instead of NGSolve's default. Mechanical frequencies
  on curved meshes move by about 4e-5 at p = 2 and 5e-7 at p = 3 (VALIDATION.md).
- **changes results** (against the earlier code): the mechanics uses three scalar `H1` fields instead of
  `VectorH1`, because NGSolve 6.2.2608 does not apply the PML to `Grad` of a `VectorH1` field. Mechanical Q with a PML
  differs from the earlier code; without a PML the matrices are identical. See VALIDATION.md.
- **changes results** (against the earlier code): default silicon density 2329 kg/m³ (Hall 1967) instead of 2330,
  and temperature-dependent stiffness (165.68, 63.94, 79.54 GPa at 295 K) instead of (166, 64, 80). Pass
  `Silicon(stiffness=(166e9, 64e9, 80e9), density=2330)` to reproduce the earlier values.
