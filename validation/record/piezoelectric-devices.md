# Piezoelectric devices

Part of the [validation record](../../VALIDATION.md), which has the summary, what is open and the contents.

Published piezo-optomechanical devices, each rebuilt from its paper and supplement (BENCHMARK_DATA.md, Part 8, has
what was read and what was guessed). These test the coupled solves, the electrodes, C, k², g and Δn together on real
geometries, where the exact checks of the [Exact answers](exact-answers.md) part test each piece alone. Smoke on the
office desktop (15 December 2026); full on a workstation (16 December 2026, 16 threads, 26 of 29 runs;
`piezo_devices/run_piezo_devices.py`). Where smoke and full agree, the difference from the paper is not the mesh.
`tests/test_piezo_devices.py` runs every one at smoke with `-m slow` (22 minutes) and asserts all but the failures
listed here.

g to a qubit or a resonator is phofo_sim's ½√(ω_r Ω) √(C_m / (C_Σ + C_m)). Arrangoiz-Arriola & Safavi-Naeini ([PRA 94, 063864 (2016)](https://doi.org/10.1103/PhysRevA.94.063864), App. A) give the same for a transmon coupled through C0 to a tank C1, L1 when C1 ≫ C0
(C_m = C0²/C1): no factor √2 between the conventions. Chiappina's Eq. 1 agrees with it (to 5e-6) when U_m is the
cycle-averaged energy.

## Arrangoiz-Arriola 2018: the mirror cell and the defect cavity

Paper: [Arrangoiz-Arriola 2018](https://doi.org/10.1103/PhysRevX.8.031007).

**Result: cell pass; cavity pass, with g compared at their mode's share in the defect.**
`benchmarks.arrangoiz_arriola2018`.

- The mirror cell (X-cut LiNbO3, crystal Z along the beam, the fillets read off Fig. 1(b)), coupled: complete gap
  6.367–6.666 GHz at full (fine, order 3) against 6.394–6.539 (lower edge 0.4%, upper 1.9%; smoke 6.375–6.677).
  Uncoupled there is no gap. The upper edge is a Γ band that order 3, more vacuum and [Warner's constants](https://doi.org/10.1121/1.1910709) move by under
  0.2%; the block width moves the lower edge (0.69 µm: 6.461; 0.73 µm: 6.289).
- The cavity: the localized mode at 6.420 GHz at full (10 cells a side, medium, 836k elements) against their 6.455
  (pass). Its g is 3.73 MHz against 2.2 (3.67 at smoke with 6 cells, so neither the mesh nor the length). Their g is
  ours: App. A of PRA 94, 063864 (Foster synthesis, C0 in series with C1 ∥ L1) gives ½√(ωΩ) C0/√((C0+C1)(C0+C_r)),
  which is ½Ω√(C_m/C_r) with C_m = C0²/C1. The single-ended drive gives the same C_m as a drive across the two gates
  (|Γ| 122.6 and 122.4 nC/m on the two). What differs is how localized the mode is. Fig. 7(a)'s circles mark the 0.3
  threshold, which calibrates its axis: the tallest unmarked peak reads 0.28, the smallest marked one 0.35, and their
  mode 2 0.37 ± 0.03 (mode 1 about 0.9). Fig. 7(b) shows mode 2's potential mostly in the neighbouring mirror cells.
  Ours has 0.79 of its energy in the defect at full and 0.78 at smoke. g² follows the share at a constant ratio as the
  mirror block's width (read off, ±20 nm) moves the mode against its band's edge (smoke, 6 cells):

| block width (µm) | f (GHz) | share in the defect | g (MHz) | g² / share (MHz²) |
| --- | --- | --- | --- | --- |
| 0.71 (as built) | 6.423 | 0.78 | 3.67 | 17.3 |
| 0.70 | 6.435 | 0.61 | 3.24 | 17.2 |
| 0.69 | 6.434 | 0.48 | 2.89 | 17.4 |

  So `run_cavity` compares g √(0.37 / share), with g and the share in its notes: 2.55 MHz at full (+16%, tolerance
  30%), 2.53 at smoke (+15%) and 2.54 at smoke with 3 cells a side. The rest is within the gates' cross-section,
  which the paper does not state (smoke, the block as built):

| variant | g (MHz) |
| --- | --- |
| as built (gate as thick as the film, 0.15 µm gap) | 3.68 |
| gate 0.1 µm thick | 3.10 |
| vacuum 1.2 µm | 3.80 |
| 8 cells a side | 3.66 |
| gap 0.2 µm, gate 0.1 µm | 2.45 |

- **The block-width sweep at full** (a workstation, 8 threads, 17 December 2026;
  `piezo_devices/run_piezo_devices.py` runs `arrangoiz-cavity` and `arrangoiz-cavity-w068` to `-w072`, 5 to 6 minutes
  each). g² / share stays constant, as at smoke:

  | block width (µm) | f (GHz) | share in the defect | g (MHz) | g √(0.37 / share) (MHz) | g² / share (MHz²) |
  | --- | --- | --- | --- | --- | --- |
  | 0.68 | 6.4387 (−0.25%) | 0.36 | 2.52 | 2.564 (+17%) | 17.8 |
  | 0.69 | 6.4443 | 0.39 | 2.61 | 2.536 (+15%) | 17.4 |
  | 0.70 | 6.4311 | 0.66 | 3.41 | 2.554 (+16%) | 17.6 |
  | 0.71 (as built) | 6.4200 (−0.54%) | 0.79 | 3.73 | 2.555 (+16%) | 17.6 |
  | 0.72 | 6.4125 | 0.83 | 3.83 | 2.552 (+16%) | 17.6 |

  At 0.68 µm our mode has their share (0.36 against 0.37) and frequency (−0.25%), and g is still 2.52 MHz,
  +15%: the remaining 15% does not come from the share.
- Open: the gates' cross-section (the last 15%).

## Stockill 2022: GaP on a MoRe resonator

Paper: [Stockill 2022](https://doi.org/10.1038/s41467-022-34338-x).

**Result: C and f pass; k² open: 8.4 times the k² of their own admittance curve.** `benchmarks.stockill2022`. Full again
(a workstation, 8 threads, 17 December 2026, `stockill-coupling`, 341 s), with the comparison against
their curve's k²: f 3.0349 GHz (+4.7%), k² 3.53e-6 against 4.27e-7 from their extrema, unchanged.

| | smoke, tetrahedra | full, tetrahedra | smoke, prism films | full, prism films | theirs |
| --- | --- | --- | --- | --- | --- |
| C_res (fF) | 0.197 | 0.195 | 0.226 | 0.211 | 0.17 |
| breathing mode (GHz) | 3.037 | 3.035 | 3.071 | 3.058 | 2.9 |
| k² | 3.52e-6 | 3.53e-6 | 2.80e-6 | 3.11e-6 | 4.2e-7 (their curve) |
| k² as they read theirs: \|Y\| extrema at their Q | 3.84e-6 | 3.85e-6 | 3.19e-6 | 3.47e-6 | 1.59e-6 (quoted) |
| f_p − f_s of those extrema (kHz) | 5.83 | 5.84 | 4.90 | 5.30 | 2.40 |
| their depth (dB, 10 log10 \|Y\|) | 13.6 | 13.7 | 11.8 | 12.7 | 2.39 |

- **Their 1.59e-6 is a linewidth, not a coupling** (17 December 2026). Their k²_eff is (f_p² − f_s²)/f_p² with f_s
  and f_p the maximum and minimum of |Y| of a driven sweep (SI C, p. 10, Fig. S1). The sweep had mechanical loss: the
  peak-to-dip is only 2.39 dB. A lossy Butterworth-Van Dyke circuit fits the whole digitized curve (600 dpi, axes
  from the ticks) to 0.002 dB rms with k² = 4.2e-7 (4.16–4.33e-7 for f_s between 2.9 and 3.02 GHz), Q = 1.3e6 and
  C0 = 0.154–0.165 fF (their C_res 0.17). The tails alone (|f − f_s| > 5 kHz, where the loss does not matter) give
  4.3e-7, and the two numbers on the figure (Δf 2.40 kHz, depth 2.39 dB) 4.27e-7 by `lossy_bvd`, which inverts the
  circuit in closed form. The 2.40 kHz between their extrema is the linewidth f/Q = 2.3 kHz, widened a little by
  the coupling; lossless, their circuit's f_p − f_s would be 0.63 kHz. So 1.59e-6 overstates their own model's k²
  3.7 times, and the reference is now 4.2e-7 (`k2_eff`; their number is `k2_quoted`). Their R_m = 2.1 MΩ at Q = 1e5
  (Eq. S2) rests on the 1.59e-6; with 4.2e-7 it is about 8 MΩ. Our circuit swept with their Q and read as they read
  theirs gives 3.85e-6 at full, 2.4 times their quoted number, with a dip 13.7 dB deep against their 2.39.
- With tetrahedral MoRe, C (15%) and f (4.7%) pass and k² is 8.4 times theirs at both levels: converged, so it is the
  model, not the mesh. The two routes to k² (f_oc against f_sc; C_m / (C0 + C_m)) agree to 1e-4 and the driven
  admittance matches the circuit, so our circuit is consistent; what differs is the coupling the geometry gives.
- What has been ruled out: their C0 (their curve's own admittance gives 0.154–0.165 fF; ours 0.195); e14 (both
  −0.10 C/m²; their "C cm⁻²" is a unit typo) and ε (11.1); the MoRe (40 nm on the block and the pads, as modelled);
  the electrode on the MoRe's top and sides only, with the MoRe a dielectric of ε 1 between it and the GaP (smoke:
  k² 3.37e-6, C0 0.176 fF, 4% from the standard model). Their number is simulated; the paper says k² could
  not be measured.
- Still open: their Eq. S1 typed in literally (e′31 = −e′32 = e14/2, half the rotated tensor's) gives 0.31 times ours,
  1.1e-6, still 2.6 times theirs. A guess: their sweep was of a less coupled mode. Our symmetric modes beside the
  breathing mode, 2.895 GHz (k² 6.3e-7) and 3.050 GHz (2.8e-7) at smoke, bracket their 4.2e-7, and their block's tapers
  are not equal (0.53 and 0.60 µm), which mixes modes that our two mirror planes keep apart.
- The prism films ([Thin films as prisms](meshing-and-pml.md#thin-films-as-prisms-modelfilm)) move towards the tetrahedra from smoke to
  full but are not there at medium: C 8% and k² 12% apart.

## Weaver 2024: the LiNbO3 block on MoRe

Paper: [Weaver 2024](https://doi.org/10.1038/s41565-023-01515-y).

**Result: the block alone passes at −30° with 15 nm MoRe on its walls (−2.2%; the thickness fitted to it); the whole
beam's frequency is not reproduced, a known difference: its strongest-g0 mode is at 5.400 GHz (+7.1%; g0 678 kHz, +28%,
passes), the OMC's own breathing mode, converged in the mesh, 0.33 GHz above the block's coupled mode, and the two have
begun to mix; the optical frequency explained by a thinner Si, not settled.**
`benchmarks.weaver2024`. The block's mode at 4.640 GHz against 5.043 measured with [100] along the beam (8.0% low;
tolerance 6%: fails); 4.804 GHz (4.7% low) with [110], as modelled until 16 December 2026. These first numbers are
at +30° with 45 nm MoRe on the walls, searched in 4.5–5.5 GHz (the 4.990 GHz once given for −30° was a weakly
coupled stub mode); the paragraphs below change the sign, the geometry and the film in turn.

**The sense of the 30° and the block's real mode** (desktop smoke, 16 December 2026; all shorted modes in
3.2–6.4 GHz with their k²): the 4.5–5.5 GHz window of `run_block` picks weakly coupled stub modes at both signs
(4.640 GHz, k² 0.0028; 4.990 GHz, k² 0.0011). The strongly coupled block modes lie below it: at +30°, k² 0.0145 at
4.265 GHz; at −30°, k² 0.097 at 3.788 and 0.092 at 4.315 GHz. The field across the block meets e_yyy = 1.53 C/m² at
+30° and −4.67 at −30° (as in `sarabalis2020`: the across-block direction is θx = +30°, near its zero of k², for
our +30°, and θx = −30°, its peak, for −30°). Weaver chose the 30° for the coupling, so theirs is very likely our
−30°, with the block's mode 14–25% below 5.043 GHz. The MoRe on the walls (13,141 against 4,636 kg/m³; 45 nm films
carry 53% of the block's mass) is the obvious lever; not yet solved.

**With the geometry checked against the SEMs** (16 December 2026, CHANGELOG: tracks 160 nm, the stub's 3 waveguide
holes, `run_block` over 3–6 GHz; smoke, 37,784 elements, 174 s): at +30° the mode with the largest k² is at 3.566
GHz (k² 0.019, 29% low); at −30° at 4.180 GHz (k² 0.060, 17% low), with 3.721 (0.057) and 4.284 GHz (0.042) close
behind. The stub's holes spread the block's coupling over several stub modes, so the block alone no longer has one
clear mode at either sign; −30° still couples about 3 times more. The whole beam (`weaver-beam-smoke` and
`weaver-beam-smoke-m30` in piezo_devices/run_piezo_devices.py; since 21 December `weaver-beam-smoke` is the run at
−30°, the default, and `weaver-beam-smoke-p30` the one at +30°) is the test that counts.

**The whole beam, first run.** At the smoke mesh it solved on a workstation (16 December 2026) but did not model the
cavity: g0 13.2 kHz against 530. The beam had air and a PML along its whole length and none at its ends, and the
optical mode was picked as the one of four near 193.1 THz with the most light within 2 µm of the cavity: their Q
was 144–1410 and the one picked (196.43 THz) had none of its light there. Rebuilt: the light (air and an optical
PML) about the cavity only, out to 6 waveguide holes past the transition; the rest of the beam, the block and the
tracks carry only the mechanics and the potential; the optical mode is the confined fundamental one in 170–205 THz
by the nanobeam selectors, an error if there is none. To run again (the workstation, 16 December 2026).
With the PML along the whole beam the medium mesh needed 435 GB; the rebuilt one is to be sized.

**The whole beam, second run** (the workstation, 16 December 2026, smoke, 416,105 elements, 22 min). The optical mode was
the cavity's (179.03 THz, Q 1.5e6, all of it in the defect), but g0 was 18 kHz against 530: the 16 mechanical modes
solved, 4.93–5.18 GHz about the measured 5.043, were the beam's and the waveguide's, none the cavity's. The OMC
alone (`geom.nanobeam.cavity`, smoke, the x-, y- and z-symmetric class) puts its breathing mode well above them:

| OMC alone | breathing mode | Q (into the PML) | g0/2π |
| --- | --- | --- | --- |
| Table S1 holes, 220 nm, [110] along the beam | 5.69 GHz | 2.0e3 | 879 kHz |
| SEM taper, 220 nm, [110] | 5.67 GHz | 7.8e3 | 877 kHz |
| SEM taper, 166 nm, 20 K index, [110] | 5.67 GHz | 6.9e3 | 1022 kHz |
| Table S1 holes, 220 nm, [100] | 5.49 GHz | 3.7e3 | 942 kHz |
| SEM taper, 166 nm, 20 K index, [100] | 5.48 GHz | 4.7e3 | 1089 kHz |

The block alone is at 4.80 GHz with [110], 4.64 with [100]. In Weaver's device the two hybridize into one mode (5.043 GHz measured, 530 kHz in
their finite-element model, about what 900 kHz gives with half the energy in the block); in ours they are 0.85–0.9 GHz
apart, so they hardly mix. Neither the taper nor the Si's thickness moves the OMC's mode; [100] along the beam
lowers it by 3% (the breathing mode is not a stretch along the beam alone), not the 12% of √E. The Si's direction
in the beam is not stated (the paper or its SI); the model now has [100] along the beam (it had [110], a guess), as
[Chan 2012](https://doi.org/10.1063/1.4747726) assumes, whose OMC design and g0 method Weaver's SI follows, and as every other Painter-type OMC here has it. The beam run now solves every mode in
4.4–5.9 GHz (`MECHANICAL_WINDOW`), so it finds the cavity's mode and the block's and reports both: its g0 and
frequency will fail for this detuning, not for a wrong mode. Rerun pending. The run's "PML in the beam" warning: the
probe line ran along the middle of the beam through a waveguide hole inside the PML; it now runs beside the holes.

**The whole beam, third run** (the workstation, 16 December 2026: Chan taper, resonator-side holes,
`FIRST_HOLE` 0.13 µm, 160 nm tracks; every mode in 3.6–5.9 GHz, 149 of them; smoke, 434,916 elements, 66 min at
+30°, 68 at −30°). The optical mode is the cavity's at both signs (179.16 THz, Q 5.0e6); C_block 0.423 fF.

| | +30° | −30° |
| --- | --- | --- |
| largest g0/2π | 743 kHz at 5.408 GHz (k² 1.2e-6) | 759 kHz at 5.403 GHz (k² 9.6e-5) |
| its share in the defect | 0.67 | 0.68 |
| largest k² | 0.012 at 3.764 GHz (g0 0.1 kHz) | 0.050 at 3.733 GHz (g0 0.2 kHz) |

The cavity's breathing mode is now found: 5.40 GHz, 7% above the measured 5.043, with g0 40% above Weaver's 530
kHz (the OMC alone has 942–1089 kHz at 5.48–5.49 GHz). The second run's 18 kHz was a search that stopped at 5.18
GHz, below it. The block's strongly coupled modes lie at 3.7–4.4 GHz, 1.0–1.7 GHz below, and no mode has both: the
coupled modes have g0 under 1 kHz and the cavity's modes k² under 6e-4. So the beam fails on the detuning, at
either sign; −30° only raises the block's k² (0.050 against 0.012). Weaver's hybrid mode needs the block's modes
about 30% higher: the MoRe on its walls (53% of its mass in the model, thickness guessed) is the first thing to
check.

**The MoRe on the block's walls holds its modes down** (the block alone at −30°, desktop smoke, 16 December 2026;
the film's thickness changed on the walls and the tracks together, the MoRe's E and ρ as stated otherwise):

| MoRe | largest k² | k²-weighted mean frequency, 3–6 GHz | sum of k² |
| --- | --- | --- | --- |
| 45 nm (the model) | 0.060 at 4.180 GHz | 3.99 GHz | 0.29 |
| 20 nm | 0.090 at 4.890 GHz | 4.63 GHz | 0.31 |
| 15 nm | 0.112 at 5.039 GHz | 4.83 GHz | 0.30 |
| 10 nm | 0.086 at 5.158 GHz | 4.89 GHz | 0.32 |
| 45 nm, massless | 0.073 at 5.837 GHz | 5.32 GHz | 0.25 |
| 45 nm, massless, E 1 GPa | 0.055 at 5.434 GHz | 5.10 GHz | 0.21 |

The film's mass, not its stiffness, is what lowers the block: without it the coupled modes rise by 1.1–1.3 GHz,
to where the cavity's breathing mode is (5.40 GHz in the beam). With 15 nm on the walls the most strongly coupled
mode is at 5.04 GHz, about Weaver's 5.043. A film on a 75° wall thinner than the 45 nm laid on the flat is
plausible, but neither paper states the wall's thickness, so this is a fit, not a measurement. Next: the whole
beam with a thinner film on the walls only (the tracks kept at 45 nm).

Since 16 December 2026 the model has 15 nm on the walls (`WALL_METAL`) and 45 nm on the tracks. The block alone at
−30° (smoke, 44,492 elements): the largest k² is 0.067 at 4.933 GHz, then 0.047 at 4.701 and 0.047 at 5.119; the
k²-weighted mean 4.70 GHz, the sum 0.33. `run_block` passes (2.2% against 5.043 GHz, tolerance 6%), though 15 nm is
fitted to that very frequency. The whole beam at −30° (`weaver-beam-smoke-m30`; `weaver-beam-smoke` since 21
December) is the test.

**The whole beam, fourth run: 15 nm on the walls, −30°** (the workstation, 17 December 2026; smoke,
441,097 elements, 145 modes in 3.6–5.9 GHz, 57 min). The optical mode is unchanged (179.16 THz, Q 5.0e6); C_block
0.422 fF.

| −30° | 45 nm on the walls (third run) | 15 nm on the walls |
| --- | --- | --- |
| largest g0/2π | 759 kHz at 5.403 GHz, k² 9.6e-5 | 678 kHz at 5.400 GHz, k² 2.2e-4 |
| its share in the defect | 0.68 | 0.62 |
| largest k² | 0.050 at 3.733 GHz, g0 0.2 kHz | 0.056 at 5.066 GHz, g0 8.2 kHz |
| modes with g0 > 100 kHz and k² > 1e-3 | none | 5.443 GHz (310 kHz, 0.0038); 5.140 GHz (117 kHz, 0.0049) |

The block's coupled modes now lie at 4.6–5.1 GHz, 0.33 GHz below the cavity's, and the two have begun to mix: the
cavity's g0 spreads over 5.14–5.44 GHz, and modes there carry k² up to 0.005 (under 6e-4 with 45 nm). The run fails
on the frequency alone (g0 +28%, inside 30%), and now the cavity's mode is the one that is off: 7% above 5.043 GHz
(the OMC alone, smoke: 5.48–5.49 GHz). Weaver's single hybrid near 5.04 GHz would need it about 0.35 GHz lower.

**The cavity's breathing mode is converged; the 7% is not the mesh** (office desktop, 4 threads, 18 December 2026;
`piezo_devices/run_weaver_omc_mesh.py`, outputs
`weaver_omc_mesh_presets-smoke_orders2,3_desktop_20261218_1103.txt` and `..._presets-medium_orders2_..._1103.txt`,
seconds each). The OMC alone as the beam now has it (`weaver2024.taper()`, Si with [100] along the beam), its x-,
y- and z-symmetric class, mechanics only; the breathing mode is the one with the most energy in the defect (0.96;
Q 540 into the PML):

| mesh, order | unknowns | breathing mode (GHz) | against 5.043 GHz |
| --- | --- | --- | --- |
| smoke, 2 | 40,639 | 5.4078 | +7.2% |
| smoke, 3 | 126,999 | 5.4047 | +7.2% |
| medium, 2 | 88,526 | 5.4058 | +7.2% |

- The mode moves by 0.06% at most; medium at order 3 (281k unknowns, 3.4 GB) is past the desktop's limit and not
  needed for that.
- The whole beam's 5.400 GHz is this OMC's own mode, 0.1% below it: the block hardly moves it. The 5.48–5.49 GHz of
  the table above were the OMC with the earlier tapers.
- So the frequency fails in the model, not in its numerics: with the SEMs' holes and Chan's taper fitted to them,
  the OMC's breathing mode lies 7% above Weaver's hybrid. What they built or modelled differently is not in the
  papers; the Si's thickness, the one thing already known to differ, moves it by under 1%.

**The optical frequency: 179 against 193.1 THz.** The OMC alone with Table S1's holes (`geom.nanobeam.cavity`,
smoke) puts the cavity's mode at 179.05 THz (Q 2.3e6), 7% below the measured 193.087 THz (SI Table S2).

- The mode sits just below the defect cell's lower optical band edge at X, 183.5 THz, and a 193 THz cavity needs
  that edge near 197. The edge barely follows the holes (189.6 THz with them 350 nm across, 187.7 with both axes 32
  nm larger) but does follow the period (350 nm: 190.7), the beam's width (450 nm: 192.5) and above all the Si's
  thickness (200, 180, 170, 160 nm: 187.8, 192.9, 195.8, 199.0 THz; about 0.3 THz per nm).
- **The SEMs agree with Table S1 in the plane** to 2–4%: Weaver Fig. 1i (4.2 nm/px at 600 dpi; ±10–15 nm) and
  Fig. 1h (32 nm/px), and the sister device of van Thiel et al., [Nat. Phys. 21, 401
  (2025)](https://doi.org/10.1038/s41567-024-02742-3), Fig. 1a (24 nm/px). Beam 516–545 nm; waveguide holes 186 ×
  330 nm, the long axis along the beam (as modelled); waveguide period 472–496 nm. The scale bars check out
  against the block (its base 504 × 1195 nm against the SI's 506 for that device and 1200) and against the 490 nm
  period. The worst in-plane error they allow (beam 515 nm, holes 20 nm larger) brings the edge to about 187 THz.
- **The taper is not the guessed one.** Weaver's simulated mode (Fig. 1d) and van Thiel's SEM agree: from the
  centre hole the spacings run 372, 383, 402, 430, 452, 475, 485 nm, then 490; 14 holes a side (7 graded, 7 at 490
  nm); the cavity's centre 6.7–6.9 µm from the block and from the far shield. The model had two spacings of 372
  nm, a 3-step linear transition and 15 holes a side. This moves the cavity by under 1 THz. Since 16 December 2026
  the beam has Chan 2012's taper (the SI adapts the nanobeam from it), fitted to both: 7 tapering holes, η = 1.0,
  the centre cell 368 nm, 14 holes a side, rms 2.5 nm against van Thiel and 2.7 against Fig. 1d (the linear one
  7.8 and 7.5); with `FIRST_HOLE` 0.13 µm the cavity's centre is 6.56 µm from the block's base (was 7.15).
- **The measurement was at 25 mK.** Si's index at 1.55 µm falls from 3.4788 (295 K) to 3.4489 (20 K,
  `silicon_refractive_index`): the cavity rises to 180.49 THz. Their simulated design ("around 1,550 nm") was at room
  temperature, presumably, and `Silicon` keeps the room-temperature constants for benchmarks.
- **What is left is the Si's thickness.** The whole OMC with the SEM taper and the 20 K index is at 191.95 THz with
  170 nm of Si and 193.50 THz with 165 nm: 193.09 THz at about 166 nm (about 160 nm with the room-temperature index,
  as their design would be). Table S1 and the fabrication section say 220 nm SOI (NGK), and nothing they cite says
  otherwise: the main text cites Jiang et al., [Nat. Phys. 19, 1423 (2023)](https://doi.org/10.1038/s41567-023-02129-w)
  for the LiNbO3-on-SOI platform (220 nm Si there too), the SI cites Chan 2012 (220 nm) for the OMC's design, and
  the group's own Si OMCs (Zivari, Chen) are 250 nm; van Thiel 2025 names no thickness. A cause would be the Ar
  milling that removes the 320 nm LiNbO3 everywhere but the block etching on into the Si. Jiang 2023 (SI Note 2)
  avoids exactly that step: physical etching of LiNbO3 on SOI "damages the surface of the silicon thin film" and
  lowers the optical Q, so they pattern the LiNbO3 elsewhere and transfer-print it onto pristine SOI. Weaver mill it
  in place, and name the block's formation as what limits their optical linewidth (p. 171). That the milling
  touches the Si is so documented; how much Si it removes is not: no cross-section or thickness measurement of
  these devices is published, so the thickness is fitted, not measured. 55 nm is a large overetch; the least it
  can be: with the 20 K index, the beam 515 nm and the holes 20 nm larger (the SEMs' limits) the defect cell's
  edge is 188.8, 193.1, 195.6 and 198.3 THz at 220, 200, 190 and 180 nm, and the cavity sits 4.5–5.4 THz below it:
  still 180–185 nm of Si, 35–40 nm removed (25–30 nm if our optics is 1% low, about its spread against other
  papers' cells). The wafer can take little of it: a virgin 200 mm SOI wafer of nominal 220 nm measured 215.0–235.7
  nm over 361 points (mean 219.5, 3σ 5.7%; Selvaraja et al., [Group IV Photonics
  2011](https://doi.org/10.1109/GROUP4.2011.6053719), Table I), against a typical specification of about 10% (22
  nm) for such wafers then; epitaxially thickened wafers spread 11.5–13.5 nm ([IPC
  2012](https://doi.org/10.1109/IPCon.2012.6358827)). So a wafer's chip may be 5–10 nm off its nominal thickness,
  not 25–40; the rest would have to be the processing. Weaver's wafer (NGK's bonded LiNbO3 on SOI) is not
  specified further.
- **Their own design** places the mode near 1550 nm (Fig. 1d, the text), which Table S1 with 220 nm of Si does not
  reproduce either: their finite-element model most likely had a thinner Si than the wafer's 220 nm. Since g0 (530 kHz)
  is that model's, the beam should match it in the optical frequency before g0 is compared. Fitting the thickness to
  the frequency keeps g0 and the mechanical frequency as tests; the optical frequency is then no longer one.
- **The mechanics hardly moves with it**: the defect cell's breathing mode at X is 4.67 GHz at 220 nm and 4.64 at
  170 nm; the block alone with its stubs thinned to 170 nm (220 under the block, which masks it in the milling)
  drops 0.7–1.6%. The block's 4.80 against 5.043 GHz is a separate question (the Fig. 1 device's block is 506 nm
  wide, the measured one 580).

## Bochmann 2013: AlN beam with a sandwich electrode

Paper: [Bochmann 2013](https://doi.org/10.1038/nphys2748).

**Result: pass, with the Al's thickness fitted.** `benchmarks.bochmann2013`. Smoke (17 December 2026) and full (a workstation,
8 threads, 17 December 2026; `bochmann-extensional` 409 s, `bochmann-tuning` 48 s) agree within
1% (smoke's tuning 429 MHz/V): modes 41.76, 125.46, 172.09 MHz (+0.14, −0.43, +0.05%) at L_e = 50 µm, C 14.42 fF (+20%),
tuning 432.3 MHz/V against 310 (1.39 times).

- The extensional modes 41.8, 125.5, 172.1 MHz against 41.7, 126, 172 (rms 0.26%), with the electrode's length
  fitted, L_e = 50 µm. Fig. 1a shows about 52 ± 5 µm; the paper gives the beam, 0.33 × 1 × 100 µm, not the
  electrode.
- The Al films are 150 nm each (guessed). With 100 nm, the on-chip lines' thickness (SI p. 2), the modes wanted
  60 µm (rms 0.78%), outside Fig. 1a, and gave C 17.3 fF (+44%, failing) and a tuning of 581 MHz/V. Fitting the
  thickness at Fig. 1a's 52 µm instead would move the read-off's ±5 µm into the thickness (200–125 nm for 46–54 µm,
  a 1D bar) and leave nothing to check L_e against.
- The holes are left out of the beam's mechanics, but the crystal covers the whole part without electrodes, about
  48 µm (Figs. 1a, 1c), not only the cavity. The centre cell's holes slow sound along the beam to 0.86 of the solid
  beam's (Bloch, k = 0.05 µm⁻¹), as much as the Al does; in a 1D bar, weak holes (axial stiffness 0.87 of the
  solid's) with 100 nm Al fit the modes at 52 µm, and the centre cell's holes all along fit them badly (rms 4%). So
  the fitted thickness stands in for both.
- C 14.4 fF against their 12 (+20%, passes). SI p. 2 gives it without a method; a parallel plate at ε_r ≈ 8.6 over
  52 µm gives 12 fF (Tsubouchi's ε33 is 10.7).
- The tuning 429 MHz/V against 310 (1.38 times; a factor of 2 is the test). The shift is scaled by the cavity's
  196 THz (Fig. 1d), not the centre cell's band edge at 209 THz (6.4% less). Not the voltage: the actuated part's
  S_yy 7.7e-6 and S_zz −1.55e-5 per volt are d31 and d33 times 1 V over 330 nm, and SI p. 2 quotes voltages across
  the beam's electrodes; the tuning is DC (Fig. 2c: ±5 V moves the dip ±1.55 GHz). Open: their sputtered film's
  e31 (Tsubouchi's is a bulk value) and the photoelastic shift (no AlN constants), each perhaps 10–30%.

## Chiappina 2023: LiNbO3 on silicon, a piezo box

Paper: [Chiappina 2023](https://doi.org/10.1364/OE.493532).

**Result: pass; the transducer rerun.** `benchmarks.chiappina2023`. Full:

- The silicon mirror and waveguide cells: 8 band edges within 0.1–2.1%. The shield: 4.523–5.455 GHz against
  4.45–5.55.
- The piezo box: 5.253 GHz against 5.114 (2.7%); g_pe 8.07 MHz (X-cut half) and 8.43 (Y-cut half) against 9.02
  (smoke 8.50 and 8.82).
- Eq. 1 read literally (U_m the whole energy, not its cycle average) gives 5.7 MHz: fails, as it must, by √2.
- The whole transducer solved on a workstation but did not model the OMC (16 December 2026): g_om 29.7 kHz against
  827 at 5.358 GHz, g_pe 0.74 MHz against 2.77, with the optical mode at 195.5 THz. It sat in a box of PEC walls
  0.75 µm out, with no PML, and the mode was the one of six with the most light in the defect. The OMC alone through
  `geom.nanobeam.cavity` (one-sided, modelled whole): 188.37 THz, Q 2.4e6, all its light in the defect; the next
  mode, 181.1 THz, has a node in its envelope. Rebuilt: the light (air and an optical PML) about the OMC only, the
  PML ending 0.2 µm short of the box; the box, its LN and Nb carry only the mechanics and the potential; the optical
  mode is the confined fundamental one in 180–210 THz by the nanobeam selectors.
- Rerun (the workstation, 16 December 2026, 590 s): the optical mode 188.38 THz (Q 6.5e5); the mode with the largest g_om at
  5.104 GHz against 5.151 (0.9%), g_om 646 kHz against 827 (22%), but its g_pe 0.12 MHz against 2.77. Not the IDT:
  over the hybrid modes √Σ g_pe² is 8.20 MHz against their 8.53 (their six modes of Fig. 6c) and √Σ g_om² 994 kHz
  against 1003. Hybridization only shares the bare modes' couplings out (a rate is linear in the mode;
  `chiappina2023.root_sum_square`), so the IDT's coupling is all there, in other modes: the two upper ones (5.216
  and 5.246 GHz, 6.0 and 5.5 MHz). The box alone at p = 820 nm (smoke, half y, 98 s) has its IDT mode at 5.252 GHz
  (8.25 MHz) and an IDT-dark mode (1.1 MHz, 10% of its energy in the LN) at 5.112, on the OMC's 5.12. So the OMC
  mixes with the dark mode (5.104 and 5.134 GHz, g_om 646 and 616 kHz, g_pe 0.12 and 0.25 MHz), and the IDT mode
  stays 130 MHz above. In theirs the IDT mode is near 5.08 GHz at 820 nm (Fig. 3d) and the OMC at 5.156. Our box's
  3% (passing) is more than the 100 MHz the anticrossing spans; the box's IDT mode also moves half as fast with p
  as theirs (5.269, 5.252, 5.220, 5.175 GHz at 795, 820, 870, 950 nm; Fig. 3d about −1.2 MHz/nm).
- The fix: compare what hybridization leaves alone, √Σ g_pe² and √Σ g_om² over the hybrid modes (8.53 MHz, 1003
  kHz), beside the red mode's frequency and g_om; the red mode's g_pe is reported, not compared. On the rerun's
  modes the new comparisons pass (−3.9%, −0.9%).
- Run again with them (the workstation, 16 December 2026, 575 s): passes, every mode as before to the digit.
  What the totals do not test is the mixing: our best g_om·g_pe in one mode is 169 kHz × 5.45 MHz (5.246 GHz),
  theirs 827 kHz × 2.77 MHz (5.151 GHz), 2.5 times more, as the IDT mode stays 130 MHz above the OMC.

**From the module's docstring** (moved here 21 December 2026). The OMC alone, 188.37 THz, is 3% from their design's
194 THz (p. 22919): the mode sits 4.6 THz below the centre cell's lower band edge at X (193.0 THz with the 349 nm
spacing read off Fig. 4a), and 10 nm less spacing moves that edge to 197.0 THz, so the read-off spacings account
for it. At smoke (15 December 2026) Eq. 1 from the fields equals the circuit's g to 5e-6 (430k unknowns, 5.5 GB,
134 s) and read literally gives 6.01 MHz (−33%); the cells are within 1.9% and the shield's gap is 4.574–5.460 GHz.
The transducer runs above are of the beam centred on hole 14 with the light out to 4.69 µm, as it was until 21
December (hole 13 and 5.10 µm since: "Review of the code merged from 15 to 18 December").

## Mirhosseini 2020: the silicon OMC of an AlN-on-SOI transducer

Paper: [Mirhosseini 2020](https://doi.org/10.1038/s41586-020-3038-6).

**Result: pass but the modified cell's band 2 bottom (4.8%).** `benchmarks.mirhosseini2020`. Smoke, and full on
a workstation, 8 threads, 17 December 2026 (cells 426 s, the OMC about a minute a taper).
The device's piezoelectric is AlN on SOI; only its silicon OMC and the OMC's cells are compared.

- ED Fig. 3's original panel is neither printed hole. It is Chan 2012's mirror cell, 366 × 165 nm (d1 across, d2
  along; the same hole area as the device's cells), in isotropic Si (E 170 GPa, ν 0.28, ρ 2329: the usual
  isotropic Si, a guess as to where it came from). Smoke, 17 December 2026: optical bands at X 173.7 and 206.3 THz
  against 176.2 and 209.4 (−1.4%, −1.5%; the group's earlier model of Chan's cell gives 176.2–209.2, "Chan 2012 mirror
  cell"), band 1 top 3.343 GHz against 3.38, band 2 bottom 6.268 against 6.22. Band 2 at Γ and X and band 3 at Γ and X
  agree to 1% as well (6.806, 7.444, 7.170, 7.729 GHz against 6.79, 7.43, 7.15, 7.74 read off). The same cell in Chan's
  anisotropic Si: band 1 top 3.06 GHz, band 2 bottom 5.67; with [110] along the beam 3.25 and 5.91.
- The caption's d1 = 366 nm is right and its d2 = 205 nm is not. ED Fig. 2d's 295 × 205 nm (the device's own
  mirror) gives band 2 bottom 5.275 GHz (−15%) and optical 172.0 / 216.3 THz; the caption's 366 × 205 gives 2.846
  and 5.255 GHz (−16%) for band 1 top and band 2 bottom. No hole in a sweep of 14 in Chan's Si gets band 2 above
  5.83 GHz. These are reported in the notes, not compared.
- ED Fig. 3's modified panel is ED Fig. 2d's waveguide cell, 189 × 320 nm, in Chan's Si: optical 180.0 / 237.5 THz
  against 179.9 / 237.9, band 1 top 3.319 GHz against 3.29, band 2 5.973 against 5.98 at its top; its bottom 4.062
  against 3.87 (5%) fails and is open. In isotropic Si band 1 tops at 3.64 GHz (+10%). So the two panels were
  computed in different Si.
- Full: the original panel 173.7 / 206.3 THz (−1.4%, −1.5%), band 1 top 3.333 GHz (−1.4%), band 2 bottom 6.261
  (+0.7%); the modified 180.0 / 237.4 THz, band 1 top 3.317, band 2 5.958 at its top and 4.056 at its bottom (+4.8%,
  fails). As smoke.
- The OMC alone (guessed lattice taper: [Chiappina 2023](https://doi.org/10.1364/OE.493532)'s). The breathing mode's coupling is shared by two confined
  modes about 110 MHz apart: 5.087 GHz with 759 kHz and 5.196 GHz with 635 kHz (smoke). So the benchmark compares √Σ
  g0² over the confined breathing modes in 4.7–5.6 GHz (as for Chiappina 2023's transducer) and reports the largest
  single g0. On a lighter mesh (9 holes a side, optics 4 points per wavelength; the frequencies and g0 within 0.2% of
  smoke), 17 December 2026:

  | lattice taper (`TAPERS`) | optical mode | mode with the largest g0 | largest g0 | √Σ g0² |
  | --- | --- | --- | --- | --- |
  | Chiappina's (the default) | 189.25 THz (−2.4%) | 5.089 GHz (−1.4%) | 758 kHz | 1000 kHz (−8.3%) |
  | Chan's smoothstep, centre cell 350 nm | 186.40 THz (−3.9%) | 5.109 GHz | 874 kHz | 1017 kHz (−6.7%) |
  | quadratic (the shape of ED Fig. 2d's hole areas), centre 327 nm | 186.17 THz (−4.0%) | 5.078 GHz | 992 kHz | 1012 kHz (−7.2%) |

  The taper moves the largest single g0 by 30% and √Σ g0² by 2%. The rest of the gap to 1090 kHz is the
  photoelastic constants: the "1550_combined" set gives 811 and 1069 kHz (−1.9%) with Chiappina's taper. Ruled out:
  the sign (MB and PE add, as in the group's earlier model of Chan's cavity, which our g0 matches to 0.5%; partial
  cancelling would lower g0); [110] along the beam (5.235 GHz, √Σ g0² 936 kHz); isotropic Si (5.607 GHz, +8.7%);
  the mass's normalization (g0 does not depend on it).

  Full, the three tapers (`mirhosseini-omc`, `-smoothstep`, `-quadratic`):

  | lattice taper | optical mode | Q | mode with the largest g0 | largest g0 | √Σ g0² |
  | --- | --- | --- | --- | --- | --- |
  | Chiappina's (the default) | 189.22 THz (−2.5%) | 4.6e5 | 5.085 GHz (−1.5%) | 760 kHz | 990 kHz (−9.2%) |
  | Chan's smoothstep | 186.38 THz (−3.9%, fails) | 2.8e5 | 5.104 GHz | 874 kHz | 1013 kHz (−7.0%) |
  | quadratic | 186.14 THz (−4.1%, fails) | 2.0e5 | 5.074 GHz | 992 kHz | 1063 kHz (−2.5%) |

  The default stays: the other two bring √Σ g0² nearer but miss the optical mode.
- ED Fig. 2b's rendering shows roughly 33 holes, not the 27 modelled (an approximate count); that changes Q, not g0.

## Jiang 2019 and 2020: LiNbO3 nanobeams, and Dahmani 2020's IDT

**Result: mirror cell, optical bands, g0 and IDT pass; shield and the 2020 cell open.** `benchmarks.jiang2019`,
`benchmarks.jiang2020`.

- The walls slope: the widths of Fig. 1 are of the top face (with mid-plane widths the bands are 15–25% low).
- The 2019 mirror cell (Y-cut 0°), coupled, full: gap 1.452–2.146 GHz against 1.48–2.17 (1.9%, 1.1%); mean band
  deviations 1.1–2.8%. Uncoupled the gap is 6.8% and 4.2% low and the bands 4–7%: their bands include the
  piezoelectric coupling.
- Optical bands at X: 178.7–209.4 THz against 179.1–208.7 (0.2%, 0.4%).
- p′₂₂ at X-cut 135° with [Andrushchak's p](https://doi.org/10.1063/1.3238507) is 0.304 against their ~0.30; phofo_sim's default (Krupych) gives 0.18,
  its p14 and p41 of the opposite sign (open: which set is in which axis convention).
- The cavity at full (6 mirror cells a side, 2.7 M optical unknowns, 27 minutes, 0.6 µm of air): all of Fig. S3
  that is compared passes; to be rerun with 0.75 µm of air and a 0.5 µm PML, as smoke now has. The smoke cavity
  (taper only; 16 December 2026, 0.75 µm of air and a 0.5 µm PML) gives 0.74 times these: X-cut 135° 164 kHz (PE
  157, MB 6.6), the breathing mode at 2.165 GHz with 99.9% of its energy in the taper, the optical mode at 200.2 THz
  (Q 2.9e3). With 0.4 µm of air and of PML it gave 0.42 times: that PML ranked a 191.8 THz optical mode above the
  200 THz one by Q.

| | ours | theirs (Fig. S3, ±3 kHz) |
| --- | --- | --- |
| breathing mode | 2.103 GHz | 2.1 |
| g0 at X-cut 135° | 225 kHz | 222 |
| g_PE at X-cut 135° | 213 kHz | 210 |
| g_MB | 12.6 kHz | 10.5 |
| g0 at X-cut 90° / Y-cut 90° | 73.5 / 73.5 kHz | 73 / 72 |
| X-cut 0° (g_PE, g0) | −32, 20 kHz | −35, 24 |
| Y-cut 0° (g_PE, g0) | −39, 26 kHz | −40, 30 |
| effective mass | 1257 fg | 645 |

  The effective mass is 1.95 times theirs while g0 agrees: g0 does not depend on where the mass is normalized, the
  mass does (ours to the largest displacement anywhere). Neither the paper nor its supplement defines m_eff (p. 2
  gives 645 fg and x_zp = 2.48 fm, which is √(ħ / 2 m_eff Ω) at 2.1 GHz, so the two are one number). A factor 2,
  not a place: no normalization point gives a smaller mass than the largest |u| does. Two conventions would give
  it, both common in finite-element software: m_eff = 2⟨W_k⟩ / (Ω² |u|²_max) with ⟨W_k⟩ = ¼ Ω² ∫ρ|u|² the cycle-averaged
  kinetic energy, that is ½ ∫ρ|u|² / |u|²_max; or ∫ρ|u|² over half the beam (a y = 0 symmetry cut) not
  doubled. Like with like, ours is 629 fg against 645 (−2.5%). Not compared.
- The shield (LiNbO3 + 100 nm Al): gap 1.864–2.536 GHz at full against 1.65–2.33, 13% and 8.8% high (smoke the same),
  with the low bands at X within 5%. Not the coupling, not the mesh.
  The Al (smoke, 16 December 2026, Γ and X; each variant 5–10 s). The lower edge is a flat band, the block's own
  flexure, and the 100 nm Al plate on the block stiffens it. Al on the blocks alone gives the whole shift
  (1.873–2.555 GHz), Al on the connectors alone 1.715–2.212. Without Al: 1.716–2.426 against 1.65–2.33 (+4.0%,
  +4.1%; `run_shield("smoke", aluminium=False)`, which passes), at Γ 0.873, 1.271, 1.716, 2.426, 3.168 against
  0.88, 1.21, 1.65, 2.34, 2.8, 3.0; uncoupled 1.705–2.325 (+3.3%, −0.2%). The Al's stiffness
  alone (ρ → 0) gives 2.023–2.761, 50 nm of Al 1.787–2.462, evaporated Al's 45 GPa 1.777–2.426. Al soft enough to
  be mere mass (10–20 GPa) brings its own modes into the window and the upper edge down to 2.06–2.12.
  Not the rest of the cell. The SEM of Fig. 1(i) (500 nm = 222 px) shows the fabricated blocks about 826 × 652 nm
  at the base and connectors 170 nm wide there, which a 50 nm top with 11° walls gives (166). The wall angle moves
  the edges 1% per degree (9–12°). The crystal (Y- or X-cut, the shield along crystal X, Y or Z) moves them within
  1%, LN's constants (Andrushchak's) 0.2%. Not the class either: the cell has as many bands below 2 GHz at Γ and X
  as Fig. 1(e), so theirs is the complete set and the gap a complete one.
  They write that the metallization is included (p. 3), not how. As an elastic 100 nm Al plate it gives their gap
  only when left out. `run_shield(aluminium=False)` computes the shield without it; the reference stays the Al'd
  one. At full without the Al (a workstation,
  16 December 2026, 670k unknowns, 46 min): 1.705–2.414 GHz against 1.65–2.33 (+3.3%, +3.6%), passes; at Γ 0.827,
  1.247, 1.705, 2.414, 3.155 against 0.88, 1.21, 1.65, 2.34, 2.8, 3.0.
- The 2020 mirror cell (X-cut 135°). Supp. Fig. 1 shows the coupled bands of a cell about 7% lower in frequency than
  the 2019 design. Smoke, 17 December 2026, against 96 points read off from Γ to X:
  - our coupled bands divided by 1.07–1.08 lie within 1.3–1.6% (3.6% at most, at Γ and X);
  - the uncoupled bands fit no single scale better than 2.2% (8% at worst; at Γ the fifth band is 6% below theirs and
    the rest 1–10% above);
  - a cell 8% larger in the plane, thickness kept, fits to 2.2%, but the upper edge at X comes out 6% low.

  So their bands include the coupling, as 2019's do; the earlier guess that they were uncoupled is withdrawn. [Jiang
  2019](https://doi.org/10.1364/OPTICA.6.000845) has the same offset: its Fig. 4(a, b) shade "the simulated mechanical bandgap of the nanobeam mirror unit
  cell" at 1.38–2.02 GHz, 0.93 times its Fig. 1(d)'s 1.48–2.17. Neither paper says what that simulation changed; the
  measured breathing modes (1.80–1.97 GHz in 2019, 1.85 here) lie 7–14% below the designed 2.1. `run_unit_cell` now
  multiplies ours by that 0.93 (`simulation_scale`, fixed, not fitted) and reports the best-fitting scale.
  - Smoke, coupled: window at X 1.489–1.841 GHz against 1.43–1.85 (+4.1%, −0.5%); the L1 crossing 0.427 against
    0.40; bands at Γ and X 1.4% and 2.1%; fitted scale 0.929 (1.7%). The lower edge fails (tolerance 4%).
  - Smoke, uncoupled: 1.433–1.747 (the upper edge −5.6%); bands 5.0% and 4.1%; fitted 0.964 (2.8%).
  - The full run of 16 December (unscaled 1.594–1.975 GHz) gives 1.482–1.837 × 0.93 (+3.7%, −0.7%): the lower edge
    fails at full's 3%.
  - Full, coupled (the workstation, 8 threads, 17 December 2026, 904 s, 200k unknowns): window
    1.483–1.837 GHz (+3.7%, −0.7%), the L1 crossing 0.428 against 0.40 (+7.0%, tolerance 6%), bands at Γ and X 1.3% and
    2.1%, fitted scale 0.928 (1.7%). The lower edge and the crossing fail; the bands pass.
  - Full, uncoupled (379 s, 116k unknowns): 1.427–1.742 GHz (−0.2%, −5.8%), the crossing 0.459 (+15%), bands 5.1%
    and 4.2%, fitted 0.968 (2.7%). As smoke: the coupled bands fit theirs.
  - Open: the cell behind Supp. Fig. 1.
- [Dahmani 2020](https://doi.org/10.1103/PhysRevApplied.13.024069)'s IDT (the one Jiang 2020 cites; Jiang 2020's own is not described anywhere): with the layout of
  their Sec. II (1.92 µm pitch, 50% duty, fingers ending 300 nm from 400 nm bus wires), full: f_s 1675 MHz, f_p 1781,
  k² 0.162 against 1683, 1795, 0.170 (0.5%, 0.8%, 4.6%). Fingers across the whole width (the first guess) gave
  0.305. Their Sec. II scales e by 0.67 for the S-matrix; on this layout that gives 0.096, so App. B's k² is of
  bulk e. Our C0 per period is 0.65 fF against their 1.339, not compared.

## Shao 2019: Δn of a LiNbO3 acousto-optic modulator

Paper: [Shao 2019](https://doi.org/10.1364/OPTICA.6.001498).

**Result: MB and PE pass; EO open: 1.47 times theirs with their own n_eff⁵, 2.2 times with ours.**
`benchmarks.shao2019`. The TE 3.24 GHz row of Table S1 against the mode the rule picks (the largest |Δn_tot| within
±5%, set before the runs). Ours is at full; the "their n_eff⁵" column is the full run's PE and EO × (n_eff/n_mat)⁴ =
0.6738 (smoke with `prefactor="mode"`: 4.21, 38.7, 86.4, 120.8):

| ×1e-12 | picked, 3.272 GHz, ours (n_eff n_mat⁴) | the same, their n_eff⁵ | theirs, 3.24 GHz |
| --- | --- | --- | --- |
| MB | 4.31 | 4.31 | 4.24 |
| PE | 58.0 | 39.1 | 47.84 |
| EO | 128.5 | 86.6 | 58.91 |
| total | 182.3 | 121.4 | 102.5 |
| VπL (V cm) | 0.0259 | 0.0389 | 0.0454 |
| g0/2π (Hz, their α) | 2730 | 1818 | 1600 |

- Which mode each row is (smoke, 17 December 2026: all ten rows, TE and TM). The moving-boundary term depends on
  neither the n⁵ prefactor nor r, so it tells the modes apart. The rows map to 1.550, 2.164, 2.398, 3.228 and 3.274
  GHz. The 3.24 row is the 3.274 GHz mode the rule picks (TE MB 4.21 against 4.24); the 3.228 GHz mode is their
  3.16 row (MB 3.11 against 3.07). That mode's total matching the 3.24 row to 0.4% was a coincidence of the two
  factors below. The rule is kept.
- Their n⁵. Eq. S2 calls n "the optical mode index", and Eqs. S3 and S5 use n⁵ with the same n: n_eff⁵. Ours is
  n_eff n_mat⁴ (Δε = −ε0 n_mat⁴ Δη), so our PE and EO are 1.48 times theirs for TE and 1.66 times for TM.
  - `run(prefactor="mode")` compares their definition. The default compares ours, and both are in the notes.
  - With theirs at smoke: frequency, MB (0.7%), PE (−19%), total (+18%), VπL (−14%) and g0 (+13%) pass; EO fails
    (1.47 times).
  - Over the identified modes, PE comes out 0.77–0.90 of theirs (TE) and 0.75–1.05 (TM).
- A factor of about 1.45 on EO is left, open: 1.33–1.47 for TE (through r33) and 1.37–1.62 for TM (through r13), on
  every identified mode. Ruled out:
  - not phofo_sim's EO term: EO and PE keep the exact ratio −r33 e33 / (ε0 ε33 p33) on the open plate to 1e-6
    (`test_electro_optic_against_photoelastic_on_the_open_plate`);
  - not the electrodes (floating instead of grounded: 1%);
  - not the outer boundary (insulating instead of grounded: 1–11%);
  - not the unclamped ε (10%), the etch depth (2%), or r33 clamped or at 1550 nm (5% at most).

  It is common to r33 and r13, so their e or ε (the piezoelectric field) is more likely than r (a guess). The scalar
  n_mat⁴ is exact for the component that dominates (TE: n_e on crystal Z; TM: n_o on X), so the isotropic optics
  moves this by a few % at most (estimated, not run).

## Sarabalis 2020: k² of an IDT on LiNbO3 on sapphire against the angle

Paper: [Sarabalis 2020](https://doi.org/10.1063/5.0012288).

**Result: open.** `benchmarks.sarabalis2020`. At smoke 5 angles: 4 pass, the zero fails. At full all 37 angles
(−90° to 90° in 5°): 26 of 41 comparisons pass.

- The peak 0.526% at −35° against 0.587% at −30°; ours is 20–28% low from −25° to 0°, and 25–58% high from 55° to
  80°. Near the zero (+20° to +30°) ours does not go to 0 (0.024–0.078%), and its smallest value is 9° from theirs.
- A curve skewed by a few degrees, not a scale. The sapphire (smoke, 16 December 2026): the paper's orientation is
  ours; c13 and c33 move k² by under 0.5% and c14's sign not at all (180° about c only reverses the wave). c14's
  size, the only in-plane anisotropy of c-plane sapphire, moves it strongly through the Rayleigh-SH hybridization
  (10% of c14: 16% at -20°; c14 = 0 brings +25° to their zero but -45° and 65° 15-48% high). So the skew is the
  stack's anisotropy, not one constant. Ours are [Wachtman 1960](https://doi.org/10.6028/jres.064a.022)'s (Table 7).
- The LiNbO3: they cite [Andrushchak 2009](https://doi.org/10.1063/1.3238507) for its tensors but name no elastic set; their
  d_YZY = 69 pC/N is nearest [Smith & Welsh 1971](https://doi.org/10.1063/1.1660528)'s (69.2; Andrushchak's 66.6, Kovacs's 67.3; the thesis says 68).
  The benchmark now uses Andrushchak's (`LithiumNiobate(constants="andrushchak")`; c13 70 and c33 240 GPa against
  Kovacs's 65.1 and 227.9). Sarabalis's thesis names no constant set and gives no more of the cell.
  Smoke, against Kovacs: −30° 0.560% (was 0.490, theirs 0.587), 65° 0.117 (0.138, theirs 0.099); −20° 0.342 and 0°
  0.171 stay 30% and 22% low. Smith & Welsh's c and e: 65° 0.097, −20° and 0° 28% and 18% low. Half the skew from
  either; the band from −25° to 0° is left. The full results above are Kovacs's.
- Andrushchak's at full (a workstation, 16 December 2026, 7451 s): the peak 0.568% at −0.4° from theirs, 55–80° pass, but
  k² dropped from 0.560% at −30° to 0.397 at −25° (theirs 0.587, 0.558), and +20° read 0.067 in the notes, 0.055 in
  the table. The table is right: below 0.05% theirs, the row compares ours − theirs (0.067 − 0.012); the row now
  says so and gives theirs.
- The jump was the mode pairing. The two guided standing waves lie 1–3 MHz apart. The k² took the shorted wave and
  the open one it overlapped most, and the pair that moved. From −35° to −15° the open coupled wave crosses the
  uncoupled one: at −30° the open waves 674.18 and 674.42 MHz, the shorted uncoupled one 674.29. The open waves are
  then mixtures, and the pairing took one's frequency for the other's.
- The fix: opening the finger adds a rank-one stiffness (its charge held at zero), so the sum of the two waves' Ω²
  rises by exactly the coupled wave's Ω_p² − Ω_s², however they mix. `sarabalis2020.k2_eff` takes Eq. 1 on that sum.
  On the full run's own frequencies the sum gives 0.521, 0.502, 0.471, 0.414, 0.336% at −30, −25, −20, −15, −10°
  (theirs 0.587, 0.558, 0.490, 0.420, 0.350). That is a smooth curve within 18% of theirs from −90° to +10°, with
  the peak 0.522% at −31.6° (theirs 0.587 at −31°). Smoke (desktop, 13 s an angle): 0.522, 0.505, 0.469% at −30,
  −25, −20° (the pairing 0.560, 0.397, 0.342). Elsewhere the two differ by under 0.03%-points, but at +15° and +30°
  (0.080 against 0.045, 0.088 against 0.058).
- The zero is physics, not tracking. Near +15° to +30° one wave moves and the other not at all (+25°: shorted 675.08
  and 675.74, open 675.08 and 675.95 MHz), k² 0.075–0.089% against their 0.004–0.05. Both Rayleigh waves carry 7–14%
  of their ρ|u|² in u_y (along the fingers: SH) at every angle but 0° and ±60°, and that part carries the k². With
  the sapphire's c14 = 0 (smoke) the waves have no u_y at any angle. k² is then 0.007, 0.001, 0.015% at +15, +20,
  +25° (their zero +24°), and the pairing and the sum agree everywhere; but −45° to −20° come out 9–14% high
  (0.538, 0.639, 0.557%) and 65° 27% high. So their curve has no Rayleigh–SH mixing at the zero: their sapphire
  (no constants named) is likely isotropic in its c plane, or the zero is of another wave. Wachtman's
  c14 is kept; the zero and +15° to +35° fail.
- Run again with the sum (the workstation, 16 December 2026, 5524 s): every frequency as before to the digit, and
  the sum as predicted. 34 of 40 comparisons pass: the peak 0.523% (theirs 0.587) 1.2° from theirs, the zero 4.6°
  from theirs (tolerance 5°), −90° to +10° within 20% but −80° (+24%). It fails at +15° to +35° (0.075–0.10%, the
  Rayleigh–SH mixing above) and at +80° (0.069% against 0.052, 32%).

**From the module's docstring** (moved here 21 December 2026; smoke, 16 December 2026, at −45, −30, −20, 0, 25 and
65°).

- The sapphire's other constants: c13 + 5 GPa and c33 + 3 GPa move k² by under 0.5%; the sign of c14 by nothing (the
  crystal turned 180° about c, which only reverses the wave's direction); c14 × 1.1 moves −20° from 0.350 to
  0.295%; the a axis turned 30° (m along the LiNbO3 Z, against the paper) moves several angles towards theirs, 0°
  away.
- k² in % at the six angles: Kovacs 0.465, 0.490, 0.350, 0.174, 0.078, 0.138; Andrushchak 0.446, 0.560, 0.342,
  0.171, 0.075, 0.117 (its elastic constants alone 0.463, 0.566, 0.344, 0.174, 0.076, 0.132); Smith & Welsh's c and
  e 0.442, 0.565, 0.351, 0.181, 0.076, 0.097.
- The geometry, reread with [Mayor et al. 2021](https://doi.org/10.1103/PhysRevApplied.15.014039) and Dahmani et al. 2020 of the same group: stated, and ours, are the
  225 nm slab under the fingers, 200 nm of Al with its mass, Λ = 8 µm, a Floquet cell at X, shorted against open,
  and the orientation. Stated nowhere, Sarabalis's thesis (Stanford 2021) included: the finger width (Mayor's duty
  cycle of 50%, Λ/4, is ours), an adhesion layer, the substrate's depth and bottom, and the air above the cell.

## Han 2016 and Chu 2017: bulk acoustic resonators

Papers: [Han 2016](https://doi.org/10.1103/PhysRevLett.117.123603) and [Chu 2017](https://doi.org/10.1126/science.aao1511).

**Result: pass.** `benchmarks.hbar`. Full: Han's AlN on sapphire: g 1.835 MHz against 1.9 (and 1.845 by their S
Eq. 12, 0.6%), with the field in the AlN 48.7 MHz against 50, the FSR 9.121 MHz against 9.12. Chu's HBAR on
sapphire: g 310.15 kHz from the formula (theirs 310.15), 263.6 with their factor 0.85 against 260 measured, the FE
FSR 13.284 against 13.2 MHz and the FE g 274.4 against 310 kHz (within 15%).

## What the device benchmarks found in phofo_sim

Fixed: a dielectric or piezoelectric matrix set after a material is made was not normalized (now properties);
`name_outside_faces(free=...)` renamed electrode and load faces; a thin film declared `whole_region` filled its
region with millions of elements without a word (now warned, with `model.Film` as the way out); `g0` stopped on any
moving solid without photoelastic constants, an electrode or a transducer away from the light, with no way to leave
it out (now `photoelastic_regions`, `tests/test_optomechanics.py`). Not fixed, worked around in the modules:

- `bloch.solve` keeps no fields, and `mechanics.solve` / `optics.solve` take no Bloch condition (Shao builds its
  forms with `model_forms` and `BlochCondition`); g0 cannot take Bloch optical modes.
- A region's `shape.maxh` is overwritten when the region has a points-per-wavelength size (use features).
- g0 assumes p is even under the model's mirrors; a crystal cut that does not share them needs the odd part removed
  (`jiang2019.y_symmetric_part`).
- The photoelastic term uses n⁴ isotropically; Jiang's anisotropic ε changes g_PE by about 5%.
- `n_modes` below the number of modes in a window makes ARPACK restart (2 times slower).
- `piezo.potentials` on a periodic cell differs from the coupled solve by 5–9%.
- Silicon has no static permittivity (12.1 used); photothermal `Sapphire` has no stiffness; netgen lofts through
  many spline edges twist.
