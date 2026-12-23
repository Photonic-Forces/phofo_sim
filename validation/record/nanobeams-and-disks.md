# Nanobeams and disks

Part of the [validation record](../../VALIDATION.md), which has the summary, what is open and the contents.

## Chan 2012 cavity

Paper: [Chan 2012](https://doi.org/10.1063/1.4747726).

**Result: pass against the group's earlier model; explained against the paper.** At full level f_m, m_eff and g0 are
within 0.2%, 0.0% and 0.5% of the group's earlier model. Against the paper f_o −0.2% and f_m +0.9%, and g0 1038 for 860
kHz: here MB and PE add, in the paper they partly cancel. That is most likely the paper's sign of MB: no taper or
orientation flips ours, and [Chan's thesis](https://doi.org/10.7907/zrfk-2w24) has MB opposite PE in all three of its
designs ([why MB and PE add](#chan-2012-cavity-why-mb-and-pe-add)). Smoke is converged to 0.1% in frequency and g0.

### Chan 2012 cavity: mesh convergence

**10 November 2026.** A workstation. `chan2012_convergence/run_chan2012_convergence.py`: the
published cavity of Chan et al., [APL 101, 081115 (2012)](https://doi.org/10.1063/1.4747726), with `nanobeam.cavity`'s
defaults, solved as `chan2012.run_cavity` does; every feature on target in every run. Relative change against `fine`
(order 3, 58.9k elements, 1.59M optical unknowns, 1243 s):

| run | elements | optical unknowns | f_o | f_m | m_eff | g_PE | g_MB | g_MB surface | g0 | s |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| smoke | 23,622 | 254,178 | +1.3e-4 | +6.8e-4 | +1.9e-2 | −3.2e-4 | −2.2e-3 | −2.5e-2 | −4.5e-4 | 136 |
| medium | 36,994 | 394,458 | +8.5e-5 | +3.4e-4 | +3.4e-3 | −1.2e-4 | −1.7e-3 | −4.6e-3 | −2.2e-4 | 265 |
| medium, optics ppw 12 | 41,768 | 516,429 | +7.5e-5 | +3.4e-4 | +3.2e-3 | −1.0e-4 | −1.8e-3 | −5.9e-3 | −2.2e-4 | 295 |
| medium, across 4 | 51,683 | 540,468 | +5.8e-5 | +3.3e-4 | −2.7e-4 | −2.6e-4 | −1.4e-3 | +7.4e-4 | −3.4e-4 | 325 |
| medium, perimeter 32 | 45,127 | 471,678 | +6.9e-5 | +2.4e-4 | +3.5e-3 | +3.7e-5 | −1.3e-3 | −4.2e-3 | −5.1e-5 | 229 |
| medium, order 3 | 36,533 | 983,528 | −3.7e-6 | +2.8e-6 | +3.3e-3 | −1.2e-5 | −2.8e-4 | −9.1e-3 | −3.0e-5 | 687 |

fine: f_o 193.4878 THz, Q_o 6.27e5, f_m 5.143125 GHz, m_eff 135.9 fg, g_PE 968.41, g_MB 70.36 (surface form
70.45), g0 1038.77 kHz.

- **Smoke is converged to 0.1% in frequency and g0.** The slowest quantity is the surface form of g_MB; the volume
  form, the one g0 uses, is at 0.2% (smoke) and 0.03% (medium, order 3).
- **The element order, not the element size, moves medium onto fine.** Order 3 on the medium sizes reproduces
  fine to 4e-6 in f and 3e-5 in g0, with 62% of its optical unknowns. Smaller elements at order 2 each change f
  and g0 by at most 2e-4 and do not approach fine in frequency.
- **m_eff varies by up to 0.4% between meshes at fixed g0**: it divides by the largest displacement at the mesh's
  vertices. g0 does not use it.
- **Q_o is set by the mirror** (6.27e5 to 6.29e5 on every mesh).
- **Two targets do nothing here** (from the first run): the mechanical points per wavelength (the
  optical target sets the element size in the silicon: the same mesh) and the PML layers (7 for 5: 1e-8).

### Chan 2012 cavity: modes and g0

**9 November 2026.** `python -m pytest tests/manual/test_chan2012_cavity.py -s`: smoke, order 2, 4 threads, about
a minute. Chan's stiffness (166, 64, 80) GPa and photoelastic set (−0.094, 0.017, −0.051); the taper is a
reconstruction. **Full level**: `chan2012_mie_full/run_chan2012_mie_full.py` on a workstation, medium, box PML of
tetrahedra, 112k elements, 1.03M optical unknowns per class, 16.3 GB per factorization, 8.3 minutes.

| | phofo_sim, full level | Chan 2012 (simulated) | the group's earlier model |
| --- | --- | --- | --- |
| optical mode | 193.517 THz, Q 6.27e5 | 194 THz, Q 2.2e7 | 193.41 THz |
| mechanical mode | 5.1464 GHz, m_eff 136.7 fg | 5.1 GHz, 136 fg | 5.135 GHz, 136.7 fg |
| g_MB | 70.2 kHz (surface form 69.7) | −90 kHz | −66.4 kHz |
| g_PE | 968.1 kHz | +950 kHz | −966.9 kHz |
| MB and PE | add | partly cancel | add |
| g0 | 1038.3 kHz | 860 kHz | 1033.3 kHz |

The smoke mesh since the meshes repeat (the recorded numbers of the manual test): f_o 193.515 THz, f_m 5.1471
GHz, m_eff 138.0 fg, g_PE 968.05, g_MB 70.25 (surface form 68.13), g0 1038.30 kHz, Q_o 6.29e5.

- **The sign.** The overall sign of g0 is arbitrary; only the relative sign of MB and PE is physical. The paper
  measured g0 = 1.1 MHz and put the gap to its simulated 860 kHz down to the photoelastic constants; with MB and PE
  adding, its own values give 1040 kHz. So the benchmark checks the frequencies, m_eff, |g_PE| and |g_MB| against
  the paper and only reports g0 and the relative sign. **Explained** ("Chan 2012 cavity: why MB and PE add").
- **Q_o is set by the design**, not the mesh: `published("Chan2012")` has 3 mirror holes per side beyond the 8 of
  the taper, and the field still reaches the beam's PML at 1e-5 of its peak. With 14 holes Q_o reaches 1.5e7
  ("Swept PML layers around a cylinder"); the paper has 2.2e7.
- **The earlier model's optical frequency** (found 9 December 2026; no run). 193.41 THz, with ε = 12.1: the title of a
  result plot saved in its file, which holds no solution. The exported table's Kersul-equation
  g0 uses the solved frequency, and back from its g0MB, intbnd,
  normalization integral, x_zpf and largest displacement it is 193.412 THz. The parameter `optfreq` = 196.46 THz in
  the same file is the optical frequency of the group's ε = 11.7 model, about √(12.1/11.7) higher
  (BENCHMARK_DATA.md).
- That model's surface integral uses the software's default normal `nx` (from before the `dnx` fix); it still
  agrees with our surface form to 1%, so `nx` happened to point out of the silicon on the faces that matter.
- The optical modes in the window have envelope orders 2, 1 and 0 at 176.4, 183.2 and 193.5 THz: the selector
  picks the fundamental, not the highest-Q mode by accident.

### Chan 2012 cavity: why MB and PE add

**17 December 2026.** Office desktop, 1 thread, a scratch script (not committed). The
smoke cavity as `run_cavity` builds it, with the same mode selection. The surface form of g_MB is split by the faces it
is integrated over: the sidewalls (|y| = w/2), the top and bottom (z = ±t/2) and the hole walls. g_PE is split by its
constants. The signs are relative to g_PE: + adds. In kHz.

| | the taper as published (8 holes, η 1.08) | 7 holes, η 1.0 | 9 holes, η 1.0 | [110] along x |
| --- | --- | --- | --- | --- |
| f_o (THz) | 193.515 | 192.191 | 194.007 | 193.515 |
| f_m (GHz), m_eff (fg) | 5.1471, 138 | 5.1614, 140 | 5.1443, 137 | 5.3363, 115 |
| g_MB, volume (surface) | +70.3 (+68.1) | +77.4 (+75.1) | +66.1 (+64.3) | +101.6 (+99.8) |
| sidewalls | +359 | +372 | +344 | +341 |
| top and bottom | −147 | −151 | −142 | −137 |
| hole walls | −144 | −146 | −138 | −105 |
| g_PE | 968.1 | 981.3 | 935.7 | 818.2 |
| g0 | 1038.3 | 1058.7 | 1001.8 | 919.8 |

- **[100] along the beam, as the paper says** (Fig. 1 caption). With [110] the breathing mode is at 5.336 GHz and
  115 fg, against the paper's 5.1 GHz and 136 fg.
- **g_MB is the remainder of terms 2 to 5 times its size.** The sidewalls add 340 to 370 kHz to g_PE; the top and
  bottom faces and the hole walls take 240 to 300 kHz off. Fig. 2d has the same pattern: sidewalls and hole walls of
  opposite sign. No taper tried moves g_MB by more than 11 kHz, and none flips it. For the paper's −90 kHz the
  sidewalls would have to give about 45% less.
- **Chan's thesis has MB opposite PE in every design.** J. Chan, [PhD thesis, Caltech 2012](https://doi.org/10.7907/zrfk-2w24), Table 3.2,
  p. 42: G2 −380 and +530 kHz, 5G −400 and +900 kHz, and this design ("5GHF") −90 and +870 kHz. Its text says
  the two have opposing signs for these modes and cannot be made to add. The same sign in three designs points at a
  convention of their code, for example a normal into the silicon as in the group's first implementation
  ("The normal of the moving-boundary term"), not at the geometry [guess]. Flipping our MB alone gives −64 to −77 kHz
  against their −90. With such a flip, their optimization of g0 would drive the true MB towards zero, as found here
  [guess].
- **The paper's shear term is half the right one.** Eq. (3) of the paper (thesis Eqs. 3.46–3.47) has p44 S_xy with S
  the tensor strain; the right term has 2 S_xy (BENCHMARK_DATA.md, "Chan et al., APL 101, 081115"). Our three shear
  terms give 82 of the 968 kHz; coded as written they would give 41, and g_PE 927 kHz. The paper's 950 and the
  thesis's 870 kHz for the same design bracket ours.
- **x_zpf and m_eff use the same convention** (max |Q| = 1; thesis Eq. 3.26): ours 3.44 fm and 138 fg, the thesis
  3.4 fm. They are not the cause.
- g_PE by its constants (the published taper): p11 829, p12 57, p44 82 kHz. With set B 1004.5 kHz; with Biegelsen's
  1550 nm fit 990.0 kHz.

## Chan 2012 mirror cell: band gaps

**Result: pass.** Both gaps within 0.6% of the paper's figure at every mesh level; the mechanical gap within 0.1% of
the group's earlier model.

**6 November 2026.** `chan2012.run_unit_cell(level)`. The mirror cell of Chan et al., [APL 101, 081115
(2012)](https://doi.org/10.1063/1.4747726): (a, t, w, hx, hy) = (436, 220, 529, 165, 366) nm, Chan's stiffness, n =
3.4788. Optics: PEC on y = 0, PMC on z = 0, gap at X. Mechanics: symmetric on y = 0 and z = 0, full gap over Γ-X.

| mesh | unknowns (optics / mechanics) | optical gap at X (THz) | mechanical gap (GHz) | breathing band at Γ (GHz) | time |
| --- | --- | --- | --- | --- | --- |
| smoke, 9 k-points | 14,799 / 2,659 | 173.7-206.4 | 3.058-5.672 | 6.067 | 5 s |
| medium, 9 k-points | 18,195 / 3,426 | 173.7-206.3 | 3.057-5.671 | 6.067 | 6 s |
| fine (order 3), 21 k-points | 61,332 / 15,554 | 173.7-206.3 | 3.051-5.659 | 6.066 | 82 s |
| **Chan 2012**, Fig. 1c, e (digitized) | | about 174-207 | about 3.05-5.7 | about 6.1 | |
| the group's earlier model (w = 530 nm, n = 3.48) | | 176.2-209.2 | 3.049-5.659 | 6.053 | |

- Every value is within 0.6% of the digitized paper values; the tolerance is 3% (smoke) and 2% (full), set by how
  precisely a band edge can be read off the figure.
- The fine mesh agrees with the earlier model's mechanical gap to 0.1%. The optical gap is about 1.4% below its, as
  expected from its larger index and width.
- Chan's "y-symmetric" optical modes have E_y even across y = 0 (PEC): PMC on y = 0 has no gap at X. By the
  vector-field convention of `phofo_sim/model` that class is "odd"; the mechanical "symmetric" class is "even".
- Since the meshes repeat, smoke gives 173.70-206.34 THz, 3.0576-5.6717 GHz and 6.0669 GHz.

## Pennec 2011 corrugated cell: band gaps

**Result: pass.** The corrugated nanobeam cell of A. Martínez's group's crystals (`geom.corrugated_nanobeam.unit_cell`),
against the gaps stated in the text of Pennec et al., [AIP Adv. 1, 041901 (2011)](https://doi.org/10.1063/1.3675799) and
Oudich et al., [PRB 89, 245122 (2014)](https://doi.org/10.1103/PhysRevB.89.245122): at full the full phononic gap is
3.512–4.066 GHz against Oudich's 3.54–4.11 GHz (−0.8%, −1.1%; smoke −0.2%, −0.1%), and the lowest band of the oe class
at X is 0.2645 a/λ against Pennec's lower gap edge 0.270 (−2.0%). Pennec's own phononic gap, 0.306–0.355 c_t/a =
3.58–4.15 GHz, is 1% above Oudich's. Pennec's upper oe edge is explained, not reproduced (below).

**25 November 2026.** Office desktop, 4 threads.
`corrugated/run_pennec2011_cell.py --level smoke`, output `pennec2011_cell_level-smoke_desktop_20261125_1346.txt`.
Benchmark `pennec2011.run_unit_cell`. The cell: a = w = 500 nm, stubs 250 nm along the beam and 500 nm beyond each edge,
r = 150 nm, t = 220 nm; cubic silicon (165.7, 63.9, 79.62) GPa, ρ 2331, n 3.47, [100] along the beam. 2,389 mechanical
and 16,914 optical unknowns; mechanics over 16 wavevectors from Γ to X in all four classes, each class's gap
containing 3.8 GHz intersected. Seconds.

- **The orientation**, which neither paper gives: with [110] along the beam the gap is 3.537–3.935 GHz, the upper
  edge −4.3% from Oudich's, outside the 3%. [100] along the beam is what the papers' numbers fit.
- **The optical class.** Pennec's "oe", odd about the plane across the width and even about the mid-plane, is here
  E_y even across y = 0 (PEC) and TE-like (PMC on z = 0): their first branch is oe, and the lowest band of the cell
  is in this class. In the other reading (by the parity of their plotted E_x), the lowest band of that class is at
  0.289, 7% above.
- **The upper oe edge**, 0.337 in Pennec: here the class has a flat band at 0.287 a/λ at X inside their gap, then bands
  at 0.371 and 0.389. The flat band is the stubs' own mode: with the stubs 0.4 and 0.6 µm beyond the edge it moves to
  0.302 and 0.276, while the lowest band stays at 0.264. Mercadé et al. 2020 ([Nanophotonics 9,
  3535](https://doi.org/10.1515/nanoph-2020-0148), Fig. 1a), for a cell like this with w = 570 nm, show the same: TE
  bands at about 155 and 175 THz at X and a quasi-gap to about 215 THz; ours for their cell, 153.4 and 169.2, then 219.7
  THz. Why Pennec's diagram has no such band (it is guided at k = 0.3 already, inside their plotted range) is not known;
  the upper edge is not compared.
- **Mercadé's mirror cell** (w = 570, stubs 250 × 500 nm, r = 150, a = 500 nm, the same silicon) has a full gap of
  3.49–3.99 GHz here, around their 3.82 GHz cavity mode; their figure, by eye, about 3.6–3.95 GHz. Not a benchmark:
  their gap edges are only in a figure, and their thickness and silicon constants are not given.

**25 November 2026, full level.** A workstation, 32 threads.
`corrugated/run_pennec2011_cell.py --level full`. The fine preset: 42,896 mechanical and 165,880 optical unknowns, under a minute for each
orientation.

| | smoke | fine | Oudich 2014 | fine against Oudich |
| --- | --- | --- | --- | --- |
| full phononic gap, lower edge (GHz) | 3.532 | 3.512 | 3.54 | −0.8% |
| full phononic gap, upper edge (GHz) | 4.106 | 4.066 | 4.11 | −1.1% |
| oe class, lowest band at X (a/λ) | 0.2644 | 0.2645 | 0.270 (Pennec) | −2.0% |

- **The gap moves with the mesh more than Chan 2012's does**: −0.6% and −1.0% from smoke to fine (Chan's cell, about
  0.1%). Both levels are within the 3%; smoke places this gap to about 1%.
- **[110] along the beam** at fine: 3.517–3.890 GHz, the upper edge −5.4% from Oudich's. [100] stands.
- The oe class at X at fine: 0.264, 0.288, 0.370, 0.389, 0.427 a/λ, as at smoke.

## Balram 2014 GaAs disk

**Result: pass.** MB and PE have the paper's common sign; g_MB, g_PE and g0 are within 1.5%, 1.2% and 1.1% of its
figure, the same at smoke and medium.

**10 November 2026.** 4 threads, UMFPACK. `benchmarks.balram2014`: the free GaAs disk of Balram et al., [Optica 1, 414
(2014)](https://doi.org/10.1364/OPTICA.1.000414), R = 1 µm, t = 220 nm, one octant (`geom.disk`), `materials.GaAs()`
(Balram's photoelastic constants and E = 85.9 GPa; ν = 0.312, ρ = 5317 kg/m³ and n = 3.37 are literature values the
paper does not state). Optical class cos(m φ), m odd; the breathing mode symmetric on all three planes.

| level | optical unknowns | TE1,m | f_o | f_m | g_MB | g_PE | g0 | g_MB surface | time |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| smoke | 117k | m = 7 | 194.207 THz (1543.7 nm), Q 1.5e4 | 1.3808 GHz | 170.45 | 195.59 | 366.04 | 169.3 | 15 s |
| full (medium) | 345k | m = 7 | 194.138 THz (1544.2 nm), Q 1.51e4 | 1.3808 GHz | 170.43 | 195.57 | 366.00 | 170.7 | 107 s |
| Balram 2014 (digitized) | | | | | ≈ 168 | ≈ 198 | ≈ 370 | | |

- MB and PE have the same sign, as the paper says; the sizes are 1.5%, 1.2% and 1.1% from the values read off
  its figure. The two meshes agree to 1e-4 in g0, so the remaining percent is in the reading of the figure or the
  constants.
- The thin-disk estimate of the breathing mode gives 1.3795 GHz.
- **For the Chan 2012 sign question**: our relative sign of MB and PE is not flipped as a whole (a flipped
  convention would give opposite signs here). So in Chan 2012, where phofo_sim and the group's earlier model find MB and
  PE adding against the paper's partly cancelling, the flip is most likely the paper's ([Chan 2012 cavity: why MB and PE
  add](#chan-2012-cavity-why-mb-and-pe-add)). Balram 2014 also find opposite signs in their nanobeams (MB −94,
  PE +860 kHz), whose geometry is published only as plots.

## Leijssen 2017 sliced nanobeam

Paper: [Leijssen 2017](https://doi.org/10.1038/ncomms16024).

**Result: pass; x_zpf and g0 explained; the measured modes explained by the orientation.** On its pads, with the
geometry from the group's files of the fabricated beam (unpublished), at full: the optical mode +0.02% and the
mechanical mode −0.3% from the earlier model's, the effective mass +0.4% and |dω/dx| −0.4% from the paper's simulated
values. x_zpf and g0 are 10% and 12% below the paper's: they follow from the mass, the frequency and dω/dx, and our mode
is at 3.724 MHz, where the paper's x_zpf of 43 fm needs about 3.0 MHz (its measured modes are near 3.3 MHz). At full
that is outside the 10% tolerance, so the benchmark reports FAILED there on these two; the cause is the paper's
frequency, not the model. Against the measured modes (3.2187 and 3.3412 MHz at 3 K) the model is 13% high. Released
from its buried oxide, which stays only in pillars under the pads beyond the beam's ends, the beam keeps under 1
MPa: the bars along it take the push, and the modes drop by 1%. A compressive device layer would need −145 to −200
MPa, which buckles those bars first. Cubic silicon with [100] along the beam puts the released modes' mean 0.4%
above the measured one ([110]: 11%). The thesis does not give the orientation; the group's devices run along [100]
(26 November 2026), so that is the one taken.

**The device** (BENCHMARK_DATA.md, "The group's published sliced nanobeams"): a beam 16 µm long, 650 nm wide, 250 nm
thick, rails 120 nm, slit 45 nm, 16 trapezoidal holes on each side; each end on a bar 0.4 µm wide before a 3 × 9 µm hole
in a pad of 18.8 × 15 µm, two bars of 1 µm along the beam joining the pads, clamped on the anchors the 3.8 µm undercut
leaves [derived]; isotropic silicon (E 170 GPa, ν 0.28, ρ 2329 kg/m³, ε 11.7), with p11, p12 of Biegelsen ([PRL 32, 1196
(1974)](https://doi.org/10.1103/PhysRevLett.32.1196)) for the photoelastic part. Smoke (25 November 2026, office
desktop, 4 threads, `leijssen2017.run("smoke")`, 149 s): 521k optical and 617k mechanical unknowns
(one octant; the pads hold most of the mechanical ones); its numbers are the smoke column of the full run's table below.

- **x_zpf** is √(ħ / 2 m_eff Ω): with our 1.507 pg it is 38.5 fm at 3.756 MHz, and 43 fm at 3.0 MHz. g0 = (dω/dx)
  x_zpf, so g0 carries the same factor: with the paper's x_zpf, ours would be 34.3 MHz. The paper's simulated
  numbers most likely used a frequency near the measured 3.3 MHz.
- **Measured**: 1457.5 nm (205.7 THz, +1.0% from ours; what the benchmark compares with since 22 December 2026, at 2%,
  with the earlier model's frequency only reported), κ/2π 20.4 GHz; the paper's simulated optical decay is
  8.8 GHz (the earlier model's 2 Im f = 8.6 GHz).
- The earlier model's 24 modes of the whole device (3.2405, 3.5769, 3.7032, 3.7356, 4.905 MHz, …) include those of the
  pads and the bars beside the beam; of ours, in the class in which the slit opens, the next is at 20.26 MHz.
- Measured g0/2π: 24.7 and 25.4 MHz (two modes near 3.3 MHz), below the simulated 35 MHz.

**25 November 2026, full level.** A workstation, 32 threads.
`sliced_nanobeam/run_sliced_benchmarks.py --level full`. The medium preset: 448,611
elements, 805k optical and 1.80M mechanical unknowns per class, 10.6 and 20.2 GB for the factorizations, 398 s.

| | smoke | medium | change | reference | medium against it |
| --- | --- | --- | --- | --- | --- |
| optical mode (THz) | 203.633 | 203.599 | −1.7e-4 | 203.56 (earlier model) | +0.02% |
| mechanical mode (MHz) | 3.7560 | 3.7244 | −0.84% | 3.7356 (earlier model) | −0.30% |
| effective mass (pg) | 1.507 | 1.506 | −0.05% | 1.5 | +0.4% |
| \|dω/dx\|/2π (THz/nm) | 0.7975 | 0.7968 | −0.09% | 0.8 | −0.4% |
| x_zpf (fm) | 38.5 | 38.68 | +0.46% | 43 | −10.1% |
| g0/2π, moving boundary (MHz) | 30.71 | 30.82 | +0.35% | 35 | −12.0% |

- **The slit has 2.1 elements across at medium**, below the target of 3 (the report says LOW). The optical mode,
  which lives in the slit, and dω/dx moved by 2e-4 and 1e-3 from smoke: the slit's field, nearly uniform across 45
  nm, needs few order-2 elements.
- **The mechanical mode came down 0.84%** from smoke to medium, from +0.5% to −0.3% of the earlier model's: the strands'
  flexural modes are what smoke resolves least (La Gala's came down as much).
- Q_o 2.29×10⁴ (smoke 2.26×10⁴; earlier model 2.4×10⁴), κ/2π = f/Q = 8.91 GHz (paper 8.8). The photoelastic part stays
  below 0.01 MHz: the light is in the slit, where only the moving boundary acts.

**26 November 2026, on its oxide pillars.** The workstation, 32 threads, the later runs with
`leijssen_oxide.py` and `run_leijssen_oxide.py` changed (a stress of the device layer, the crystal's orientation)
and copied to the workstation uncommitted. `sliced_nanobeam/run_leijssen_oxide.py` (the geometry in `leijssen_oxide.py`):
oxide −380 MPa with undercuts of 4.0, 4.2 and 4.5 µm; the device layer −50 MPa, the oxide unstressed; both; [100]
along the beam; [110]. La Gala's
devices stand on a pedestal alongside the beam; this one stands on pillars beyond its ends.

- **Measured**: the two in-plane modes (the half-beams) at 3 K, 3.2187 and 3.3412 MHz, read off the peaks of
  Leijssen's thesis (AMOLF 2017), Fig. 5.2a, to 0.2 kHz; "around 3.2 MHz and 3.4 MHz" at room temperature (p. 137).
  Now `measured_MHz` in `references.toml`. Our unstressed 3.7567 and 3.7239 MHz (apart, together; smoke) are 13%
  above their mean.
- **The undercut, from the SEM**: the thesis's Fig. 3.17a (the same structure, 10 kV) shows the oxide pillars as
  dark squares. Scaled by the slab (53.6 µm), the opening the beam spans (16 µm) and the bars, the pillars' edges are
  4.0 to 4.5 µm in from the slab's edges and the slots, the slots 2.2 to 2.3 µm wide (the earlier model has 3 µm),
  the pillars 7.45 to 7.75 × 6.75 to 6.9 µm. With 2.3 µm slots and a 4.2 µm undercut the model's pillar is 7.7 × 6.6
  µm; the earlier model's 3 µm slot and 3.8 µm undercut would give 7.8 × 7.4. `sem_undercut_um` and `sem_slot_um` in
  `references.toml`.
- **The model**: as La Gala's (`lagala_oxide.pedestal`): a quarter (mirror planes x = 0, y = 0) of the 54 × 15 µm
  slab, etched free all round, with the beam, the 1 µm bars along it, the 0.4 µm bar it ends on, the slot and the
  pad; the pillar the isotropic undercut leaves in the 3 µm BOX (250 nm on 3 µm, thesis Sec. 5.4); 10 µm of handle
  under the slab and 10 µm beyond, clamped on its bottom and far sides; isotropic silicon (E 170 GPa) unless said.
  Smoke: 190k mechanical unknowns, under a minute per run.

| run (smoke) | σ_xx rail / bars along the beam (MPa) | apart: unstressed → released (MHz) | together | what puts the modes on 3.2187 / 3.3412 |
| --- | --- | --- | --- | --- |
| oxide −380 MPa, 4.0 µm | −0.7 / −60.9 | 3.7625 → 3.7235 | 3.7296 → 3.6915 | oxide −4943 / −3896 MPa |
| oxide −380 MPa, 4.2 µm | −0.6 / −53.8 | 3.7567 → 3.7229 | 3.7239 → 3.6909 | oxide −5641 / −4433 MPa |
| oxide −380 MPa, 4.5 µm | −0.5 / −43.3 | 3.7634 → 3.7366 | 3.7303 → 3.7043 | oxide −7192 / −5673 MPa |
| device layer −50 MPa, 4.2 µm | −2.7 / −48.8 | 3.7567 → 3.6280 | 3.7239 → 3.5956 | device layer −197 / −155 MPa |
| both, 4.2 µm | −3.3 / −102.5 | 3.7567 → 3.5929 | 3.7239 → 3.5613 | buckled (see below) |
| oxide −380 MPa, 4.2 µm, [100] along the beam | −0.5 / −56.9 | 3.3413 → 3.3091 | 3.3115 → 3.2803 | released mean +0.4% |
| oxide −380 MPa, 4.2 µm, [110] along the beam | −0.8 / −53.3 | 3.7063 → 3.6645 | 3.6742 → 3.6333 | released mean +11.2% |

The "what puts" column for the apart modes, from f² − f₀² proportional to the stress (the together modes ask for
3 to 7% less); for the orientations, the mean of the two released modes against the measured mean, 3.2800 MHz.

- **The oxide leaves the beam almost unstressed**: the pillar's top edge moves 7 to 8 nm towards the beam, the
  beam's end 0.04 nm. The 1 µm bars along the beam take the push (−43 to −61 MPa), and the 0.4 µm bar the beam ends
  on bends (σ_yy about ±100 MPa) instead of passing it on: the supports relieve the stress as designed. The pad over the
  pillar is stretched, several hundred MPa, as La Gala's strip.
- **The modes still drop 0.7 to 3.4%**, more than the beam's few MPa would give: the compressed bars soften the
  supports the beam ends on.
- **The bars along the beam are near buckling**: their out-of-plane mode falls from 3.45 to 1.78 MHz (4.0 µm), from
  3.38 to 2.01 (4.2) and from 3.26 to 2.26 (4.5). Linear in the stress, they would buckle at an oxide of about −520,
  −590 and −730 MPa; at a device layer of −91 MPa alone, or −32 MPa with the oxide at −380 (the "both" run reports
  negative eigenvalues in both classes). The 13% would need −145 to −200 MPa in the device layer, past that.
- **The orientation closes the gap**: with [100] along the beam the released modes' mean is 0.4% above the measured
  mean, with [110] 11.2% (isotropic 13.0%). The bars are then at 91% of their buckling (the out-of-plane mode 3.05
  → 0.90 MHz). The thesis does not give the orientation, but most if not all of the group's devices run along [100]
  (the group, 26 November 2026), so this is the orientation of the device. [100] along the beam is a 45° turn from
  ⟨110⟩, the cleave direction of a (001) handle, so it needs a device layer turned 45° on its handle or a layout at 45°
  to the chip's edges (La Gala above).
- The linear release holds while nothing buckles; it does not follow the bars once they do. The largest
  displacement with the oxide, 56 to 64 nm, is the curl of the pad's overhang.

## La Gala 2022 sliced nanobeams on notches

Paper: [La Gala 2022](https://doi.org/10.1088/1361-6463/ac569d).

**Result: open.** Unstressed, the first differential and common in-plane modes of the 10 µm notch are 2.2 times
below the measured ones (the paper's Fig. 5), while the ratio a/b follows the paper's Fig. 5(c) to 2.4% at every
notch. The devices carry a tensile stress that no file records. The 10 µm notch's two modes ask for different
stresses: its differential mode asks for 54 MPa in the beam's rails after release, its common mode for 85. Released
from the buried oxide instead (a pedestal left under the supports by the HF undercut, the device layer unstressed),
the stress in the beam falls with the notch. The undercut and the oxide stress trade against each other, and neither
is recorded. The 10 µm notch's common mode stays 14% low (a/b 1.55, measured 1.32) at every undercut and stress
tried: not the stress. With cubic silicon and [100] along the beam, the group's orientation, to which [Leijssen
2017](https://doi.org/10.1038/ncomms16024)'s measured modes also point, the oxide takes −450 MPa at a 4 µm undercut; with [110] it is the isotropic fit
again. Against the paper's Fig. 5(c), a/b averaged over three devices, the released a/b at full with [100] (17
December 2026) is within 1.0% at 0, 1 and 3 µm. At 10 µm the released a/b, 1.58, is 18% above the measured 1.34,
and nothing in the model explains it: under tension a/b depends only on the geometry, which the layout and the SEM
confirm. `lagala2022` compares a/b with Fig. 5(c) and keeps the 10 µm common mode and its a/b as notes.

**21 December 2026: the film stress again, with the paper's values only.** A workstation, 8 threads;
`sliced_nanobeam/run_lagala_stress.py` at smoke and full (7 and 21 minutes) at 0, 150, 300 and 400 MPa, and
`run_lagala_oxide.py --notches 10` (2 minutes). [100] along the beam, 65 nm slit.

- **It repeats the runs below**: the unstressed modes at full, and the 10 µm notch released from the oxide at
  −380 MPa (a 2.3928, b 1.5283 MHz), come back in every digit. The 10 µm notch needs 200 / 323 MPa for a / b at full
  (56.2 / 90.9 in the rails after), 199 / 322 at smoke.
- **One σ for both** is a compromise: 240 MPa puts a 7.8% above and b 10.7% below the measured. The third-order mode
  is then at 9.31 MHz (measured 8.66), with c/a 3.37 (measured 3.38).
- **a/b of Fig. 5(c)** asks for almost no film stress, 5 MPa: 1.002, 1.039, 1.073 and 1.346 at 0, 1, 3 and 10 µm
  (measured 1.007, 1.035, 1.0985, 1.343). The frequencies ask for hundreds, so no film stress fits both.
- **The script interpolates f² between the stresses**, no longer f: predicting the run at 300 MPa from those at 150
  and 400, f² is 0.2% off and f 2%. The output of these runs was written with f (205 / 324 MPa, and 245 for both);
  the numbers here are from its frequencies, interpolated in f².
- At full the direct solver's residual reached 1.2e-7 (expected below 1e-8), and one of the four differential modes
  of the unstressed 3 µm notch was flagged as not converged; that notch's a is the one of 16 December in every digit.

**17 December 2026: the 10 µm common mode, and a/b from Fig. 5(c).** Office desktop, smoke, `lagala2022` with a
film stress (188k unknowns, one notch a process, under 2 GB). With 200 MPa the 10 µm notch gives a 2.569, c 8.824
and b 1.625 MHz (a/b 1.581; measured a 2.56, c 8.66, b 1.94), as the oxide release at full (1.579): the stress
fits a and c, not b.

- **Not the stress.** The axial force is the same along the beam and the notch after any release (nothing else
  carries it), so under tension a/b depends on the geometry only, whatever stress, undercut, orientation or film.
- **Not the layout.** The layout of the fabricated devices (the group's files, unpublished): notch 216 nm × 10.0 µm (x 15 to 25 µm), arm 0.8 µm, 3.5 µm squares, as
  modelled. The inset of Fig. 4 gives the notch 0.367 of the beam's width, about 0.24 µm; a wider notch hardly moves
  a/b at 200 MPa (0.245 µm 1.539, 0.30 µm 1.469). What would fit is a shorter notch: 7 µm gives 1.338, 5 µm 1.197.
- **Not another mode.** In Fig. 5(a) the mixing peaks a−b, 2a−b, a+b, c−b and c+a−b all put b at 1.94 MHz, and
  Fig. 5's sketch is the in-plane common mode. Our other modes near it are out of plane, 1.430 MHz (the strands
  together) and 2.872 MHz (opposed).
- **The device may differ.** No stress, slit or magnification moves b alone. The paper finds the 10 µm notch off
  its trend too (Sec. 5: dissipation, "deformations, buckling").
- **Fig. 5(c)**, read by pixel (±0.003 in ΔΩ/Ω_mean): measured a/b 1.007, 1.035, 1.0985 and 1.343 at 0, 1, 3 and 10
  µm, three devices averaged; the paper's simulation 1.016, 1.044, 1.077, 1.370. Ours unstressed at smoke: 1.002,
  1.040, 1.072, 1.323 (−0.5, +0.5, −2.4, −1.5%); released at full: 1.002, 1.040, 1.110, 1.579 (−0.5, +0.5, +1.0,
  +17.6%). Fig. 5(b)'s 3 µm spectrum has b near 2.54 MHz (ours 2.5047 at full).
- `lagala2022.run` compares a/b with Fig. 5(c) (3%) at 0, 1 and 3 µm; the 10 µm b and a/b are notes.
  `lagala_oxide.structure` and `sliced_nanobeam/run_lagala_oxide.py --notch-width` take the notch's width (default the layout's
  217 nm), for the SEM's 0.24 µm on a workstation.
- **The SEM's 0.24 µm notch at full** (the workstation, 8 threads, 17 December 2026;
  `run_lagala_oxide.py --level full --undercut 4 --oxide-stress -450 --notch-width 0.24 --notches 3 10`, 13
  minutes). Released: 3 µm a 2.7935 MHz, b 2.5359, a/b 1.102 (+0.3% against Fig. 5(c);
  217 nm: +1.0%); 10 µm a 2.5850 (+1.0%), b 1.6738 (−13.7%), a/b 1.544 (+15.0%; 217 nm: +17.6%). σ_xx in a rail at the
  centre 68.9 and 57.3 MPa. As smoke said, the wider notch helps a little and leaves the 10 µm device unexplained.

**16 December 2026: cubic silicon, [100] along the beam.** `lagala2022` and `lagala_oxide` now default to it (the
group's orientation; `Silicon()`), not the isotropic E 170 GPa of the 2017 simulation. Unstressed, smoke, 65 nm
slit:

| notch | a (MHz) | b (MHz) | a/b | measured a/b | isotropic a, b (MHz) |
| --- | --- | --- | --- | --- | --- |
| 0 µm | 1.0182 | 1.0162 | 1.002 | | 1.1440, 1.1415 |
| 1 µm | 1.0189 | 0.9798 | 1.040 | | 1.1446, 1.1017 |
| 3 µm | 1.0182 | 0.9498 | 1.072 | | 1.1438, 1.0691 |
| 10 µm | 1.0189 | 0.7703 | 1.323 | 1.32 | 1.1444, 0.8713 |

At full (a workstation) a is 1.0095, 1.0107, 1.0101,
1.0097 MHz and b 1.0075, 0.9723, 0.9430, 0.7661 MHz (a/b 1.002, 1.039, 1.071, 1.318), 0.8–0.9% below smoke as with
isotropic Si; the 70 nm slit 0.3% higher. Leijssen 2017 in the same run as on 25 November (g0 30.8 MHz, x_zpf 38.7
fm; isotropic, its reference being the group's earlier model).
Every mode falls by 11% (a) to 12% (b), so the stress the measured frequencies ask for rises; the film-stress runs
below are isotropic; with [100] they, and the oxide release at full, are the next paragraph. The 10 µm notch's
unstressed a/b is 1.323 now, at the paper's 1.32.

**17 December 2026: [100] at full, the film stress and the oxide.** A workstation (2 h 12 min for the
film stress, 41 min for the oxide).

- **The film stress** (160 to 460 MPa in steps of 20). What the 10 µm notch's modes need, before release for a / b
  (in the rails after): 200 / 323 MPa (56.1 / 90.9). [100] lowers the unstressed modes by 11–12%, and the softer
  beam keeps more of the film's stress in its rails (71 to 81 MPa against 68 to 75). The 10 µm third-order
  differential mode: 10.91 MHz against 8.66 (c/a 3.25, measured 3.38).
- **The oxide at −450 MPa, 4 µm undercut** (the smoke fit above; 0.88 to 1.08 M unknowns, 12 to 17 GB a
  factorization):

| notch | a, ours / measured (MHz) | | b, ours / measured (MHz) | | a/b, ours / measured | σ_xx in a rail (MPa) |
| --- | --- | --- | --- | --- | --- | --- |
| 0 µm | 2.9309 | | 2.9248 | | 1.002 | 77.2 |
| 1 µm | 2.8596 | | 2.7494 | | 1.040 | 72.5 |
| 3 µm | 2.7808 | | 2.5047 | | 1.110 | 68.2 |
| 10 µm | 2.5563 / 2.560 | −0.1% | 1.6187 / 1.940 | −16.6% | 1.579 / 1.320 | 55.7 |

- **[100] at −450 MPa gives the 10 µm notch as isotropic Si at −380 MPa did** (25 November, smoke: b −14.2% at
  10 µm), and confirms the smoke estimate at full. The largest displacement is 64 nm, under a third of the
  220 nm layer.
- **The 10 µm common mode** stays apart, a/b 1.58.
- The oxide release still explains what the film stress cannot: the stress in the rails falls with the notch (77 to
  56 MPa).
- At the 1 µm notch, unstressed, the direct solver's residual was 1.8e-8 (expected below 1e-8); no mode was flagged.

**25 November 2026, unstressed and with a film stress.** Office desktop, then a workstation at full.
`lagala2022.run` and `sliced_nanobeam/run_lagala_stress.py`. The layout of the fabricated devices of La
Gala's notch study (the group's files, unpublished; BENCHMARK_DATA.md, "The group's published sliced nanobeams"): a beam 2 × 15 µm, 650 nm wide, 220 nm thick, rails 120 nm, 29 trapezoidal holes on each
side, a notch of 217 nm, arms 0.8 µm wide with 3.5 µm corner squares, clamped where they meet the bulk at |y| = 7 µm;
isotropic silicon (E 170 GPa, ν 0.28). Measured: the paper's Fig. 5 for the 10 µm notch. For the stress, each beam is released (`mechanics.release`) from a biaxial film stress σ of 180 to 420 MPa
and f interpolated between the stresses run. Full is the medium preset, 427k to 519k unknowns per class.

| notch | a, smoke / full (MHz) | change | b, smoke / full (MHz) | change | a/b, full | measured / ours, a and b |
| --- | --- | --- | --- | --- | --- | --- |
| 0 µm | 1.1440 / 1.1345 | −0.83% | 1.1415 / 1.1320 | −0.83% | 1.002 | |
| 1 µm | 1.1446 / 1.1357 | −0.78% | 1.1017 / 1.0936 | −0.74% | 1.038 | |
| 3 µm | 1.1438 / 1.1350 | −0.77% | 1.0691 / 1.0617 | −0.69% | 1.069 | |
| 10 µm | 1.1444 / 1.1346 | −0.85% | 0.8713 / 0.8667 | −0.53% | 1.309 | 2.26, 2.24 |

- **The third-order mode says tension**: ours, unstressed, is 5.41 times the first (a clamped beam's 5.40), the
  measured one 3.38, near a string's 3. A uniform scale would need the beam 1.6 times shorter or E / ρ 6 times
  larger. The 70 nm slit for 65 nm raises every frequency by 0.3%; full moves the modes 0.5 to 0.9% from smoke.
- **The stress each frequency of the 10 µm notch needs**, before release for a / b (and in the rails after), at full:
  193 / 306 MPa (53.8 / 85.1); smoke within 3 MPa. The rails keep 0.185 σ with no notch and 0.279 σ with 10 µm, as
  the arms bend in less on a narrow notch.
- **The 10 µm notch's two modes ask for different stresses**: stress raises a/b there (1.59 at 300 MPa), while the
  measured 1.32 is the unstressed one. That device's notch or the device itself differs.
- **Where the stress comes from.** Leijssen & Verhagen, [Sci. Rep. 5, 15974 (2015)](https://doi.org/10.1038/srep15974),
  found a compressive stress. SOI beams clamped straight into the oxide-held bulk are compressed or buckled (Bagheri
  2011, [Nat. Nanotech. 6, 726](https://doi.org/10.1038/nnano.2011.180); Iwase 2012, [J. Micromech. Microeng. 22,
  065028](https://doi.org/10.1088/0960-1317/22/6/065028), −39 MPa; Kurosu 2022, [Jpn. J. Appl. Phys. 61,
  SD1025](https://doi.org/10.35848/1347-4065/ac5532)). Hui 2026 ([Microsyst. Nanoeng. 12,
  132](https://doi.org/10.1038/s41378-026-01277-2)) shows by Raman that it is the BOX acting through the anchor, as
  these models have it; the bonded device layer itself is 2 to 18 MPa tensile (Iida 2000, [J. Appl. Phys. 87,
  675](https://doi.org/10.1063/1.371925); Camassel 2001, [Phys. Rev. B 63,
  035309](https://doi.org/10.1103/PhysRevB.63.035309)). No paper compares a pedestal alongside the beam with pillars
  beyond its ends.

**25 November 2026, with the buried oxide.** A workstation, 32 threads.
`sliced_nanobeam/run_lagala_oxide.py`: −300 MPa with an undercut of 4 µm, −380 MPa with 4 µm, −300 with 3.6 µm and
−300 with 5 µm. The device layer carries no stress; the 3 µm
buried oxide (Sec. 5) the biaxial compression of a thermal oxide (E 72 GPa, ν 0.17 [typical values]). The HF etches it
isotropically from every opening: at depth d it is gone within √(R² − d²), R the undercut [assumed: not recorded]. A
pedestal is left under each bulk strip; the beam, notch, arms and squares are free for R ≥ 3.47 µm. The layout's
window matches Fig. 4's SEM to 0.1 µm. A quarter, with the oxide and 10 µm of handle, at smoke (424k unknowns);
unstressed it gives `lagala2022`'s modes to 0.4%.

| notch | a, ours / measured (MHz) | | b, ours / measured (MHz) | | σ_xx in a rail (MPa) | needed by a, at full (above) |
| --- | --- | --- | --- | --- | --- | --- |
| 0 µm | 2.9203 | | 2.9141 | | 72.0 | |
| 1 µm | 2.8574 | | 2.7539 | | 69.5 | |
| 3 µm | 2.7866 | | 2.5355 | | 65.7 | |
| 10 µm | 2.5789 / 2.56 | +0.7% | 1.6644 / 1.94 | −14.2% | 54.5 | 53.8 |

The oxide at −380 MPa, undercut 4 µm. The oxide stress the measured 10 µm common mode asks for, from f² − f₀²
proportional to it (the −380 MPa run confirms the estimate to 1.2%):

| undercut | σ_xx in a rail at −300 MPa, 0 / 1 / 3 / 10 µm (MPa) | for b, 10 µm |
| --- | --- | --- |
| 3.6 µm | 63.1 / 60.7 / 56.6 / 46.5 | −513 |
| 4 µm | 56.9 / 54.9 / 51.9 / 43.0 | −554 |
| 5 µm | 38.8 / 37.7 / 35.7 / 30.0 | −766 |

- **The stress in the beam falls with the notch** (0.74 to 0.77 at 10 µm of that at 0), where a film stress does
  the opposite. The oxide pulls the supports apart by about a fixed amount, and a longer notch takes up part of it.
- **The undercut and the oxide stress trade against each other**: a deeper undercut lets the strip curl up more over
  its pedestal and less of the pull reaches the arm. An SEM of the undercut would fix the stress.
- **The 10 µm notch's common mode is not the stress**: a/b 1.49 to 1.55 at every undercut and stress, measured 1.32.
- The largest displacement, 39 to 54 nm, is small against the 220 nm layer, so the linear release holds. Smoke only.

**26 November 2026, the stress drawn.** `sliced_nanobeam/plot_lagala_release.py` on a workstation, drawn on the
office desktop. The rails carry 70 to 85 MPa between the holes with no notch, 52 to
63 MPa with 10 µm, the narrower notch more; u_x grows linearly to 5 to 7 nm at the beam's end. The strip on the
pedestal is stretched hard (mean σ_yy 178 to 200 MPa, up to about 500 MPa); the oxide relaxes to a mean σ_xx of −301
to −321 MPa, near −380 MPa only at the handle.

**26 November 2026, the crystal's orientation.** The same at −380 MPa and 4 µm with cubic `Silicon`, [100] at 0° or 45°
from the beam (`sliced_nanobeam/run_lagala_oxide.py --orientation 0` and `45`, a workstation). The isotropic E 170 GPa is close to
E along [110] (169 GPa); along [100] it is 130 GPa. The group's devices run along [100] (the group, 26 November 2026;
not in the papers), as Leijssen 2017's fit (below) also says.

| notch | [100]: a, b at −380 MPa (MHz) | against the measured | oxide for a / b (MPa) | [110]: oxide for a / b (MPa) | a/b unstressed, [100] / measured |
| --- | --- | --- | --- | --- | --- |
| 0 µm | 2.7390, 2.7334 | | | | 1.002 |
| 1 µm | 2.6747, 2.5738 | | | | 1.040 |
| 3 µm | 2.6005, 2.3537 | | | | 1.072 |
| 10 µm | 2.3928, 1.5283 | −6.5%, −21.2% | −447 / −691 | −367 / −558 | 1.323 / 1.320 |

- **[110] gives the isotropic fit again**; **[100] asks for more oxide stress and fits as well**: the beam and its
  supports are softer, the release leaves less in the beam, and the unstressed modes are 10% lower.
- **The 10 µm notch's common mode stays apart**: a/b 1.57 released, 1.32 unstressed and measured.
- −447 MPa is more than the −200 to −350 MPa usually quoted for a thermal oxide; a smaller undercut would ask for less.
  Leijssen's SEM gives 4.2 µm for that process (below).

## Primo 2020 split beam

**Result: explained.** Fig. 3 of Primo et al., [PRL 125, 233601 (2020)](https://doi.org/10.1103/PhysRevLett.125.233601):
the split beam of Wu et al., [PRX 4, 021052 (2014)](https://doi.org/10.1103/PhysRevX.4.021052), its halves offset along
z by 0 to 100 nm, at smoke and order 3. The cavity matches: frequency within 0.07% of theirs at every offset, Q within
0.2 to 2% (4.6% at 0 nm, Q 21,000). g_κ matches: G_κ within 3.4 to 5.3% of their QNM values (the benchmark's 10%), and
within 0.6% of the slope of their own κ over the offset; integrated from 0 to 100 nm it gives a rise of κ/2π of 75.9 GHz
where theirs rose 76.0. G_ω is 6 to 11% below their QNM values (the benchmark's 2%), but their QNM G_ω is not what their
own frequencies do: it is 5 to 19% above their slope, and integrated over the offset it gives a rise of 178.9 GHz where
their frequency rose 160.0. Ours, for the moving half shifted rigidly, gives 162.6 GHz (+1.6%), and lies within the
spread of their slope at each offset (fits of degree 2 and 3 over three ranges; their frequencies are given to 1 GHz).
Their QNM moving-boundary g_ω is high in Fig. 2 as well (2.3 to 3.0% above their moving mesh, [the
ring](#primo-2020-ring-beside-an-absorber)), there with no consequence for ours.

**What it took.** `geom.split_beam`: the still half and the clamp as held regions (`Structure.held`, new: a
moving solid is clamped where it touches one). The holes as their model has them, which their geometry sequence
alone misleads about: a Move that would put hole 0 on the slot is switched off, so each half has 13 holes, hole 0 a
small one at a_min beside the slot. With 12 the frequency was 1.5% high and Q 19% low; the mesh saved in their
model file settled it (BENCHMARK_DATA.md, Part 7). Their mechanics uses linear elements: the cantilever's 7.16 MHz is
7.164 on their own mesh with linear tetrahedra, about 6.90 MHz converged. G = g / x_zpf of the tip does not depend on
it, and the cantilever mode's G_ω is within 0.3 to 1.2% of the rigid shift's.

**At zero offset** the structure is its own mirror image in z, and G must vanish: ours is −0.003 GHz/nm (0.2% of G at
50 nm), the rigid shift's −0.003; their QNM G_ω is 0.129 (7%).

**Our own frequencies over the offset are no check.** Each offset has its own mesh, and at smoke the frequency moves
by some 0.03% from mesh to mesh (tens of GHz, against the 40 GHz the offset adds per 25 nm): f rose 219 GHz from 0 to
100 nm. Our κ, a far smaller number, does not have that noise: the slope of our own κ is within 1% of our G_κ.

**12 December 2026, smoke.** A workstation, 8 threads, with the 13 holes.
`qnm_g0/run_split_beam.py --threads 8 --order 3 --offsets 50`, then `--offsets 0 25 75 100`: 192k to 202k elements, 23 to 27 min
an offset. Ours (Primo's), G in GHz/nm; G_κ in phofo_sim's sign (Primo's Fig. 3 has the other); "slope": of Primo's
own f and f/Q over the offset, a cubic fit over their 21 offsets:

| offset (nm) | f (THz) | Q | G_ω | G_ω, rigid (slope) | G_κ | G_κ, rigid (slope) |
| --- | --- | --- | --- | --- | --- | --- |
| 0 | 195.757 (195.902) | 21,400 (20,458) | −0.003 (0.129) | −0.003 (−0.040) | 0.0079 (0.0079) | 0.0081 (−0.0009) |
| 25 | 195.826 (195.916) | 13,994 (13,719) | 0.896 (1.008) | 0.893 (0.846) | 0.377 (0.358) | 0.375 (0.375) |
| 50 | 195.863 (195.945) | 6,971 (6,900) | 1.720 (1.873) | 1.710 (1.645) | 0.758 (0.727) | 0.756 (0.757) |
| 75 | 195.890 (195.996) | 3,796 (3,757) | 2.420 (2.607) | 2.401 (2.356) | 1.140 (1.103) | 1.137 (1.144) |
| 100 | 195.976 (196.062) | 2,296 (2,291) | 2.949 (3.137) | 2.915 (2.981) | 1.543 (1.482) | 1.538 (1.537) |

The spread of their slope of f (degree 2 and 3, over 0–100, 10–90 and 20–100 nm): 0.76 to 0.90 at 25 nm, 1.61 to
1.67 at 50, 2.35 to 2.40 at 75, 2.88 to 3.18 at 100. The earlier runs at 50 nm with 12 holes
(11 December, orders 2 and 3) are superseded.

**14 December 2026.** The run script now takes the model, its silicon and the choice of the modes from
`benchmarks.primo2020`; nothing in the model changed. 50 nm again on the workstation, 16 threads: every printed number as on 12 December (195.863 THz,
Q 6970.88, G_ω 1.71993, G_κ 0.758186, rigid 1.71026 and 0.75567), 21 min.

## Primo 2020 ring beside an absorber

**Result: pass.** Fig. 2 of Primo et al., [PRL 125, 233601 (2020)](https://doi.org/10.1103/PhysRevLett.125.233601): a
GaAs ring (m = 35) beside a doped ring that absorbs, over their 50 gaps from 20 to 150 nm, against their moving-mesh
finite differences. At medium, order 3: g_ω,MB within 0.11%, g_ω,PE within 0.008%, g_κ,MB within 0.39% and g_κ,PE within
0.48% (the benchmark's 2% and 10%); at fine, g_κ,MB within 0.27% and g_κ,PE within 0.37%. Q is 0.24 to 0.53% below
theirs (fine: 0.13 to 0.44%) and g_κ,PE's error follows it (correlation −0.98 to −0.99), so what is left is the loss
rate itself, not the coupling. Without the dispersion term ½ ∫ ω ∂ε/∂ω E·E in the denominator g_κ,PE is +6.6 to +8.3%
off: the absorber's conductivity makes it needed, though it is under 0.2% of the norm. Their own QNM perturbation is 2.3
to 3.0% off their moving mesh in g_ω,MB and 0.8 to 4.6% in g_κ,MB; ours is closer.

**What it took.** `geom.ring.absorber_wedge`: a wedge of 180°/m with PMC on both planes, the absorber as a held
region, PEC walls named by radius (naming all outside faces also named the interfaces, and made them walls). g0's
displacement extension on an oblique mirror plane, with the mechanics' exact constraint. Complex ε in the surface form,
stored as two real fields. `Material.dispersion` (ω ∂ε/∂ω) in g0's denominator, and the row's `dispersion_share`.
`Material.photoelastic_frame = "cylindrical"`: Primo's cubic p is given in (r, φ, z), and a fixed tensor (the one at
the wedge's middle) put g_ω,PE 0.4 to 0.5% high at every gap and every mesh.

**14 December 2026, medium and fine.** A workstation, 16 threads, with the two corrections
of 13 December below. `qnm_g0/run_ring_absorber.py --preset medium --order 3 --every 1`: 3,941 to 5,562
elements, 11 to 19 s a gap, 12 min in all. Ours (Primo's moving mesh), in kHz and phofo_sim's sign; the errors in %:

| gap (nm) | Q | g_ω,MB | g_κ,MB | g_ω,PE | g_κ,PE | errors: Q, g_ω,MB, g_κ,MB, g_ω,PE, g_κ,PE; g_κ,PE without the term |
| --- | --- | --- | --- | --- | --- | --- |
| 20 | 96.3 (96.6) | 90.87 (90.78) | −75.22 (−75.07) | 242.42 (242.44) | 13.36 (13.32) | −0.26, +0.11, +0.20, −0.007, +0.26; +6.6 |
| 49 | 463.4 (465.1) | 47.25 (47.22) | −7.181 (−7.163) | 248.76 (248.77) | 2.728 (2.719) | −0.35, +0.05, +0.25, −0.005, +0.34; +7.8 |
| 84 | 1396 (1403) | 39.33 (39.32) | −1.457 (−1.451) | 250.97 (250.98) | 0.8995 (0.8956) | −0.47, +0.04, +0.39, −0.003, +0.43; +8.3 |
| 116 | 3040 (3054) | 37.36 (37.35) | −0.5186 (−0.5172) | 251.76 (251.77) | 0.4174 (0.4157) | −0.44, +0.02, +0.27, −0.002, +0.39; +8.0 |
| 150 | 6324 (6357) | 36.56 (36.55) | −0.2133 (−0.2126) | 252.16 (252.16) | 0.2047 (0.2038) | −0.53, +0.02, +0.33, −0.002, +0.46; +7.7 |

The same at fine: 5,651 to 7,802 elements, up to 43 s a gap,
20 min. The largest errors over the 50 gaps, in %:

| | elements | Q | g_ω,MB | g_κ,MB | g_ω,PE | g_κ,PE |
| --- | --- | --- | --- | --- | --- | --- |
| medium | 3.9k to 5.6k | −0.24 to −0.53 | +0.11 | +0.39 | −0.008 | +0.48 |
| fine | 5.7k to 7.8k | −0.13 to −0.44 | +0.12 | +0.27 | −0.007 | +0.37 |
| 12 December (before the corrections) | 8.4k to 10.1k | −0.07 to −0.84 | +0.11 | +0.80 | −0.005 | +0.52 |

The optical frequency is within 4e-5 of theirs at every gap, the mechanical one 4.0943 GHz (4.0944), x_zpf 0.5897 fm
(0.5897). The surface form of g_κ,MB is within 1.6% (volume form 0.39%). Q's error falls with the mesh, slowly, and
still grows with the gap: at 150 nm −0.53% on 3.9k elements, −0.44% on 5.7k, and about −0.31% on the 8.4k of 12
December once the 0.49% of its wrong ε is taken off. So it is not converged at fine; g_κ,PE's error is Q's.

**12 December 2026, medium, before the corrections.** The workstation, 8 threads, with the ring.
`qnm_g0/run_ring_absorber.py --preset medium --order 3 --every 1`: 8,401 to 10,084
elements, 30 to 43 s a gap, 31 min in all. Ours (Primo's moving mesh), in kHz and phofo_sim's sign; the errors in %:

| gap (nm) | Q | g_ω,MB | g_κ,MB | g_ω,PE | g_κ,PE | errors: Q, g_ω,MB, g_κ,MB, g_ω,PE, g_κ,PE; g_κ,PE without the term |
| --- | --- | --- | --- | --- | --- | --- |
| 20 | 96.5 (96.6) | 90.88 (90.78) | −75.14 (−75.07) | 242.43 (242.44) | 13.333 (13.321) | −0.06, +0.11, +0.09, −0.005, +0.09; +6.4 |
| 49 | 462.6 (465.1) | 47.25 (47.22) | −7.196 (−7.163) | 248.76 (248.77) | 2.728 (2.719) | −0.53, +0.07, +0.46, −0.004, +0.31; +7.8 |
| 84 | 1393 (1403) | 39.34 (39.32) | −1.460 (−1.451) | 250.97 (250.98) | 0.8994 (0.8956) | −0.71, +0.06, +0.62, −0.003, +0.42; +8.3 |
| 116 | 3030 (3054) | 37.37 (37.35) | −0.521 (−0.517) | 251.76 (251.77) | 0.4176 (0.4157) | −0.77, +0.05, +0.72, −0.003, +0.46; +8.1 |
| 150 | 6307 (6357) | 36.57 (36.55) | −0.214 (−0.213) | 252.15 (252.16) | 0.2048 (0.2038) | −0.80, +0.05, +0.75, −0.003, +0.48; +7.7 |

The optical frequency is within 3e-5 of theirs at every gap, the mechanical one 4.0943 GHz (4.0944), x_zpf 0.5897 fm
(0.5897). The surface form of g_κ,MB is up to 1.7% off at the largest gaps (volume form 0.75%). Earlier runs, in
`qnm_g0/results`: desktop, smoke, order 2, 8 gaps, with the turning tensor (`qnm_ring_desktop_20261212_1044`):
g_ω,PE within 0.04%, g_κ +0.5 to +1.6%, Q 0.5 to 1.9% low; and with the fixed tensor (`…_20261211_2331`, and
a medium run on the workstation), g_ω,PE +0.4 to +0.5%.

**13 December 2026, two corrections to the model** (found in a review; the table of 12 December is from
before both, the sweeps of 14 December after). The materials, the classes and the choice of the modes are now in
`benchmarks.primo2020`.

* The absorber's ε = 3.46² + iσ/(ε₀ω) was taken at 200 THz for every gap; the mode is at 199.99 to 202.68 THz, and
  Primo's model has σ itself. Taken at each gap's frequency, on one and the same mesh (medium, order 3, the
  desktop), Q rises by 0.35% at 52 nm and by 0.49% at 150 nm, and not at 20 nm: most of the Q error that grew
  with the gap. `primo2020.ring_structure(gap, frequency)` takes the frequency.
* The ring's thickness was declared as half of what it is, so every preset meshed the ring twice as fine as it
  says. Declared in full, medium has 3.9k to 5.2k elements where the sweep above had 8.4k to 10.1k: the sweep above
  is about what "fine" gives now.

With both, three gaps on the desktop, 4 threads, `qnm_g0/run_ring_absorber.py --preset medium --order 3 --gaps 20
51.84 150` (`qnm_g0/results/qnm_ring_preset-medium_order3_gaps20,51.84,150_desktop_20261213_1426`), 13 to 19 s a
gap; errors against Primo's moving mesh in %:

| gap (nm) | elements | Q | g_ω,MB | g_κ,MB | g_ω,PE | g_κ,PE | g_κ,PE without the term |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 20 | 5,163 | −0.26 | +0.11 | +0.20 | −0.007 | +0.26 | +6.6 |
| 51.84 | 4,597 | −0.42 | +0.06 | +0.31 | −0.005 | +0.40 | +8.0 |
| 150 | 3,941 | −0.53 | +0.02 | +0.33 | −0.002 | +0.46 | +7.7 |

All within the criteria on half the elements, and as the sweep of 14 December at these gaps.
