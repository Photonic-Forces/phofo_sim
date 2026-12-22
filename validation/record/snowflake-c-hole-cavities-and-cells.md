# Snowflake C-hole cavities and cells

Part of the [validation record](../../VALIDATION.md), which has the summary, what is open and the contents.

## The cavities on the new default mesh

**Result.** The runs of the [Chen 2026](https://doi.org/10.1038/s41467-025-67956-2), [Kersul 2023](https://doi.org/10.1063/5.0135407) and [Ren 2020](https://doi.org/10.1038/s41467-020-17182-9) cavities on the default mesh. The comparisons are
under each cavity ("Chen 2026 on the default mesh", "Kersul 2023 on the default mesh", "Ren 2020 on the default
mesh"), the mirror cell in "Chen 2026 mirror cell with 8 rows".

**13 November 2026.** A workstation. `snowflake_cavities/run_snowflake_cavities.py --only
bands-chen-8rows chen-default kersul-default chen-grading0.6-pe chen-grading0.6-fillet32.5 ren-default
ren-7rows-default`. Smoke, grading 0.6, full
space. The `-default` runs are on the default mesh; the two `chen-grading0.6-` runs on radius / 2, as on 11
November. The fundamental optical mode is in the x PEC class for all three designs.

| run | elements | optical unknowns | f_o (THz) | λ (nm) | Q_o | f_m (GHz) | g0 (kHz) | √Σg0² (kHz) | s |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| chen-default | 679,683 | 6,543,501 | 193.9929 | 1545.38 | 2.70e6 | 10.20623 | 984.7 | 984.9 | 2263 |
| kersul-default | 674,266 | 6,490,911 | 196.2308 | 1527.75 | 9.1e5 | 10.00925 | 784.9 | 1006.8 | 2128 |
| chen-grading0.6-pe | 613,268 | 5,917,629 | 194.0010 | 1545.31 | 2.65e6 | 10.21528 | 985.3 | 985.5 | 1472 |
| chen-grading0.6-fillet32.5 | 633,808 | 6,114,783 | 194.9675 | 1537.65 | 2.23e6 | 10.17719 | 1000.5 | 1000.5 | 1500 |
| ren-default | 612,554 | 5,893,290 | 192.1751 | 1560.00 | 6.65e6 | 10.16823 | 1082.0 | 1085.7 | 1480 |
| ren-7rows-default | 569,005 | 5,473,668 | 192.1872 | 1559.90 | 2.27e6 | 10.16775 | 1082.9 | 1086.2 | 928 |

## Chen 2026 cavity

Paper: [Chen 2026](https://doi.org/10.1038/s41467-025-67956-2).

**Result: pass against the group's earlier model; explained against the paper.** On the default mesh f_o +0.02%, f_m
−4.3 MHz and g0 −0.1% from the group's beam25; −0.53%, +26 MHz and −1.2% from the paper. With a 32.5 nm C-hole fillet,
which the paper does not give: −0.03%, −2.8 MHz, +0.35%, so the difference is most likely that fillet. f_o and g0 are
converged at smoke, f_m to about 1 MHz on the default mesh.

### Chen 2026 on the default mesh

**13 November 2026.** The runs `chen-default`, `chen-grading0.6-pe` and `chen-grading0.6-fillet32.5` of "The
cavities on the new default mesh".

| against | f_o | f_m | g0 |
| --- | --- | --- | --- |
| radius / 2 (`chen-grading0.6-pe`, which reproduces 11 November to the last digit) | −4.2e-5 | −9.1 MHz | −0.06% |
| the group's beam25 (193.958 THz, 10.2105 GHz, 986 kHz) | +0.02% | −4.3 MHz | −0.1% |
| the paper (1537.24 nm, 10.18 GHz, 997 kHz) | −0.53% | +26.2 MHz | −1.2% |

**Chen 2026 with a 32.5 nm convex C-hole fillet** (the published reading is 40 nm), on the same mesh rules:

| against | f_o | f_m | g0 | Q_o |
| --- | --- | --- | --- | --- |
| 40 nm | +0.50% | −38.1 MHz (−0.37%) | +1.5% | −16% |
| the paper | −0.03% (λ +0.41 nm) | −2.8 MHz | +0.35% | |

- The fillet was chosen on the defect cell to fit f_o and f_m (next section; the cell predicted +0.60% and −0.29%).
  g0 was not fitted and lands within 0.4%. On the default mesh f_m should come down about 9 MHz more, to about −12
  MHz from the paper. The group's earlier model has not run 32.5 nm.
- So the difference is most likely the fillet radius of the paper's C-holes, which its Fig. S1a does not give for
  these corners. `published("Chen2026")` has 32.5 nm since; the validation scripts keep 40 nm, as the group's earlier
  models have.
- **Photoelastic sets** (Biegelsen, [PRL 32, 1196 (1974)](https://doi.org/10.1103/PhysRevLett.32.1196), the
  default): `biegelsen1975_1550` raises g0 by 0.55%, `1550_combined` by 3.2%, with either fillet (g_MB does not
  change). With 32.5 nm Biegelsen 1974 is nearest the paper; the set cannot stand in for the fillet.

### Which inputs move Chen 2026 towards the paper

**13 November 2026.** MacBook, 4 threads. `chen_inputs/run_chen_inputs.py`, 43 s; output
`chen_inputs_macbook_20261113_1411.txt`. phofo_sim and the group's earlier model use the same constants and differ from
the paper by the same amounts. The paper gives none of its constants, and two parts of the geometry are our reading of
its Fig. S1a: which corners get r1 = 40 and r2 = 25 nm, and which half of the nearest snowflakes is stretched by 1.2.
One input at a time on the defect unit cell (3 rows, smoke, about 12k elements): the optical band edge at X and the
mechanical band at Γ that the cavity's modes come from.

| change | f_o (THz) | shift | f_m (GHz) | shift |
| --- | --- | --- | --- | --- |
| the paper against phofo_sim's cavity, converged | | +0.47 to +0.52% | | −0.25 to −0.35% |
| base | 190.4424 | | 10.2582 | |
| n 3.449 (Frey et al., [Proc. SPIE 6273, 790 (2006)](https://doi.org/10.1117/12.672850), below 20 K, for 3.4788) | 191.5363 | +0.57% | | (no change) |
| slab 245 nm (for 250) | 191.2709 | +0.44% | 10.2705 | +0.12% |
| C_ij at 4 K (Hall, [Phys. Rev. 161, 756 (1967)](https://doi.org/10.1103/PhysRev.161.756), for 295 K) | | (no change) | 10.3042 | +0.45% |
| no stretch (1.0, for 1.2) | 189.1813 | −0.66% | 10.2609 | +0.03% |
| snowflake tip fillet 25 nm (for 40) | 190.8123 | +0.19% | 10.2582 | 0.00% |
| C-hole convex fillet 32.5 nm (for 40) | 191.5786 | +0.60% | 10.2286 | −0.29% |
| C-hole convex fillet 25 nm (for 40) | 192.4115 | +1.03% | 10.1805 | −0.76% |
| C-hole fillets swapped (convex 25, concave 40) | 193.1208 | +1.41% | 10.2828 | +0.24% |

- **No material constant fits both**: the low-temperature index fits f_o and leaves f_m, the low-temperature
  stiffness moves f_m away, a thinner slab moves f_o towards the paper and f_m away.
- **The C-hole's convex fillet does**: the only change that moves f_o up and f_m down, in about the ratio the paper
  needs. On the defect's 82 nm arms 40 nm makes the arm ends almost semicircles.
- **The stretch matters for the optics** (−0.66% without it); stretching the other half is not an option of
  `snowflake`, so that reading is not tested.

### Where the Chen 2026 cavity needs its fine fillets

**13 November 2026.** A workstation. `snowflake_cavities/run_snowflake_cavities.py`, grading 0.6. The
floor is 40 nm to the middle of row 2, 50 nm to the middle of row 4, 100 nm beyond (as in the group's earlier
models). The core is `snowflake.cavity`'s (the C-hole strip and the nearest row) unless "strip
core" (|y| below 0.360 µm, as the group's earlier graded meshes).

| run | fillets | elements | f_o (THz) | f_m (GHz) | g0 (kHz) | √Σg0² (kHz) | Q_o |
| --- | --- | --- | --- | --- | --- | --- | --- |
| chen-grading0.6-type1 (12 Nov.) | radius / 2 | 613,268 | 193.8202 | 10.21528 | 982.4 | 982.6 | 2.70e6 |
| chen-grading0.6-curvature3-type1 (12 Nov.) | radius / 3 | 1,219,059 | 193.8928 | 10.20563 | 983.1 | 983.1 | 2.71e6 |
| chen-grading0.6-curvature4-type1 | radius / 4 | 1,972,000 | 193.9131 | 10.20636 | 983.5 | 983.5 | 2.67e6 |
| chen-grading0.6-curvature3-floor-type1 | radius / 3 in the core, floor beyond | 681,121 | 193.8866 | 10.20744 | 982.6 | 983.0 | 2.88e6 |
| chen-grading0.6-curvature3-strip-floor-type1 | the same, strip core | 397,349 | 193.8705 | 10.20797 | 976.1 | 980.3 | 2.72e6 |
| chen-grading0.6-strip-length0.5-floor (full space) | radius / 2 in the strip, floor beyond, `Coarsening(length=0.5)` | 298,616 | 194.0103 | 10.21623 | 982.0 | 985.1 | 2.57e6 |

- **f_m has converged with the fillet resolution**: radius / 3 to / 4 moves it by +0.7 MHz and g0 by +0.04%; f_o
  still by 1.0e-4. From radius / 2 to / 4 f_m falls 8.9 MHz, to 4.1 MHz below the group's beam25.
- **The fine fillets are needed in the core only**: radius / 3 in the core with the floor beyond, against radius / 3
  everywhere, f_o −3.2e-5, f_m +1.8 MHz, g0 −0.05%, at 0.56 times the elements.
- **The nearest row needs them for g0**: with the strip as the core g0 −0.71%, and nearby modes carry 10 to 38 kHz
  each; 40 nm elements on 25 nm fillets cut the nearest row's corners.
- **The cheapest mesh** (strip core, length 0.5, radius / 2; half the unknowns): f_o +4.8e-5, f_m +0.95 MHz, g0
  −0.33%, √Σg0² −0.04%, Q_o −3%. Good enough for scans of differences, not for absolute g0 to 0.1%.

**The cavity default from this**: radius / 3 in `snowflake.cavity`'s core, the floor beyond, grading 0.6. It is
within 1.1 MHz in f_m, 0.09% in g0 and 1.4e-4 in f_o of radius / 4, at 0.35 times its elements; measured only at
grading 0.6.

### The Chen 2026 cavity's mesh convergence

**12 November 2026.** A workstation. `snowflake_cavities/run_snowflake_cavities.py`, 47 to 72 minutes
each. Optics in the x PEC class, type1 so that the finer meshes fit. The reference is smoke, grading 0.6, radius / 2.

| run | what changes | elements | f_o (THz) | Q_o | f_m (GHz) | g0 (kHz) | f_o | f_m | g0 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| chen-grading0.6-type1 | the reference | 613,268 | 193.8202 | 2.70e6 | 10.21528 | 982.4 | | | |
| chen-grading0.6-uniform-type1 | no coarsening | 1,438,355 | 193.8314 | 2.74e6 | 10.21237 | 982.9 | +5.8e-5 | −2.9 MHz | +0.05% |
| chen-grading0.6-medium-type1 | medium | 1,031,851 | 193.8312 | 2.74e6 | 10.21000 | 982.7 | +5.7e-5 | −5.3 MHz | +0.03% |
| chen-grading0.6-curvature3-type1 | radius / 3 | 1,219,059 | 193.8928 | 2.71e6 | 10.20563 | 983.1 | +3.8e-4 | −9.6 MHz | +0.07% |
| chen-type1 | grading 0.3 | 962,315 | 193.8766 | 2.65e6 | 10.20472 | 982.9 | +2.9e-4 | −10.6 MHz | +0.05% |

- **f_o and g0 have converged** at smoke and grading 0.6 (no step moves them by more than 0.04% and 0.07%); f_m
  falls by 3 to 11 MHz at every step, most with the rounded corners (`curvature_safety`, not a preset target).
  Smoke against medium passes `ps.convergence`'s 1e-3.
- **Grading 0.6** against 0.3: f_m 10.6 MHz higher, at 0.64 times the elements and half the memory. **Three PML
  layers** are enough (5: f_o −1.5e-5, Q_o −1.6%, g0 +0.06%).
- **Type1** against the full space on the same mesh: f_o −0.093%, g0 −0.30%, Q_o +1.8%, at 56 GB for 122 GB. Type1
  runs compare with each other, not for g0 to 0.1%.
- The graded meshes have low-Q mechanical modes (Q 100 to 600), probably of the coarsened silicon PML; their g0 is
  below 1 kHz.

### Chen 2026 and Kersul 2023 cavities against the group's earlier models

Paper: [Kersul 2023](https://doi.org/10.1063/5.0135407).

**11 November 2026.** A workstation. `snowflake_cavities/run_snowflake_cavities.py --only
chen-grading0.6 kersul-grading0.6`. Smoke, radius / 2, grading
0.6, full space: the reference mesh until the default mesh of 13 November. Chen 2026 is `chen-grading0.6-pe` to the
last digit (g0 985.3 kHz, MB 594.5, PE 390.9). Kersul 2023: f_o 196.234 THz (earlier model 196.233), the main mode
10.02462 GHz with 844.0 kHz (the group's beam25 10.0288 GHz and 733.1 kHz; the paper 10.102 GHz), √Σg0² 1012.5 kHz
(beam25 1011 and 1010; the paper about 1.0 MHz). Chen: 5.9M optical unknowns, 3839 s; Kersul 5.7M, 3737 s.

- **Compare √Σg0², not the main mode's g0.** Chen 2026 has one mechanical mode carrying the coupling. Kersul 2023
  spreads it over four (300, 218, 844, 411 kHz), and the split depends on the mesh ([Kersul 2023
  cavity](#kersul-2023-cavity)).
- **Why grading 0.6.** At grading 0.3 the Chen octant has 9.28M optical unknowns per class; PARDISO predicted 194.8
  GB inside the 205 GB limit and the factorization failed, as the process also held the mesh and the matrices. Since
  then `ps.limit_memory` counts that too (4.8 kB per optical unknown here).
- **What the cavity mesh costs** (`mesh_cost/run_mesh_cost_check.py`, a workstation): on the Chen mirror cell grading
  0.6 halves the memory and moves the optics by 0.03% and the mechanics by 0.07% (0.9 moved the optics by up to
  0.26%); radius / 1 or / 0.5 fillets cost the mechanics 0.5-0.9%; coarsening the far air saves little, as 51% of
  the air's elements are inside the holes and 40% within 100 nm of the slab. Type1 on the [Chan 2012](https://doi.org/10.1063/1.4747726) cavity at medium:
  f_o −0.01%, g0 −0.07%, Q_o not converged.

## Kersul 2023 cavity

**Result: pass.** √Σg0² on the default mesh is −0.4% from the group's beam25 and +0.7% from the g0 of Kersul et al.,
[APL Photonics 8, 056112 (2023)](https://doi.org/10.1063/5.0135407). Six modes share the coupling, and how it splits
depends on the mesh, so the main mode's own g0 is not compared. Its 11 November run is in "Chen 2026 and Kersul 2023
cavities against the group's earlier models".

### Kersul 2023 on the default mesh

**13 November 2026.** The run `kersul-default` of "The cavities on the new default mesh". Against 11 November
(radius / 2): f_o −1.6e-5, √Σg0² 1006.8 for 1012.5 kHz (−0.6%). √Σg0² against the group's beam25 and beam18 (1011, 1010
kHz): −0.4%, −0.3%; against the paper's g0 (about 1.0 MHz): +0.7%. Six modes share the coupling (9.960, 9.973,
9.987, 10.009, 10.029, 10.074 GHz with 182, 137, 121, 785, 275, 492 kHz; N_eff 2.31), 15 to 25 MHz lower than on 11
November. The main mode's own g0 (785 kHz; beam25 733, beam18 774) depends on how the mesh splits the coupling.

## Ren 2020 cavity

**Result: pass against the group's earlier model; explained against the paper.** On the default mesh f_o −0.03%, f_m
−1.8 MHz and g0 −0.2% from the group's beam25, and g0 +0.3% from omc_ngs. The g0 of Ren et al., [Nat. Commun. 11, 3373
(2020)](https://doi.org/10.1038/s41467-020-17182-9), is 23% higher. No reconstructed input moves g0 by more than 5%; a
photoelastic part doubled by a strain without ½, as in Ren's thesis, would put it 5.9% above the paper. Not confirmed.

### Ren 2020 on the default mesh

**13 November 2026.** The runs `ren-default` and `ren-7rows-default` of "The cavities on the new default mesh".

| against | f_o | f_m | g0 |
| --- | --- | --- | --- |
| the group's beam25 (192.226 THz, 10.170 GHz, 1084 kHz: MB 683, PE 401) | −0.03% | −1.8 MHz | −0.2% (MB 680.7, −0.3%; PE 401.2, +0.05%) |
| omc_ngs (1079 kHz) | | | +0.3% |
| the paper (194 THz, 10.27 GHz, 1.4 MHz) | −0.94% | −102 MHz | −22.7% |
| Ren's 7 rows and 7 mirror cells, for 8 | +6e-5 | −0.5 MHz | +0.09% (Q_o 2.27e6 for 6.65e6) |

Three codes agree on the cavity rebuilt from the paper, and the row count is not the gap. With g_PE doubled
("What could close the Ren 2020 g0 gap"): 680.7 + 2 × 401.2 = 1483 kHz, +5.9% against the paper. That remains the
one candidate of the right size; the paper gives no MB/PE split to confirm it.

### What could close the Ren 2020 g0 gap

**13 November 2026.** MacBook. `ren2020_inputs/run_ren2020_inputs.py`, 13 cases, 906 s;
output `ren2020_inputs_macbook_20261113_1440.txt`.

The group's earlier model gives the Ren 2020 cavity g0 = 1084 kHz, omc_ngs 1079 kHz, the paper's simulation 1.4 MHz. The
mesh and the solver are ruled out (BENCHMARK_DATA.md, Ren 2020). This run changes one reconstructed input at a time on a
cut-down cavity, `published("Ren2020").replace(rows=2, right_cells=2)`: smoke, radius / 1, grading 0.6 (72,175
elements), type1. Q_o is about 3e3 with two mirror cells, so only the shifts are meant.

| change | f_o (THz) | f_m (GHz) | g0 (kHz) | MB | PE | √Σg0² | g0 | √Σg0² | f_m |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| the paper against this base | 194 | 10.27 | 1400 | | | | +31% | | +56 MHz |
| base | 191.639 | 10.2140 | 1069.5 | 671.4 | 398.1 | 1071.2 | | | |
| slot 60 nm by ho (lArm 174.2 → 168.0) | 190.529 | 10.2245 | 1092.6 | 700.6 | 391.9 | 1094.5 | +2.2% | +2.2% | +11 MHz |
| slot 60 nm by hi (lPad 108 → 114.2) | 189.987 | 9.9415 | 799.5 | 504.6 | 294.9 | 1093.9 | −25.2% | +2.1% | −272 MHz |
| slot 55 nm by hi (lPad 108 → 119.2) | 188.664 | 9.7380 | 919.3 | 585.5 | 333.8 | 1115.4 | −14.0% | +4.1% | −476 MHz |
| gap lWav 165 nm (for 175) | 193.179 | 10.4085 | 1107.1 | 714.8 | 392.3 | 1110.2 | +3.5% | +3.6% | +195 MHz |
| gap lWav 185 nm (for 175) | 189.911 | 10.0268 | 1020.1 | 623.5 | 396.6 | 1026.8 | −4.6% | −4.1% | −187 MHz |
| strip hCell 699 nm (for 709) | 191.835 | 10.2096 | 1066.4 | 666.3 | 400.1 | 1074.3 | −0.3% | +0.3% | −4 MHz |
| strip hCell 719 nm (for 709) | 191.348 | 10.2029 | 1073.6 | 676.1 | 397.5 | 1077.0 | +0.4% | +0.5% | −11 MHz |
| every length but t scaled by 0.991 | 193.016 | 10.2842 | 1101.0 | 691.5 | 409.4 | 1104.0 | +2.9% | +3.1% | +70 MHz |
| C-hole convex fillet 25 nm (for 36.1) | 192.392 | 10.1546 | 1108.6 | 698.5 | 410.0 | 1110.3 | +3.7% | +3.6% | −59 MHz |
| C-hole concave fillet 15 nm (for 25) | 191.324 | 10.1718 | 1068.5 | 671.6 | 396.9 | 1070.2 | −0.1% | −0.1% | −42 MHz |
| photoelastic 1550_combined | 191.639 | 10.2140 | 1102.8 | 671.4 | 431.5 | 1104.7 | +3.1% | +3.1% | 0 |
| photoelastic biegelsen1975_1550 | 191.639 | 10.2140 | 1076.0 | 671.4 | 404.7 | 1077.8 | +0.6% | +0.6% | 0 |
| base with g_PE doubled (MB + 2 PE, computed) | | | 1467.6 | | | | +37.2% | | |

- **The slot ho − hi is worth 2 to 4%, not 23%.** It is 66.2 nm in `published("Ren2020")`; Ren's thesis says the
  optimizer bounded it at 60 nm (55 in some iterations). Narrowed by a shorter C, g0 rises 2.2%. By a longer pad
  the breathing mode falls 270 to 480 MHz and its coupling spreads over nearby modes (√Σg0² +2 to +4%).
- **No other reconstructed input comes near.** Each moves g0 by 5% at most within its uncertainty. All the
  favourable ones at once add up to about +18%, with f_m shifts that pull against each other.
- **A doubled photoelastic part is the right size.** Ren's thesis (eq. 1.27) writes the strain without the factor
  ½. If the paper's code did the same, g_PE doubles: +37%, 5% above the paper's 1.4 MHz. Not confirmed: the
  thesis gives no MB/PE split.
- **The measured devices agree with this model**: 1.09 MHz at room temperature, 1.15 to 1.18 MHz at mK, against
  1.07 (here), 1.08 (the earlier model) and 1.4 MHz (the paper's simulation).

## C-hole mirror cells: optical bands

**Result: explained.** Chen's gap is the cavity mode's class, bounded below by the crystal's first band (+0.8%,
+0.1%); Ren's is both classes, bounded by the y PMC strip mode (+1.3%, −0.9%): the two papers seem to define the gap
differently. Eight rows change nothing. Not checked on a finer mesh.

### Chen 2026 mirror cell with 8 rows

**13 November 2026.** The run `bands-chen-8rows` of "The cavities on the new default mesh" (144,965 elements,
476 s). Optical modes at X in THz:

| class | 4 rows (11 November) | 8 rows |
| --- | --- | --- |
| y PEC, modes in the rows | 157.79, 157.82 | 157.43, 157.44, 157.81, 157.82, 158.21, 158.22 |
| y PEC, strip and row 0 | 159.20 (strip), 160.57 (row 0), 203.16 (strip) | 159.20, 160.57, 203.15 |
| y PMC, modes in the rows | 157.80, 157.85 | 157.43, 157.45, 157.81, 157.84, 158.21, 158.23 |
| y PMC, row 0 and strip | 161.19, 189.00 | 161.18, 189.00 |

The row modes stay at 157.4 to 158.2 THz with 8 rows; they do not come up to the top of the crystal's first band
(172.1 THz), and the strip modes do not move. So the line cell's X does not sample that band's top, whatever the
number of rows. Chen's lower gap edge (170.8 THz) matches the crystal's band top (+0.8%): the paper's gap is the
crystal's, not the mirror cell's at X.

### C-hole mirror cells: optical bands at X

**11 November 2026.** A workstation, 32 threads, factorizations limited to 36 GB.
`snowflake_cavities/run_snowflake_cavities.py --only bands`; the crystals' pseudo-gaps on the office desktop. Smoke,
4 snowflake rows, PML side, z PMC, 150-215 THz; in brackets the mode's share of the optical energy in the C-hole
strip (`share_in`). Chen: 79,047 elements, 308 s. Ren: 72,255 elements, 237 s.

| cell, class | modes at X in THz (share in the strip) | free around 195 THz |
| --- | --- | --- |
| Chen 2026, y PEC | 157.79 (0.00), 157.82 (0.02), 159.20 (0.86), 160.57 (0.20), 203.16 (0.93) | 160.57-203.16 |
| Chen 2026, y PMC | 157.80 (0.00), 157.85 (0.00), 161.19 (0.18), 189.00 (0.77) | 189.00 to beyond 215 |
| Ren 2020, y PEC | 164.10 (0.78), 165.02 (0.01), 165.19 (0.07), 166.89 (0.16), 208.07 (0.91) | 166.89-208.07 |
| Ren 2020, y PMC | 165.03 (0.00), 165.09 (0.00), 167.43 (0.14), 192.52 (0.75) | 192.52 to beyond 215 |

Three modes of each class are bands of the snowflake crystal (80-100% of their energy in the rows). The upper gap
edge in y PEC is a strip mode. The crystals' own pseudo-gaps (`safavi_naeini2014.crystal_gaps`, smoke) are
172.1-225.5 THz (Chen) and 180.1-231.3 THz (Ren); with a few rows the line cell samples the crystal's first band
at a few transverse wavevectors only, so its row modes at X stop below that band's top.

| gap | Chen 2026 (paper 170.8-203.0 THz) | Ren 2020 (paper 190-210 THz) |
| --- | --- | --- |
| both classes, every mode | 189.00-203.16 (+10.7%, +0.1%) | 192.52-208.07 (+1.3%, −0.9%) |
| y PEC (the cavity mode's class), every mode | 160.57-203.16 (−6.0%, +0.1%) | 166.89-208.07 (−12.2%, −0.9%) |
| y PEC, from the top of the crystal's first band | 172.1-203.16 (+0.8%, +0.1%) | 180.1-208.07 (−5.2%, −0.9%) |

Chen's gap fits the cavity mode's class, bounded below by the crystal's first band; Ren's fits both classes,
bounded below by the y PMC strip mode. The two papers seem to define the gap differently. Eight rows change
nothing ("Chen 2026 mirror cell with 8 rows"). Not checked: a finer mesh.

## C-hole line cells: mechanical bands

**Result: pass.** The mechanical gaps of the Chen and Ren mirror cells are within 1.3% of the papers, and the defect
cells' guided bands lie in them.

**11 November 2026.** MacBook, no MKL (UMFPACK and SciPy). Smoke, **4 snowflake rows** (the papers' cavities and
the group's earlier models have 8), modes symmetric in y and z, 9 wavevectors from Γ to X, 9-11.2 GHz. The slab runs on
past the rows into a silicon PML (`unit_cell(..., side="pml")`, the default) and modes below Q = 1000 are dropped
(`bloch.solve(q_min=...)`). A gap is the interval with no mode at any wavevector that holds the paper's cavity
frequency (`Bands.free_interval`). Each cell 74-86k elements, about 3 min; `examples/devices/snowflake_chole.ipynb` reruns the line cells.

| cell | phofo_sim | reference | difference |
| --- | --- | --- | --- |
| Chen 2026 mirror, gap | 9.962-10.433 GHz | 9.99-10.49 GHz (Chen SI) | −0.3%, −0.5% |
| Ren 2020 mirror, gap | 9.908-10.467 GHz | 10.0-10.6 GHz (Ren) | −0.9%, −1.3% |
| Chen 2026 defect, guided band at Γ | 10.240 GHz | cavity 10.18 GHz (Chen), 10.2105 GHz (the group's beam25) | in the mirror gap, just above the cavity |
| Ren 2020 defect, guided band at Γ | 10.191 GHz | cavity 10.27 GHz (Ren), 10.170 GHz (the group's beam25) | in the mirror gap |
| Ren 2020 crystal (a, r, w, t) = (500, 205, 75, 220) nm, full phononic gap | 8.965-10.981 GHz | 8.85-11.05 GHz (Ren) | +1.3%, −0.6% |
| Ren 2020 crystal, TE-like pseudo-gap | 180.1-231.3 THz | 180-240 THz (Ren) | +0.1%, −3.6% |

(The crystal rows and the Chen and Ren defect rows are from clamped-side cells.)

- **The side of the cell.** A cell cut off beside its last row holds edge modes there, 95-98% of their ρ|u|² in
  the outermost row (`snowflake.edge_share`), with a free side and with a clamped one. With the PML side they leak
  away (Q 8-10) while the modes of the line keep Q of 4e5 to 4e13, so the Q filter separates them.

## Safavi-Naeini 2014 crystal

Paper: [Safavi-Naeini 2014](https://doi.org/10.1103/PhysRevLett.112.153603).

**Result: explained.** At full level the optical pseudo-gap is within 2.0% of the paper; the lower edge of the
mechanical gap is +5.5% and fails its 4%, converged, so not from the mesh. Most likely the paper's bands are at r ≈
205 nm, where all four edges are within tolerance; the paper does not give that radius. The cell is a rhombus, as
NGSolve gets the hexagon's Bloch phases wrong.

### Safavi-Naeini 2014 crystal at full level

**11 November 2026.** A workstation, 32 threads, factorizations limited to 36 GB.
`safavi_naeini_full/run_safavi_naeini_full.py`; the checks of causes on the office desktop.
`run_unit_cell("full", text_radius=True)`: fine (order 3), 213,756 optical and 47,284 mechanical unknowns, 3830 s
for both radii.

| quantity | phofo_sim | paper | difference |
| --- | --- | --- | --- |
| optical pseudo-gap, r = 200 nm | 181.28-231.12 THz | 185-235 THz | −2.0%, −1.7% (tolerance 3%: pass) |
| mechanical gap, r = 200 nm | 7.279-9.491 GHz | 6.9-9.5 GHz | **+5.5%**, −0.1% (tolerance 4%: the lower edge fails) |
| optical, r = 210 nm (the text's radius) | 188.3-235.8 THz | | +1.8%, +0.3% |
| mechanical, r = 210 nm | 6.478-9.205 GHz | | −6.1%, −3.1% |

The lower mechanical edge has converged: 7.584 (smoke), 7.450 (medium), 7.296 (medium at order 3), 7.279 GHz
(fine). So the 5.5% comes from the model. Three possible causes, mechanics at Γ, M and K on the medium mesh:

| case | unknowns | gap (GHz) | against the paper | against sharp, r = 200 nm |
| --- | --- | --- | --- | --- |
| sharp, r = 200 nm, order 3 | 29,461 | 7.297-9.503 | +5.8%, +0.0% | |
| [100] turned 15° from x, order 3 | 29,461 | 7.182-9.518 | +4.1%, +0.2% | −1.6%, +0.2% |
| r = 205 nm, order 3 | 31,138 | 6.883-9.343 | −0.2%, −1.7% | −5.7%, −1.7% |
| sharp, r = 200 nm, order 2 | 9,549 | 7.448-9.606 | +7.9%, +1.1% | |
| fillets 10 nm (tips) and 10 nm (notches), order 2 | 140,506 | 7.592-9.828 | +10.0%, +3.5% | +1.9%, +2.3% |
| fillets 20 nm and 15 nm, order 2 | 62,294 | 8.145-10.272 | +18.0%, +8.1% | +9.4%, +6.9% |

- The crystal orientation moves the lower edge by 1.6% at most (0° and 15° are the two ends).
- Rounded corners raise both edges, away from the paper's values.
- r = 205 nm fits both mechanical edges and the optics (184.5-233.4 THz at smoke: −0.3%, −0.7%). It lies between
  the paper's Fig. 1 (200 nm) and its text (210 nm); that does not show the paper used it.

The pass/fail case stays at r = 200 nm, as Fig. 1 says, and the 4% tolerance is not widened to make the full level
pass.

**Most likely the paper's bands are at r ≈ 205 nm (14 November 2026).** One radius puts all four gap edges within their
tolerances at once (mechanics −0.2% and −1.7% at medium, order 3; optics −0.3% and −0.7% at smoke), where r = 200 nm
misses the lower mechanical edge by 5.5% and the other inputs tried (orientation, fillets) do not move it the right way
or far enough. 205 nm lies between the paper's two radii, 200 nm in Fig. 1 and 210 nm in the text, and the lower edge,
set by the bending of the webs, is the edge most sensitive to r (−5.7% for +5 nm). The paper does not give 205 nm, so
this is a suspicion, not a finding; the design paper's isotropic silicon (E = 170 GPa, Safavi-Naeini 2010: Safavi-Naeini
& Painter, [Opt. Express 18, 14926 (2010)](https://doi.org/10.1364/OE.18.014926)) is not tried.

### The snowflake cell

**10 November 2026.** 4 threads, UMFPACK. `geom.snowflake`, `benchmarks.safavi_naeini2014`.

**The cell is a rhombus, not a hexagon.** The hexagonal Wigner-Seitz cell has three pairs of periodic faces for
two lattice vectors, and NGSolve 6.2.2608 (`Periodic`) gets the Bloch phases of its corners wrong. The empty
hexagonal lattice (air between metal plates, medium, order 3) in such a cell is right at Γ (346.17 THz to 1e-5)
and wrong away from it: at M 182.8, 202.2, 285.7, 326.9 THz for the exact 173.09 (twice) and 299.79 (twice); at K
195.4, 213.0, 227.7 THz for the three-fold 199.86. The rhombus spanned by a1 and a2 agrees to 1e-6 at M, K and a
low-symmetry point. `bloch.solve` now refuses a cell with more face pairs than lattice vectors away from Γ
(`check_identifications`; `tests/test_eigenvalue_bloch.py`).

**Refinement at periodic images.** netgen meshes one face of a periodic pair and copies it, so webs cut by the
cell's sides got 1.4 (smoke) and 2.0 (medium) elements against targets of 2 and 3. The mesher now also refines at
the images of every refinement point shifted by a lattice vector (`meshing.periodic_images`). Webs then: 2.15,
2.0, 2.33 (smoke); 3.01, 2.75, 3.06 (medium); 4.49, 4.40, 4.09 (fine, target 4).

**Band gaps, Safavi-Naeini 2014**, r = 200 nm as in the paper's Fig. 1. Paper: phononic gap 6.9-9.5 GHz, optical
pseudo-gap 185-235 THz.

| mesh | mechanical unknowns | phononic gap (GHz) | time |
| --- | --- | --- | --- |
| smoke, 3 or 6 steps per leg | 3,243 | 7.584-9.708 | 10 s, 19 s |
| medium, 4 steps per leg | 7,010 | 7.450-9.609 | 35 s |
| medium at order 3, 4 steps per leg | 21,754 | 7.296-9.502 | 240 s |

- The lower edge is set by the bending of the webs, the least resolved feature; the smoke mesh is 10% high on it,
  hence the smoke tolerances (4% optics, 12% mechanics). The full level is in "Safavi-Naeini 2014 crystal at
  full level". Since the meshes repeat, smoke gives 7.524-9.664 GHz.
- Optical pseudo-gap at smoke: 181.2-230.9 THz (−2.1%, −1.8%).
- r = 210 nm (the text's radius): 6.648-9.344 GHz at smoke, 6.487-9.210 GHz at medium order 3.
- The material is not given in the paper; `Silicon()` with x along [100] is used.

**Rounded snowflake corners.** netgen refines along curved edges to about radius / `curvature_safety` (default
2), far finer than the targets ask. Lowering it saves elements but folds curved ones, so the default stays 2:

| cell, smoke | curvature_safety 2 | 1 | 0.5 |
| --- | --- | --- | --- |
| Safavi-Naeini, fillets 20 / 15 nm (sharp: 2,055) | 33,259, 0 folded | 10,438, 9 folded | 3,579, 8 folded |
| Chen-like (a 502, r 201, w 80.4, t 250, fillets 40 / 25 nm) | 41,152, 0 folded | 32,192, 3 folded | 31,067, 11 folded |
| nanobeam cell (Chan 2012) | 1,746, 0 folded | 1,381 | 1,282 |

The Chen-like cell kept 31k elements at any setting: 40 nm tip fillets on an 80.4 nm arm leave a flat of 0.4 nm
across the tip. A flat shorter than 2 nm is now rounded away (`SnowflakeCrystal.tip_radius`; the wall moves by
less than 1 nm): 14,663 elements, 0 folded.
